"""Verification of the dextran transport models (continuum and particles). Run through run_demo.py --dextran or

    python -m chipcfd.verify_dextran [quick|full]

Every check returns value, reference, relative error (or z-score) and pass/fail against a stated tolerance.
"""
import json
import math
import os
import sys
import time

import numpy as np

from . import dextran as dx, gci, particles as P, transport as T
from .params import DextranParams, Geometry


def _chk(name, value, ref, tol, note=""):
    err = abs(value - ref) / abs(ref) if ref else abs(value)
    return dict(name=name, value=float(value), reference=float(ref), rel_error=float(err), tol=tol, ok=bool(err <= tol), note=note)


def analytic_continuum(log=print):
    out = []
    out.append(_chk("water viscosity 25 C (mPa s)", dx.mu_water(25) * 1e3, 0.8900, 1e-4, "IAPWS R12-08"))
    out.append(_chk("water viscosity 37 C (mPa s)", dx.mu_water(37) * 1e3, 0.6913, 1e-4, "IAPWS R12-08"))
    g1 = Geometry(h_pg_ridge_mm=0.0)                                   # no ridge: the cross-section is 1D in y
    D = 1.5e-10
    for d in (5.0, 2.5):
        G = T.build_grid(g1, d)
        r = T.simulate(G, D, D, lumen="flushed", t_end=120.0, dt=0.25, out_every=480, snapshots=(120.0,))
        c = r["snaps"][120][0]; yy = G["y"]; m = yy > G["y1"]
        ex = np.array([math.erfc((v - G["y1"] + G["d"] / 2) / (2 * math.sqrt(D * 120.0))) for v in yy[m]])
        out.append(_chk(f"semi-infinite slab, max profile error vs erfc (d={d} um)", float(np.abs(c[m] - ex).max()), 0.0,
                        2e-3 if d == 5.0 else 5e-4, "absolute error, concentration units"))
    G = T.build_grid(g1, 5.0); d = G["d"]
    r = T.simulate(G, D, D, lumen="flushed", t_end=1800.0, dt=2.5, out_every=720)
    L = G["W"] - G["y1"] + d / 2
    n = np.arange(200); kn = (2 * n + 1) * math.pi / (2 * L)
    mass = (L - d / 2) - np.sum(4 / ((2 * n + 1) * math.pi) * np.cos(kn * d / 2) / kn * np.exp(-D * kn ** 2 * 1800.0))
    out.append(_chk("finite slab uptake at 30 min vs Fourier series", (r["m_gelregion"][-1] + r["m_lane2"][-1]) / G["h"], mass, 1e-3))
    # steady flux: lumen | membrane | gel layer | medium layer | sink, exact series resistance
    eps, Dg, Phi, kap = 0.9, 0.5 * D, 0.8, 1e-7
    r = T.simulate(G, D, Dg, eps_gel=eps, Phi=Phi, kappa=kap, lumen="flushed", t_end=40000.0, dt=50.0, out_every=800, far_zero=True)
    L1, L2 = G["y4"] - G["y1"], (G["W"] - d / 2) - G["y4"]
    Ptot = 1.0 / ((d / 2) / D + 1.0 / kap + L1 / (eps * Dg * Phi) + L2 / D)
    out.append(_chk("steady flux, membrane + two layers vs 1/P = 1/kappa + L1/D1 + L2/D2", r["flux_in"][-1] / G["h"], Ptot, 1e-6))
    # conservation: closed system and flushed system with flow
    G = T.build_grid(None, 5.0)
    r = T.simulate(G, D, 0.9 * D, eps_gel=0.99, kappa=1e-8, lumen="resolved", t_end=1800.0, dt=5.0)
    out.append(_chk("mass conservation, closed cross-section (relative drift)", r["m_total"][-1] / r["m_total"][0], 1.0, 1e-9))
    F = T.darcy_unit_flow(G, 1e-13, 0.75e-3)
    r = T.simulate(G, D, 0.9 * D, eps_gel=0.99, lumen="flushed", flow=F, dp_Pa=11.0, t_end=1800.0, dt=5.0)
    out.append(_chk("mass conservation with flow: content + outflow vs input", (r["m_total"][-1] + r["m_out"][-1]) / r["m_in"][-1], 1.0, 1e-9))
    out.append(_chk("volume conservation of the Darcy solution: outflow / inflow", F["q_per_Pa"] / F["q_in_per_Pa"], 1.0, 1e-9))
    # curved membrane: membrane-limited flux must correspond to the arc length pi r, not the staircase length 4 r
    for d in (5.0, 2.5, 1.25):
        Gs = T.build_grid(None, d, "semi")
        r = T.simulate(Gs, D, D, kappa=1e-11, lumen="flushed", t_end=10.0, dt=1.0, out_every=10)
        out.append(_chk(f"curved meniscus: membrane-limited flux / kappa = arc length (d={d} um), um",
                        r["flux_in"][-1] / 1e-11 * 1e6, math.pi * Gs["r_men"] * 1e6, 1e-3, "normalised staircase factor; 4 r = 330 um without it"))
    for c in out:
        log(f"   {'ok ' if c['ok'] else 'FAIL'} {c['name']}: {c['value']:.6g} (reference {c['reference']:.6g}, error {c['rel_error']:.1e})")
    return out


def grid_convergence(dp: DextranParams = None, log=print):
    """Three grids (5, 2.5, 1.25 um), Richardson extrapolation and GCI (Celik et al. 2008) for the production cases."""
    dp = dp or DextranParams()
    sp = dx.make_species("10k", dp, monodisperse=True)[0]
    H = dx.hindrance(sp.Rh, dp); eps = 1 - dx.gel_solid_fraction(dp)
    cases = dict(monolayer=dict(kappa=dp.mono.Pe_10k_m_s, lumen="flushed"), acellular=dict(lumen="flushed"),
                 acellular_flow=dict(lumen="flushed", dp_Pa=11.0))
    res = {}
    for name, kw in cases.items():
        vals = {"gel_roi_30min": [], "papp": [], "gel_roi_5min": []}
        for d in (5.0, 2.5, 1.25):
            G = T.build_grid(None, d)
            if "dp_Pa" in kw:
                kw = dict(kw, flow=T.darcy_unit_flow(G, dp.gel.k, 0.75e-3))
            r = T.simulate(G, sp.D0, H * sp.D0, eps_gel=eps, t_end=1800.0, dt=5.0, **kw)
            ratio = r["roi_mean"]["gel"] / r["roi_mean"]["lumen"]
            vals["gel_roi_30min"].append(r["roi_mean"]["gel"][-1]); vals["gel_roi_5min"].append(r["roi_mean"]["gel"][5])
            vals["papp"].append(T.papp_from_ratio(r["t"], ratio, G))
        res[name] = {k: dict(levels=v, **gci.gci(v[2], v[1], v[0], 1.25, 2.5, 5.0)) for k, v in vals.items()}
        g = res[name]["gel_roi_30min"]
        log(f"   {name:<15} gel ROI at 30 min: {g['levels'][0]:.5f} / {g['levels'][1]:.5f} / {g['levels'][2]:.5f}  "
            f"extrapolated {g['ext']:.5f}, GCI {g['gci'] * 100:.3f} %, order {g['p']:.2f}")
    # time step
    G = T.build_grid(None, 2.5); ts = {}
    for name, kw in (("monolayer", dict(kappa=dp.mono.Pe_10k_m_s)), ("acellular", {})):
        v = []
        for dt in (10.0, 5.0, 2.5):
            r = T.simulate(G, sp.D0, H * sp.D0, eps_gel=eps, lumen="flushed", t_end=1800.0, dt=dt, out_every=int(300 / dt), **kw)
            v.append([r["roi_mean"]["gel"][1], r["roi_mean"]["gel"][-1]])
        ts[name] = dict(dt=[10.0, 5.0, 2.5], gel_roi_5min=[a[0] for a in v], gel_roi_30min=[a[1] for a in v])
        log(f"   {name:<15} time step 10 / 5 / 2.5 s: gel ROI at 5 min {v[0][0]:.6f} / {v[1][0]:.6f} / {v[2][0]:.6f}")
    return dict(grid=res, time_step=ts)


def particle_tests(level="full", log=print):
    out = []; t0 = time.time()
    D = 1.5e-10
    # 1. a uniform field must stay uniform across a diffusivity jump (and a porosity / partition jump)
    G = T.build_grid(None, 5.0); eps, Dg, Phi = 0.9, 0.5 * D, 0.8
    N = 100000 if level == "full" else 30000
    r = P.run(G, D, Dg, eps_gel=eps, Phi=Phi, N=N, dt=0.2, t_end=600.0, init="uniform", seed=11, out_dt=600.0, prof_bin_um=50.0)
    prof = r["prof"][-1]; yb = r["y_prof"]; S = eps * Phi
    regs = dict(lumen=(yb < G["y1"], 1.0, 1.0), gel_over_ridge=(((yb > G["y1"]) & (yb < G["y2"])) | ((yb > G["y3"]) & (yb < G["y4"])), S * (G["h"] - G["hr"]) / G["h"], (G["h"] - G["hr"]) / G["h"]),
                gel_lane=((yb > G["y2"]) & (yb < G["y3"]), S, 1.0), far_lane=(yb > G["y4"], 1.0, 1.0))
    for k, (m, ref, areafrac) in regs.items():
        val = prof[m].mean()
        nexp = ref * m.sum() * 50e-6 * G["h"] / r["weight"]            # expected particle count in the region
        c = _chk(f"uniform stays uniform, {k} (depth-averaged concentration)", val, ref, max(0.01, 3.0 / math.sqrt(nexp)),
                 f"D_gel/D0 = 0.5, eps = 0.9, Phi = 0.8; statistical s.d. {1 / math.sqrt(nexp):.4f}")
        out.append(c)
    # 2. steady flux through two layers, without and with a membrane, against the exact series resistance.
    #    Small 1D geometry (lumen 100 um | gel 150 um | medium 100 um, no ridge) so that the steady state is reached:
    #    the slowest transient decays with L^2 / (pi^2 D), about 70 s here; the flux is averaged after 8-10 of these.
    g1 = Geometry(w_perf_mm=0.1, w_gel_mm=0.1, w_pg_mm=0.025, h_pg_ridge_mm=0.0); G1 = T.build_grid(g1, 5.0)
    L1, L2 = G1["y4"] - G1["y1"], G1["W"] - G1["y4"]
    for name, kap, dt, tt, t_avg in (("no membrane", None, 0.05, 1500.0, 700.0), ("membrane", 3e-7, 0.01, 1300.0 if level == "full" else 900.0, 600.0)):
        Ptot = 1.0 / ((1.0 / kap if kap else 0.0) + L1 / (eps * Dg) + L2 / D)
        rb = P.batches(G1, n_batch=2, seed0=40, D0=D, D_gel=Dg, eps_gel=eps, kappa=kap, lumen="flushed", N=10000, dt=dt, t_end=tt,
                       out_dt=50.0, absorb_far=True)
        rates = []
        for q in rb["runs"]:
            m = q["t"] >= t_avg
            rates.append((q["removed_t"][m][-1] - q["removed_t"][m][0]) / (q["t"][m][-1] - q["t"][m][0]) / G1["h"])
        counts = np.mean([(q["removed_t"][q["t"] >= t_avg][-1] - q["removed_t"][q["t"] >= t_avg][0]) / q["weight"] for q in rb["runs"]]) * len(rates)
        val = float(np.mean(rates)); se = 1.0 / math.sqrt(counts)
        pt = rb["runs"][0]["p_transit"]
        out.append(_chk(f"particles: steady flux through gel + medium layers, {name}, vs exact series (m/s)", val, Ptot, max(0.02, 3 * se),
                        (f"transit probabilities {pt[0]:.4f} / {pt[1]:.4f}; " if kap else "") + f"statistical s.d. {se * 100:.2f} % ({counts:.0f} particles absorbed)"))
    for c in out:
        log(f"   {'ok ' if c['ok'] else 'FAIL'} {c['name']}: {c['value']:.5g} (reference {c['reference']:.5g}, error {c['rel_error'] * 100:.2f} %)")
    log(f"   particle tests {time.time() - t0:.0f} s")
    return out


def particle_vs_continuum(dp: DextranParams = None, level="full", log=print):
    """Production cases, 10 kDa mode: particles (independent seeds, 95 % CI) against the 1.25-um-extrapolated continuum."""
    dp = dp or DextranParams()
    sp = dx.make_species("10k", dp, monodisperse=True)[0]
    H = dx.hindrance(sp.Rh, dp); eps = 1 - dx.gel_solid_fraction(dp); Dg = H * sp.D0
    G = T.build_grid(None, 2.5); Gp = T.build_grid(None, 5.0)
    nb = 8 if level == "full" else 3; N = 50000 if level == "full" else 20000
    res = {}
    F = T.darcy_unit_flow(Gp, dp.gel.k, 0.75e-3); F2 = T.darcy_unit_flow(G, dp.gel.k, 0.75e-3)
    cases = dict(monolayer=(dict(kappa=dp.mono.Pe_10k_m_s, lumen="resolved"), {}, {}),
                 acellular=(dict(lumen="resolved"), {}, {}),
                 acellular_flow=(dict(lumen="flushed", dp_Pa=11.0), dict(flow=F2), dict(flow=F)))
    for name, (kw, kc, kp) in cases.items():
        t0 = time.time()
        c = T.simulate(G, sp.D0, Dg, eps_gel=eps, t_end=1800.0, dt=2.5, out_every=24, **kw, **kc)
        b = P.batches(Gp, n_batch=nb if name != "acellular_flow" else max(3, nb // 2), seed0=200, D0=sp.D0, D_gel=Dg, eps_gel=eps, N=N if name != "acellular_flow" else N // 2,
                      dt=0.2, t_end=1800.0, **kw, **kp)
        key = "m_gelregion" if name == "monolayer" else "gel"
        cv = c["m_gelregion"] + c["m_lane2"] if name == "monolayer" else c["roi_mean"]["gel"]
        if name == "monolayer":                                         # everything that crossed the membrane
            pv = np.array([q["m_gelregion"] + q["m_lane2"] for q in b["runs"]])
            from scipy import stats
            mean, ci = pv.mean(0), stats.t.ppf(0.975, len(pv) - 1) * pv.std(0, ddof=1) / math.sqrt(len(pv))
        else:
            mean, ci = b["gel"]["mean"], b["gel"]["ci95"]
        idx = [5, 15, 30]
        res[name] = dict(t_min=[5, 15, 30], continuum=[float(cv[i]) for i in idx], particles=[float(mean[i]) for i in idx],
                         ci95=[float(ci[i]) for i in idx], quantity="solute beyond the membrane (m2)" if name == "monolayer" else "gel ROI mean",
                         n_batch=b["n_batch"], N=N, dt=0.2, p_transit=b["runs"][0]["p_transit"], reverted=int(sum(q["reverted"] for q in b["runs"])),
                         series=dict(t=c["t"].tolist(), continuum=np.asarray(cv).tolist(), particles=mean.tolist(), ci95=ci.tolist()),
                         prof=dict(y=b["y_prof"].tolist(), particles=b["prof"]["mean"][-1].tolist(), ci95=b["prof"]["ci95"][-1].tolist(),
                                   y_c=c["y"].tolist(), continuum=c["prof"][-1].tolist()))
        z = [(p - q) / max(e / 2.0, 1e-30) for p, q, e in zip(res[name]["particles"], res[name]["continuum"], res[name]["ci95"])]
        res[name]["within_ci"] = [bool(abs(p - q) <= e) for p, q, e in zip(res[name]["particles"], res[name]["continuum"], res[name]["ci95"])]
        log(f"   {name:<15} 30 min: particles {res[name]['particles'][2]:.5g} +- {res[name]['ci95'][2]:.2g} (95 % CI), continuum {res[name]['continuum'][2]:.5g}"
            f"  [{time.time() - t0:.0f} s]")
    return res


def particle_convergence(dp: DextranParams = None, level="full", log=print):
    """Monolayer case: halve the time step and double the particle number."""
    dp = dp or DextranParams()
    sp = dx.make_species("10k", dp, monodisperse=True)[0]
    H = dx.hindrance(sp.Rh, dp); eps = 1 - dx.gel_solid_fraction(dp); Dg = H * sp.D0
    Gp = T.build_grid(None, 5.0); G = T.build_grid(None, 2.5)
    c = T.simulate(G, sp.D0, Dg, eps_gel=eps, kappa=dp.mono.Pe_10k_m_s, lumen="resolved", t_end=1800.0, dt=2.5, out_every=720)
    ref = float(c["m_gelregion"][-1] + c["m_lane2"][-1])
    nb = 6 if level == "full" else 3
    rows = []
    sets = [(0.4, 50000), (0.2, 50000), (0.1, 50000), (0.2, 25000), (0.2, 100000)] if level == "full" else [(0.4, 20000), (0.2, 20000), (0.2, 40000)]
    from scipy import stats
    for dt, N in sets:
        t0 = time.time()
        b = P.batches(Gp, n_batch=nb, seed0=300, D0=sp.D0, D_gel=Dg, eps_gel=eps, kappa=dp.mono.Pe_10k_m_s, lumen="resolved", N=N, dt=dt,
                      t_end=1800.0, out_dt=1800.0)
        v = np.array([q["m_gelregion"][-1] + q["m_lane2"][-1] for q in b["runs"]])
        ci = stats.t.ppf(0.975, nb - 1) * v.std(ddof=1) / math.sqrt(nb)
        rows.append(dict(dt=dt, N=N, n_batch=nb, value=float(v.mean()), ci95=float(ci), rel_to_continuum=float(v.mean() / ref - 1),
                         ci95_rel=float(ci / ref), p_transit=b["runs"][0]["p_transit"][0], seconds=time.time() - t0))
        log(f"   dt {dt:<4} s, N {N:>6}: {v.mean() / ref - 1:+.2%} vs continuum, 95 % CI +-{ci / ref:.2%}  [{time.time() - t0:.0f} s]")
    return dict(reference=ref, rows=rows)


def run(level="full", log=print, out_json=None):
    res = {}
    log("Analytical tests, continuum model"); res["analytic_continuum"] = analytic_continuum(log)
    log("Grid and time-step convergence"); res["convergence"] = grid_convergence(log=log)
    log("Analytical tests, particle model"); res["analytic_particles"] = particle_tests(level, log)
    log("Particles against the continuum model"); res["particle_vs_continuum"] = particle_vs_continuum(level=level, log=log)
    log("Particle convergence (time step, particle number)"); res["particle_convergence"] = particle_convergence(level=level, log=log)
    res["all_ok"] = bool(all(c["ok"] for c in res["analytic_continuum"] + res["analytic_particles"]))
    if out_json:
        with open(out_json, "w") as fh:
            json.dump(res, fh, indent=1)
    return res


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "full")
