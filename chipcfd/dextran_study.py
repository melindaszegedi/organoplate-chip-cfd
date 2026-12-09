"""Dextran transfer study: conditions -> flow (hydrostatic heads) -> continuum transport per size class -> readouts
(intensity ratio, Papp, P_eff) -> sensitivity -> particle tracing -> 3D check -> verification.

No experimental data were available when this was written: the monolayer permeability is an input, not a fit, and
every result for the monolayer is a prediction for the stated Pe. `calibration` gives Papp as a function of Pe so that
a measured Papp can be converted into Pe.
"""
import copy
import time

import numpy as np

from . import dextran as dx, heads, particles as P, threed, transport as T
from .params import DextranParams, Params


def _species_inputs(sp, dp, D0_ref):
    H = dx.hindrance(sp.Rh, dp)
    return dict(D0=sp.D0, D_gel=H * sp.D0, eps_gel=1.0 - dx.gel_solid_fraction(dp), Phi=dp.gel.partition,
                kappa=dx.monolayer_Pe(sp, dp, D0_ref))


def conditions(dp: DextranParams, p: Params, log=print):
    a = dp.assay
    mu_w = dx.mu_water(a.T_C); mu = mu_w * a.mu_medium_rel
    p = copy.deepcopy(p); p.gel.k = dp.gel.k; p.fluid.mu = mu
    pm = heads.port_model(p, 25)
    t = np.arange(0.0, a.t_end_min * 60 + 1, 60.0)
    wl = heads.well_levels(pm, [a.vol_donor_in_uL, a.vol_donor_out_uL, a.vol_basal_uL, a.vol_basal_uL], a.well_side_mm, p.fluid.rho, t)
    g = p.geom
    w, h = g.w_perf_mm * 1e-3, g.h_mm * 1e-3
    Dh = 2 * w * h / (w + h)
    q0 = abs(wl["lumen_flow_uL_min"][0]) * 1e-9 / 60
    c0 = a.c0_mg_mL                                                    # kg/m3
    out = dict(T_C=a.T_C, mu_water_mPa_s=mu_w * 1e3, mu_medium_mPa_s=mu * 1e3, phi_gel=dx.gel_solid_fraction(dp),
               k_gel_m2=dp.gel.k, k_jackson_james_m2=dx.jackson_james_k(dx.gel_solid_fraction(dp), dp.gel.fibre_radius_nm * 1e-9),
               heads=dict(t_min=(t / 60).tolist(), transmural_Pa=wl["transmural_Pa"].tolist(), lumen_flow_uL_min=wl["lumen_flow_uL_min"].tolist(),
                          time_constants_s=wl["time_constants_s"], V_end_uL=wl["V_uL"][-1].tolist(),
                          transmural_mean_Pa=float(np.sum(0.5 * (wl["transmural_Pa"][1:] + wl["transmural_Pa"][:-1]) * np.diff(t)) / t[-1]),
                          gel_conductance_nL_min_Pa=float(-pm["G"][0, 2:].sum() * 6e13)),
               reynolds=dict(lumen_levelling_t0=p.fluid.rho * (q0 / (w * h)) * Dh / mu, lumen_levelling_seconds=wl["time_constants_s"][0]),
               pm=pm, p_flow=p)
    out["species"] = {}
    D0_ref = dx.make_species("10k", dp, monodisperse=True)[0].D0
    for which in ("3k", "10k"):
        sp = dx.make_species(which, dp); m = dx.make_species(which, dp, monodisperse=True)[0]
        Mn = dx.number_average_M(sp); H = dx.hindrance(m.Rh, dp)
        out["species"][which] = dict(
            classes=[dict(M=s.M, Rh_nm=s.Rh * 1e9, D0=s.D0, w_mass=s.w_mass, w_signal=s.w_signal, Pe=dx.monolayer_Pe(s, dp, D0_ref), kind=s.kind) for s in sp],
            mode=dict(M=m.M, Rh_nm=m.Rh * 1e9, D0=m.D0, D_gel=H * m.D0, hindrance=H, Pe=dx.monolayer_Pe(m, dp, D0_ref)),
            Mn=Mn, osmotic_Pa=dx.osmotic_pressure_Pa(c0, Mn, a.T_C),
            t_vertical_min=h ** 2 / m.D0 / 60, t_gel_lane_min=(g.w_gel_mm * 1e-3) ** 2 / (H * m.D0) / 60,
            t_window_axial_min=(g.window_mm * 0.5e-3) ** 2 / m.D0 / 60)
    out["D0_ref"] = D0_ref
    return out


def run_case(G, species, dp, D0_ref, cell=True, lumen="flushed", flow=None, dp_Pa=0.0, t_end=None, dt=5.0, snapshots=(), sigma=None, out_every=None):
    """All size classes of one tracer; returns the fluorescence-weighted result (weights sum to 1)."""
    t_end = t_end or dp.assay.t_end_min * 60
    res = []
    for sp in species:
        k = _species_inputs(sp, dp, D0_ref)
        if not cell:
            k["kappa"] = None
        res.append(T.simulate(G, lumen=lumen, flow=flow, dp_Pa=dp_Pa, sigma=(dp.mono.sigma if sigma is None else sigma) if cell else 0.0,
                              t_end=t_end, dt=dt, out_every=out_every or max(1, int(round(dp.assay.dt_image_min * 60 / dt))), snapshots=snapshots, **k))
    w = np.array([s.w_signal for s in species]); w = w / w.sum()
    out = T.combine(res, w)
    out["cell_peclet"] = max(r["cell_peclet"] for r in res)
    return out


def readout(r, G, dp, label="fluorescein"):
    """Intensity ratio, Papp by the assay formula, and model-intrinsic quantities (per unit chip length, c0 = 1)."""
    a = dp.assay
    b = dx.brightness(label, a.pH_gel) / dx.brightness(label, a.pH_lumen)
    t = r["t"]
    ratio = b * r["roi_mean"]["gel"] / r["roi_mean"]["lumen"]
    win = (a.fit_window_min[0] * 60, a.fit_window_min[1] * 60)
    h_int_assay = a.interface_mm2 * 1e-6 / (G["W"] * 0 + 2.2e-3)      # interface height implied by A (window 2.2 mm)
    papp = T.papp_from_ratio(t, ratio, G, win, h_int_assay)
    Vr = (G["y3"] - G["y2"]) * G["h"]
    sl = np.convolve(np.diff(ratio) / np.diff(t), np.ones(3) / 3.0, "valid").max()      # steepest 3-interval slope
    crossed = r["m_gelregion"] + r["m_lane2"] + r["m_out"]
    J = np.gradient(crossed, t)                                        # m2/s per unit length at c0 = 1
    A_lumen = G["y1"] * G["h"]
    return dict(t_min=(t / 60).tolist(), ratio=ratio.tolist(), papp_m_s=papp, papp_cm_s=papp * 100,
                papp_spec_area_m_s=T.papp_from_ratio(t, ratio, G, win, 0.57e-6 / 2.2e-3),
                papp_initial_m_s=float(sl * Vr / h_int_assay), papp_saturation_limit_m_s=float(Vr / h_int_assay / (win[1] - win[0])),
                peff_end_m_s=float(J[-1] / G["interface_len"]), peff_mean_m_s=float(crossed[-1] / t[-1] / G["interface_len"]),
                crossed_fraction_of_lumen=float(crossed[-1] / A_lumen), gel_roi_end=float(r["roi_mean"]["gel"][-1]),
                lane2_roi_end=float(r["roi_mean"]["lane2"][-1]), lane2_flux_end_m_s=float(np.gradient(r["m_lane2"] + r["m_out"], t)[-1] / G["interface_len"]),
                convected_out_fraction=float(r["m_out"][-1] / max(crossed[-1], 1e-300)), gel_roi=r["roi_mean"]["gel"].tolist(),
                lumen_roi=r["roi_mean"]["lumen"].tolist(), lane2_roi=r["roi_mean"]["lane2"].tolist())


def _t50(G, sp, dp, D0_ref, cell, flow=None, dp_Pa=0.0):
    k = _species_inputs(sp, dp, D0_ref)
    if not cell:
        k["kappa"] = None
    r = T.simulate(G, lumen="flushed", flow=flow, dp_Pa=dp_Pa, sigma=dp.mono.sigma if cell else 0.0, t_end=48 * 3600.0, dt=120.0, out_every=1, **k)
    target = 0.5 * k["eps_gel"] * k["Phi"]
    g = r["roi_mean"]["gel"]
    if g[-1] < target:
        return None
    i = int(np.argmax(g >= target))
    return float(np.interp(target, g[i - 1:i + 1], r["t"][i - 1:i + 1]) / 60.0) if i > 0 else 0.0


def run(dp: DextranParams = None, p: Params = None, level="standard", verify_level="quick", log=print, verification=None):
    """level: 'quick' (5 um grid, no 3D check; about 1 min) or 'standard' (2.5 um grid, 3D check, particles; ~10 min).
    verify_level: None, 'quick' or 'full' (the particle convergence study takes about 15 min)."""
    dp = dp or DextranParams(); p = p or Params()
    t0 = time.time()
    res = dict(params=dp.as_dict(), level=level)
    log("Conditions, hydrostatic heads")
    cond = conditions(dp, p, log)
    hd = cond["heads"]
    log(f"   well levels: lumen in/out equalise in {hd['time_constants_s'][0]:.0f} s; transmural pressure {hd['transmural_Pa'][0]:.1f} -> "
        f"{hd['transmural_Pa'][-1]:.1f} Pa over the assay (time constant {hd['time_constants_s'][-1] / 3600:.1f} h)")
    d = 2.5 if level == "standard" else 5.0
    G = T.build_grid(p.geom, d); mu = cond["mu_medium_mPa_s"] * 1e-3
    dpm = hd["transmural_mean_Pa"]; D0_ref = cond["D0_ref"]
    F_gel = T.darcy_unit_flow(G, dp.gel.k, mu)
    F_cell = T.darcy_unit_flow(G, dp.gel.k, mu, Lp=dp.mono.Lp_m_s_Pa)
    eps = 1 - dx.gel_solid_fraction(dp)
    uD = F_gel["q_per_Pa"] * dpm / (G["h"] - G["hr"]); uD_cell = F_cell["q_per_Pa"] * dpm / (G["h"] - G["hr"])
    Lgel = G["y4"] - G["y1"]
    res["flow"] = dict(transmural_mean_Pa=dpm, darcy_flux_acellular_um_s=uD * 1e6, darcy_flux_monolayer_um_s=uD_cell * 1e6,
                       cross_flow_window_nL_min_acellular=F_gel["q_per_Pa"] * dpm * 2.2e-3 * 6e13,
                       reynolds_gel=p.fluid.rho * uD * np.sqrt(dp.gel.k) / mu,
                       lumen_axial_velocity_um_s=F_gel["q_per_Pa"] * dpm * 1.1e-3 / (G["y1"] * G["h"]) * 1e6)
    snaps = tuple(60.0 * m for m in (1, 5, 15, 30))
    cases, fields = {}, dict(G=G, snaps={}, flow=F_gel, dp=dpm)
    labels = dict(zip(("3k", "10k"), (dp.tracer.label_3k, dp.tracer.label_10k)))
    for which in ("3k", "10k"):
        sp = dx.make_species(which, dp); mono = dx.make_species(which, dp, monodisperse=True)
        osm = cond["species"][which]["osmotic_Pa"]
        dp_cell = dpm - dp.mono.sigma * osm                              # Kedem-Katchalsky: Lp (dp - sigma dPi), upper bound of dPi
        m = cond["species"][which]["mode"]
        cond["species"][which].update(peclet_gel_acellular=uD * Lgel / m["D_gel"], peclet_gel_monolayer=uD_cell * Lgel / m["D_gel"],
                                      peclet_membrane=(1 - dp.mono.sigma) * F_cell["q_per_Pa"] * dp_cell / (G["h"] - G["hr"]) / m["Pe"],
                                      peclet_lumen_axial_acellular=res["flow"]["lumen_axial_velocity_um_s"] * 1e-6 * 1.1e-3 / m["D0"],
                                      dp_effective_monolayer_Pa=dp_cell)
        log(f"{which}: {len(sp)} size classes, Mn {cond['species'][which]['Mn']:.0f} g/mol, osmotic pressure {osm:.0f} Pa, "
            f"gel Peclet number {uD * Lgel / m['D_gel']:.1f} (no cells) / {uD_cell * Lgel / m['D_gel']:.4f} (monolayer)")
        runs = dict(
            monolayer=dict(species=sp, cell=True, flow=F_cell, dp_Pa=dp_cell),
            monolayer_static=dict(species=sp, cell=True, lumen="resolved"),
            monolayer_mono=dict(species=mono, cell=True, flow=F_cell, dp_Pa=dp_cell),
            monolayer_noflow=dict(species=mono, cell=True),
            acellular=dict(species=sp, cell=False, flow=F_gel, dp_Pa=dpm),
            acellular_noflow=dict(species=sp, cell=False),
            acellular_mono=dict(species=mono, cell=False, flow=F_gel, dp_Pa=dpm),
            acellular_static=dict(species=mono, cell=False, lumen="resolved"))
        cases[which] = {}
        for name, kw in runs.items():
            keep = name in ("monolayer", "acellular", "acellular_noflow")
            r = run_case(G, kw.pop("species"), dp, D0_ref, snapshots=snaps if keep else (), **kw)
            cases[which][name] = readout(r, G, dp, labels[which])
            cases[which][name]["cell_peclet"] = r["cell_peclet"]
            if keep:
                fields["snaps"][(which, name)] = r["snaps"]; fields.setdefault("prof", {})[(which, name)] = (r["y"], r["prof"], r["t"])
        c = cases[which]
        Gc = T.build_grid(p.geom, 5.0); Fc = T.darcy_unit_flow(Gc, dp.gel.k, mu); Fcc = T.darcy_unit_flow(Gc, dp.gel.k, mu, Lp=dp.mono.Lp_m_s_Pa)
        c["t50_min"] = dict(monolayer=_t50(Gc, mono[0], dp, D0_ref, True, Fcc, dp_cell), acellular=_t50(Gc, mono[0], dp, D0_ref, False, Fc, dpm),
                            acellular_noflow=_t50(Gc, mono[0], dp, D0_ref, False))
        log(f"   monolayer: Papp {c['monolayer']['papp_cm_s']:.2e} cm/s for Pe {m['Pe'] * 100:.2e} cm/s (mode); no cells, steepest slope: "
            f"{c['acellular']['papp_initial_m_s'] * 100:.2e} cm/s with the head, {c['acellular_noflow']['papp_initial_m_s'] * 100:.2e} cm/s without flow")
    res["cases"] = cases
    r3, r10 = cases["3k"], cases["10k"]
    res["ratios"] = dict(
        D0_ratio_3k_10k=cond["species"]["3k"]["mode"]["D0"] / cond["species"]["10k"]["mode"]["D0"],
        papp_ratio_monolayer=r3["monolayer"]["papp_m_s"] / r10["monolayer"]["papp_m_s"],
        papp_ratio_acellular_initial=r3["acellular"]["papp_initial_m_s"] / r10["acellular"]["papp_initial_m_s"],
        papp_ratio_acellular_noflow_initial=r3["acellular_noflow"]["papp_initial_m_s"] / r10["acellular_noflow"]["papp_initial_m_s"],
        acellular_over_monolayer_fit={w: cases[w]["acellular"]["papp_m_s"] / cases[w]["monolayer"]["papp_m_s"] for w in ("3k", "10k")},
        acellular_over_monolayer_initial={w: cases[w]["acellular"]["papp_initial_m_s"] / cases[w]["monolayer"]["papp_m_s"] for w in ("3k", "10k")})

    log("Field data for the COMSOL-style plots (plan-view flow under the well-level heads, 10 kDa field time series)")
    fields.update(field_data(dp, p, cond, G, F_gel, F_cell, dpm, log))

    log("Papp as a function of the monolayer permeability (calibration curve)")
    res["calibration"] = calibration(dp, p, cond, log)
    log("Sensitivity")
    res["sensitivity"] = sensitivity(dp, p, cond, log)

    if level == "standard":
        log("Particle tracing (10 kDa mode, for the figures and the animation)")
        m10 = dx.make_species("10k", dp, monodisperse=True)[0]; k = _species_inputs(m10, dp, D0_ref)
        Gp = T.build_grid(p.geom, 5.0); Fp = T.darcy_unit_flow(Gp, dp.gel.k, mu)
        st = tuple(np.arange(0.0, dp.assay.t_end_min * 60 + 1, 20.0))
        pk = dict(D0=k["D0"], D_gel=k["D_gel"], eps_gel=k["eps_gel"], N=12000, dt=0.2, t_end=dp.assay.t_end_min * 60, snap_times=st, n_snap=100000, out_dt=20.0)
        fields["particles"] = dict(G=Gp,
                                   monolayer=P.run(Gp, kappa=k["kappa"] * 10, lumen="flushed", seed=7, **pk),
                                   acellular=P.run(Gp, lumen="flushed", flow=Fp, dp_Pa=dpm, seed=8, **pk),
                                   note="monolayer panel drawn with 10 x Pe so that crossings are visible at 12 000 particles")
        log("3D check of the cross-section model (tracer spreading along the gel beyond the window)")
        res["check_3d"] = {}
        for which in ("3k", "10k"):
            mm = dx.make_species(which, dp, monodisperse=True)[0]; k = _species_inputs(mm, dp, D0_ref)
            for name, kap in (("acellular_noflow", None), ("monolayer", k["kappa"])):
                a2 = threed.run(k["D0"], k["D_gel"], k["eps_gel"], k["Phi"], kap, mode="2d")
                a3 = threed.run(k["D0"], k["D_gel"], k["eps_gel"], k["Phi"], kap, mode="3d", snap_min=(5, 15, 30))
                fields.setdefault("threed", {})[(which, name)] = dict(grid=a3["grid"], c=a3["fields"])
                i = [5, 15, 30]
                res["check_3d"][f"{which}_{name}"] = dict(t_min=i, gel_roi_2d=a2["gel"][i].tolist(), gel_roi_3d=a3["gel"][i].tolist(),
                                                          ratio_3d_over_2d=(a3["gel"][i] / a2["gel"][i]).tolist(), cells=a3["cells"], steps=a3["steps"],
                                                          papp_ratio=float(np.polyfit(a3["t"], a3["gel"], 1)[0] / np.polyfit(a2["t"], a2["gel"], 1)[0]))
                log(f"   {which} {name:<16} gel ROI 3D/2D at 5, 15, 30 min: " + ", ".join(f"{v:.3f}" for v in res["check_3d"][f"{which}_{name}"]["ratio_3d_over_2d"]))
    if verification is not None:
        res["verification"] = verification
    elif verify_level:
        from . import verify_dextran
        log(f"Verification ({verify_level})")
        res["verification"] = verify_dextran.run(verify_level, log)
    cond = {k: v for k, v in cond.items() if k not in ("pm", "p_flow")}
    res["conditions"] = cond
    res["seconds"] = time.time() - t0
    return res, fields


def field_data(dp, p, cond, G, F_gel, F_cell, dpm, log=print):
    """Extra fields for comsol_style.py; nothing here changes the results. Plan view: the validated depth-averaged flow
    model driven by the well levels 5 min after dosing (lumen wells have levelled). Series: 10 kDa concentration fields
    every 10 s for 5 min, then every 30 s."""
    from . import planform
    from .params import UL_MIN
    a = dp.assay; pm, pf = cond["pm"], cond["p_flow"]
    t_pl = 300.0
    wl = heads.well_levels(pm, [a.vol_donor_in_uL, a.vol_donor_out_uL, a.vol_basal_uL, a.vol_basal_uL], a.well_side_mm, pf.fluid.rho, [t_pl])
    pr = pf.fluid.rho * dx.G0 / (a.well_side_mm * 1e-3) ** 2 * wl["V_uL"][0] * 1e-9          # port pressures (Pa)
    Q = pm["G"] @ pr                                                                        # flow into the chip at each port
    pp = copy.deepcopy(pf)
    pp.op.q_top_uL_min, pp.op.q_bot_uL_min, pp.op.p_out_top_Pa, pp.op.p_out_bot_Pa = Q[0] / UL_MIN, Q[2] / UL_MIN, pr[1], pr[3]
    rpl, fpl = planform.solve(pp, 25)
    log(f"   plan view at 5 min: port pressures {', '.join(f'{v:.2f}' for v in pr)} Pa; transmural {rpl['transmural_Pa']:.2f} Pa "
        f"(well-level model {wl['transmural_Pa'][0]:.2f} Pa)")
    out = dict(planview=dict(field=fpl, t_min=t_pl / 60, port_Pa=pr.tolist(), transmural_Pa=rpl["transmural_Pa"], q_port_nL_min=(Q * 6e13).tolist()),
               flow_cell=F_cell, series={})
    t_end = a.t_end_min * 60
    ts = tuple(np.concatenate([np.arange(0.0, 300.0, 10.0), np.arange(300.0, t_end + 1, 30.0)]))
    sp = dx.make_species("10k", dp); D0_ref = cond["D0_ref"]
    dp_cell = dpm - dp.mono.sigma * cond["species"]["10k"]["osmotic_Pa"]
    for name, kw in (("monolayer", dict(cell=True, flow=F_cell, dp_Pa=dp_cell)), ("acellular", dict(cell=False, flow=F_gel, dp_Pa=dpm))):
        r = run_case(G, sp, dp, D0_ref, snapshots=ts, out_every=2, **kw)
        out["series"][("10k", name)] = dict(c={k: v.astype(np.float32) for k, v in r["snaps"].items()}, t=r["t"],
                                            ratio=r["roi_mean"]["gel"] / np.maximum(r["roi_mean"]["lumen"], 1e-30))
    out["dp_cell"] = dp_cell
    return out


def _quick(dp, p, which="10k", mono=True, meniscus="flat", dp_Pa=None, mu=None, rh=dx.rh_dextran_m, lumen_cell="flushed", d=5.0,
           flow_on=True, T_ref_D0=None):
    """Papp of the monolayer and the cell-free chip for one parameter set (5 um grid)."""
    G = T.build_grid(p.geom, d, meniscus)
    D0_ref = T_ref_D0 or dx.make_species("10k", dp, monodisperse=True)[0].D0
    sp = dx.make_species(which, dp, monodisperse=mono, rh=rh)
    mu = mu or dx.mu_water(dp.assay.T_C) * dp.assay.mu_medium_rel
    Mn = dx.number_average_M(sp); osm = dx.osmotic_pressure_Pa(dp.assay.c0_mg_mL, Mn, dp.assay.T_C)
    label = dp.tracer.label_3k if which == "3k" else dp.tracer.label_10k
    out = {}
    if lumen_cell == "flushed" and flow_on:
        Fc = T.darcy_unit_flow(G, dp.gel.k, mu, Lp=dp.mono.Lp_m_s_Pa)
        r = run_case(G, sp, dp, D0_ref, True, "flushed", Fc, dp_Pa - dp.mono.sigma * osm)
    else:
        r = run_case(G, sp, dp, D0_ref, True, lumen_cell)
    out["monolayer"] = readout(r, G, dp, label)["papp_m_s"]
    if flow_on and dp_Pa:
        r = run_case(G, sp, dp, D0_ref, False, "flushed", T.darcy_unit_flow(G, dp.gel.k, mu), dp_Pa)
    else:
        r = run_case(G, sp, dp, D0_ref, False, "flushed" if lumen_cell == "flushed" else "resolved")
    ro = readout(r, G, dp, label)
    out["acellular"] = ro["papp_initial_m_s"]          # steepest slope: the 30-min fit saturates without cells
    out["acellular_fit"] = ro["papp_m_s"]
    return out


def calibration(dp, p, cond, log=print):
    """Papp (assay formula) against the monolayer permeability Pe of the mode, for both dextrans, plus the cell-free
    limits. Use it to read Pe off a measured Papp; above the plateau the assay no longer resolves the monolayer."""
    dpm = cond["heads"]["transmural_mean_Pa"]
    pes = np.logspace(-9.5, -5.5, 9)
    out = dict(Pe_m_s=pes.tolist())
    for which in ("3k", "10k"):
        D0w = dx.make_species(which, dp, monodisperse=True)[0].D0
        v = []
        for pe in pes:
            q = copy.deepcopy(dp); q.mono.Pe_10k_m_s = pe
            v.append(_quick(q, p, which, dp_Pa=dpm, T_ref_D0=D0w)["monolayer"])   # Pe refers to this dextran's mode
        lim = _quick(dp, p, which, dp_Pa=dpm)
        nf = _quick(dp, p, which, dp_Pa=0.0, flow_on=False)
        out[which] = dict(papp_m_s=v, acellular_initial_m_s=lim["acellular"], acellular_fit_m_s=lim["acellular_fit"],
                          acellular_noflow_initial_m_s=nf["acellular"], acellular_noflow_fit_m_s=nf["acellular_fit"])
        log(f"   {which}: Papp/Pe = {v[0] / pes[0]:.2f} at low Pe; cell-free: {lim['acellular_fit'] * 100:.2e} cm/s (30-min fit), "
            f"{lim['acellular'] * 100:.2e} cm/s (steepest slope)")
    return out


def sensitivity(dp, p, cond, log=print):
    """One-at-a-time changes; Papp of the 10 kDa mode relative to the baseline. Monolayer: assay formula (linear fit
    over the window). No cells: steepest slope of the ratio, because the 30-min fit is saturated (gel full in minutes)."""
    dpm = cond["heads"]["transmural_mean_Pa"]
    base = _quick(dp, p, dp_Pa=dpm)

    def mod(**kw):
        q = copy.deepcopy(dp)
        for k, v in kw.items():
            sec, name = k.split("__"); setattr(getattr(q, sec), name, v)
        return q
    mu0 = dx.mu_water(dp.assay.T_C)
    rows = [
        ("Gel permeability k", "3e-14 m2", "1e-12 m2", lambda: _quick(mod(gel__k=3e-14), p, dp_Pa=dpm), lambda: _quick(mod(gel__k=1e-12), p, dp_Pa=dpm)),
        ("Gel hindrance D_gel/D0", "0.6", "1.0", lambda: _quick(mod(gel__hindrance=0.6), p, dp_Pa=dpm), lambda: _quick(mod(gel__hindrance=1.0), p, dp_Pa=dpm)),
        ("Partition coefficient", "0.8", "1.2", lambda: _quick(mod(gel__partition=0.8), p, dp_Pa=dpm), lambda: _quick(mod(gel__partition=1.2), p, dp_Pa=dpm)),
        ("Monolayer Pe", "x 0.5", "x 2", lambda: _quick(mod(mono__Pe_10k_m_s=dp.mono.Pe_10k_m_s / 2), p, dp_Pa=dpm), lambda: _quick(mod(mono__Pe_10k_m_s=dp.mono.Pe_10k_m_s * 2), p, dp_Pa=dpm)),
        ("Monolayer Lp", "1e-12", "1e-10 m/s/Pa", lambda: _quick(mod(mono__Lp_m_s_Pa=1e-12), p, dp_Pa=dpm), lambda: _quick(mod(mono__Lp_m_s_Pa=1e-10), p, dp_Pa=dpm)),
        ("Reflection coefficient", "0", "0.5", lambda: _quick(mod(mono__sigma=0.0), p, dp_Pa=dpm), lambda: _quick(mod(mono__sigma=0.5), p, dp_Pa=dpm)),
        ("Medium viscosity (flow)", "water", "20 % FBS (x 2.07)", lambda: _quick(dp, p, dp_Pa=dpm, mu=mu0), lambda: _quick(dp, p, dp_Pa=dpm, mu=mu0 * 2.07)),
        ("Temperature", "25 C", "37 C", lambda: _quick(mod(assay__T_C=25.0), p, dp_Pa=dpm, T_ref_D0=cond["D0_ref"]), lambda: base),
        ("pH of the gel (lumen 7.4)", "7.0", "7.6", lambda: _quick(mod(assay__pH_gel=7.0), p, dp_Pa=dpm), lambda: _quick(mod(assay__pH_gel=7.6), p, dp_Pa=dpm)),
        ("Free dye (share of signal)", "0", "5 %", lambda: base, lambda: _quick(mod(tracer__w_free=0.05), p, dp_Pa=dpm)),
        ("Size distribution", "single size", "7 classes", lambda: base, lambda: _quick(dp, p, mono=False, dp_Pa=dpm)),
        ("Dyes per chain", "~ chain mass", "one per chain", lambda: _quick(dp, p, mono=False, dp_Pa=dpm), lambda: _quick(mod(tracer__signal="number"), p, mono=False, dp_Pa=dpm)),
        ("Radius relation R_h(M)", "Sigma fit", "0.33 M^0.463", lambda: base, lambda: _quick(dp, p, dp_Pa=dpm, rh=dx.rh_dextran_alt_m, T_ref_D0=cond["D0_ref"])),
        ("Meniscus", "flat", "bulged", lambda: base, lambda: _quick(dp, p, meniscus="semi", dp_Pa=dpm)),
        ("Transmural head (well volumes)", "0 Pa", "x 2", lambda: _quick(dp, p, dp_Pa=0.0, flow_on=False), lambda: _quick(dp, p, dp_Pa=2 * dpm)),
        ("Lumen", "static, no flow", "flushed", lambda: _quick(dp, p, dp_Pa=0.0, lumen_cell="resolved", flow_on=False), lambda: base),
    ]
    out = dict(baseline=base, rows=[])
    for name, lo_l, hi_l, lo, hi in rows:
        a, b = lo(), hi()
        out["rows"].append(dict(name=name, low_label=lo_l, high_label=hi_l,
                                monolayer=[a["monolayer"] / base["monolayer"] - 1, b["monolayer"] / base["monolayer"] - 1],
                                acellular=[a["acellular"] / base["acellular"] - 1, b["acellular"] / base["acellular"] - 1]))
        r = out["rows"][-1]
        log(f"   {name:<32} monolayer {r['monolayer'][0]:+7.1%} / {r['monolayer'][1]:+7.1%}    no cells {r['acellular'][0]:+7.1%} / {r['acellular'][1]:+7.1%}")
    return out
