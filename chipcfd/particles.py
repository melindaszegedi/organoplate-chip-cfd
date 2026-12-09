"""Particle tracing: Brownian particles in the chip cross-section (flat meniscus), equivalent to the continuum model
in transport.py and verified against it (chipcfd/verify_dextran.py).

Each particle follows the Ito equation dX = [u(X)/eps] dt + sqrt(2 D(X)) dW. D is piecewise constant (medium, gel),
so the grad D drift is zero inside each region and the jump is handled at the interface:

* Interface without cells (diffusivity jump): skew diffusion. A path that touches the interface during the step -
  its end point lies across, or the Brownian bridge between start and end touched it, probability
  exp(-s0 s1 / (D_i dt)) for distances s0, s1 - ends on side j with probability a_j / (a_i + a_j), a = eps Phi sqrt(D),
  at the mirrored distance, rescaled by sqrt(D_j / D_i) on the far side. This is the exact transition law of
  diffusion with piecewise-constant D in one dimension; it belongs to the reflection schemes reviewed by Schmidt et
  al. (2020) and it keeps a uniform concentration uniform, the test that naive random walks fail (LaBolle et al.
  1996). Placing only end-point crossers with that probability (one-sided reflection) also keeps a uniform field
  uniform but adds a spurious interface resistance of the order of one step: between equal media it would reflect
  half of the crossers. Uniformity alone is therefore not a sufficient test; the steady-flux test is run as well.
* Membrane (monolayer). A particle that reaches the membrane from side i crosses with the transit probability
      p_i = kappa sqrt(pi dt / D_i) / S_i,     S = 1 in medium, eps Phi in gel,
  otherwise it is reflected. For Gaussian steps the number of particles that reach a plane per unit area and time from
  a uniform concentration c is c S sqrt(D / (pi dt)), so the rule gives the flux kappa (c_i - c_j) and balances
  automatically across a diffusivity jump. It is the Gaussian-step form of the transit-probability model of Fieremans
  et al. (2010) and Lee et al. (2020), extended to unequal diffusivities as in Alemany et al. (arXiv:2201.09609) by
  rescaling the remaining step with sqrt(D_j / D_i). Valid for p << 1 (p < 0.01 is enforced unless allow_large_p).
  NOTE: derived here for Gaussian steps; the prefactor differs from the fixed-step formulas printed in those papers,
  which could not be opened when this was written. The scheme is validated against the exact series solution instead.
* Walls reflect (specular). Flow (acellular, flushed lumen): drift from the finite-volume face fluxes, interpolated
  linearly inside each cell (Pollock 1988) so that the particle velocity is divergence-consistent; particles are
  injected at the lumen face in proportion to flux x concentration; the opposite lane removes particles at the sink
  rate of the continuum model (fluid leaving along the lane).

Concentrations are particle counts times `weight` (m2 per particle); the lumen at concentration 1 holds N particles.
"""
import math

import numpy as np


def run(G, D0, D_gel, eps_gel=1.0, Phi=1.0, kappa=None, lumen="resolved", N=100000, dt=0.1, t_end=1800.0, seed=1,
        out_dt=60.0, snap_times=(), n_snap=4000, flow=None, dp_Pa=0.0, init="lumen", allow_large_p=False,
        prof_bin_um=25.0, absorb_far=False):
    rng = np.random.default_rng(seed)
    y1, y2, y3, y4, W, h, hr, d = (G[k] for k in ("y1", "y2", "y3", "y4", "W", "h", "hr", "d"))
    if G["meniscus"] != "flat":
        raise ValueError("the particle model uses the flat meniscus")
    A_l = y1 * h
    weight = A_l / N
    Sg = eps_gel * Phi
    a_med, a_gel = math.sqrt(D0), Sg * math.sqrt(D_gel)
    if kappa is not None:
        p_med = kappa * math.sqrt(math.pi * dt / D0); p_gel = kappa * math.sqrt(math.pi * dt / D_gel) / Sg
        if max(p_med, p_gel) > 0.01 and not allow_large_p:
            raise ValueError(f"transit probability {max(p_med, p_gel):.3g} > 0.01: reduce dt")
    else:
        p_med = p_gel = None
    sig_max = math.sqrt(2.0 * dt * max(D0, D_gel))

    def seed_lumen(n):
        return rng.random(n) * y1, rng.random(n) * h
    if init == "lumen":
        y, z = seed_lumen(N)
    else:                                              # "uniform": equilibrium everywhere (test of the interface scheme)
        ng = rng.poisson(N * Sg * ((y4 - y1) * h - 2 * (y2 - y1) * hr) / A_l)
        yg = y1 + rng.random(3 * ng) * (y4 - y1); zg = rng.random(3 * ng) * h
        ok = ~((zg < hr) & ((yg < y2) | (yg > y3))); yg, zg = yg[ok][:ng], zg[ok][:ng]
        yl, zl = seed_lumen(N); y2_, z2_ = seed_lumen(N)
        y = np.concatenate([yl, yg, y4 + y2_]); z = np.concatenate([zl, zg, z2_])
    use_flow = flow is not None and dp_Pa != 0.0
    if use_flow:
        nz, ny = G["nz"], G["ny"]
        UY = np.zeros((nz, ny + 1)); UY[:, 1:-1] = flow["uy"] * dp_Pa
        UZ = np.zeros((nz + 1, ny)); UZ[1:-1, :] = flow["uz"] * dp_Pa
        i1 = int(round(y1 / d))
        u_face = UY[:, i1].copy()                      # Darcy flux through the lumen/gel face, per z cell
        s_sink = flow["sink_per_Pa"] * dp_Pa
        zc_cells = G["z"]
    nsteps = int(round(t_end / dt)); out_n = max(1, int(round(out_dt / dt)))
    edges = np.arange(0.0, W + 1e-12, prof_bin_um * 1e-6)
    out = dict(t=[], m_lumen=[], m_gelregion=[], m_lane2=[], n=[], prof=[], snaps={}, weight=weight,
               roi_mean=dict(lumen=[], gel=[], lane2=[]), y_prof=0.5 * (edges[1:] + edges[:-1]), reverted=0,
               p_transit=(p_med, p_gel), removed=0.0, injected=0.0, removed_t=[])

    def record(t):
        lum = y < y1; l2 = y >= y4
        out["t"].append(t); out["n"].append(len(y)); out["removed_t"].append(out["removed"])
        out["m_lumen"].append(lum.sum() * weight); out["m_lane2"].append(l2.sum() * weight)
        out["m_gelregion"].append((len(y) - lum.sum() - l2.sum()) * weight)
        out["roi_mean"]["lumen"].append(((y > 50e-6) & (y < y1 - 50e-6)).sum() * weight / (max(y1 - 100e-6, 1e-12) * h))
        out["roi_mean"]["gel"].append(((y > y2) & (y < y3)).sum() * weight / ((y3 - y2) * h))
        out["roi_mean"]["lane2"].append(((y > y4 + 50e-6) & (y < W - 50e-6)).sum() * weight / ((W - y4 - 100e-6) * h))
        out["prof"].append(np.histogram(y, edges)[0] * weight / (prof_bin_um * 1e-6 * h))
        if any(abs(t - ts) < 0.5 * dt for ts in snap_times):
            k = rng.choice(len(y), min(n_snap, len(y)), replace=False)
            out["snaps"][round(t)] = (y[k].copy(), z[k].copy())

    def plane(Y0, y, z, yn, zn, kind, Dloc):
        """kind: 'lumen' (medium | gel at y1), 'lane2' (gel | medium at y4) or 'inner' (gel | gel beside a ridge)."""
        s0, s1 = y - Y0, yn - Y0
        cross = s0 * s1 < 0
        membrane = (kappa is not None) and kind == "lumen"
        if kind == "inner" or membrane:
            idx = np.nonzero(cross)[0]
        else:                                          # the path may touch the interface and return within the step:
            near = (np.abs(s0) < 6.0 * sig_max) & ~cross   # Brownian-bridge probability exp(-s0 s1 / (D dt))
            touch = np.zeros(len(y), bool)
            ii = np.nonzero(near)[0]
            touch[ii] = rng.random(len(ii)) < np.exp(-s0[ii] * s1[ii] / (Dloc[ii] * dt))
            idx = np.nonzero(cross | touch)[0]
        if len(idx) == 0:
            return
        crossed = cross[idx]
        f = np.where(crossed, s0[idx] / np.where(crossed, s0[idx] - s1[idx], 1.0), 0.5)
        zc = z[idx] + f * (zn[idx] - z[idx])
        zf = np.abs(zc); zf = h - np.abs(h - zf)
        wall = zf < hr
        if kind == "inner":                            # ridge side wall: reflect; above the ridge the gel is continuous
            ir = idx[wall & crossed]
            yn[ir] = 2.0 * Y0 - yn[ir]
            return
        from_left = s0[idx] < 0
        from_med = from_left if kind == "lumen" else ~from_left
        ratio = np.where(from_med, math.sqrt(D_gel / D0), math.sqrt(D0 / D_gel))
        if membrane:                                   # transit probability, otherwise specular reflection
            p = np.where(from_med, p_med, p_gel)
            trans = (~wall) & (rng.random(len(idx)) < p)
            it = idx[trans]
            yn[it] = Y0 + ratio[trans] * (yn[it] - Y0)
            ir = idx[~trans]
            yn[ir] = 2.0 * Y0 - yn[ir]
            return
        # bare interface (skew diffusion): every path that touches ends on side j with probability a_j / (a_i + a_j),
        # at the mirrored distance, rescaled by sqrt(D_j / D_i) on the far side
        p_far = np.where(from_med, a_gel / (a_med + a_gel), a_med / (a_med + a_gel))
        far = (~wall) & (rng.random(len(idx)) < p_far)
        dist = np.abs(s1[idx])
        sgn_far = np.where(from_left, 1.0, -1.0)
        yn[idx] = np.where(far, Y0 + sgn_far * dist * ratio, Y0 - sgn_far * dist)

    record(0.0)
    for n in range(1, nsteps + 1):
        gel = (y >= y1) & (y < y4)
        sg = np.sqrt(2.0 * dt * np.where(gel, D_gel, D0))
        yn = y + sg * rng.standard_normal(len(y)); zn = z + sg * rng.standard_normal(len(y))
        Dloc = np.where(gel, D_gel, D0)
        plane(y1, y, z, yn, zn, "lumen", Dloc); plane(y4, y, z, yn, zn, "lane2", Dloc)
        plane(y2, y, z, yn, zn, "inner", Dloc); plane(y3, y, z, yn, zn, "inner", Dloc)
        yn_raw = yn.copy()
        yn = np.abs(yn); yn = W - np.abs(W - yn); zn = np.abs(zn); zn = h - np.abs(h - zn)
        box = (zn < hr) & (((yn > y1) & (yn < y2)) | ((yn > y3) & (yn < y4)))
        zn[box] = 2.0 * hr - zn[box]
        bad = ((zn < hr) & (((yn > y1) & (yn < y2)) | ((yn > y3) & (yn < y4)))) | (zn > h) | (zn < 0)
        if bad.any():
            yn[bad], zn[bad] = y[bad], z[bad]; yn_raw[bad] = y[bad]; out["reverted"] += int(bad.sum())
        y, z = yn, zn
        if use_flow:                                   # drift step (operator splitting), then injection and sink
            i = np.clip((y / d).astype(int), 0, G["ny"] - 1); j = np.clip((z / d).astype(int), 0, G["nz"] - 1)
            xi = y / d - i; ze = z / d - j
            uy = (1 - xi) * UY[j, i] + xi * UY[j, i + 1]; uz = (1 - ze) * UZ[j, i] + ze * UZ[j + 1, i]
            e = np.where((y >= y1) & (y < y4), eps_gel, 1.0)
            inl = y < y1                               # the lumen is a reservoir: its inflow is the explicit injection
            uy[inl] = 0.0; uz[inl] = 0.0               # below (interpolated drift there would count the inflow twice)
            y = y + uy / e * dt; z = z + uz / e * dt
            z = np.abs(z); z = h - np.abs(h - z); y = np.minimum(y, W - 1e-12)
            l2 = y >= y4
            kill = l2 & (rng.random(len(y)) < s_sink * dt)
            out["removed"] += kill.sum() * weight
            y, z = y[~kill], z[~kill]
            nin = rng.poisson(np.maximum(u_face, 0.0) * dt * d / weight)
            if nin.sum():
                zi = np.repeat(zc_cells, nin) + (rng.random(nin.sum()) - 0.5) * d
                yi = y1 + rng.random(nin.sum()) * np.repeat(u_face, nin) * dt / eps_gel
                y = np.concatenate([y, yi]); z = np.concatenate([z, zi]); out["injected"] += nin.sum() * weight
        if absorb_far:                                 # verification only: the outer wall of the far lane absorbs
            hit = y > W - 1e-9 - 0.0 * d
            hit = hit | (yn_raw > W)
            out["removed"] += hit.sum() * weight
            y, z = y[~hit], z[~hit]
        if lumen == "flushed":                         # reservoir: the lumen is re-seeded at concentration 1
            keep = y >= y1
            yl, zl = seed_lumen(N)
            y = np.concatenate([yl, y[keep]]); z = np.concatenate([zl, z[keep]])
        if n % out_n == 0 or n == nsteps:
            record(n * dt)
    for k in ("t", "m_lumen", "m_gelregion", "m_lane2", "n", "removed_t"):
        out[k] = np.array(out[k])
    out["prof"] = np.array(out["prof"]); out["roi_mean"] = {k: np.array(v) for k, v in out["roi_mean"].items()}
    return out


def _one(args):
    G, kw = args
    return run(G, **kw)


def batches(G, n_batch=8, seed0=100, workers=None, **kw):
    """Independent seeds; returns mean and 95 % CI half-width (Student t) of the time series.
    workers > 1 runs the seeds in parallel processes (set CHIPCFD_WORKERS; the default 1 is safest inside IDEs)."""
    import os
    from scipy import stats
    workers = workers or int(os.environ.get("CHIPCFD_WORKERS", "1"))
    jobs = [(G, dict(kw, seed=seed0 + i)) for i in range(n_batch)]
    if workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(workers) as ex:
            runs = list(ex.map(_one, jobs))
    else:
        runs = [_one(j) for j in jobs]
    t = runs[0]["t"]; tcrit = stats.t.ppf(0.975, n_batch - 1)
    res = dict(t=t, runs=runs, n_batch=n_batch)
    for key in ("lumen", "gel", "lane2"):
        a = np.array([r["roi_mean"][key] for r in runs])
        res[key] = dict(mean=a.mean(0), ci95=tcrit * a.std(0, ddof=1) / math.sqrt(n_batch))
    for key in ("m_gelregion", "m_lane2", "m_lumen"):
        a = np.array([r[key] for r in runs])
        res[key] = dict(mean=a.mean(0), ci95=tcrit * a.std(0, ddof=1) / math.sqrt(n_batch))
    a = np.array([r["prof"] for r in runs]); res["prof"] = dict(mean=a.mean(0), ci95=tcrit * a.std(0, ddof=1) / math.sqrt(n_batch))
    res["y_prof"] = runs[0]["y_prof"]
    return res
