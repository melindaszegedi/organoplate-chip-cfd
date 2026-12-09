"""Runs the complete study: exact theory, cross-section mesh study, whole-chip mesh study, sensitivity sweeps and the
pressure-lid network. Every step reports progress through the `log` callback."""
import copy
import json
import os
import time

import numpy as np

from . import cross_section, duct_exact, gci, lid_network, planform
from .geometry import centreline_length
from .params import Params

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def load_reference():
    with open(os.path.join(ROOT, "reference", "openfoam_3d_results.json")) as fh:
        return json.load(fh)


def _gci3(vals, hs):
    """vals/hs ordered coarse -> fine."""
    return gci.gci(vals[2], vals[1], vals[0], hs[2], hs[1], hs[0])


def run(p: Params = None, fine=False, log=print):
    """fine=True adds a 6.25 um plan-view grid (about 350 000 cells) and uses the three finest grids for the GCI."""
    p = p or Params()
    t0 = time.time()
    res = dict(params=p.as_dict(), fine=fine, centreline_mm=centreline_length(p.geom),
               at_reference_point=p.as_dict() == Params().as_dict())   # the 3D reference was computed at the defaults
    g = p.geom

    # 1. whole chip, three aligned grids (plan view)
    levels = [25, 12.5, 6.25] if fine else [50, 25, 12.5]
    log(f"Whole-chip flow (plan view): grids {', '.join(str(h) for h in levels)} um")
    pf, fields = [], {}
    for h in levels:
        t = time.time()
        r, f = planform.solve(p, h)
        pf.append(r); fields[h] = f
        log(f"   {h:>5} um  {r['cells']:>7,d} cells  cross-flow {r['cross_uL_min']:.4f} uL/min  "
            f"transmural {r['transmural_Pa']:.2f} Pa  inlet {r['p_in_top_Pa']:.2f} Pa  ({time.time() - t:.1f} s)")
    res["planform_levels"] = pf
    res["planform_gci"] = {k: _gci3([r[k] for r in pf], levels) for k in
                           ("cross_uL_min", "transmural_Pa", "p_in_top_Pa", "p_in_bot_Pa", "gel_mean_speed_um_s", "q_lane_top_x0_uL_min")}

    # 2. lane cross-section at the window centre, three grids, against the exact series
    q_lane = res["planform_gci"]["q_lane_top_x0_uL_min"]["ext"]
    xs_levels = [10, 5, 2.5]
    log(f"Lane cross-section at the window (flow {q_lane:.3f} uL/min): grids {', '.join(str(h) for h in xs_levels)} um")
    xs = []
    for h in xs_levels:
        c = cross_section.solve(p, h, q_lane); xs.append(c)
        log(f"   {h:>5} um  floor shear {c['tau_floor_patch_dyn']:.4f}  ceiling {c['tau_ceil_patch_dyn']:.4f} dyn/cm2")
    res["xs_levels"] = [{k: v for k, v in c.items() if not isinstance(v, np.ndarray)} for c in xs]
    res["xs_gci"] = {k: _gci3([c[k] for c in xs], xs_levels) for k in ("tau_floor_patch_dyn", "tau_ceil_patch_dyn", "dpdx_Pa_per_mm")}
    ex = duct_exact.summary(g.w_perf_mm * 1e-3, g.h_mm * 1e-3, q_lane * 1e-9 / 60, p.fluid.mu, 50e-6)
    res["exact"] = ex
    log(f"   exact duct series: floor patch {ex['tau_patch_avg_dyn']:.4f} dyn/cm2, parallel-plate formula {ex['tau_parallel_plate_dyn']:.3f}")

    # 3. sensitivity: gel permeability and outlet-pressure offset (25 um grid)
    log("Sensitivity sweeps (25 um grid)")
    ks = [1e-14, 3e-14, 1e-13, 3e-13, 1e-12]
    sweep_k = []
    for k in ks:
        q = copy.deepcopy(p); q.gel.k = k
        r, _ = planform.solve(q, 25)
        sweep_k.append(dict(k=k, cross_uL_min=r["cross_uL_min"], transmural_Pa=r["transmural_Pa"], gel_mean_speed_um_s=r["gel_mean_speed_um_s"]))
        log(f"   k = {k:.0e} m2   cross-flow {r['cross_uL_min']:.4f} uL/min")
    res["sweep_k"] = sweep_k
    offs = [-40, -20, 0, 20, 40]
    sweep_off = []
    for d in offs:
        q = copy.deepcopy(p); q.op.p_out_top_Pa = p.op.p_out_top_Pa + d
        r, _ = planform.solve(q, 25)
        sweep_off.append(dict(offset_Pa=d, cross_uL_min=r["cross_uL_min"], transmural_Pa=r["transmural_Pa"]))
    res["sweep_offset"] = sweep_off
    dcross = (sweep_off[-1]["cross_uL_min"] - sweep_off[0]["cross_uL_min"]) / (offs[-1] - offs[0])
    dtrans = (sweep_off[-1]["transmural_Pa"] - sweep_off[0]["transmural_Pa"]) / (offs[-1] - offs[0])
    log(f"   outlet offset: {dcross * 1000:.3f} nL/min of gel flow per Pa")

    # 4. pressure lid
    chip = {k: res["planform_gci"][k]["ext"] for k in ("cross_uL_min", "transmural_Pa", "p_in_top_Pa", "p_in_bot_Pa")}
    res["lid"] = lid_network.analyse(p, chip, dcross, dtrans)
    log(f"Pressure lid: capillary {res['lid']['lanes']['top']['dp_capillary_Pa']:.0f} Pa, chip {chip['p_in_top_Pa']:.1f} Pa, "
        f"outlet pin {res['lid']['lanes']['top']['dp_outlet_pin_Pa']:.1f} Pa (top lane)")

    res["reference"] = load_reference()
    res["runtime_s"] = time.time() - t0
    return res, fields, xs
