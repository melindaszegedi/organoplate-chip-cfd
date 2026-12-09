"""Chip metrics from solved OpenFOAM cases, computed the way the report and SimScale define them.

    python metrics.py v2 cases/f160 cases/f113 cases/f80 --out results_flat.json     (coarse -> fine; GCI if three)
    python metrics.py v3 cases/v3_160 --out results_v3.json

Prints a comparison with the shipped reference (reference/openfoam_3d_results.json) when it applies.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from chipcfd.gci import gci          # noqa: E402
from foamread import Case            # noqa: E402

RHO, MU, YC = 1007.0, 0.75e-3, 0.425e-3
UL = 6e10                            # m3/s -> uL/min


def patch_avg_tau(fc, sf, tau, nz, x0, x1, y0, y1):
    """Area-averaged wall shear (dyn/cm2) on the faces of a 0.2 x 0.1 mm patch with outward normal z = nz."""
    n = sf / np.linalg.norm(sf, axis=1)[:, None]
    sel = (np.abs(n[:, 2] - nz) < 0.05) & (fc[:, 0] > x0) & (fc[:, 0] < x1) & (fc[:, 1] > y0) & (fc[:, 1] < y1)
    a = np.linalg.norm(sf[sel], axis=1)
    return float(np.linalg.norm((tau[sel] * a[:, None]).sum(0) / a.sum())) * 10, int(sel.sum())


def common(c, m):
    pr = c.probe(np.array([[0, YC, 0.11e-3], [0, -YC, 0.11e-3], [0, 0, 0.11e-3]]), c.p) * RHO
    m["probe_top_Pa"], m["probe_bot_Pa"], m["probe_gel_Pa"] = map(float, pr)
    m["transmural_Pa"] = float(pr[0] - pr[1])
    fc, sf, tau = c.wall_shear("flow_walls")
    m["tau_floor"], m["n_floor"] = patch_avg_tau(fc, sf, tau, -1, -1e-4, 1e-4, YC - 5e-5, YC + 5e-5)
    m["tau_ceil"], m["n_ceil"] = patch_avg_tau(fc, sf, tau, 1, -1e-4, 1e-4, YC - 5e-5, YC + 5e-5)
    m["cells"] = int(c.ncell)


def metrics_v2(path):
    c = Case(path, rho=RHO, mu=MU)
    m = {}
    for k in ("inTop", "inBot", "outTop", "outBot"):
        m["Q_" + k] = c.flux("flow_" + k) * UL
    m["p_inTop_Pa"] = c.patch_avg_p("flow_inTop"); m["p_inBot_Pa"] = c.patch_avg_p("flow_inBot")
    common(c, m)
    m["cross_uLmin"] = -m["Q_inTop"] - m["Q_outTop"]
    win = (np.abs(c.cc[:, 0]) < 1.0e-3) & (np.abs(c.cc[:, 1]) > 0.29e-3) & (np.abs(c.cc[:, 1]) < 0.56e-3) & (c.cc[:, 2] < 0.22e-3)
    m["h_ch_um"] = float(np.mean(c.vol[win] ** (1 / 3)) * 1e6)          # channel cell size in the window lanes
    gel = (np.abs(c.cc[:, 1]) < 0.175e-3) & (np.abs(c.cc[:, 0]) < 1.1e-3) & (c.cc[:, 2] < 0.22e-3)
    sp = np.linalg.norm(c.U[gel], axis=1)
    m["gel_mean_um_s"] = float((sp * c.vol[gel]).sum() / c.vol[gel].sum() * 1e6)
    m["mass_imbalance_uLmin"] = sum(m["Q_" + k] for k in ("inTop", "inBot", "outTop", "outBot"))
    log = os.path.join(path, "log.simpleFoam")
    if os.path.exists(log):
        txt = open(log).read()
        m["iterations"] = txt.count("\nTime = "); m["converged"] = "SIMPLE solution converged" in txt
    return m


def metrics_v3(path):
    c = Case(path, rho=RHO, mu=MU)
    m = {k: c.flux("flow_" + k) * UL for k in ("inTop", "inBot", "outTop", "outBot")}
    m["surface_flux"] = c.flux("flow_surface") * UL
    m["p_inTop_bore_Pa"] = c.patch_avg_p("flow_inTop"); m["p_inBot_bore_Pa"] = c.patch_avg_p("flow_inBot")
    pw = c.probe(np.array([[-4.5e-3, 4.5e-3, 1.02e-3], [4.5e-3, 4.5e-3, 1.02e-3]]), c.p) * RHO
    m["p_inwell_top_Pa"], m["p_outwell_top_Pa"] = map(float, pw)
    common(c, m)
    m["cross_uLmin"] = -m["inTop"] - m["outTop"]
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["v2", "v3"])
    ap.add_argument("cases", nargs="+", help="case folders, coarse to fine")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    fn = metrics_v2 if a.kind == "v2" else metrics_v3
    R = {os.path.basename(os.path.normpath(p)): fn(p) for p in a.cases}
    for k, v in R.items():
        print(k, json.dumps({q: (round(x, 5) if isinstance(x, float) else x) for q, x in v.items()}))
    out = dict(levels=R)
    if a.kind == "v2" and len(R) == 3:
        c_, m_, f = (R[k] for k in R)
        out["gci"] = {}
        print("\nquantity          finest     extrapolated   GCI     order")
        for key in ("cross_uLmin", "p_inTop_Pa", "p_inBot_Pa", "transmural_Pa", "tau_floor", "tau_ceil", "gel_mean_um_s"):
            g = gci(f[key], m_[key], c_[key], f["h_ch_um"], m_["h_ch_um"], c_["h_ch_um"])
            out["gci"][key] = g
            print(f"{key:16s} {f[key]:10.5f} {g['ext']:12.5f} {100 * g['gci']:6.2f} %  {g['p']:.2f}")
    ref_path = os.path.join(ROOT, "reference", "openfoam_3d_results.json")
    if os.path.exists(ref_path):
        ref = json.load(open(ref_path))
        print("\nshipped reference (flat meniscus, extrapolated): " + ", ".join(
            f"{k} {ref['of_flat']['gci'][k]['ext']:.4f}" for k in ("cross_uLmin", "transmural_Pa", "p_inTop_Pa", "tau_floor")))
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
        print("written", a.out)


if __name__ == "__main__":
    main()
