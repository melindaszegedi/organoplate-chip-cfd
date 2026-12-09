"""Hydrostatic heads: well levels as pressure boundary conditions of the plan-view model (gravity was missing before).

The plan-view model is linear, so four unit solutions give the 4-port conductance matrix G (flow into the chip at each
perfusion-lane port per pascal at each port) and the transmural pressure at the window per pascal. Well levels then
follow dV/dt = -Q with p = rho g V / A_well, solved exactly with the matrix exponential (quasi-steady Stokes flow).
Ports: 0 lumen inlet, 1 lumen outlet, 2 opposite-lane inlet, 3 opposite-lane outlet. The gel-lane ends are closed,
as in the existing model (9 mm of gel to each gel well; its conductance is negligible).
"""
import copy

import numpy as np
from scipy.linalg import expm

from . import planform
from .dextran import G0
from .params import Params, UL_MIN

PORTS = ("lumen_in", "lumen_out", "basal_in", "basal_out")


def port_model(p: Params = None, h_um=25, raster=None):
    """Returns G (4x4, m3/s/Pa, flow INTO the chip), t (4,) transmural Pa per Pa and s (4,) lumen flow at x=0 per Pa."""
    p = copy.deepcopy(p or Params())
    from . import geometry as Gm
    R = raster or Gm.rasterise(p.geom, h_um * 1e-3)
    cols = []
    for q_top, q_bot, pot, pob in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        p.op.q_top_uL_min, p.op.q_bot_uL_min, p.op.p_out_top_Pa, p.op.p_out_bot_Pa = q_top, q_bot, pot, pob
        r, _ = planform.solve(p, h_um, raster=R)
        cols.append([r["p_in_top_Pa"], r["p_in_bot_Pa"], r["q_out_top_uL_min"] * UL_MIN, r["q_out_bot_uL_min"] * UL_MIN,
                     r["transmural_Pa"], r["q_lane_top_x0_uL_min"] * UL_MIN])
    M = np.array(cols).T                      # rows: p_in_top, p_in_bot, q_out_top, q_out_bot, transmural, q_lane
    M[:, :2] /= UL_MIN                        # per m3/s of inflow
    A = M[:2, :2]; B = M[:2, 2:]              # p_in = A q_in + B p_out
    Ai = np.linalg.inv(A)

    def q_in(pin, pout):
        return Ai @ (np.asarray(pin) - B @ np.asarray(pout))
    G = np.zeros((4, 4)); t = np.zeros(4); s = np.zeros(4)
    for j in range(4):
        e = np.zeros(4); e[j] = 1.0
        pin, pout = e[[0, 2]], e[[1, 3]]
        qi = q_in(pin, pout)
        x = np.concatenate([qi, pout])
        qo = M[2:4] @ x
        G[:, j] = [qi[0], -qo[0], qi[1], -qo[1]]
        t[j] = M[4] @ x; s[j] = M[5] @ x
    return dict(G=G, transmural=t, lumen_flow=s)


def well_levels(pm, V0_uL, well_side_mm, rho, t_s, tilt_Pa=None):
    """Well volumes, transmural pressure and port flows over time for initial volumes V0 (uL, order of PORTS).
    tilt_Pa: optional constant extra pressure per port (rocker: rho g x sin(angle))."""
    A = (well_side_mm * 1e-3) ** 2
    c = rho * G0 / A                                      # Pa per m3
    V0 = np.asarray(V0_uL, float) * 1e-9
    K = -pm["G"] * c                                      # dV/dt = K V + b
    b = -pm["G"] @ (np.zeros(4) if tilt_Pa is None else np.asarray(tilt_Pa, float))
    # particular solution through the augmented system (G is singular: total volume is conserved)
    Z = np.zeros((5, 5)); Z[:4, :4] = K; Z[:4, 4] = b
    out = dict(t=np.asarray(t_s, float), V_uL=[], transmural_Pa=[], lumen_flow_uL_min=[])
    for t in out["t"]:
        V = (expm(Z * t) @ np.append(V0, 1.0))[:4]
        pr = c * V + (0 if tilt_Pa is None else np.asarray(tilt_Pa))
        out["V_uL"].append(V * 1e9); out["transmural_Pa"].append(float(pm["transmural"] @ pr))
        out["lumen_flow_uL_min"].append(float(pm["lumen_flow"] @ pr) / UL_MIN)
    for k in ("V_uL", "transmural_Pa", "lumen_flow_uL_min"):
        out[k] = np.array(out[k])
    ev = np.linalg.eigvals(K)
    out["time_constants_s"] = sorted((-1.0 / ev.real[ev.real < -1e-12]).tolist())
    return out
