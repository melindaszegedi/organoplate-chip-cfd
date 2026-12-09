"""Whole-chip plan-view flow model (depth-integrated Darcy / Hele-Shaw), solved by finite volumes.

In every cell the depth-integrated flow per unit width is q = -(T / mu) grad p, with a transmissivity T (m^3):
    perfusion lane   T = h^3 phi / 12     phi from the exact rectangular-duct solution (side walls included),
    gel lane         T = k h              Darcy flow through the full 220 um height,
    phaseguide strip T = k (h - 55 um)    gel above the phaseguide ridge.
Cells that are only partly fluid get the area-weighted T, so curved and diagonal walls converge with refinement.
Face transmissivities are harmonic means (exact for layers in series). Mass conservation in each cell gives a sparse
linear system for the pressure; inflow is spread over the inlet end circle, the outlet end circle is held at the
outlet pressure. The grid is aligned with the gel interfaces, so the gel thickness is exact on every level.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import geometry as G
from .duct_exact import shape_factor
from .params import Params, UL_MIN


def transmissivity(p: Params, frac):
    g = p.geom
    h = g.h_mm * 1e-3
    T_lane = h ** 3 * shape_factor(g.w_perf_mm, g.h_mm) / 12
    T_gel = p.gel.k * h
    T_pg = p.gel.k * g.h_pg_gel_mm * 1e-3
    T = (frac[G.LANE_TOP] + frac[G.LANE_BOT]) * T_lane + frac[G.GEL] * T_gel + frac[G.PG] * T_pg
    return T, dict(T_lane=T_lane, T_gel=T_gel, T_pg=T_pg)


def solve(p: Params, h_um, raster=None):
    g, mu = p.geom, p.fluid.mu
    hmm = h_um * 1e-3
    R = raster or G.rasterise(g, hmm)
    x, y = R["x"], R["y"]
    T, Ts = transmissivity(p, R["frac"])
    X, Y = np.meshgrid(x, y)
    P, r = g.pitch_mm, g.d_end_mm / 2
    lanef = R["frac"][G.LANE_TOP] + R["frac"][G.LANE_BOT]
    circ = lambda xc, yc: ((X - xc) ** 2 + (Y - yc) ** 2 <= (r - 0.5 * hmm) ** 2) & (lanef > 0.99)
    inlet = {"top": circ(-P, P), "bot": circ(-P, -P)}
    outlet = {"top": circ(P, P), "bot": circ(P, -P)}
    q_in = {"top": p.op.q_top_uL_min * UL_MIN, "bot": p.op.q_bot_uL_min * UL_MIN}
    p_out = {"top": p.op.p_out_top_Pa, "bot": p.op.p_out_bot_Pa}

    active = T > 0
    fixed = outlet["top"] | outlet["bot"]
    unk = active & ~fixed
    idx = -np.ones(T.shape, int); idx[unk] = np.arange(unk.sum())
    pfix = np.zeros(T.shape)
    pfix[outlet["top"]] = p_out["top"]; pfix[outlet["bot"]] = p_out["bot"]
    N = unk.sum()
    b = np.zeros(N)
    for k in ("top", "bot"):                                   # inflow spread evenly over the inlet circle
        m = inlet[k]
        b[idx[m]] += q_in[k] / m.sum()
    rows, cols, vals = [], [], []
    diag = np.zeros(N)
    ny, nx = T.shape
    face = {}
    for axis in (0, 1):                                       # faces between (j,i) and (j+1,i) / (j,i+1)
        Ta = T[:-1, :] if axis == 0 else T[:, :-1]
        Tb = T[1:, :] if axis == 0 else T[:, 1:]
        with np.errstate(divide="ignore", invalid="ignore"):
            Tf = np.where((Ta > 0) & (Tb > 0), 2 * Ta * Tb / (Ta + Tb), 0.0) / mu
        face[axis] = Tf
        ia = idx[:-1, :] if axis == 0 else idx[:, :-1]
        ib = idx[1:, :] if axis == 0 else idx[:, 1:]
        pa = pfix[:-1, :] if axis == 0 else pfix[:, :-1]
        pb = pfix[1:, :] if axis == 0 else pfix[:, 1:]
        fa = (fixed[:-1, :] if axis == 0 else fixed[:, :-1])
        fb = (fixed[1:, :] if axis == 0 else fixed[:, 1:])
        m = Tf > 0
        both = m & (ia >= 0) & (ib >= 0)
        rows += [ia[both], ib[both]]; cols += [ib[both], ia[both]]; vals += [-Tf[both], -Tf[both]]
        np.add.at(diag, ia[both], Tf[both]); np.add.at(diag, ib[both], Tf[both])
        a_fixed_b = m & (ia >= 0) & fb                         # unknown a next to an outlet cell b
        np.add.at(diag, ia[a_fixed_b], Tf[a_fixed_b]); np.add.at(b, ia[a_fixed_b], Tf[a_fixed_b] * pb[a_fixed_b])
        b_fixed_a = m & (ib >= 0) & fa
        np.add.at(diag, ib[b_fixed_a], Tf[b_fixed_a]); np.add.at(b, ib[b_fixed_a], Tf[b_fixed_a] * pa[b_fixed_a])
    rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag)
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    pr = np.full(T.shape, np.nan)
    pr[unk] = spla.spsolve(A.tocsc(), b)
    pr[fixed] = pfix[fixed]

    # face fluxes (m3/s); positive towards +y (axis 0) or +x (axis 1)
    p0 = np.nan_to_num(pr)
    Fy = face[0] * (p0[:-1, :] - p0[1:, :])
    Fx = face[1] * (p0[:, :-1] - p0[:, 1:])
    # depth-integrated flux per unit width at cell centres -> depth-averaged velocity
    qx = np.zeros(T.shape); qy = np.zeros(T.shape)
    qx[:, :-1] += Fx / 2; qx[:, 1:] += Fx / 2
    qy[:-1, :] += Fy / 2; qy[1:, :] += Fy / 2
    qx /= hmm * 1e-3; qy /= hmm * 1e-3                           # m2/s
    depth = (lanef + R["frac"][G.GEL]) * g.h_mm * 1e-3 + R["frac"][G.PG] * g.h_pg_gel_mm * 1e-3
    with np.errstate(divide="ignore", invalid="ignore"):
        ux = np.where(active, qx / np.maximum(depth, 1e-12), np.nan)
        uy = np.where(active, qy / np.maximum(depth, 1e-12), np.nan)

    def boundary_flux(mask):                                   # net flow into the cells of mask from outside
        tot = 0.0
        a, bb = mask[:-1, :], mask[1:, :]
        tot += Fy[~a & bb].sum() - Fy[a & ~bb].sum()
        a, bb = mask[:, :-1], mask[:, 1:]
        tot += Fx[~a & bb].sum() - Fx[a & ~bb].sum()
        return tot
    q_out = {k: boundary_flux(outlet[k]) for k in ("top", "bot")}

    def at(xq, yq):                                            # bilinear interpolation of the pressure
        i = np.searchsorted(x, xq) - 1; j = np.searchsorted(y, yq) - 1
        tx = (xq - x[i]) / (x[i + 1] - x[i]); ty = (yq - y[j]) / (y[j + 1] - y[j])
        v = pr[j:j + 2, i:i + 2]
        return float((1 - ty) * ((1 - tx) * v[0, 0] + tx * v[0, 1]) + ty * ((1 - tx) * v[1, 0] + tx * v[1, 1]))

    # flow crossing the window plane x = 0 in each lane (for the cross-section model)
    i0 = np.searchsorted(x, 0.0) - 1
    lane_top_x0 = Fx[:, i0][(y > 0.2)].sum()
    gelmask = (R["frac"][G.GEL] + R["frac"][G.PG]) > 0.99
    win = gelmask & (np.abs(X) < g.window_mm / 2)
    sp_gel = np.hypot(ux, uy)[win]
    res = dict(
        h_um=h_um, cells=int(active.sum()),
        q_in_top_uL_min=p.op.q_top_uL_min, q_in_bot_uL_min=p.op.q_bot_uL_min,
        q_out_top_uL_min=q_out["top"] / UL_MIN, q_out_bot_uL_min=q_out["bot"] / UL_MIN,
        cross_uL_min=(q_in["top"] - q_out["top"]) / UL_MIN,
        mass_imbalance_uL_min=(q_in["top"] + q_in["bot"] - q_out["top"] - q_out["bot"]) / UL_MIN,
        p_in_top_Pa=float(np.nanmean(pr[inlet["top"]])), p_in_bot_Pa=float(np.nanmean(pr[inlet["bot"]])),
        p_lane_top_x0_Pa=at(0.0, g.y_centre_mm), p_lane_bot_x0_Pa=at(0.0, -g.y_centre_mm), p_gel_x0_Pa=at(0.0, 0.0),
        q_lane_top_x0_uL_min=lane_top_x0 / UL_MIN,
        gel_mean_speed_um_s=float(np.nanmean(sp_gel) * 1e6),
    )
    res["transmural_Pa"] = res["p_lane_top_x0_Pa"] - res["p_lane_bot_x0_Pa"]
    res["R_chip_top_Pa_s_m3"] = res["p_in_top_Pa"] / q_in["top"] if q_in["top"] else float("nan")
    res["R_chip_bot_Pa_s_m3"] = res["p_in_bot_Pa"] / q_in["bot"] if q_in["bot"] else float("nan")
    field = dict(x=x, y=y, p=pr, ux=ux, uy=uy, frac=R["frac"], T=T, outlet=fixed)
    return res, field
