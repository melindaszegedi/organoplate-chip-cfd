"""Continuum solute transport in the chip cross-section at the contact window (finite volumes, y across the lanes,
z over the depth). This is the deterministic reference for the particle model in particles.py.

Regions (flat meniscus): lumen lane | gel over the phaseguide ridge | gel lane | gel over the ridge | opposite lane.
The ridges (55 um) are solid. With meniscus="semi" the gel bulges into both lanes as a semicircle of radius
(220 - 55)/2 um, which reproduces the 0.57 mm2 gel-medium interface of the MIMETAS sheet.

Equations (psi = concentration that free medium would have in equilibrium with the cell; c_pore = Phi psi in gel):
    S dpsi/dt = div( eps D Phi grad psi ) - div( u_D c_carried ) - s psi ,      S = eps Phi (gel) or 1 (medium)
    membrane faces (Kedem & Katchalsky 1958):  J_s = Pe (psi_a - psi_b) + (1 - sigma) J_v (psi_a + psi_b)/2
    flow: Darcy in the gel, u_D = -(k/mu) grad p; membrane J_v = Lp (dp_m - sigma dPi); lanes at uniform pressure.
The fluid that crosses the gel leaves the opposite lane along its axis: in the cross-section this is a uniform sink s
with a potential in-plane velocity (assumption, see METHODS_DEXTRAN). The lumen is either resolved (static, closed
cross-section) or flushed (held at the donor concentration; appropriate whenever there is axial flow).

Discretisation: cell-centred finite volumes on a uniform Cartesian grid aligned with all interfaces, harmonic face
conductances (exact for layers in series, membrane resistance added in series), central convection (cell Peclet
number is checked), BDF2 in time started with one backward-Euler step, sparse LU (SciPy splu) factorised once.
On the curved meniscus the membrane permeability of each staircase face is divided by |n_y| + |n_z| so that the
membrane area is the true arc length, not the staircase length.
"""
import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .params import Geometry

SOLID, LUMEN, GEL, LANE2 = 0, 1, 2, 3


def build_grid(g: Geometry = None, d_um=5.0, meniscus="flat"):
    g = g or Geometry()
    d = d_um * 1e-6
    y1 = g.w_perf_mm * 1e-3; y2 = y1 + g.w_pg_mm * 1e-3; y3 = y2 + g.w_gel_mm * 1e-3; y4 = y3 + g.w_pg_mm * 1e-3
    W = y4 + g.w_perf_mm * 1e-3; h = g.h_mm * 1e-3; hr = g.h_pg_ridge_mm * 1e-3
    for L in (y1, y2, y3, y4, W, h, hr):
        if abs(L / d - round(L / d)) > 1e-6:
            raise ValueError(f"cell size {d_um} um does not divide {L * 1e6:.0f} um; use 5, 2.5 or 1.25")
    ny, nz = int(round(W / d)), int(round(h / d))
    y = (np.arange(ny) + 0.5) * d; z = (np.arange(nz) + 0.5) * d
    Y, Z = np.meshgrid(y, z)
    mat = np.where(Y < y1, LUMEN, np.where(Y < y4, GEL, LANE2)).astype(np.int8)
    mat[(Z < hr) & (((Y > y1) & (Y < y2)) | ((Y > y3) & (Y < y4)))] = SOLID
    r = (h - hr) / 2; zc = hr + r
    if meniscus == "semi":
        mat[(Y - y1) ** 2 + (Z - zc) ** 2 < r * r] = np.where(Y < y1, GEL, mat)[(Y - y1) ** 2 + (Z - zc) ** 2 < r * r]
        mat[(Y - y4) ** 2 + (Z - zc) ** 2 < r * r] = np.where(Y >= y4, GEL, mat)[(Y - y4) ** 2 + (Z - zc) ** 2 < r * r]
    elif meniscus != "flat":
        raise ValueError("meniscus must be 'flat' or 'semi'")
    G = dict(d=d, y=y, z=z, Y=Y, Z=Z, mat=mat, ny=ny, nz=nz, y1=y1, y2=y2, y3=y3, y4=y4, W=W, h=h, hr=hr,
             meniscus=meniscus, r_men=r, zc_men=zc)
    # membrane length per unit chip length (true interface): flat = h - hr, semi = pi r
    G["interface_len"] = (h - hr) if meniscus == "flat" else math.pi * r
    return G


def _faces(a):
    """neighbour pairs: (left, right) along y and (lower, upper) along z"""
    return (a[:, :-1], a[:, 1:]), (a[:-1, :], a[1:, :])


def _stair_factor(G, side):
    """Membrane area factor of the staircase faces on the curved meniscus centred at y1 (side 1) or y4 (side 4):
    1 / (|n_y| + |n_z|) with the circle normal n, then normalised so that the total membrane length is exactly the
    arc length pi r (the local estimate alone converges only slowly with the grid)."""
    d, yc = G["d"], (G["y1"] if side == 1 else G["y4"])
    out = []
    for ax in (0, 1):
        if ax == 0:
            yf = G["Y"][:, :-1] + d / 2; zf = G["Z"][:, :-1]
        else:
            yf = G["Y"][:-1, :]; zf = G["Z"][:-1, :] + d / 2
        ry, rz = yf - yc, zf - G["zc_men"]
        nrm = np.hypot(ry, rz) + 1e-30
        out.append(1.0 / (np.abs(ry) / nrm + np.abs(rz) / nrm))
    mm = membrane_masks(G, (LUMEN if side == 1 else LANE2,))
    tot = sum(float(out[ax][mm[ax]].sum()) for ax in (0, 1)) * d
    return [o * (G["interface_len"] / tot) for o in out]


def membrane_masks(G, which=(LUMEN,)):
    """Faces between gel and the lanes listed in `which` (the monolayer lines the lumen by default)."""
    m = G["mat"]
    res = []
    for (a, b) in _faces(m):
        mm = np.zeros(a.shape, bool)
        for lane in which:
            mm |= ((a == lane) & (b == GEL)) | ((a == GEL) & (b == lane))
        res.append(mm)
    return res


def _face_series(G, cell_half, extra=None):
    """Face conductance per area from cell half-conductances (W/m-like units), optional series conductance `extra`."""
    out = []
    for ax, (a, b) in enumerate(_faces(cell_half)):
        with np.errstate(divide="ignore", invalid="ignore"):
            r = 1.0 / a + 1.0 / b
            if extra is not None:
                r = r + np.where(np.isfinite(extra[ax]), 1.0 / extra[ax], 0.0)
            out.append(np.where((a > 0) & (b > 0), 1.0 / r, 0.0))
    return out


def darcy_unit_flow(G, k, mu, Lp=None, lanes_membrane=(LUMEN,)):
    """Face Darcy fluxes (m/s, positive towards +y / +z) for 1 Pa between the lumen (p = 1) and the opposite lane
    (p = 0). Gel: Darcy; optional membrane hydraulic conductivity Lp (m/s/Pa) on the monolayer faces.
    Also returns the potential in-plane flow in the opposite lane with its uniform sink s (1/s per Pa)."""
    mat, d, nz, ny = G["mat"], G["d"], G["nz"], G["ny"]
    half = np.where(mat == GEL, (k / mu) / (d / 2), np.where(mat == SOLID, 0.0, np.inf))
    extra = None
    if Lp is not None:
        mm = membrane_masks(G, lanes_membrane)
        sf = [np.ones_like(m, float) for m in mm]
        if G["meniscus"] == "semi":
            sf = _stair_factor(G, 1)
        extra = [np.where(mm[ax], Lp * sf[ax], np.inf) for ax in (0, 1)]
    gf = _face_series(G, half, extra)
    for ax, (a, b) in enumerate(_faces(mat)):                    # no in-plane flow inside a lane here
        gf[ax][(a != GEL) & (b != GEL)] = 0.0
    unk = mat == GEL
    idx = -np.ones(mat.shape, int); idx[unk] = np.arange(unk.sum())
    pfix = np.where(mat == LUMEN, 1.0, 0.0)
    N = int(unk.sum()); diag = np.zeros(N); rhs = np.zeros(N); R, C, V = [], [], []
    for ax in (0, 1):
        (ia, ib), (pa, pb), (ma, mb) = _faces(idx)[ax], _faces(pfix)[ax], _faces(mat)[ax]
        g = gf[ax]
        both = (g > 0) & (ia >= 0) & (ib >= 0)
        R += [ia[both], ib[both]]; C += [ib[both], ia[both]]; V += [-g[both], -g[both]]
        np.add.at(diag, ia[both], g[both]); np.add.at(diag, ib[both], g[both])
        m = (g > 0) & (ia >= 0) & (ib < 0) & (mb != SOLID)
        np.add.at(diag, ia[m], g[m]); np.add.at(rhs, ia[m], g[m] * pb[m])
        m = (g > 0) & (ib >= 0) & (ia < 0) & (ma != SOLID)
        np.add.at(diag, ib[m], g[m]); np.add.at(rhs, ib[m], g[m] * pa[m])
    R.append(np.arange(N)); C.append(np.arange(N)); V.append(diag)
    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    p = pfix.copy(); p[unk] = spla.spsolve(A, rhs)
    uy = gf[0] * (p[:, :-1] - p[:, 1:]); uz = gf[1] * (p[:-1, :] - p[1:, :])
    # flow into the gel from the lumen, and out into the opposite lane (m2/s per Pa per unit chip length)
    (ma, mb) = _faces(mat)[0]; (za, zb) = _faces(mat)[1]
    q_in = (uy[(ma == LUMEN) & (mb == GEL)].sum() - uy[(ma == GEL) & (mb == LUMEN)].sum()
            + uz[(za == LUMEN) & (zb == GEL)].sum() - uz[(za == GEL) & (zb == LUMEN)].sum()) * d
    q_out = (uy[(ma == GEL) & (mb == LANE2)].sum() - uy[(ma == LANE2) & (mb == GEL)].sum()
             + uz[(za == GEL) & (zb == LANE2)].sum() - uz[(za == LANE2) & (zb == GEL)].sum()) * d
    # potential flow in the opposite lane: div u = -s, normal inflow from the gel faces, walls impermeable
    l2 = mat == LANE2
    s = q_out / (l2.sum() * d * d)
    idx2 = -np.ones(mat.shape, int); idx2[l2] = np.arange(l2.sum())
    N2 = int(l2.sum()); diag = np.zeros(N2); rhs = np.full(N2, -s * d); R, C, V = [], [], []
    for ax, u in ((0, uy), (1, uz)):
        (ia, ib), (ma_, mb_) = _faces(idx2)[ax], _faces(mat)[ax]
        both = (ia >= 0) & (ib >= 0)
        R += [ia[both], ib[both]]; C += [ib[both], ia[both]]; V += [-np.ones(both.sum()), -np.ones(both.sum())]
        np.add.at(diag, ia[both], 1.0); np.add.at(diag, ib[both], 1.0)
        m = (ib >= 0) & (ma_ == GEL); np.add.at(rhs, ib[m], u[m])        # inflow through a face on the low side
        m = (ia >= 0) & (mb_ == GEL); np.add.at(rhs, ia[m], -u[m])
    diag[0] += 1.0                                                        # fix the potential level
    R.append(np.arange(N2)); C.append(np.arange(N2)); V.append(diag)
    A2 = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N2, N2))
    phi = np.zeros(mat.shape); phi[l2] = spla.spsolve(A2, rhs)
    for ax, u in ((0, uy), (1, uz)):
        (ia, ib) = _faces(idx2)[ax]; (fa, fb) = _faces(phi)[ax]
        both = (ia >= 0) & (ib >= 0)
        u[both] = (fa - fb)[both]                                         # u = -grad(phi) scaled by d: (phi_a - phi_b)
    return dict(uy=uy, uz=uz, p=p, q_per_Pa=q_out, q_in_per_Pa=q_in, sink_per_Pa=s)


def simulate(G, D0, D_gel, eps_gel=1.0, Phi=1.0, kappa=None, lumen="resolved", flow=None, dp_Pa=0.0, sigma=0.0,
             t_end=1800.0, dt=5.0, out_every=12, snapshots=(), kappa_lane2=None, psi0_lumen=1.0, far_zero=False):
    """One species. kappa: membrane permeability on the lumen/gel faces (m/s) or None (acellular).
    lumen: 'resolved' (closed cross-section, lumen starts at 1) or 'flushed' (lumen cells held at 1).
    flow: result of darcy_unit_flow, scaled by dp_Pa (constant). Returns time series and requested snapshots."""
    mat, d, ny, nz = G["mat"], G["d"], G["ny"], G["nz"]
    gel = mat == GEL
    S = np.where(gel, eps_gel * Phi, np.where(mat == SOLID, 0.0, 1.0))
    half = np.where(gel, eps_gel * D_gel * Phi, np.where(mat == SOLID, 0.0, D0)) / (d / 2)
    extra, mm1 = None, membrane_masks(G, (LUMEN,))
    if kappa is not None or kappa_lane2 is not None:
        extra = [np.full(m.shape, np.inf) for m in mm1]
        if kappa is not None:
            sf = _stair_factor(G, 1) if G["meniscus"] == "semi" else [1.0, 1.0]
            for ax in (0, 1):
                extra[ax] = np.where(mm1[ax], kappa * sf[ax], extra[ax])
        if kappa_lane2 is not None:
            mm2 = membrane_masks(G, (LANE2,)); sf = _stair_factor(G, 4) if G["meniscus"] == "semi" else [1.0, 1.0]
            for ax in (0, 1):
                extra[ax] = np.where(mm2[ax], kappa_lane2 * sf[ax], extra[ax])
    gf = _face_series(G, half, extra)
    dirichlet = (mat == LUMEN) if lumen == "flushed" else np.zeros(mat.shape, bool)
    if far_zero:                                                     # verification only: outermost cell column held at 0
        far = np.zeros(mat.shape, bool); far[:, -1] = True; dirichlet = dirichlet | far
    unk = (mat != SOLID) & ~dirichlet
    idx = -np.ones(mat.shape, int); idx[unk] = np.arange(unk.sum())
    N = int(unk.sum())
    psiD = np.where(dirichlet & (mat == LUMEN), 1.0, 0.0)
    pore = np.where(gel, Phi, 1.0)                                   # c_pore = pore * psi
    R, C, V = [], [], []; diag = np.zeros(N); b = np.zeros(N)
    in_rows = []                                                     # (cell index, coeff on psi_cell, constant): flux in from Dirichlet
    cellPe = 0.0
    for ax in (0, 1):
        (ia, ib), (da, db), (pa, pb) = _faces(idx)[ax], _faces(psiD)[ax], _faces(pore)[ax]
        (ka, kb) = _faces(dirichlet)[ax]
        g = gf[ax] / d                                               # 1/s per unit S
        u = (flow["uy"] if ax == 0 else flow["uz"]) * dp_Pa / d if (flow is not None and dp_Pa != 0.0) else np.zeros(g.shape)
        mem = mm1[ax] & (kappa is not None)
        wa = np.where(mem, (1 - sigma) * 0.5, 0.5 * pa)              # carried concentration = wa psi_a + wb psi_b
        wb = np.where(mem, (1 - sigma) * 0.5, 0.5 * pb)
        if flow is not None and dp_Pa != 0.0:
            with np.errstate(divide="ignore", invalid="ignore"):
                cellPe = max(cellPe, float(np.nanmax(np.where(g > 0, np.abs(u) / g, 0.0))))
        act = (g > 0) | (u != 0)
        # flux a -> b (per unit volume): F = g (psi_a - psi_b) + u (wa psi_a + wb psi_b)
        both = act & (ia >= 0) & (ib >= 0)
        i, j = ia[both], ib[both]
        ca, cb = (g + u * wa)[both], (-g + u * wb)[both]             # F = ca psi_a + cb psi_b
        R += [i, i, j, j]; C += [i, j, i, j]; V += [-ca, -cb, ca, cb]
        m = act & (ia >= 0) & kb                                     # unknown a, Dirichlet b
        i = ia[m]; np.add.at(diag, i, -(g + u * wa)[m]); np.add.at(b, i, -((-g + u * wb) * db)[m])
        ml = m & (db == 1.0)                                         # faces towards the flushed lumen
        in_rows.append((ia[ml], -(g + u * wa)[ml], -((-g + u * wb) * db)[ml]))
        m = act & (ib >= 0) & ka                                     # Dirichlet a, unknown b
        j = ib[m]; np.add.at(diag, j, (-g + u * wb)[m]); np.add.at(b, j, ((g + u * wa) * da)[m])
        ml = m & (da == 1.0)
        in_rows.append((ib[ml], (-g + u * wb)[ml], ((g + u * wa) * da)[ml]))
    s_sink = flow["sink_per_Pa"] * dp_Pa if (flow is not None and dp_Pa != 0.0) else 0.0
    sink = np.where(mat == LANE2, s_sink, 0.0)[unk]
    R.append(np.arange(N)); C.append(np.arange(N)); V.append(diag - sink)
    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    Sv = S[unk]; M = sp.diags(Sv).tocsc()
    lu1 = spla.splu((M - dt * A).tocsc()); lu2 = spla.splu((1.5 * M - dt * A).tocsc())
    psi = np.where(mat == LUMEN, psi0_lumen, 0.0)[unk].astype(float)
    cin_i = np.concatenate([r[0] for r in in_rows]) if in_rows else np.zeros(0, int)
    cin_a = np.concatenate([r[1] for r in in_rows]) if in_rows else np.zeros(0)
    cin_b = np.concatenate([r[2] for r in in_rows]) if in_rows else np.zeros(0)
    a2 = d * d
    Ycell = G["Y"][unk]; mcell = mat[unk]
    roi = dict(lumen=(G["Y"] > 50e-6) & (G["Y"] < G["y1"] - 50e-6), gel=(G["Y"] > G["y2"]) & (G["Y"] < G["y3"]),
               lane2=(G["Y"] > G["y4"] + 50e-6) & (G["Y"] < G["W"] - 50e-6))
    nsteps = int(round(t_end / dt))
    out = dict(t=[], m_gelregion=[], m_lane2=[], m_lumen=[], m_total=[], m_out=[], m_in=[], prof=[], snaps={},
               roi_mean={k: [] for k in roi}, flux_in=[], cell_peclet=cellPe)
    full = np.zeros(mat.shape)

    def record(t, psi, m_in, m_out, fin):
        full[:] = psiD; full[unk] = psi
        Cc = S * full                                                # total concentration per chip volume
        out["t"].append(t)
        out["m_gelregion"].append(float((Cc * gel).sum() * a2)); out["m_lane2"].append(float((Cc * (mat == LANE2)).sum() * a2))
        out["m_lumen"].append(float((Cc * (mat == LUMEN)).sum() * a2)); out["m_total"].append(float((Sv * psi).sum() * a2))
        out["m_in"].append(m_in); out["m_out"].append(m_out); out["flux_in"].append(fin)
        out["prof"].append(Cc.mean(axis=0))                          # widefield: depth average over the full 220 um
        for k, msk in roi.items():
            out["roi_mean"][k].append(float(Cc[msk].mean()))
        if any(abs(t - ts) < 0.5 * dt for ts in snapshots):
            out["snaps"][round(t)] = Cc.copy()

    def influx(psi):                                                 # solute per time per unit length entering from the lumen
        return float((cin_a * psi[cin_i] + cin_b).sum() * a2) if len(cin_i) else 0.0
    # cumulative input / outflow integrated with the same BDF2 recursion as the solution, so that
    # content = input - outflow holds to round-off (discrete conservation check of the assembled operator)
    m_in = m_out = 0.0; m_in_prev = m_out_prev = 0.0
    record(0.0, psi, 0.0, 0.0, influx(psi))
    prev = None
    for n in range(1, nsteps + 1):
        if prev is None:
            new = lu1.solve(Sv * psi + dt * b)
        else:
            new = lu2.solve(Sv * (2.0 * psi - 0.5 * prev) + dt * b)
        f_new = influx(new); o_new = float((sink * new).sum() * a2)
        if prev is None:
            m_in_new, m_out_new = m_in + dt * f_new, m_out + dt * o_new
        else:
            m_in_new = (2.0 * m_in - 0.5 * m_in_prev + dt * f_new) / 1.5
            m_out_new = (2.0 * m_out - 0.5 * m_out_prev + dt * o_new) / 1.5
        m_in_prev, m_out_prev, m_in, m_out = m_in, m_out, m_in_new, m_out_new
        prev, psi = psi, new
        if n % out_every == 0 or n == nsteps:
            record(n * dt, psi, m_in, m_out, f_new)
    for k in ("t", "m_gelregion", "m_lane2", "m_lumen", "m_total", "m_out", "m_in", "flux_in"):
        out[k] = np.array(out[k])
    out["prof"] = np.array(out["prof"]); out["roi_mean"] = {k: np.array(v) for k, v in out["roi_mean"].items()}
    out["y"] = G["y"]
    return out


# ---- readouts ----------------------------------------------------------------------------------------------------------
def papp_from_ratio(t, ratio, G, window=(0.0, 1800.0), interface_len=None):
    """Papp = d(F_gel/F_lumen)/dt * V_receiver / A_barrier, per unit chip length: V = gel lane cross-section between
    the phaseguides, A = interface height. Linear least-squares slope over `window` (s). Returns m/s."""
    t = np.asarray(t); m = (t >= window[0] - 1e-9) & (t <= window[1] + 1e-9)
    slope = np.polyfit(t[m], np.asarray(ratio)[m], 1)[0]
    V = (G["y3"] - G["y2"]) * G["h"]
    return float(slope * V / (interface_len or (G["h"] - G["hr"])))


def combine(results, weights):
    """Signal-weighted sum of single-species results (weights = fluorescence fraction x brightness)."""
    out = dict(t=results[0]["t"], y=results[0]["y"])
    for k in ("m_gelregion", "m_lane2", "m_lumen", "m_out", "m_in", "flux_in", "prof"):
        out[k] = sum(w * r[k] for w, r in zip(weights, results))
    out["roi_mean"] = {k: sum(w * r["roi_mean"][k] for w, r in zip(weights, results)) for k in results[0]["roi_mean"]}
    out["snaps"] = {k: sum(w * r["snaps"][k] for w, r in zip(weights, results)) for k in results[0]["snaps"]}
    return out
