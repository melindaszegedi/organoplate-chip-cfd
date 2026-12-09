"""Cross-section of the top perfusion lane at the centre of the contact window, solved numerically.

Fully developed axial flow u(y, z) in the 300 x 220 um lane obeys  mu (u_yy + u_zz) = dp/dx.
Boundaries: floor, ceiling and outer wall are no-slip. The gel-side wall is made of two parts, exactly as in the chip:
  * z < 55 um: the solid phaseguide ridge (no-slip),
  * z > 55 um: the gel (Brinkman porous medium). Its screening length sqrt(k) is 0.3 um for k = 1e-13 m2, so the
    medium meets the gel through a thin Brinkman layer, which is the Robin condition u = sqrt(k) du/dn on that face.
Vertex-centred finite differences with the boundaries on grid lines (second-order accurate for the velocity and the
wall shear), sparse direct solve. The pressure gradient is scaled so the lane carries the requested flow; the gel
itself carries only the Darcy flow u = k |dp/dx| / mu.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .params import Params, UL_MIN


def solve(p: Params, h_um, q_lane_uL_min):
    g, mu, k = p.geom, p.fluid.mu, p.gel.k
    h = h_um * 1e-6
    W, H, zr = g.w_perf_mm * 1e-3, g.h_mm * 1e-3, g.h_pg_ridge_mm * 1e-3
    ny, nz = int(round(W / h)), int(round(H / h))
    y = np.arange(ny + 1) * h                       # y = 0: gel side of the lane, y = W: outer wall
    z = np.arange(nz + 1) * h
    # interior unknowns i = 1..ny-1, j = 1..nz-1; the gel-side line i = 0 is eliminated with the Robin condition
    ni, nj = ny - 1, nz - 1
    idx = np.arange(ni * nj).reshape(nj, ni)
    N = ni * nj
    J, I = np.meshgrid(np.arange(1, nz), np.arange(1, ny), indexing="ij")
    diag = np.full((nj, ni), 4.0 / h ** 2)
    rows, cols, vals = [], [], []
    def link(mask, di, dj):
        a = idx[mask]; b = idx[np.roll(np.roll(mask, dj, 0), di, 1)]
        rows.append(a); cols.append(b); vals.append(np.full(a.size, -1.0 / h ** 2))
    # neighbours inside the unknown block
    m = np.zeros((nj, ni), bool); m[:, :-1] = True; link(m, 1, 0)
    m = np.zeros((nj, ni), bool); m[:, 1:] = True; link(m, -1, 0)
    m = np.zeros((nj, ni), bool); m[:-1, :] = True; link(m, 0, 1)
    m = np.zeros((nj, ni), bool); m[1:, :] = True; link(m, 0, -1)
    # gel-side line: u0 = sqrt(k) (u1 - u0) / h  ->  u0 = c u1 with c = sqrt(k) / (h + sqrt(k)); ridge part u0 = 0
    c = np.sqrt(k) / (h + np.sqrt(k))
    gel_face = z[1:-1] >= zr
    diag[:, 0] -= np.where(gel_face, c, 0.0) / h ** 2
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    u_in = spla.spsolve(A.tocsc(), np.ones(N)).reshape(nj, ni)      # -lap(u) = 1, i.e. |dp/dx| / mu = 1
    u = np.zeros((nz + 1, ny + 1))
    u[1:-1, 1:-1] = u_in
    u[1:-1, 0] = np.where(gel_face, c * u_in[:, 0], 0.0)
    # flow rate by the trapezoidal rule (second order on the vertex grid)
    wy = np.full(ny + 1, h); wy[[0, -1]] = h / 2
    wz = np.full(nz + 1, h); wz[[0, -1]] = h / 2
    q_unit = float((u * wz[:, None] * wy[None, :]).sum())
    G = q_lane_uL_min * UL_MIN / q_unit * mu
    u *= G / mu
    # wall shear: second-order one-sided difference, u_wall = 0
    tau_floor = mu * (4 * u[1, :] - u[2, :]) / (2 * h)
    tau_ceil = mu * (4 * u[-2, :] - u[-3, :]) / (2 * h)
    yc = y - W / 2                                    # from the lane centre
    patch = np.abs(yc) <= 0.05e-3 + 1e-12
    wp = np.where(np.isclose(np.abs(yc), 0.05e-3), 0.5, 1.0) * patch    # trapezoidal patch average
    return dict(
        h_um=h_um, ny=ny, nz=nz, y_mm=(y + g.y_wall_mm * 1e-3) * 1e3, z_mm=z * 1e3, u=u,
        dpdx_Pa_per_mm=float(G * 1e-3),
        u_gel_darcy_um_s=float(k * G / mu * 1e6),
        u_max_mm_s=float(u.max() * 1e3),
        y_from_centre_mm=yc * 1e3,
        tau_floor_profile_dyn=tau_floor * 10, tau_ceil_profile_dyn=tau_ceil * 10,
        tau_floor_patch_dyn=float((tau_floor * wp).sum() / wp.sum() * 10),
        tau_ceil_patch_dyn=float((tau_ceil * wp).sum() / wp.sum() * 10),
    )
