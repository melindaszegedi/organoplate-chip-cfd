"""3D check of the cross-section model: diffusion (and the membrane) in the window region with the gel lane continuing
beyond the window ends, where the tracer spreads along the gel. Explicit finite volumes on a structured grid
(dx 50 um along the lanes, dy 10 um, dz 11 um so that the 55 um ridge is 5 cells), half domain x >= 0 by symmetry.

Layout assumption: inside the window (|x| < 1.1 mm) the cross-section is the flat-meniscus one; outside it only the gel
lane (350 um) continues between solid walls, and the opposite lane is closed at the window end. The lumen is flushed
(held at 1). mode="2d" drops the x direction on the same grid, so the ratio 3D/2D isolates the end effect.
"""
import numpy as np

from .params import Geometry


def run(D0, D_gel, eps_gel=1.0, Phi=1.0, kappa=None, t_end=1800.0, mode="3d", g: Geometry = None, x_max_mm=3.3,
        out_dt=60.0, log=None, snap_min=()):
    g = g or Geometry()
    dx, dy, dz = 50e-6, 10e-6, 11e-6
    y1 = g.w_perf_mm * 1e-3; y2 = y1 + g.w_pg_mm * 1e-3; y3 = y2 + g.w_gel_mm * 1e-3; y4 = y3 + g.w_pg_mm * 1e-3
    W = y4 + g.w_perf_mm * 1e-3; h = g.h_mm * 1e-3; hr = g.h_pg_ridge_mm * 1e-3; xw = g.window_mm * 0.5e-3
    nx = 1 if mode == "2d" else int(round(x_max_mm * 1e-3 / dx)); ny = int(round(W / dy)); nz = int(round(h / dz))
    x = (np.arange(nx) + 0.5) * dx; y = (np.arange(ny) + 0.5) * dy; z = (np.arange(nz) + 0.5) * dz
    X, Z, Y = np.meshgrid(x, z, y, indexing="ij")                     # arrays (nx, nz, ny)
    win = (X < xw) if mode == "3d" else np.ones(X.shape, bool)
    lum = win & (Y < y1); lane2 = win & (Y > y4)
    gel = (Y > y2) & (Y < y3) | (win & (Y > y1) & (Y < y4) & ~((Z < hr) & ((Y < y2) | (Y > y3))))
    S = np.where(gel, eps_gel * Phi, np.where(lum | lane2, 1.0, 0.0))
    cond = np.where(gel, eps_gel * D_gel * Phi, np.where(lum | lane2, D0, 0.0))

    def faces(axis, dd, mem=None):
        a = np.take(cond, range(0, cond.shape[axis] - 1), axis); b = np.take(cond, range(1, cond.shape[axis]), axis)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = dd / 2 / a + dd / 2 / b
            if mem is not None:
                r = r + np.where(mem, 1.0 / kappa, 0.0)
            return np.where((a > 0) & (b > 0), 1.0 / r, 0.0) / dd
    memy = None
    if kappa is not None:
        memy = (lum[:, :, :-1] & gel[:, :, 1:])
    gx = faces(0, dx) if nx > 1 else None
    gz = faces(1, dz); gy = faces(2, dy, memy)
    dt = 0.8 / (2 * max(D0, D_gel) * ((1 / dx ** 2 if nx > 1 else 0) + 1 / dy ** 2 + 1 / dz ** 2))
    n = int(np.ceil(t_end / dt)); dt = t_end / n
    psi = np.where(lum, 1.0, 0.0)
    Sinv = np.where(S > 0, 1.0 / np.maximum(S, 1e-30), 0.0) * dt
    roi = win & (Y > y2) & (Y < y3)
    out = dict(t=[0.0], gel=[0.0], cells=int((S > 0).sum()), dt=dt, steps=n)
    snap_it = {int(round(m * 60.0 / dt)): m for m in snap_min}      # optional full fields (for the slice / top-view plots)
    if snap_it:
        out["fields"] = {}; out["grid"] = dict(x=x, y=y, z=z, xw=xw, y1=y1, y2=y2, y3=y3, y4=y4, W=W, h=h, hr=hr, solid=(S == 0))
    k_out = max(1, int(round(out_dt / dt)))
    for it in range(1, n + 1):
        r = np.zeros_like(psi)
        f = gy * (psi[:, :, :-1] - psi[:, :, 1:]); r[:, :, :-1] -= f; r[:, :, 1:] += f
        f = gz * (psi[:, :-1, :] - psi[:, 1:, :]); r[:, :-1, :] -= f; r[:, 1:, :] += f
        if gx is not None:
            f = gx * (psi[:-1] - psi[1:]); r[:-1] -= f; r[1:] += f
        psi += Sinv * r
        psi[lum] = 1.0
        if it % k_out == 0 or it == n:
            out["t"].append(it * dt); out["gel"].append(float((S * psi)[roi].mean()))
        if it in snap_it:
            out["fields"][snap_it[it]] = (S * psi).astype(np.float32)
    out["t"] = np.array(out["t"]); out["gel"] = np.array(out["gel"])
    return out
