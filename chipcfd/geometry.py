"""Plan-view (top-down) geometry of one OrganoPlate 3-lane chip and its rasterisation onto a Cartesian grid.

Coordinates in mm, origin at the centre of the contact window, x along the lanes, y towards the top lane.
The top lane runs from its inlet well at (-4.5, +4.5) down to the window, along the gel for 2.2 mm and back up to its
outlet well at (+4.5, +4.5); the bottom lane is the mirror image. Bends are mitred as in the MIMETAS drawing.
"""
import math
import numpy as np
from matplotlib.path import Path

from .params import Geometry


def _unit(a):
    l = math.hypot(*a)
    return (a[0] / l, a[1] / l)


def _rnorm(d):                       # right-hand normal of a direction
    return (d[1], -d[0])


def lane_outline(g: Geometry, A, B, C, D):
    """Mitred outline of a lane of width g.w_perf_mm along the polyline A-B-C-D; returns (lo, hi) point lists."""
    sub = lambda a, b: (a[0] - b[0], a[1] - b[1])
    add = lambda a, b: (a[0] + b[0], a[1] + b[1])
    mul = lambda a, s: (a[0] * s, a[1] * s)
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
    d1, d2, d3 = _unit(sub(B, A)), _unit(sub(C, B)), _unit(sub(D, C))
    r1, r2, r3 = _rnorm(d1), _rnorm(d2), _rnorm(d3)

    def mitre(c, ra, rb, o):
        m = _unit(add(ra, rb))
        return add(c, mul(m, o / dot(m, ra)))

    w2 = g.w_perf_mm / 2
    lo = [add(A, mul(r1, w2)), mitre(B, r1, r2, w2), mitre(C, r2, r3, w2), add(D, mul(r3, w2))]
    hi = [add(A, mul(r1, -w2)), mitre(B, r1, r2, -w2), mitre(C, r2, r3, -w2), add(D, mul(r3, -w2))]
    return lo, hi


def top_lane_centreline(g: Geometry):
    """Bend points chosen so that the gel-side wall is straight exactly over the contact window."""
    P, yc = g.pitch_mm, g.y_centre_mm
    A, D = (-P, P), (P, P)
    bx = -g.window_mm / 2
    for _ in range(60):
        lo, _ = lane_outline(g, A, (bx, yc), (-bx, yc), D)
        bx += -g.window_mm / 2 - lo[1][0]
    return A, (bx, yc), (-bx, yc), D


def lane_polygon(g: Geometry, sign=+1):
    A, B, C, D = top_lane_centreline(g)
    lo, hi = lane_outline(g, A, B, C, D)
    pts = [(p[0], sign * p[1]) for p in lo + hi[::-1]]
    return np.array(pts)


def centreline_length(g: Geometry):
    A, B, C, D = top_lane_centreline(g)
    return math.dist(A, B) + math.dist(B, C) + math.dist(C, D)


# material codes
SOLID, LANE_TOP, LANE_BOT, GEL, PG = 0, 1, 2, 3, 4


def grid_axes(g: Geometry, h_mm, extent_mm=5.0):
    """Cell-centre coordinates of a grid whose cell faces fall exactly on the window ends (x = +-1.1 mm) and on the
    gel/phaseguide and phaseguide/lane interfaces (y = +-0.175, +-0.275 mm). Needs window, gel width and phaseguide
    width to be whole multiples of h_mm (true for 50, 25 and 12.5 um)."""
    hw, hg = g.window_mm / 2, g.w_gel_mm / 2
    for L in (g.window_mm, g.w_gel_mm, g.w_pg_mm):
        if abs(L / h_mm - round(L / h_mm)) > 1e-6:
            raise ValueError(f"cell size {h_mm} mm does not divide {L} mm; use 0.05, 0.025 or 0.0125")
    mx = int(math.ceil((extent_mm - hw) / h_mm)); nx = 2 * mx + int(round(g.window_mm / h_mm))
    my = int(math.ceil((extent_mm - hg) / h_mm)); ny = 2 * my + int(round(g.w_gel_mm / h_mm))
    x = -hw - mx * h_mm + (np.arange(nx) + 0.5) * h_mm
    y = -hg - my * h_mm + (np.arange(ny) + 0.5) * h_mm
    return x, y


def rasterise(g: Geometry, h_mm, sub=3, extent_mm=5.0, chunk=48):
    """Area fraction of each material in every cell (sub x sub supersampling), computed in row chunks.

    Returns dict with x, y (cell centres, mm), h (mm) and frac[material] arrays of shape (ny, nx)."""
    x, y = grid_axes(g, h_mm, extent_mm)
    nx, ny = len(x), len(y)
    s = (np.arange(sub) + 0.5) / sub - 0.5
    P, r = g.pitch_mm, g.d_end_mm / 2
    hw = g.window_mm / 2
    paths = {code: Path(lane_polygon(g, sign)) for sign, code in ((+1, LANE_TOP), (-1, LANE_BOT))}
    frac = {m: np.zeros((ny, nx)) for m in (SOLID, LANE_TOP, LANE_BOT, GEL, PG)}
    xs = (x[:, None] + s[None, :] * h_mm).reshape(-1)                      # nx*sub
    for j0 in range(0, ny, chunk):
        j1 = min(ny, j0 + chunk)
        ys = (y[j0:j1, None] + s[None, :] * h_mm).reshape(-1)              # rows*sub
        XX, YY = np.meshgrid(xs, ys)
        mat = np.zeros(XX.shape, np.int8)
        gel = (np.abs(YY) <= g.w_gel_mm / 2) & (np.abs(XX) <= P)
        for xc in (-P, P):
            gel |= (XX - xc) ** 2 + YY ** 2 <= r * r
        mat[gel] = GEL
        mat[(np.abs(XX) <= hw) & (np.abs(YY) > g.w_gel_mm / 2) & (np.abs(YY) <= g.y_wall_mm)] = PG
        pts = np.stack([XX.ravel(), YY.ravel()], 1)
        for sign, code in ((+1, LANE_TOP), (-1, LANE_BOT)):
            band = (sign * YY.ravel() > 0.2)                                 # only test points on that lane's side
            inside = np.zeros(XX.size, bool)
            if band.any():
                inside[band] = paths[code].contains_points(pts[band])
            inside = inside.reshape(XX.shape)
            for xc in (-P, P):
                inside |= (XX - xc) ** 2 + (YY - sign * P) ** 2 <= r * r
            mat[inside] = code
        m4 = mat.reshape(j1 - j0, sub, nx, sub)
        for code in frac:
            frac[code][j0:j1] = (m4 == code).mean(axis=(1, 3))
    return dict(x=x, y=y, h=h_mm, frac=frac)
