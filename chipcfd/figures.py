"""Static figures (PNG) for slides and for the report.

Uses Matplotlib's object-oriented API (Figure objects, no pyplot), so it never changes the plotting backend or style of
the program it runs in: safe inside Spyder, Jupyter or any IDE, and no windows pop up.
"""
import os

import matplotlib
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle
import numpy as np

from . import duct_exact, geometry as G

C_TOP, C_GEL, C_BOT, C_PG = "#e08850", "#6f9bd6", "#66b35a", "#a9b8c9"
S1, S2, S3, INK, MUTED, RULE = "#00909a", "#b7791f", "#7d6bb0", "#142224", "#5b6d70", "#d6dfe0"

STYLE = {
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": RULE, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 110, "savefig.dpi": 160,
    "savefig.bbox": "tight", "axes.titleweight": "bold", "axes.titlesize": 11,
}


def _fig(nrows=1, ncols=1, figsize=(7, 6), **kw):
    fig = Figure(figsize=figsize)
    return fig, fig.subplots(nrows, ncols, **kw)


def _material(field):
    f = field["frac"]
    m = np.full(f[G.GEL].shape, np.nan)
    for code in (G.LANE_TOP, G.LANE_BOT, G.GEL, G.PG):
        m[f[code] >= 0.5] = code
    return m


def _extent(field):
    x, y = field["x"], field["y"]
    h = x[1] - x[0]
    return [x[0] - h / 2, x[-1] + h / 2, y[0] - h / 2, y[-1] + h / 2]


def _frame(ax, xl, yl):
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal"); ax.grid(False)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")


def geometry_map(field, path):
    fig, ax = _fig(figsize=(7, 6.4))
    cmap = ListedColormap([C_TOP, C_BOT, C_GEL, C_PG])
    m = _material(field)
    ax.imshow(m, origin="lower", extent=_extent(field), cmap=cmap, vmin=0.5, vmax=4.5, interpolation="nearest")
    for (x, y, t) in ((-4.5, 4.5, "top-lane\ninlet"), (4.5, 4.5, "top-lane\noutlet"), (-4.5, -4.5, "bottom-lane\ninlet"),
                      (4.5, -4.5, "bottom-lane\noutlet"), (-4.5, 0, "gel\ninlet"), (4.5, 0, "gel\noutlet")):
        ax.annotate(t, (x, y), xytext=(x * 0.62, y * 0.78 + (0.55 if y == 0 else 0)), ha="center", fontsize=8.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    ax.annotate("contact window\n2.2 mm", (0, 0.3), xytext=(0, 2.2), ha="center", fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    _frame(ax, (-5.1, 5.1), (-5.1, 5.1))
    ax.set_title("Chip layout as modelled (plan view)")
    handles = [Rectangle((0, 0), 1, 1, color=c) for c in (C_TOP, C_GEL, C_PG, C_BOT)]
    ax.legend(handles, ["top perfusion lane", "gel lane", "phaseguide strip (gel above 55 um ridge)", "bottom perfusion lane"],
              loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, frameon=False, fontsize=8.5)
    fig.savefig(path)


def _ends(ax, p):
    qt, qb = f"{p.op.q_top_uL_min:g}", f"{p.op.q_bot_uL_min:g}"
    for sx in (-1, 1):
        for sy in (-1, 0, 1):
            ax.add_patch(Circle((sx * 4.5, sy * 4.5), 0.4, fill=False, ec=INK, lw=0.8, ls="--" if sx > 0 else "-"))
    ax.text(4.5, 4.98, f"outlet, {p.op.p_out_top_Pa:g} Pa", ha="center", fontsize=8, color=INK)
    ax.text(-4.5, 4.98, f"inlet, {qt} uL/min", ha="center", fontsize=8, color=INK)
    ax.text(-4.5, -5.08, f"inlet, {qb} uL/min", ha="center", va="top", fontsize=8, color=INK)
    ax.text(4.5, -5.08, f"outlet, {p.op.p_out_bot_Pa:g} Pa", ha="center", va="top", fontsize=8, color=INK)


def pressure_map(field, path, p):
    fig, ax = _fig(figsize=(7, 6))
    pr = field["p"]
    im = ax.imshow(pr, origin="lower", extent=_extent(field), cmap="viridis", interpolation="nearest")
    X, Y = np.meshgrid(field["x"], field["y"])
    top = float(np.nanmax(pr)) if np.isfinite(pr).any() else 1.0
    step = max(top / 14, 1e-9)
    ax.contour(X, Y, pr, levels=np.arange(step, top, step), colors="white", linewidths=0.4, alpha=0.7)
    _ends(ax, p)
    _frame(ax, (-5.3, 5.3), (-5.5, 5.3))
    fig.colorbar(im, ax=ax, shrink=0.8, label="pressure (Pa, gauge)")
    ax.set_title(f"Pressure in the chip at {p.op.q_top_uL_min:g} / {p.op.q_bot_uL_min:g} uL/min")
    fig.savefig(path)


def speed_map(field, path, p, window=False):
    sp = np.hypot(field["ux"], field["uy"])
    fig, ax = _fig(figsize=(7.4, 6) if not window else (8, 4.6))
    im = ax.imshow(np.where(sp > 0, sp, np.nan) * 1e3, origin="lower", extent=_extent(field), cmap="turbo",
                   norm=LogNorm(1e-4, 20), interpolation="nearest")
    x, y = field["x"], field["y"]
    if window:
        sel_x = (x > -2.05) & (x < 2.05); sel_y = (y > -1.05) & (y < 1.05)
        xs, ys = x[sel_x], y[sel_y]
        ux = np.nan_to_num(field["ux"][np.ix_(sel_y, sel_x)]); uy = np.nan_to_num(field["uy"][np.ix_(sel_y, sel_x)])
        seeds = np.array([[xx, 0.0] for xx in np.linspace(-1.5, 1.5, 13)])
        # follow the gel flow with the normalised direction field so that the slow gel paths are visible
        n = np.hypot(ux, uy); n[n == 0] = 1
        kw = dict(color="white", linewidth=0.6, density=1.6, arrowsize=0.6, start_points=seeds, integration_direction="both")
        try:
            ax.streamplot(xs, ys, ux / n, uy / n, broken_streamlines=False, **kw)
        except TypeError:                                    # matplotlib < 3.6
            ax.streamplot(xs, ys, ux / n, uy / n, **kw)
        _frame(ax, (-2, 2), (-1, 1))
        ax.set_title("Contact window: flow direction (lines) and speed (colour)")
    else:
        lane = (field["frac"][G.LANE_TOP] + field["frac"][G.LANE_BOT]) > 0.5      # gel flow is shown in the window figure
        ux = np.where(lane, np.nan_to_num(field["ux"]), 0.0); uy = np.where(lane, np.nan_to_num(field["uy"]), 0.0)
        ax.streamplot(x, y, ux, uy, color="white", linewidth=0.5, density=2.2, arrowsize=0.5)
        _ends(ax, p)
        _frame(ax, (-5.3, 5.3), (-5.5, 5.3))
        ax.set_title("Depth-averaged speed and streamlines")
    fig.colorbar(im, ax=ax, shrink=0.8, label="depth-averaged speed (mm/s, log scale)")
    fig.savefig(path)


def cross_section(xs, p, q_lane, path):
    c = xs[-1]
    g = p.geom
    fig, (a1, a2) = _fig(1, 2, figsize=(11, 3.8), gridspec_kw=dict(width_ratios=[1.25, 1]))
    Y, Z = np.meshgrid(c["y_mm"] * 1e3, c["z_mm"] * 1e3)
    cs = a1.contourf(Y, Z, c["u"] * 1e3, levels=20, cmap="viridis")
    a1.contour(Y, Z, c["u"] * 1e3, levels=10, colors="white", linewidths=0.4)
    a1.plot([g.y_wall_mm * 1e3] * 2, [0, g.h_pg_ridge_mm * 1e3], color="k", lw=4, solid_capstyle="butt")
    a1.text(g.y_wall_mm * 1e3 + 6, 30, "phaseguide\nridge", fontsize=8, color="white", va="center")
    a1.text(g.y_wall_mm * 1e3 + 6, 160, "gel face\n(porous)", fontsize=8, color="white", va="center")
    a1.set_aspect("equal"); a1.grid(False)
    a1.set_xlabel("y (um)"); a1.set_ylabel("z (um)")
    a1.set_title(f"Top lane at the window centre ({c['h_um']} um grid)")
    fig.colorbar(cs, ax=a1, shrink=0.85, label="axial velocity (mm/s)")
    yy = np.linspace(-g.w_perf_mm / 2, g.w_perf_mm / 2, 301)
    tau_ex = duct_exact.floor_shear(g.w_perf_mm * 1e-3, g.h_mm * 1e-3, q_lane * 1e-9 / 60, p.fluid.mu, yy * 1e-3) * 10
    a2.axvspan(-50, 50, color=RULE, alpha=0.6, lw=0)
    a2.text(0, 2.12, "patch used for the shear average", ha="center", fontsize=8, color=MUTED)
    a2.plot(yy * 1e3, tau_ex, color=MUTED, lw=2, ls="--", label="exact duct series (all solid walls)")
    for cc, col, lab in ((xs[0], S3, f"{xs[0]['h_um']} um"), (xs[-1], S1, f"{xs[-1]['h_um']} um")):
        a2.plot(cc["y_from_centre_mm"] * 1e3, cc["tau_floor_profile_dyn"], color=col, lw=2, label=f"numerical, {lab} grid")
    a2.set_xlabel("distance from lane centre (um, + = outer wall)"); a2.set_ylabel("floor shear stress (dyn/cm2)")
    a2.set_title("Floor shear across the lane"); a2.set_ylim(0, 2.3)
    a2.legend(frameon=False, fontsize=8, loc="lower center")
    fig.tight_layout(); fig.savefig(path)


def convergence(res, path):
    ref = res["reference"]["of_flat"]
    items = [
        ("planform", "cross_uL_min", "Gel cross-flow (uL/min)", "cross_uLmin"),
        ("planform", "transmural_Pa", "Transmural pressure (Pa)", "transmural_Pa"),
        ("planform", "p_in_top_Pa", "Top inlet pressure (Pa)", "p_inTop_Pa"),
        ("xs", "tau_floor_patch_dyn", "Floor shear, window patch (dyn/cm2)", "tau_floor"),
    ]
    fig, axs = _fig(1, 4, figsize=(14, 3.4))
    for ax, (src, key, title, rk) in zip(axs, items):
        lv = res["planform_levels"] if src == "planform" else res["xs_levels"]
        gi = (res["planform_gci"] if src == "planform" else res["xs_gci"])[key]
        h = np.array([l["h_um"] for l in lv]); v = np.array([l[key] for l in lv])
        ax.plot(np.r_[0, h[::-1]], np.r_[gi["ext"], v[::-1]], color=S1, lw=2, marker="o", ms=5, label="Python model")
        ax.plot([0], [gi["ext"]], marker="o", ms=8, mfc="white", mec=S1, mew=2, ls="none")
        of = ref["gci"][rk]["ext"]
        ax.axhline(of, color=S2, lw=1.5, ls="-", label="OpenFOAM 3D (extrapolated)")
        if key == "tau_floor_patch_dyn":
            ax.axhline(res["exact"]["tau_patch_avg_dyn"], color=MUTED, lw=1.5, ls="--", label="exact theory")
        ax.set_title(f"{title}\nobserved order {gi['p']:.2f}, GCI {100 * gi['gci']:.2f} %", fontsize=10)
        ax.set_xlabel("grid spacing (um)"); ax.set_xlim(left=-0.5)
    axs[0].legend(frameon=False, fontsize=8, loc="upper left")
    axs[3].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(path)


def sensitivity(res, path):
    fig, (a1, a2) = _fig(1, 2, figsize=(10, 3.6))
    k = np.array([s["k"] for s in res["sweep_k"]]); q = np.array([s["cross_uL_min"] for s in res["sweep_k"]])
    a1.loglog(k, q * 1e3, color=S1, lw=2, marker="o", ms=5)
    a1.set_xlabel("gel permeability k (m2)"); a1.set_ylabel("gel cross-flow (nL/min)")
    a1.set_title("Cross-flow scales with permeability")
    o = np.array([s["offset_Pa"] for s in res["sweep_offset"]]); q2 = np.array([s["cross_uL_min"] for s in res["sweep_offset"]])
    a2.plot(o, q2 * 1e3, color=S1, lw=2, marker="o", ms=5)
    a2.axhline(0, color=MUTED, lw=0.8)
    bias = res["lid"]["outlet_pin_bias_Pa"]
    a2.axvline(bias, color=S2, lw=1.5)
    a2.text(bias - 1.5, a2.get_ylim()[0] + 0.08 * (a2.get_ylim()[1] - a2.get_ylim()[0]), "bias of the uncompensated\noutlet pins",
            color=INK, fontsize=8, ha="right")
    a2.set_xlabel("top-lane outlet pressure minus bottom (Pa)"); a2.set_ylabel("gel cross-flow (nL/min)")
    a2.set_title("Outlet pressure offset steers the gel flow")
    fig.tight_layout(); fig.savefig(path)


def make_all(res, fields, xs, p, outdir, log=print):
    os.makedirs(outdir, exist_ok=True)
    hs = sorted(fields)
    f_whole = fields[25] if 25 in fields else fields[hs[len(hs) // 2]]
    f_fine = fields[hs[0]]
    q_lane = res["planform_gci"]["q_lane_top_x0_uL_min"]["ext"]
    jobs = [
        ("01_geometry.png", lambda f: geometry_map(f_whole, f)),
        ("02_pressure.png", lambda f: pressure_map(f_whole, f, p)),
        ("03_speed_streamlines.png", lambda f: speed_map(f_whole, f, p)),
        ("04_contact_window.png", lambda f: speed_map(f_fine, f, p, window=True)),
        ("05_lane_cross_section.png", lambda f: cross_section(xs, p, q_lane, f)),
        ("06_mesh_convergence.png", lambda f: convergence(res, f)),
        ("07_sensitivity.png", lambda f: sensitivity(res, f)),
    ]
    out = []
    with matplotlib.rc_context(STYLE):              # style applies to these figures only
        for name, fn in jobs:
            path = os.path.join(outdir, name)
            fn(path); out.append(name)
            log(f"   {name}")
    return out
