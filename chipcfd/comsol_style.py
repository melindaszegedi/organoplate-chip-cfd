"""COMSOL-style result plots of the continuum (finite-volume) solution.

Surface, contour, arrow, streamline, slice and line plots with a colour legend, titled the way COMSOL titles its plot
groups ("Time=300 s  Surface: ...  Arrow Surface: ..."), and an animation of the concentration field. The numbers are
the ones behind the other figures; only the presentation differs. These are NOT COMSOL output: the solver is the
finite-volume code in transport.py / planform.py / threed.py, and every figure carries a footnote that says so.

Colour table: "rainbow" (the classic COMSOL look) by default; "cividis", "viridis" or "thermal" are colour-blind-safe
alternatives for print. Matplotlib object-oriented API, no pyplot.
"""
import os

import matplotlib
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from . import geometry as Gm, transport as T

TABLES = {"rainbow": "jet", "cividis": "cividis", "viridis": "viridis", "thermal": "inferno"}
NOTE = "chipcfd finite-volume solution, plotted after COMSOL post-processing conventions (not COMSOL output)"
CYCLE = ["#0000ff", "#008000", "#ff0000", "#00bfbf", "#bf00bf", "#b8a000", "#404040"]   # classic 1D line cycle
EDGE = "#111111"
UM = 1e6
STYLE = {"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": EDGE, "axes.labelcolor": EDGE, "xtick.color": EDGE,
         "ytick.color": EDGE, "axes.grid": False, "axes.spines.top": True, "axes.spines.right": True, "axes.linewidth": 0.6,
         "figure.dpi": 110, "savefig.dpi": 170, "savefig.bbox": "tight", "axes.titleweight": "normal", "axes.titlesize": 8.5,
         "figure.facecolor": "white", "axes.facecolor": "white"}
CASES = {"monolayer": "Monolayer", "acellular": "No cells, with the well-level head", "acellular_noflow": "No cells, flow off"}


def _cmap(table):
    cm = matplotlib.colormaps[TABLES[table]].copy()
    cm.set_bad("white")
    return cm


def _new(figsize):
    fig = Figure(figsize=figsize); FigureCanvasAgg(fig)
    fig.text(0.008, 0.004, NOTE, fontsize=6.3, color="#666666", ha="left", va="bottom")
    return fig


def _frame(ax, title=None):
    ax.tick_params(direction="out", length=3, width=0.6, labelsize=7.5)
    if title:
        ax.set_title(title, pad=6)


def _legend(fig, ax, im, lo=None, hi=None, fmt="{:.3g}", cax=None, **kw):
    """Colour legend at the right with the data maximum above and minimum below, as in a COMSOL graphics window."""
    if cax is None:
        kw = dict(dict(fraction=0.022, pad=0.012, aspect=18), **kw)
    cb = fig.colorbar(im, ax=None if cax is not None else ax, cax=cax, **kw)
    cb.outline.set_linewidth(0.5); cb.ax.tick_params(labelsize=7.5, length=2.5, width=0.5)
    if hi is not None:
        cb.ax.text(0.5, 1.04, "▲ " + fmt.format(hi), transform=cb.ax.transAxes, ha="center", va="bottom", fontsize=7.2)
    if lo is not None:
        cb.ax.text(0.5, -0.04, "▼ " + fmt.format(lo), transform=cb.ax.transAxes, ha="center", va="top", fontsize=7.2)
    return cb


def _xs_edges(ax, G, lw=0.6, pad=6.0):
    """Geometry edges of the cross-section: outer walls, the two ridges (no domain) and the two interior boundaries."""
    y1, y2, y3, y4, W, h, hr = (G[k] * UM for k in ("y1", "y2", "y3", "y4", "W", "h", "hr"))
    for a in (y1, y3):
        ax.add_patch(Rectangle((a, 0), y2 - y1, hr, fc="white", ec=EDGE, lw=lw, zorder=3))
    ax.add_patch(Rectangle((0, 0), W, h, fill=False, ec=EDGE, lw=lw, zorder=4))
    for a in (y1, y4):
        ax.plot([a, a], [hr, h], color=EDGE, lw=lw, zorder=4)
    ax.set_xlim(-pad, W + pad); ax.set_ylim(-pad, h + pad); ax.set_aspect("equal")


def _shown(G, c):
    """Field for display: ridge cells take the value of the gel above them, so that smooth shading does not bleed white
    around the ridges (the ridges themselves are drawn blank by _xs_edges)."""
    c = np.array(c, dtype=float); solid = G["mat"] == T.SOLID
    top = int(solid.any(axis=1).nonzero()[0].max()) + 1
    c[solid] = np.broadcast_to(c[top], c.shape)[solid]
    return c


def _cell_velocity(G, F, scale=1.0):
    uy = np.zeros((G["nz"], G["ny"])); uz = np.zeros((G["nz"], G["ny"]))
    uy[:, :-1] += F["uy"] / 2; uy[:, 1:] += F["uy"] / 2; uz[:-1, :] += F["uz"] / 2; uz[1:, :] += F["uz"] / 2
    return uy * scale, uz * scale


def _arrows(ax, G, uy, uz, step_um=25.0, normalised=True, color="k", mask=None, **kw):
    st = max(1, int(round(step_um * 1e-6 / G["d"]))); s = slice(st // 2, None, st)
    Y, Z = G["Y"][s, s] * UM, G["Z"][s, s] * UM
    a, b = uy[s, s].copy(), uz[s, s].copy()
    sp = np.hypot(a, b); ok = sp > 1e-6 * max(sp.max(), 1e-300)
    if mask is not None:
        ok &= mask[s, s]
    if normalised:
        a[ok] /= sp[ok]; b[ok] /= sp[ok]
    kw = dict(dict(scale=1.0 / (0.8 * step_um), scale_units="xy", angles="xy", width=0.0016, headwidth=3.6, headlength=4.4, zorder=5), **kw) \
        if normalised else dict(dict(width=0.0016, zorder=5), **kw)
    ax.quiver(Y[ok], Z[ok], a[ok], b[ok], color=color, **kw)


# ---------------------------------------------------------------------------------------------------------------------
def planview(fields, path, table="rainbow"):
    """Whole-chip plan view of the depth-averaged flow model under the well levels (5 min after dosing)."""
    pv = fields["planview"]; f = pv["field"]; x, y = f["x"], f["y"]; h = x[1] - x[0]
    act = ~np.isnan(f["ux"]); cm = _cmap(table)
    ext = [x[0] - h / 2, x[-1] + h / 2, y[0] - h / 2, y[-1] + h / 2]
    fig = _new((12.6, 4.3)); gs = fig.add_gridspec(1, 5, width_ratios=[1, 0.035, 0.2, 2.25, 0.045], wspace=0.06, left=0.05, right=0.96, top=0.86, bottom=0.12)
    ax = fig.add_subplot(gs[0])
    p = np.ma.masked_where(~act, f["p"])
    im = ax.imshow(p, origin="lower", extent=ext, cmap=cm, interpolation="nearest")
    ax.contour(x, y, act.astype(float), [0.5], colors=EDGE, linewidths=0.5)
    zx, zy = 1.6, 0.62
    ax.add_patch(Rectangle((-zx, -zy), 2 * zx, 2 * zy, fill=False, ec=EDGE, lw=0.7, ls=(0, (4, 2))))
    ax.set_aspect("equal", adjustable="box", anchor="C"); ax.set_xlim(-5.4, 5.4); ax.set_ylim(-5.9, 5.9)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
    _frame(ax, "Surface: Pressure (Pa)")
    _legend(fig, None, im, float(p.min()), float(p.max()), fmt="{:.2f}", cax=fig.add_subplot(gs[1]))
    for (px, py, name) in ((-4.5, 4.5, "lumen in"), (4.5, 4.5, "lumen out"), (-4.5, -4.5, "basal in"), (4.5, -4.5, "basal out"), (-4.5, 0, "gel")):
        ax.annotate(name, (px, py), (0, 14 if py >= 0 else -14), textcoords="offset points", ha="center", va="center", fontsize=7)

    a = fig.add_subplot(gs[3])
    ix = np.abs(x) <= zx + 1e-9; iy = np.abs(y) <= zy + 1e-9
    xs, ys = x[ix], y[iy]
    ux = f["ux"][np.ix_(iy, ix)] * 1e6; uy = f["uy"][np.ix_(iy, ix)] * 1e6
    sp = np.ma.masked_invalid(np.hypot(ux, uy))
    im = a.imshow(sp, origin="lower", extent=[xs[0] - h / 2, xs[-1] + h / 2, ys[0] - h / 2, ys[-1] + h / 2], cmap=cm, interpolation="nearest", vmin=0)
    a.streamplot(xs, ys, np.ma.masked_invalid(ux), np.ma.masked_invalid(uy), color="k", linewidth=0.55, density=(2.4, 1.3), arrowsize=0.55, broken_streamlines=True)
    fr = f["frac"]
    for code in (Gm.LANE_TOP, Gm.LANE_BOT, Gm.GEL):
        a.contour(x, y, fr[code], [0.5], colors=EDGE, linewidths=0.55)
    a.set_xlim(-zx, zx); a.set_ylim(-zy, zy); a.set_aspect("equal"); a.set_xlabel("x (mm)"); a.set_ylabel("y (mm)")
    _frame(a, "Surface: Velocity magnitude, depth-averaged (µm/s)   Streamline: Velocity field   (dashed box in the left plot)")
    a.set_anchor("C")
    cax = fig.add_subplot(gs[4]); _legend(fig, None, im, float(sp.min()), float(sp.max()), fmt="{:.1f}", cax=cax)
    fig.canvas.draw(); bb = a.get_position(); cb = cax.get_position(); cax.set_position([cb.x0, bb.y0, cb.width, bb.height])
    for (ty, name) in ((0.5, "lumen lane"), (0.0, "gel lane"), (-0.5, "opposite lane")):
        a.text(-zx + 0.04, ty, name, fontsize=7, color="white", va="center", bbox=dict(fc="#00000080", ec="none", pad=1.2))
    fig.suptitle(f"Time={pv['t_min'] * 60:.0f} s after dosing   Plan view under the well-level heads: {pv['transmural_Pa']:.1f} Pa across the gel at the window, "
                 f"{abs(pv['q_port_nL_min'][2] + pv['q_port_nL_min'][3]):.0f} nL/min leave through the opposite lane", x=0.008, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.savefig(path)


def xsection_flow(res, fields, path, table="rainbow"):
    """Cross-section at the window: Darcy velocity magnitude (surface), pressure (contours), direction (arrows)."""
    G = fields["G"]; cm = _cmap(table)
    rows = (("No cells", fields["flow"], fields["dp"], "µm/s", 1e6), ("Monolayer", fields["flow_cell"], fields["dp_cell"], "nm/s", 1e9))
    fig = _new((10.5, 5.6)); axs = fig.subplots(2, 1); fig.subplots_adjust(hspace=0.42, top=0.9, bottom=0.1, left=0.07, right=0.97)
    for ax, (name, F, dp, unit, scale) in zip(axs, rows):
        uy, uz = _cell_velocity(G, F, dp * scale)
        shown = (G["mat"] == T.GEL) | (G["mat"] == T.LANE2)
        sp = np.ma.masked_where(~shown, np.hypot(uy, uz))
        im = ax.imshow(sp, origin="lower", extent=[0, G["W"] * UM, 0, G["h"] * UM], cmap=cm, vmin=0, interpolation="nearest")
        ax.add_patch(Rectangle((0, 0), G["y1"] * UM, G["h"] * UM, fc="#e9e9e9", ec="none", zorder=1))
        pg = np.ma.masked_where(G["mat"] != T.GEL, F["p"] * dp)
        lo, hi = float(pg.min()), float(pg.max())
        cs = ax.contour(G["y"] * UM, G["z"] * UM, pg, np.linspace(lo, hi, 13)[1:-1], colors="white", linewidths=0.55, zorder=4)
        _arrows(ax, G, uy, uz, 25.0, True, "k", mask=shown)
        _xs_edges(ax, G)
        ax.text(G["y1"] * UM / 2, G["h"] * UM / 2, "lumen\nuniform pressure\n(axial flow, out of plane)", ha="center", va="center", fontsize=7, color="#444444")
        drop = 100.0 * (1.0 - (hi - lo) / dp)
        _frame(ax, f"Surface: Darcy velocity magnitude ({unit})   Contour: Pressure   Arrow Surface: Darcy velocity field (normalised)")
        ax.text(0, 1.2, (f"{name}: {dp:.1f} Pa effective (head minus σ × osmotic pressure), {hi - lo:.3g} Pa of it across the gel ({drop:.3f} % is lost across the monolayer)"
                         if name == "Monolayer" else f"{name}: {dp:.1f} Pa applied (mean of the assay), {hi - lo:.3g} Pa of it across the gel"),
                transform=ax.transAxes, fontsize=9, fontweight="bold")
        ax.set_ylabel("z (µm)")
        _legend(fig, ax, im, float(sp.min()), float(sp.max()), fmt="{:.3g}")
    axs[1].set_xlabel("y (µm)")
    fig.savefig(path)


def concentration(fields, path, which="10k", table="rainbow"):
    G = fields["G"]; cm = _cmap(table)
    rows = [((which, "monolayer"), 0.05), ((which, "acellular"), 1.0), ((which, "acellular_noflow"), 1.0)]
    times = sorted(fields["snaps"][rows[0][0]].keys())
    fig = _new((13.0, 4.9))
    gs = fig.add_gridspec(len(rows), len(times) + 1, width_ratios=[1] * len(times) + [0.03], hspace=0.9, wspace=0.07, left=0.045, right=0.955, top=0.85, bottom=0.11)
    for i, (key, vmax) in enumerate(rows):
        for j, t in enumerate(times):
            ax = fig.add_subplot(gs[i, j])
            c = _shown(G, fields["snaps"][key][t])
            im = ax.imshow(c, origin="lower", extent=[0, G["W"] * UM, 0, G["h"] * UM], cmap=cm, vmin=0, vmax=vmax, interpolation="bilinear")
            ax.contour(G["y"] * UM, G["z"] * UM, c, np.array([0.1, 0.3, 0.5, 0.7, 0.9]) * vmax, colors="k", linewidths=0.35, zorder=2)
            _xs_edges(ax, G, 0.5)
            ax.set_xticks([0, 300, 850, 1150] if i == len(rows) - 1 else []); ax.set_yticks([0, 220] if j == 0 else [])
            _frame(ax, f"Time={t:.0f} s")
            if j == 0:
                ax.text(0, 1.55, CASES[key[1]] + (f"   (colour range 0–{vmax:g}; the lumen, c/c₀ = 1, is off the scale)" if vmax < 1 else ""), transform=ax.transAxes,
                        fontsize=9, fontweight="bold")
                ax.set_ylabel("z (µm)")
            if i == len(rows) - 1:
                ax.set_xlabel("y (µm)")
        cax = fig.add_subplot(gs[i, -1]); _legend(fig, None, im, cax=cax)
        fig.canvas.draw(); bb = ax.get_position(); cb = cax.get_position(); cax.set_position([cb.x0, bb.y0 - 0.02, cb.width, bb.height + 0.04])
    fig.suptitle(f"{'10' if which == '10k' else '3'} kDa dextran   Surface: Concentration c/c₀ (1)   Contour: c/c₀ at 10, 30, 50, 70, 90 % of the colour range",
                 x=0.008, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.savefig(path)


def line_graphs(fields, path):
    """Line Graph: depth-averaged concentration along a cut line across the chip, one line per output time."""
    G = fields["G"]
    names = ("monolayer", "acellular", "acellular_noflow")
    fig = _new((13.0, 5.6)); axs = fig.subplots(2, 3, sharex=True)
    for i, which in enumerate(("10k", "3k")):
        for j, name in enumerate(names):
            ax = axs[i, j]; y, prof, t = fields["prof"][(which, name)]
            for n, m in enumerate((1, 5, 15, 30)):
                k = int(np.argmin(np.abs(np.asarray(t) - 60.0 * m)))
                ax.plot(y * UM, prof[k], color=CYCLE[n], lw=1.2, label=f"{60 * m} s")
            for a in (G["y1"], G["y2"], G["y3"], G["y4"]):
                ax.axvline(a * UM, color="#999999", lw=0.5, ls=(0, (2, 2)), zorder=0)
            ax.grid(True, color="#dddddd", lw=0.5); ax.set_xlim(0, G["W"] * UM)
            if name == "monolayer":
                ax.set_yscale("log"); ax.set_ylim(1e-5, 2)
            else:
                ax.set_ylim(-0.03, 1.05)
            _frame(ax, f"{'10' if which == '10k' else '3'} kDa, {CASES[name].lower()}")
            if j == 0:
                ax.set_ylabel("depth-averaged c/c₀ (1)")
            if i == 1:
                ax.set_xlabel("y, arc length across the chip (µm)")
            if i == 0 and j == 2:
                ax.legend(title="Time", fontsize=7.5, title_fontsize=7.5, frameon=True, edgecolor="#888888", fancybox=False, loc="upper right")
    for ax in axs[0]:
        for a, b, lab in ((0, G["y1"], "lumen"), (G["y1"], G["y4"], "gel"), (G["y4"], G["W"], "opposite lane")):
            ax.text((a + b) / 2 * UM, 1.14, lab, transform=ax.get_xaxis_transform(), ha="center", fontsize=7, color="#555555")
    fig.suptitle("Line Graph: depth-averaged concentration c/c₀ (1) along the cut line across the chip (what a widefield objective integrates)",
                 x=0.008, y=1.02, ha="left", fontsize=9.5, fontweight="bold")
    fig.savefig(path)


def _nice(v):
    e = 10.0 ** np.floor(np.log10(v))
    return float(np.ceil(v / e) * e)


def topview(fields, path, which="10k", table="rainbow"):
    """3D model, depth-averaged concentration seen from above (the microscope's view), mirrored about the window centre."""
    cm = _cmap(table)
    cols = ("monolayer", "acellular_noflow")
    g = fields["threed"][(which, cols[0])]["grid"]
    times = sorted(fields["threed"][(which, cols[0])]["c"].keys())
    x, y = g["x"] * 1e3, g["y"] * 1e3
    ext = [-x[-1] - (x[1] - x[0]) / 2, x[-1] + (x[1] - x[0]) / 2, 0, g["W"] * 1e3]
    fig = _new((13.0, 5.4))
    gs = fig.add_gridspec(len(times), 5, width_ratios=[1, 0.016, 0.1, 1, 0.016], hspace=0.2, wspace=0.05, left=0.05, right=0.955, top=0.84, bottom=0.1)
    for j, name in enumerate(cols):
        d = fields["threed"][(which, name)]; solid = d["grid"]["solid"].all(axis=1)
        gel = (d["grid"]["y"] > g["y2"]) & (d["grid"]["y"] < g["y3"])
        vmax = 1.0 if name != "monolayer" else _nice(float(d["c"][times[-1]].mean(axis=1)[:, gel].max()))
        for i, m in enumerate(times):
            ax = fig.add_subplot(gs[i, 3 * j])
            top = np.ma.masked_where(solid, d["c"][m].mean(axis=1))
            full = np.ma.concatenate([top[::-1], top]).T
            im = ax.imshow(full, origin="lower", extent=ext, cmap=cm, vmin=0, vmax=vmax, interpolation="nearest", aspect="equal")
            for yy in (g["y1"], g["y2"], g["y3"], g["y4"]):
                xx = g["xw"] * 1e3 if yy in (g["y1"], g["y4"]) else ext[1]
                ax.plot([-xx, xx], [yy * 1e3] * 2, color=EDGE, lw=0.45)
            for xx in (-g["xw"] * 1e3, g["xw"] * 1e3):
                for a, b in ((0, g["y2"]), (g["y3"], g["W"])):
                    ax.plot([xx, xx], [a * 1e3, b * 1e3], color=EDGE, lw=0.45)
            ax.plot([-g["xw"] * 1e3, g["xw"] * 1e3], [0, 0], color=EDGE, lw=0.6); ax.plot([-g["xw"] * 1e3, g["xw"] * 1e3], [g["W"] * 1e3] * 2, color=EDGE, lw=0.6)
            for s in ax.spines.values():
                s.set_visible(False)
            ax.set_xlim(ext[0], ext[1]); ax.set_ylim(-0.03, g["W"] * 1e3 + 0.03)
            ax.set_yticks([0, round(g["W"] * 1e3, 2)]); ax.set_xticks([-3, -2, -1, 0, 1, 2, 3] if i == len(times) - 1 else [])
            _frame(ax, f"Time={60 * m:.0f} s")
            if i == 0:
                ax.text(0, 1.42, CASES[name] + (f"   (colour range 0–{vmax:g}; the lumen is off the scale)" if vmax < 1 else ""), transform=ax.transAxes, fontsize=9, fontweight="bold")
            if i == len(times) - 1:
                ax.set_xlabel("x along the chip (mm)")
            if j == 0:
                ax.set_ylabel("y (mm)")
        _legend(fig, None, im, cax=fig.add_subplot(gs[:, 3 * j + 1]))
    fig.suptitle(f"3D model, {'10' if which == '10k' else '3'} kDa dextran, seen from above   Surface: depth-averaged concentration c/c₀ (1)   "
                 f"(lumen at the bottom; the contact window is |x| < {g['xw'] * 1e3:.1f} mm)", x=0.008, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.savefig(path)


def slices3d(fields, path, which="10k", name="acellular_noflow", table="rainbow"):
    """Slice plot of the 3D model: cross-sections at several positions along the chip, in an oblique view."""
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers the projection)
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    cm = _cmap(table); d = fields["threed"][(which, name)]; g = d["grid"]
    m = max(d["c"].keys()); c = d["c"][m]; solid = g["solid"]
    x = g["x"] * 1e3; y = g["y"] * UM; z = g["z"] * UM
    dy, dz = y[1] - y[0], z[1] - z[0]
    ye = np.append(y - dy / 2, y[-1] + dy / 2); ze = np.append(z - dz / 2, z[-1] + dz / 2)
    YE, ZE = np.meshgrid(ye, ze)
    fig = _new((11.5, 4.7)); ax = fig.add_axes([-0.04, -0.06, 0.97, 1.08], projection="3d", computed_zorder=False)
    norm = matplotlib.colors.Normalize(0, 1.0)
    pos = [-3.0, -2.2, -1.6, -1.1, -0.55, 0.0, 0.55, 1.1, 1.6, 2.2, 3.0]
    for k, xp in enumerate(pos):
        i = int(np.argmin(np.abs(x - abs(xp))))
        cc = np.ma.masked_where(solid[i], c[i])
        rgba = cm(norm(cc.filled(0.0))); rgba[solid[i]] = (1, 1, 1, 0)
        ax.plot_surface(np.full(YE.shape, xp), YE, ZE, facecolors=rgba, rstride=1, cstride=1, shade=False, linewidth=0, antialiased=False, zorder=k)
    xw, W, h = g["xw"] * 1e3, g["W"] * UM, g["h"] * UM; X = 3.3
    segs = []
    for (ya, yb, xa) in ((0, W, xw), (g["y2"] * UM, g["y3"] * UM, X)):          # lanes in the window; gel lane along the chip
        for zz in (0, h):
            for yy in (ya, yb):
                segs.append([(-xa, yy, zz), (xa, yy, zz)])
    for xx in (-xw, xw):
        segs += [[(xx, 0, 0), (xx, W, 0)], [(xx, 0, h), (xx, W, h)], [(xx, 0, 0), (xx, 0, h)], [(xx, W, 0), (xx, W, h)]]
    ax.add_collection3d(Line3DCollection(segs, colors=EDGE, linewidths=0.5, zorder=100))
    ax.set_xlim(-X, X); ax.set_ylim(0, W); ax.set_zlim(0, h); ax.set_box_aspect((6.6, g["W"] * 1e3 * 2.2, g["h"] * 1e3 * 4.5), zoom=1.45)
    ax.view_init(elev=24, azim=-58)
    ax.set_xlabel("x along the chip (mm)", labelpad=14); ax.set_ylabel("y (µm)", labelpad=2); ax.set_zlabel("z (µm)", labelpad=-2)
    ax.set_yticks([0, round(W)]); ax.set_zticks([0, round(h)]); ax.tick_params(labelsize=7, pad=1)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor("white"); a.pane.set_edgecolor("#bbbbbb"); a._axinfo["grid"]["color"] = "#e3e3e3"; a._axinfo["grid"]["linewidth"] = 0.4
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cm)
    shown = np.ma.masked_where(solid, c)
    _legend(fig, None, sm, float(shown.min()), float(shown.max()), cax=fig.add_axes([0.945, 0.24, 0.012, 0.5]))
    fig.text(0.008, 0.955, f"Time={60 * m:.0f} s   Slice: Concentration c/c₀ (1)   {'10' if which == '10k' else '3'} kDa dextran, {CASES[name].lower()}   "
             f"(3D model; lumen in front; y stretched 2.2 ×, z 4.5 ×)", fontsize=9.5, fontweight="bold")
    fig.savefig(path, bbox_inches=None)


def animation(fields, path, table="rainbow", fps=10, log=print):
    """Concentration field of 10 kDa dextran over time (two graphics windows, each with a probe plot)."""
    from matplotlib.animation import FFMpegWriter, PillowWriter
    G = fields["G"]; cm = _cmap(table)
    rows = (("monolayer", 0.05, fields["flow_cell"], fields["dp_cell"]), ("acellular", 1.0, fields["flow"], fields["dp"]))
    times = sorted(fields["series"][("10k", "monolayer")]["c"].keys())
    fig = Figure(figsize=(11.6, 5.3), dpi=110); FigureCanvasAgg(fig)
    fig.text(0.008, 0.006, NOTE + ". Output step 10 s up to 300 s, then 30 s.", fontsize=6.3, color="#666666")
    gs = fig.add_gridspec(2, 4, width_ratios=[3.2, 0.055, 0.34, 1.0], hspace=0.42, wspace=0.03, left=0.05, right=0.985, top=0.93, bottom=0.12)
    ims, marks, titles = [], [], []
    for i, (name, vmax, F, dp) in enumerate(rows):
        s = fields["series"][("10k", name)]
        ax = fig.add_subplot(gs[i, 0])
        im = ax.imshow(_shown(G, s["c"][times[0]]), origin="lower", extent=[0, G["W"] * UM, 0, G["h"] * UM], cmap=cm, vmin=0, vmax=vmax, interpolation="bilinear")
        uy, uz = _cell_velocity(G, F, dp)
        if name == "acellular":
            _arrows(ax, G, uy, uz, 25.0, True, "k", mask=(G["mat"] == T.GEL) | (G["mat"] == T.LANE2), alpha=0.75)
        _xs_edges(ax, G); ax.set_ylabel("z (µm)", fontsize=8)
        if i == 1:
            ax.set_xlabel("y (µm):   lumen | gel | opposite lane", fontsize=8)
        _frame(ax); titles.append(ax.set_title("", fontsize=8.5, pad=6)); ims.append(im)
        cb = fig.colorbar(im, cax=fig.add_subplot(gs[i, 1])); cb.outline.set_linewidth(0.5); cb.ax.tick_params(labelsize=7.5, length=2.5, width=0.5)
        pa = fig.add_subplot(gs[i, 3])
        pa.plot(s["t"], s["ratio"], color="#bbbbbb", lw=1.0)
        ln, = pa.plot([], [], color=CYCLE[0], lw=1.4); mk, = pa.plot([], [], ls="", marker="o", ms=4, color=CYCLE[0])
        pa.grid(True, color="#dddddd", lw=0.5); pa.set_xlim(0, s["t"][-1]); pa.set_ylim(0, max(s["ratio"]) * 1.12)
        pa.tick_params(direction="out", length=3, width=0.6, labelsize=7.5); pa.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2)); pa.yaxis.get_offset_text().set_fontsize(7)
        pa.set_title("Probe: gel ROI / lumen ROI (1)", fontsize=8, pad=6)
        if i == 1:
            pa.set_xlabel("Time (s)", fontsize=8)
        marks.append((ln, mk, s))
    labels = ("Monolayer (colour range 0–0.05; lumen off the scale)   Surface: Concentration c/c₀ (1)",
              "No cells, well-level head   Surface: Concentration c/c₀ (1)   Arrow Surface: Darcy velocity field")
    ok = FFMpegWriter.isAvailable() and path.endswith(".mp4")
    if not ok:
        path = os.path.splitext(path)[0] + ".gif"
    wr = FFMpegWriter(fps=fps, bitrate=3000) if ok else PillowWriter(fps=fps)
    with wr.saving(fig, path, dpi=110):
        for t in times:
            for (name, *_), im, ttl, lab, (ln, mk, s) in zip(rows, ims, titles, labels, marks):
                im.set_data(_shown(G, s["c"][t]))
                ttl.set_text(f"Time={t:.0f} s   {lab}")
                k = int(np.searchsorted(s["t"], t + 1e-6))
                ln.set_data(s["t"][:k], s["ratio"][:k]); mk.set_data([s["t"][k - 1]], [s["ratio"][k - 1]])
            wr.grab_frame()
        for _ in range(fps):                                             # hold the last frame for a second
            wr.grab_frame()
    log(f"   {os.path.basename(path)}")
    return os.path.basename(path)


def make_all(res, fields, outdir, table="rainbow", log=print):
    """Writes the COMSOL-style figure set; returns the file names. The 3D plots need the 'standard' level."""
    if table not in TABLES:
        raise ValueError(f"colour table must be one of {sorted(TABLES)}")
    names = []
    with matplotlib.rc_context(STYLE):
        jobs = [("c1_planview_flow.png", lambda f: planview(fields, f, table)), ("c2_xsection_flow.png", lambda f: xsection_flow(res, fields, f, table)),
                ("c3_concentration_10k.png", lambda f: concentration(fields, f, "10k", table)), ("c3_concentration_3k.png", lambda f: concentration(fields, f, "3k", table)),
                ("c4_line_graphs.png", lambda f: line_graphs(fields, f))]
        if "threed" in fields:
            jobs += [("c5_topview_3d.png", lambda f: topview(fields, f, "10k", table)), ("c6_slices_3d.png", lambda f: slices3d(fields, f, "10k", "acellular_noflow", table))]
        for n, fn in jobs:
            fn(os.path.join(outdir, n)); names.append(n); log(f"   {n}")
        names.append(animation(fields, os.path.join(outdir, "dextran_field.mp4"), table, log=log))
    return names
