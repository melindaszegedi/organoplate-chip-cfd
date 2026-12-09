"""Figures and the particle animation of the dextran study (Matplotlib object-oriented API, no pyplot)."""
import os

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import matplotlib

from . import transport as T
from .figures import C_BOT, C_GEL, C_PG, C_TOP, INK, MUTED, RULE, S1, S2, S3, STYLE

C3K, C10K = S2, S1                                   # fixed colour per dextran in every figure
SEQ = LinearSegmentedColormap.from_list("seq", ["#f4f8f8", "#9fd0d3", "#2a9aa2", "#0b5c63", "#06343a"])
MATCMAP = ListedColormap(["#3a4749", C_TOP, C_GEL, C_BOT])
UM = 1e6


def _fig(nrows=1, ncols=1, figsize=(7, 5), **kw):
    fig = Figure(figsize=figsize); FigureCanvasAgg(fig)
    return fig, fig.subplots(nrows, ncols, **kw)


def _outline(ax, G, lw=0.8, color=INK):
    """chip walls, ridges and the lumen/gel and gel/lane interfaces (flat meniscus)"""
    y1, y2, y3, y4, W, h, hr = (G[k] * UM for k in ("y1", "y2", "y3", "y4", "W", "h", "hr"))
    ax.add_patch(Rectangle((0, 0), W, h, fill=False, ec=color, lw=lw))
    for a in (y1, y3):
        ax.add_patch(Rectangle((a, 0), y2 - y1, hr, fc="#3a4749", ec="none"))
    for a in (y1, y4):
        ax.plot([a, a], [hr, h], color=color, lw=lw, ls=(0, (3, 2)))


def _xs_axes(ax, G, xlabel=True):
    ax.set_xlim(0, G["W"] * UM); ax.set_ylim(0, G["h"] * UM); ax.set_aspect("equal"); ax.grid(False)
    ax.set_ylabel("height (µm)")
    if xlabel:
        ax.set_xlabel("across the chip (µm)")


def geometry_mesh(p, path):
    Gf = T.build_grid(p.geom, 2.5); Gs = T.build_grid(p.geom, 2.5, "semi")
    fig = Figure(figsize=(10.5, 6.2)); FigureCanvasAgg(fig)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.9], hspace=0.32, wspace=0.18)
    ax = fig.add_subplot(gs[0, :])
    ext = [0, Gf["W"] * UM, 0, Gf["h"] * UM]
    ax.imshow(Gf["mat"], origin="lower", extent=ext, cmap=MATCMAP, vmin=0, vmax=3, interpolation="nearest")
    _xs_axes(ax, Gf)
    for x, s in ((110, "lumen\n(endothelial tube)"), (575, "collagen I gel"), (1000, "opposite lane"), (350, "gel over\nridge"), (800, "gel over\nridge")):
        ax.text(x, 110 if "lumen" in s else 137, s, ha="center", va="center", color=INK, fontsize=8.5)
    ax.text(350, 27, "ridge", ha="center", va="center", color="white", fontsize=7.5); ax.text(800, 27, "ridge", ha="center", va="center", color="white", fontsize=7.5)
    ax.plot([300, 300], [55, 220], color="#c2185b", lw=2.2)
    ax.annotate("monolayer\n(membrane faces)", (300, 195), (215, 195), color=INK, fontsize=8, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    ax.set_title(f"Cross-section at the window: {Gf['ny']} × {Gf['nz']} cells of 2.5 µm ({(Gf['mat'] > 0).sum():,} fluid and gel cells)", loc="left")
    for j, (G, name) in enumerate(((Gf, "flat meniscus: interface 165 µm"), (Gs, "bulged meniscus: arc 259 µm (MIMETAS 0.57 mm²)"))):
        a = fig.add_subplot(gs[1, j])
        a.imshow(G["mat"], origin="lower", extent=ext, cmap=MATCMAP, vmin=0, vmax=3, interpolation="nearest")
        a.set_xlim(200, 420); a.set_ylim(40, 220); a.set_aspect("equal"); a.grid(False)
        d = G["d"] * UM
        for v in np.arange(200, 420 + d, d):
            a.axvline(v, color="white", lw=0.25, alpha=0.7)
        for v in np.arange(40, 220 + d, d):
            a.axhline(v, color="white", lw=0.25, alpha=0.7)
        my, mz = T.membrane_masks(G)
        jj, ii = np.nonzero(my)
        for q, i in zip(jj, ii):
            a.plot([(i + 1) * d, (i + 1) * d], [q * d, (q + 1) * d], color="#c2185b", lw=1.6)
        jj, ii = np.nonzero(mz)
        for q, i in zip(jj, ii):
            a.plot([i * d, (i + 1) * d], [(q + 1) * d, (q + 1) * d], color="#c2185b", lw=1.6)
        a.set_title("Close-up, " + name, loc="left"); a.set_xlabel("across the chip (µm)")
        if j == 0:
            a.set_ylabel("height (µm)")
    fig.savefig(path)


def flow(res, fields, path):
    G, F, dp = fields["G"], fields["flow"], fields["dp"]
    hd = res["conditions"]["heads"]
    fig = Figure(figsize=(11.5, 3.7)); FigureCanvasAgg(fig)
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 2.4], wspace=0.22)
    ax = fig.add_subplot(gs[0])
    ax.plot(hd["t_min"], hd["transmural_Pa"], color=S1, lw=2)
    ax.set_ylim(0, max(hd["transmural_Pa"]) * 1.25); ax.set_xlabel("time after dosing (min)"); ax.set_ylabel("transmural pressure (Pa)")
    ax.set_title("Well levels drive flow through the gel", loc="left")
    ax.annotate(f"mean {hd['transmural_mean_Pa']:.1f} Pa\n(used in the transport runs)", (15, hd["transmural_mean_Pa"]), (4, 5.0), color=INK, fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
    ax.text(0.03, 0.04, f"donor wells level in {hd['time_constants_s'][0]:.0f} s;\nthe transmural head decays over {hd['time_constants_s'][-1] / 3600:.1f} h", transform=ax.transAxes, fontsize=8, color=MUTED)
    a = fig.add_subplot(gs[1])
    uy = np.zeros((G["nz"], G["ny"])); uz = np.zeros((G["nz"], G["ny"]))
    uy[:, :-1] += F["uy"] / 2; uy[:, 1:] += F["uy"] / 2; uz[:-1, :] += F["uz"] / 2; uz[1:, :] += F["uz"] / 2
    sp = np.hypot(uy, uz) * dp * UM
    sp = np.ma.masked_where(G["mat"] == T.SOLID, sp)
    im = a.imshow(sp, origin="lower", extent=[0, G["W"] * UM, 0, G["h"] * UM], cmap=SEQ, vmin=0, interpolation="nearest")
    st = max(1, int(round(25e-6 / G["d"])))
    Y, Z = G["Y"][st // 2::st, st // 2::st] * UM, G["Z"][st // 2::st, st // 2::st] * UM
    a.quiver(Y, Z, uy[st // 2::st, st // 2::st], uz[st // 2::st, st // 2::st], color=INK, width=0.0016, scale=None, alpha=0.75)
    _outline(a, G); _xs_axes(a, G)
    cb = fig.colorbar(im, ax=a, orientation="horizontal", pad=0.3, fraction=0.08, aspect=45); cb.set_label("Darcy flux (µm/s), chip without cells")
    a.set_title(f"Flow through the gel at {dp:.1f} Pa: {res['flow']['cross_flow_window_nL_min_acellular']:.0f} nL/min over the window", loc="left")
    fig.savefig(path)


def concentration_maps(res, fields, path, which="10k"):
    G = fields["G"]
    rows = [((which, "monolayer"), "Monolayer", 0.05), ((which, "acellular"), "No cells, with the well-level head", 1.0), ((which, "acellular_noflow"), "No cells, flow off", 1.0)]
    times = sorted(fields["snaps"][rows[0][0]].keys())
    fig = Figure(figsize=(12.5, 5.6)); FigureCanvasAgg(fig)
    gs = fig.add_gridspec(len(rows), len(times) + 1, width_ratios=[1] * len(times) + [0.04], hspace=0.5, wspace=0.08)
    for i, (key, name, vmax) in enumerate(rows):
        for j, t in enumerate(times):
            ax = fig.add_subplot(gs[i, j])
            c = np.ma.masked_where(G["mat"] == T.SOLID, fields["snaps"][key][t])
            im = ax.imshow(c, origin="lower", extent=[0, G["W"] * UM, 0, G["h"] * UM], cmap=SEQ, vmin=0, vmax=vmax, interpolation="nearest")
            _outline(ax, G, 0.6); ax.set_xlim(0, G["W"] * UM); ax.set_ylim(0, G["h"] * UM); ax.set_aspect("equal"); ax.grid(False)
            ax.set_xticks([0, 300, 850] if i == len(rows) - 1 else []); ax.set_yticks([0, 220] if j == 0 else [])
            ax.tick_params(labelsize=7.5)
            if i == 0:
                ax.set_title(f"{t // 60} min", fontsize=10, pad=24)
            if j == 0:
                ax.text(0, 1.1, name + ("  (colour scale 0–0.05)" if vmax < 1 else ""), transform=ax.transAxes, fontsize=9.5, fontweight="bold", color=INK)
            if i == len(rows) - 1:
                ax.set_xlabel("across the chip (µm)", fontsize=8)
        cax = fig.add_subplot(gs[i, -1]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=7.5); cb.set_label("c / c donor", fontsize=8)
    fig.suptitle(f"{'10' if which == '10k' else '3'} kDa dextran in the cross-section (continuum model)", x=0.125, y=1.0, ha="left", fontweight="bold", fontsize=11.5)
    fig.savefig(path)


def intensity_curves(res, path):
    fig, axs = _fig(1, 2, (10.5, 4.4))
    for ax, (case, title) in zip(axs, (("monolayer", "With the monolayer"), ("acellular", "Without cells"))):
        for which, col in (("3k", C3K), ("10k", C10K)):
            c = res["cases"][which]
            ax.plot(c[case]["t_min"], c[case]["ratio"], color=col, lw=2, label=f"{which[:-1]} kDa")
            if case == "acellular":
                ax.plot(c["acellular_noflow"]["t_min"], c["acellular_noflow"]["ratio"], color=col, lw=2, ls=(0, (4, 2)), label=f"{which[:-1]} kDa, flow off")
            if case == "monolayer":
                ax.text(c[case]["t_min"][-1] + 0.4, c[case]["ratio"][-1], f"{which[:-1]} kDa", color=INK, fontsize=8.5, va="center")
        ax.set_xlim(0, res["params"]["assay"]["t_end_min"] * 1.13); ax.set_ylim(0, None)
        ax.set_xlabel("time after dosing (min)"); ax.set_title(title, loc="left"); ax.legend(frameon=False, fontsize=8.5, loc="upper left" if case == "monolayer" else "lower right")
    axs[0].set_ylabel("gel / lumen fluorescence ratio")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(0.01, 0.012, "Predicted for the assumed monolayer permeability (not fitted): no measured curves were available to compare.", fontsize=8, color=MUTED)
    fig.savefig(path)


def papp_bars(res, path):
    fig, axs = _fig(1, 2, (10.5, 4.3))
    w = 0.36
    groups = [("Monolayer", [("Pe put in\n(mode of the tracer)", lambda c, cond: cond["mode"]["Pe"]), ("Papp, assay formula\n(0–30 min fit)", lambda c, cond: c["monolayer"]["papp_m_s"]),
                             ("P_eff at the\nmembrane, 30 min", lambda c, cond: c["monolayer"]["peff_end_m_s"])]),
              ("No cells", [("Papp, 0–30 min fit\n(saturated)", lambda c, cond: c["acellular"]["papp_m_s"]), ("Papp, steepest\nslope", lambda c, cond: c["acellular"]["papp_initial_m_s"]),
                            ("steepest slope,\nflow off", lambda c, cond: c["acellular_noflow"]["papp_initial_m_s"])])]
    for ax, (title, items) in zip(axs, groups):
        for k, (which, col) in enumerate((("3k", C3K), ("10k", C10K))):
            v = [f(res["cases"][which], res["conditions"]["species"][which]) * 100 * 1e6 for _, f in items]
            xs = np.arange(len(items)) + (k - 0.5) * (w + 0.03)
            ax.bar(xs, v, w, color=col, label=f"{which[:-1]} kDa", linewidth=0)
            for x, val in zip(xs, v):
                ax.text(x, val, f"{val:.2f}" if val < 10 else f"{val:.0f}", ha="center", va="bottom", fontsize=8, color=INK)
        ax.set_xticks(np.arange(len(items))); ax.set_xticklabels([n for n, _ in items], fontsize=8.5); ax.grid(axis="x", visible=False)
        ax.set_title(title, loc="left"); ax.legend(frameon=False, fontsize=8.5)
    axs[0].set_ylabel("permeability (10⁻⁶ cm/s)")
    fig.tight_layout(); fig.savefig(path)


def particles_vs_continuum(ver, path):
    pv = ver["particle_vs_continuum"]
    fig, axs = _fig(1, 3, (12.5, 4.0))
    names = dict(monolayer="Monolayer (static lumen)", acellular="No cells, diffusion only", acellular_flow="No cells, with flow")
    for ax, (k, v) in zip(axs, pv.items()):
        s = v["series"]; t = np.array(s["t"]) / 60; pm, ci = np.array(s["particles"]), np.array(s["ci95"])
        sc = 1.0 / 6.6e-8 if k == "monolayer" else 1.0
        tp = np.linspace(0, t[-1], len(pm))
        ax.fill_between(tp, (pm - ci) * sc, (pm + ci) * sc, color=S2, alpha=0.3, linewidth=0, label="particles, 95 % CI")
        ax.plot(tp, pm * sc, color=S2, lw=1.2, label="particles, mean")
        ax.plot(t, np.array(s["continuum"]) * sc, color=INK, lw=1.4, ls=(0, (4, 2)), label="continuum")
        ax.set_title(names.get(k, k), loc="left"); ax.set_xlabel("time (min)"); ax.set_ylim(0, None)
        ax.set_ylabel("fraction of the lumen content beyond the membrane" if k == "monolayer" else "mean concentration in the gel ROI (c / c donor)", fontsize=8.5)
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout(); fig.savefig(path)


def tornado(res, path):
    rows = res["sensitivity"]["rows"]
    fig, axs = _fig(1, 2, (11.5, 6.0), sharey=True)
    y = np.arange(len(rows))[::-1]
    for ax, key, title in ((axs[0], "monolayer", "Papp with the monolayer"), (axs[1], "acellular", "Papp without cells (steepest slope)")):
        lo = np.array([r[key][0] for r in rows]) * 100; hi = np.array([r[key][1] for r in rows]) * 100
        ax.barh(y + 0.18, lo, 0.34, color=S3, linewidth=0, label="low value"); ax.barh(y - 0.18, hi, 0.34, color=S1, linewidth=0, label="high value")
        lim = max(np.abs(lo).max(), np.abs(hi).max()) * 1.35
        for yy, a, b in zip(y, lo, hi):
            for v, off in ((a, 0.18), (b, -0.18)):
                if abs(v) >= 0.5:
                    ax.text(v + (lim * 0.015 if v >= 0 else -lim * 0.015), yy + off, f"{v:+.0f} %", va="center", ha="left" if v >= 0 else "right", fontsize=7.5, color=INK)
        ax.axvline(0, color=MUTED, lw=0.8); ax.set_xlim(-lim, lim); ax.grid(axis="y", visible=False)
        ax.set_xlabel("change from the baseline (%)"); ax.set_title(title, loc="left")
    axs[0].set_yticks(y); axs[0].set_yticklabels([f"{r['name']}\n{r['low_label']} | {r['high_label']}" for r in rows], fontsize=7.8)
    axs[1].legend(frameon=False, fontsize=8.5, loc="lower right")
    fig.tight_layout(); fig.savefig(path)


def calibration(res, path):
    cal = res["calibration"]; pe = np.array(cal["Pe_m_s"]) * 100
    fig, ax = _fig(1, 1, (6.6, 5.0))
    ax.plot(pe, pe, color=MUTED, lw=0.9, ls=(0, (2, 2))); ax.text(pe[-3], pe[-3] * 1.25, "Papp = Pe", color=MUTED, fontsize=8, rotation=38, ha="center")
    for which, col in (("3k", C3K), ("10k", C10K)):
        ax.plot(pe, np.array(cal[which]["papp_m_s"]) * 100, color=col, lw=2, marker="o", ms=5, mec="white", mew=1, label=f"{which[:-1]} kDa")
        ax.axhline(cal[which]["acellular_fit_m_s"] * 100, color=col, lw=0.9, ls=(0, (5, 2)))
    ax.text(pe[0], cal["10k"]["acellular_fit_m_s"] * 100 * 1.12, "no cells (same 30-min fit): the assay cannot resolve Pe above this", fontsize=8, color=INK)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("monolayer permeability Pe put into the model (cm/s)"); ax.set_ylabel("Papp returned by the assay formula (cm/s)")
    ax.set_title("Reading Pe off a measured Papp", loc="left"); ax.legend(frameon=False, fontsize=9, loc="lower right")
    fig.tight_layout(); fig.savefig(path)


def animation(fields, path, fps=12, log=print):
    """Two stacked panels of Brownian particles (10 kDa): monolayer on top, cell-free chip with the head below."""
    from matplotlib.animation import FFMpegWriter, PillowWriter
    pr = fields["particles"]; G = pr["G"]
    fig = Figure(figsize=(9.6, 5.0), dpi=110); FigureCanvasAgg(fig)
    axs = fig.subplots(2, 1)
    scat = []
    for ax, (k, title) in zip(axs, (("monolayer", "Monolayer (drawn with 10 × the assumed permeability)"), ("acellular", "No cells, with the well-level head"))):
        ax.set_xlim(0, G["W"] * UM); ax.set_ylim(0, G["h"] * UM); ax.set_aspect("equal"); ax.grid(False)
        ax.add_patch(Rectangle((G["y1"] * UM, 0), (G["y4"] - G["y1"]) * UM, G["h"] * UM, fc="#e8eff8", ec="none"))
        _outline(ax, G); ax.set_title(title, loc="left", fontsize=10); ax.set_ylabel("height (µm)", fontsize=8); ax.tick_params(labelsize=7.5)
        scat.append(ax.plot([], [], ls="", marker=".", ms=1.6, color=C10K, alpha=0.7)[0])
    axs[1].set_xlabel("across the chip (µm): lumen | gel | opposite lane", fontsize=8.5)
    txt = fig.text(0.985, 0.965, "", ha="right", va="top", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    times = sorted(pr["monolayer"]["snaps"].keys())
    ok = FFMpegWriter.isAvailable() and path.endswith(".mp4")
    if not ok:
        path = os.path.splitext(path)[0] + ".gif"
    wr = FFMpegWriter(fps=fps, bitrate=2400) if ok else PillowWriter(fps=fps)
    with wr.saving(fig, path, dpi=110):
        for t in times:
            for s, k in zip(scat, ("monolayer", "acellular")):
                yy, zz = pr[k]["snaps"][t]
                s.set_data(yy * UM, zz * UM)
            txt.set_text(f"10 kDa dextran, t = {t // 60:d} min {t % 60:02d} s")
            wr.grab_frame()
    log(f"   {os.path.basename(path)}")
    return os.path.basename(path)


def make_all(res, fields, p, outdir, log=print):
    names = []
    with matplotlib.rc_context(STYLE):
        jobs = [("d1_geometry_mesh.png", lambda f: geometry_mesh(p, f)), ("d2_flow_heads.png", lambda f: flow(res, fields, f)),
                ("d3_concentration_maps_10k.png", lambda f: concentration_maps(res, fields, f, "10k")),
                ("d3_concentration_maps_3k.png", lambda f: concentration_maps(res, fields, f, "3k")),
                ("d4_intensity_curves.png", lambda f: intensity_curves(res, f)), ("d5_papp_bars.png", lambda f: papp_bars(res, f)),
                ("d7_sensitivity_tornado.png", lambda f: tornado(res, f)), ("d8_papp_vs_pe.png", lambda f: calibration(res, f))]
        if res.get("verification") and "particle_vs_continuum" in res["verification"]:
            jobs.append(("d6_particles_vs_continuum.png", lambda f: particles_vs_continuum(res["verification"], f)))
        for n, fn in jobs:
            fn(os.path.join(outdir, n)); names.append(n); log(f"   {n}")
        if "particles" in fields:
            names.append(animation(fields, os.path.join(outdir, "dextran_particles.mp4"), log=log))
    return names
