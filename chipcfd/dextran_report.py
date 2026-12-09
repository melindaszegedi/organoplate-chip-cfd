"""Text summary of the dextran study and its section in the HTML report (self-contained: figures embedded)."""
import base64
import html
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CM = 100.0


def _f(v, fmt="{:.2e}"):
    return "–" if v is None else fmt.format(v)


def key_rows(res):
    """(label, 3 kDa, 10 kDa) rows of the main table."""
    c, s = res["cases"], res["conditions"]["species"]
    g = lambda w, case, k, sc=CM: c[w][case][k] * sc
    rows = [("Mode of the size distribution (Da)", *(f"{s[w]['mode']['M']:.0f}" for w in ("3k", "10k"))),
            ("Hydrodynamic radius of the mode (nm)", *(f"{s[w]['mode']['Rh_nm']:.2f}" for w in ("3k", "10k"))),
            ("D0 in medium, D in gel (10⁻¹⁰ m²/s)", *(f"{s[w]['mode']['D0'] * 1e10:.2f}, {s[w]['mode']['D_gel'] * 1e10:.2f}" for w in ("3k", "10k"))),
            ("Monolayer Pe put in (cm/s) — ASSUMPTION, not fitted", *(f"{s[w]['mode']['Pe'] * CM:.2e}" for w in ("3k", "10k"))),
            ("Monolayer: Papp, assay formula, 0–30 min (cm/s)", *(f"{g(w, 'monolayer', 'papp_m_s'):.2e}" for w in ("3k", "10k"))),
            ("Monolayer: P_eff at the membrane, 30 min (cm/s)", *(f"{g(w, 'monolayer', 'peff_end_m_s'):.2e}" for w in ("3k", "10k"))),
            ("Monolayer: single-size equivalent Papp (cm/s)", *(f"{g(w, 'monolayer_mono', 'papp_m_s'):.2e}" for w in ("3k", "10k"))),
            ("Monolayer: lumen content transferred in 30 min (%)", *(f"{g(w, 'monolayer', 'crossed_fraction_of_lumen', 100):.2f}" for w in ("3k", "10k"))),
            ("No cells: Papp, same 30-min fit (cm/s) — saturated", *(f"{g(w, 'acellular', 'papp_m_s'):.2e}" for w in ("3k", "10k"))),
            ("No cells: Papp, steepest slope (cm/s)", *(f"{g(w, 'acellular', 'papp_initial_m_s'):.2e}" for w in ("3k", "10k"))),
            ("No cells, flow off: Papp, steepest slope (cm/s)", *(f"{g(w, 'acellular_noflow', 'papp_initial_m_s'):.2e}" for w in ("3k", "10k"))),
            ("Gel Péclet number, no cells / monolayer", *(f"{s[w]['peclet_gel_acellular']:.1f} / {s[w]['peclet_gel_monolayer']:.4f}" for w in ("3k", "10k"))),
            ("Time to 50 % gel equilibration: monolayer (h)", *(_f(c[w]["t50_min"]["monolayer"] and c[w]["t50_min"]["monolayer"] / 60, "{:.1f}") for w in ("3k", "10k"))),
            ("Time to 50 % gel equilibration: no cells, with head / flow off (min)", *(f"{_f(c[w]['t50_min']['acellular'], '{:.1f}')} / {_f(c[w]['t50_min']['acellular_noflow'], '{:.1f}')}" for w in ("3k", "10k"))),
            ("Osmotic pressure of the dosing solution (Pa)", *(f"{s[w]['osmotic_Pa']:.0f}" for w in ("3k", "10k")))]
    return rows


def summary_text(res):
    r = res["ratios"]; hd = res["conditions"]["heads"]
    L = ["OrganoPlate 3-lane 40 - dextran transfer study (3 kDa and 10 kDa)", "",
         "NOT FITTED: no measured data were available. The monolayer permeability is an assumed input;",
         "assay conditions are defaults (see docs/METHODS_DEXTRAN.md, material and assumption tables).", "",
         f"{'':<70}{'3 kDa':>14}{'10 kDa':>14}"]
    for name, a, b in key_rows(res):
        L.append(f"{name:<70}{a:>14}{b:>14}")
    L += ["", f"3 kDa / 10 kDa: D0 ratio {r['D0_ratio_3k_10k']:.2f}; Papp ratio with monolayer {r['papp_ratio_monolayer']:.2f} "
              f"(the model has no size selectivity beyond D0 by default)",
          f"No cells / monolayer Papp: {r['acellular_over_monolayer_fit']['10k']:.0f}-fold by the 30-min fit, "
          f"{r['acellular_over_monolayer_initial']['10k']:.0f}-fold by the steepest slope (10 kDa)",
          f"Well levels: transmural pressure {hd['transmural_Pa'][0]:.1f} -> {hd['transmural_Pa'][-1]:.1f} Pa during the assay "
          f"(mean {hd['transmural_mean_Pa']:.1f} Pa); lumen wells level in {hd['time_constants_s'][0]:.0f} s"]
    if "check_3d" in res:
        k = res["check_3d"]
        L.append("3D check (gel ROI, 3D / 2D at 30 min): " + ", ".join(f"{n} {v['ratio_3d_over_2d'][-1]:.3f}" for n, v in k.items()))
    v = res.get("verification")
    if v:
        checks = v.get("analytic_continuum", []) + v.get("analytic_particles", [])
        L.append(f"Verification: {sum(c['ok'] for c in checks)} of {len(checks)} analytical checks passed")
        for c in checks:
            if not c["ok"]:
                L.append(f"   FAILED: {c['name']} ({c['value']:.4g} vs {c['reference']:.4g})")
    return "\n".join(L) + "\n"


CAPTIONS = {
    "d1_geometry_mesh.png": "Geometry and mesh of the cross-section model, with close-ups of the lumen/gel interface for both meniscus shapes. Membrane faces in magenta.",
    "d2_flow_heads.png": "Transmural pressure from the well levels and the Darcy flow it drives through the gel of a chip without cells.",
    "d3_concentration_maps_10k.png": "10 kDa dextran at 1, 5, 15 and 30 min. The monolayer row has its own colour scale.",
    "d3_concentration_maps_3k.png": "3 kDa dextran at 1, 5, 15 and 30 min.",
    "d4_intensity_curves.png": "Simulated gel/lumen fluorescence ratio. Measured curves can be overlaid once they are available.",
    "d5_papp_bars.png": "Permeabilities: what was put in, what the assay formula returns, and the cell-free chip.",
    "d6_particles_vs_continuum.png": "Particle tracing against the continuum model; band = 95 % confidence interval of independent seeds.",
    "d7_sensitivity_tornado.png": "One-at-a-time sensitivity of Papp (10 kDa).",
    "d8_papp_vs_pe.png": "Calibration curve: Papp returned by the assay formula against the monolayer permeability.",
    "c1_planview_flow.png": "COMSOL-style plot. Plan view of the depth-averaged flow model driven by the well levels, 5 min after dosing: pressure over the whole chip, and velocity magnitude with streamlines at the contact window.",
    "c2_xsection_flow.png": "COMSOL-style plot. Flow through the gel in the cross-section, without cells and with the monolayer (note the units: µm/s and nm/s).",
    "c3_concentration_10k.png": "COMSOL-style plot. 10 kDa dextran concentration in the cross-section at four output times.",
    "c3_concentration_3k.png": "COMSOL-style plot. 3 kDa dextran concentration in the cross-section at four output times.",
    "c4_line_graphs.png": "COMSOL-style line graphs. Depth-averaged concentration across the chip; the monolayer panels use a logarithmic axis.",
    "c5_topview_3d.png": "COMSOL-style plot of the 3D model seen from above (depth-averaged, as a widefield microscope sees it): tracer spreads along the gel lane beyond the contact window.",
    "c6_slices_3d.png": "COMSOL-style slice plot of the 3D model (no cells, flow off) at 30 min.",
}


def html_section(res, fig_dir, names):
    e = html.escape
    out = ['<h2 id="s-dex">Dextran transfer (3 kDa and 10 kDa)</h2>',
           '<p class="read"><b>Predictions, not fits.</b> No measured dextran data and no methods section were available, so the monolayer '
           'permeability is an assumed input and the assay conditions are stated defaults. Every value is labelled PAPER, LITERATURE or '
           'ASSUMPTION in <code>docs/METHODS_DEXTRAN.md</code>.</p>',
           '<div class="tblwrap"><table><thead><tr><th>Quantity</th><th>3 kDa</th><th>10 kDa</th></tr></thead><tbody>']
    for name, a, b in key_rows(res):
        out.append(f"<tr><td>{e(name)}</td><td>{e(a)}</td><td>{e(b)}</td></tr>")
    out.append("</tbody></table></div>")
    v = res.get("verification")
    if v:
        checks = v.get("analytic_continuum", []) + v.get("analytic_particles", [])
        out.append('<h3 style="margin-top:24px">Verification</h3><div class="tblwrap"><table><thead><tr><th>Check</th><th>Value</th><th>Reference</th><th>Error</th><th></th></tr></thead><tbody>')
        for c in checks:
            out.append(f"<tr><td>{e(c['name'])}</td><td>{c['value']:.5g}</td><td>{c['reference']:.5g}</td><td>{c['rel_error']:.1e}</td><td>{'ok' if c['ok'] else 'FAILED'}</td></tr>")
        out.append("</tbody></table></div>")
    for n in names:
        path = os.path.join(fig_dir, n)
        if n.endswith(".png") and os.path.exists(path):
            with open(path, "rb") as fh:
                src = "data:image/png;base64," + base64.b64encode(fh.read()).decode()
            cap = CAPTIONS.get(n, n)
            out.append(f'<div class="band"><figure><img src="{src}" alt="{e(cap)}" loading="lazy"><figcaption><span>{e(cap)}</span></figcaption></figure></div>')
        elif n.endswith((".mp4", ".gif")):
            kind = "Concentration-field animation (COMSOL style)" if "field" in n else "Particle animation"
            out.append(f'<p class="read">{kind}: <a href="figures_dextran/{e(n)}">{e(n)}</a> (in the output folder).</p>')
    out.append('<p class="read">Interactive version with a live solver and sliders for the tracer, the monolayer permeability, the pressure head and the gel '
               'permeability: <a href="dextran_interactive.html">dextran_interactive.html</a> (in the output folder).</p>')
    md = os.path.join(ROOT, "docs", "METHODS_DEXTRAN.md")
    if os.path.exists(md):
        out.append('<details class="read"><summary>Methods of the dextran study (docs/METHODS_DEXTRAN.md)</summary><pre style="white-space:pre-wrap;font-size:12px">'
                   + e(open(md, encoding="utf-8").read()) + "</pre></details>")
    return "\n".join(out)


def append_to_report(report_path, res, fig_dir, names):
    page = open(report_path, encoding="utf-8").read()
    sec = "<!--dextran-start-->\n" + html_section(res, fig_dir, names) + "\n<!--dextran-end-->"
    anchor = '<h2 id="s-doc">Documentation</h2>'
    if "<!--dextran-start-->" in page:                  # replace a section written earlier
        a, b = page.index("<!--dextran-start-->"), page.index("<!--dextran-end-->") + len("<!--dextran-end-->")
        page = page[:a] + sec + page[b:]
    elif anchor in page:
        page = page.replace(anchor, sec + "\n\n  " + anchor, 1)
        page = page.replace('<a href="#s-doc">Documentation</a>', '<a href="#s-dex">Dextran</a><a href="#s-doc">Documentation</a>', 1)
    else:
        page = page.replace("</body>", sec + "\n</body>", 1)
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write(page)
