"""Interactive page of the dextran study: one self-contained HTML file with a small finite-volume solver in JavaScript.

The page solves the cross-section model live in the browser (10 x 11 um grid, one size class, explicit time stepping)
so that the tracer, the monolayer permeability, the pressure head and the gel permeability can be changed with
sliders. It is a teaching and exploration tool: the numbers of record come from the Python model. The JavaScript solver
was checked against transport.py (single size class, 5 um grid): apparent permeability within 0.6 %, gel/lumen ratio
at 5 and 30 min within 1.4 %, for 3 and 10 kDa with the monolayer, without cells, and without cells and flow.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def config(res, dp):
    c = res["conditions"]
    sp = {}
    for w in ("3k", "10k"):
        m = c["species"][w]["mode"]
        sp[w] = dict(M=m["M"], Rh_nm=m["Rh_nm"], D0=m["D0"], Dgel=m["D_gel"], Pe=m["Pe"], osm=c["species"][w]["osmotic_Pa"])
    ref = {w: dict(monolayer=res["cases"][w]["monolayer"]["papp_m_s"], acellular=res["cases"][w]["acellular"]["papp_m_s"]) for w in ("3k", "10k")}
    return dict(species=sp, eps=1.0 - c["phi_gel"], Phi=dp.gel.partition, mu=c["mu_medium_mPa_s"] * 1e-3, Lp=dp.mono.Lp_m_s_Pa, sigma=dp.mono.sigma,
                T_C=c["T_C"], defaults=dict(dp=res["flow"]["transmural_mean_Pa"], k=dp.gel.k), reference=ref,
                date=res.get("meta", {}).get("date", ""))


def write(res, dp, path):
    """Writes the page to `path` and returns its file name."""
    page = open(os.path.join(HERE, "interactive_template.html"), encoding="utf-8").read()
    mark = '"__CONFIG__"'
    if page.count(mark) != 1:
        raise ValueError("interactive_template.html: configuration marker not found exactly once")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(page.replace(mark, json.dumps(config(res, dp))))
    return os.path.basename(path)
