#!/usr/bin/env python3
"""OrganoPlate 3-lane 40 flow simulation demo - one command runs everything.

    python run_demo.py                 full study (about 10 s), report opens in the browser
    python run_demo.py --fine          adds a 6.25 um whole-chip grid (about 30 s)
    python run_demo.py --k 3e-13       other gel permeability (m2)
    python run_demo.py --q-top 20 --q-bot 4
    python run_demo.py --no-browser    only write the output folder
    python run_demo.py --openfoam      also run the optional 3D OpenFOAM pipeline (Linux / WSL with OpenFOAM)
    python run_demo.py --dextran       also run the 3 kDa / 10 kDa dextran transfer study (about 15 min; see
                                       docs/METHODS_DEXTRAN.md). --dextran-level quick takes about 1 min;
                                       --dextran-verify full adds the particle convergence study (about 25 min more)

Steps: dependency check -> whole-chip flow on three grids -> lane cross-section on three grids against exact theory
-> sensitivity sweeps -> pressure-lid network -> figures -> interactive report (output/report.html).

Spyder (or any IDE): open this file and press F5 (Run). Change the settings in SPYDER_SETTINGS below instead of typing
command-line options. After the run, the results are in the variables `results`, `fields` and `cross_sections`
(see Spyder's Variable Explorer).
"""
import argparse
import datetime as dt
import importlib
import json
import os
import pathlib
import platform
import shutil
import subprocess
import sys
import time
import webbrowser

# ---------------------------------------------------------------------------------------------------------------------
# Settings for running inside Spyder / an IDE (used when no command-line options are given). None = default value.
SPYDER_SETTINGS = dict(
    fine=False,          # True: add a 6.25 um whole-chip grid (about 30 s instead of 5 s)
    k=None,              # gel permeability in m2, e.g. 3e-13 (default 1e-13)
    q_top=None,          # top-lane flow in uL/min (default 26)
    q_bot=None,          # bottom-lane flow in uL/min (default 2)
    open_browser=True,   # open output/report.html when finished
    dextran=False,       # True: also run the dextran transfer study (about 15 min at the "standard" level)
    dextran_level="standard",   # "quick" (5 um grid, no particles, no 3D check) or "standard"
    dextran_verify="quick",     # None, "quick" or "full" (full adds the particle convergence study, about 25 min more)
    dextran_colours="rainbow",  # colour table of the COMSOL-style field plots: "rainbow", "cividis", "viridis" or "thermal"
)
# ---------------------------------------------------------------------------------------------------------------------

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

try:                                        # Windows consoles: never fail on a character the code page lacks
    sys.stdout.reconfigure(errors="replace")
except Exception:
    pass

REQUIRED = {"numpy": "1.20", "scipy": "1.7", "matplotlib": "3.4"}


def check_dependencies():
    missing = []
    versions = {}
    for mod, minv in REQUIRED.items():
        try:
            m = importlib.import_module(mod)
            versions[mod] = m.__version__
            have = tuple(int(x) for x in m.__version__.split(".")[:2] if x.isdigit())
            need = tuple(int(x) for x in minv.split("."))
            if have < need:
                missing.append(f"{mod}>={minv} (found {m.__version__})")
        except ImportError:
            missing.append(f"{mod}>={minv}")
    if missing:
        print("Missing Python packages: " + ", ".join(missing))
        print("Install them with:\n    pip install -r requirements.txt\n(or in Anaconda: conda install numpy scipy matplotlib)")
        sys.exit(1)
    return versions


def banner(text):
    print("\n" + text)
    print("-" * len(text))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fine", action="store_true", help="add a 6.25 um whole-chip grid")
    ap.add_argument("--k", type=float, help="gel permeability, m2 (default 1e-13)")
    ap.add_argument("--q-top", type=float, help="top-lane flow, uL/min (default 26)")
    ap.add_argument("--q-bot", type=float, help="bottom-lane flow, uL/min (default 2)")
    ap.add_argument("--out", default=os.path.join(ROOT, "output"), help="output folder (default ./output)")
    ap.add_argument("--no-browser", action="store_true", help="do not open the report")
    ap.add_argument("--openfoam", action="store_true", help="also run the 3D OpenFOAM pipeline in openfoam_3d/")
    ap.add_argument("--dextran", action="store_true", help="also run the dextran transfer study (off by default)")
    ap.add_argument("--dextran-level", default="standard", choices=["quick", "standard"])
    ap.add_argument("--dextran-verify", default="quick", choices=["none", "quick", "full"])
    ap.add_argument("--dextran-verify-json", help="reuse a verification result written by chipcfd.verify_dextran")
    ap.add_argument("--dextran-colours", default="rainbow", choices=["rainbow", "cividis", "viridis", "thermal"],
                    help="colour table of the COMSOL-style field plots (default rainbow; the others are colour-blind safe)")
    args, _unknown = ap.parse_known_args()              # ignore anything an IDE adds to the command line
    if len(sys.argv) <= 1:                               # started from Spyder / an IDE: use SPYDER_SETTINGS
        S = SPYDER_SETTINGS
        args.fine = bool(S.get("fine", False))
        args.k, args.q_top, args.q_bot = S.get("k"), S.get("q_top"), S.get("q_bot")
        args.no_browser = not S.get("open_browser", True)
        args.dextran = bool(S.get("dextran", False)); args.dextran_level = S.get("dextran_level", "standard")
        args.dextran_verify = S.get("dextran_verify", "quick") or "none"; args.dextran_verify_json = None
        args.dextran_colours = S.get("dextran_colours", "rainbow")

    t0 = time.time()
    print("OrganoPlate 3-lane 40 - flow simulation demo")
    versions = check_dependencies()
    print(f"Python {platform.python_version()}, " + ", ".join(f"{k} {v}" for k, v in versions.items()))

    from chipcfd import figures, report, study
    from chipcfd.params import Params

    p = Params()
    if args.k is not None:
        p.gel.k = args.k
    if args.q_top is not None:
        p.op.q_top_uL_min = args.q_top
    if args.q_bot is not None:
        p.op.q_bot_uL_min = args.q_bot
    if args.q_top is not None and args.q_top <= 0:
        sys.exit("--q-top must be positive")

    banner("1/4  Simulations")
    res, fields, xs = study.run(p, fine=args.fine, log=print)
    now = dt.datetime.now()
    res["meta"] = dict(date=now.strftime("%Y-%m-%d"), date_time=now.strftime("%Y-%m-%d %H:%M"),
                       python=platform.python_version(), platform=f"{platform.system()} {platform.release()} ({platform.machine()})",
                       **versions)
    ss = os.path.join(ROOT, "reference", "simscale_results.json")
    res["simscale"] = json.load(open(ss)) if os.path.exists(ss) else None

    out = os.path.abspath(args.out)
    figdir = os.path.join(out, "figures")
    os.makedirs(figdir, exist_ok=True)

    banner("2/4  Figures")
    names = figures.make_all(res, fields, xs, p, figdir, log=print)

    banner("3/4  Report")
    with open(os.path.join(out, "results.json"), "w") as fh:
        fh.write(report.to_json(res, indent=1))
    print("   results.json")
    with open(os.path.join(out, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write(report.summary_text(res))
    print("   summary.txt")
    html = report.build(res, fields, figdir, names, os.path.join(out, "report.html"), log=print)

    banner("4/4  Summary")
    print(report.summary_text(res))

    if args.dextran:
        banner("Dextran transfer study (3 kDa and 10 kDa)")
        import numpy as np
        from chipcfd import comsol_style, dextran_figures, dextran_report, dextran_study, interactive
        from chipcfd.params import DextranParams
        np.random.seed(12345)                           # all particle runs use their own fixed seeds as well
        dver = json.load(open(args.dextran_verify_json)) if getattr(args, "dextran_verify_json", None) else None
        dres, dfields = dextran_study.run(DextranParams(), p, level=args.dextran_level, verification=dver,
                                          verify_level=None if args.dextran_verify == "none" else args.dextran_verify, log=print)
        dres["meta"] = res["meta"]
        dfig = os.path.join(out, "figures_dextran")
        os.makedirs(dfig, exist_ok=True)
        dnames = dextran_figures.make_all(dres, dfields, p, dfig, log=print)
        print("COMSOL-style field plots and field animation")
        dnames += comsol_style.make_all(dres, dfields, dfig, table=args.dextran_colours, log=print)
        with open(os.path.join(out, "results_dextran.json"), "w") as fh:
            fh.write(report.to_json(dres, indent=1))
        with open(os.path.join(out, "summary_dextran.txt"), "w", encoding="utf-8") as fh:
            fh.write(dextran_report.summary_text(dres))
        dextran_report.append_to_report(html, dres, dfig, dnames)
        print("   " + interactive.write(dres, DextranParams(), os.path.join(out, "dextran_interactive.html")) + " (interactive page with a live solver; open it in a browser)")
        print("   results_dextran.json, summary_dextran.txt, figures_dextran/, dextran section added to report.html\n")
        print(dextran_report.summary_text(dres))
        res["dextran"] = dres

    if args.openfoam:
        banner("Optional: 3D OpenFOAM pipeline")
        script = os.path.join(ROOT, "openfoam_3d", "run_all.sh")
        if shutil.which("bash") and (shutil.which("simpleFoam") or os.environ.get("FOAM_BASHRC")):
            subprocess.call(["bash", script])
        else:
            print("   OpenFOAM was not found on this computer. See docs/OPENFOAM_3D.md (Linux or WSL).")

    print(f"Done in {time.time() - t0:.1f} s. Report: {html}")
    if not args.no_browser:
        webbrowser.open(pathlib.Path(html).resolve().as_uri())
    return res, fields, xs


if __name__ == "__main__":
    results, fields, cross_sections = main()
