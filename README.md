# OrganoPlate chip CFD and dextran transport

Finite-volume flow and tracer-transport model of one **MIMETAS OrganoPlate 3-lane 40** chip under an active pressure lid, validated against exact duct theory and a 3D OpenFOAM model. Built during my placement in the Salman lab (University of Oxford) to size the [pressure lid](https://github.com/melindaszegedi/organoplate-pressure-lid) and to model 3 kDa / 10 kDa dextran crossing an endothelial monolayer into a collagen gel.

**Live demo:** [interactive dextran solver](https://melindaszegedi.github.io/demos/dextran/), which runs in the browser with sliders for tracer size, monolayer permeability, pressure head and gel permeability.

![Flow field](output/figures/03_speed_streamlines.png)

Highlights
- Whole-chip plan-view solver plus a lane cross-section solver with a porous gel face; Darcy flow through the gel
- **Verification**: grid convergence index on three grids, exact rectangular-duct comparison, and a 3D OpenFOAM cross-check (floor shear 1.935 vs 1.931 dyn/cm²)
- Dextran continuum model **and** Brownian particle tracing, compared with each other
- COMSOL-style field plots and animations (made by this code, not by COMSOL), plus a self-contained interactive HTML report

> Research code. The monolayer permeability is an assumed input, not a fit: see `docs/METHODS_DEXTRAN.md` before using any number. OrganoPlate is a trademark of MIMETAS B.V.; this project is independent of MIMETAS. The 6 MB `reference/openfoam_3d_flowfield.json` (3D viewer data) is not included here, so the report's 3D viewer stays empty, and everything else runs as normal.

---

## Running the demo

One command runs the complete flow simulation of a MIMETAS OrganoPlate 3-lane 40 chip at the V2 pressure-lid
operating point (26 µL/min top lane, 2 µL/min bottom lane, gel as a porous medium), checks it, and opens an
interactive report with the results and the full documentation.

```
python run_demo.py
```

About 5–10 seconds on a laptop. The report opens in your browser and is also saved as `output/report.html`
(one self-contained file that works offline and can be emailed).

## Install (once)

The demo needs Python 3.8 or newer with NumPy, SciPy and Matplotlib.

**Windows with Anaconda:** open *Anaconda Prompt*, go to this folder and run

```
cd path\to\OrganoPlate3L_CFD_Demo
python run_demo.py
```

Anaconda already includes all three packages. You can also double-click `run_demo.bat`, which looks for Anaconda
in the usual places.

**Spyder:** open `run_demo.py` (File > Open) and press **F5** (Run). Progress prints in the console, the report opens in
your browser, and the results stay in the Variable Explorer as `results`, `fields` and `cross_sections`. To change
the gel permeability, flow rates or grid, edit `SPYDER_SETTINGS` near the top of `run_demo.py` and press F5 again.

**Any other Python:**

```
pip install -r requirements.txt
python run_demo.py
```

## What `run_demo.py` does

| Step | What runs | Time |
|---|---|---|
| 1 | Whole-chip flow in plan view on three grids (50, 25, 12.5 µm; up to 88 000 cells) and the grid convergence index | 1 s |
| 2 | Lane cross-section at the contact window on three grids (10, 5, 2.5 µm), compared with the exact duct solution | 1 s |
| 3 | Sensitivity sweeps: gel permeability 10⁻¹⁴ to 10⁻¹² m², outlet pressure offset ±40 Pa | 1 s |
| 4 | Pressure-lid network: capillaries, chip and outlet pins in series | – |
| 5 | Seven PNG figures for slides (`output/figures/`) | 2 s |
| 6 | Interactive report: animated flow field, validation table, convergence charts, 3D OpenFOAM viewer, documentation | 1 s |

Options:

```
python run_demo.py --fine              add a 6.25 µm whole-chip grid (about 350 000 cells, ~30 s)
python run_demo.py --k 3e-13           another gel permeability (m²)
python run_demo.py --q-top 20 --q-bot 4   other flow rates (µL/min)
python run_demo.py --no-browser        write output/ without opening the browser
python run_demo.py --openfoam          also run the optional 3D OpenFOAM study (Linux / WSL, see docs/OPENFOAM_3D.md)
```

## Results at the default operating point

| Quantity | This Python model | 3D OpenFOAM | Exact theory |
|---|---|---|---|
| Floor shear, window patch | 1.935 dyn/cm² | 1.931 | 1.935 |
| Gel cross-flow, top → bottom | 0.078 µL/min | 0.076 | – |
| Transmural pressure at the window | 12.1 Pa | 12.3 | – |
| Top inlet pressure | 26.8 Pa | 26.9 | – |

The pressure lid needs 95.3 mbar (top) and 7.3 mbar (bottom) supply pressure; the two outlet pins differ by about
40 Pa, which quadruples the gel cross-flow unless the outlet compartments are offset to compensate.

## Folder contents

```
run_demo.py               the one command: runs everything and opens the report
run_demo.bat              Windows double-click launcher (finds Anaconda)
requirements.txt          numpy, scipy, matplotlib
chipcfd/                  the simulation package
  params.py               every parameter (geometry, medium, gel, flow rates, lid) in one place
  geometry.py             chip layout from the MIMETAS drawing, rasterised onto aligned grids
  planform.py             whole-chip plan-view flow solver (finite volumes, sparse direct solve)
  cross_section.py        lane cross-section solver with the porous gel face
  duct_exact.py           exact rectangular-duct series solution (validation)
  gci.py                  Richardson extrapolation and grid convergence index (Celik et al. 2008)
  lid_network.py          capillary / chip / outlet-pin network of the pressure lid
  study.py                runs the whole study
  figures.py, report.py   PNG figures and the interactive HTML report
web/                      report template and the bundled three.js viewer (offline)
reference/                3D OpenFOAM results and flow field shipped with the demo
docs/
  METHODS.md              equations, numerics, verification, limitations, references
  SIMSCALE_SETUP.md       how the same simulation is set up in SimScale
  OPENFOAM_3D.md          how to rerun the 3D reference
cad/
  make_cad.py             regenerates all STEP files (needs CadQuery)
  step/                   chip CAD: v2 (flat / bulged meniscus), v3 with wells and pins, SimScale cell-zone form
openfoam_3d/              optional 3D pipeline: case generator, run scripts, metrics
output/                   created by run_demo.py: report.html, results.json, summary.txt, figures/
```

## Dextran transfer study (optional)

```
python run_demo.py --dextran                                             about 15 min
python run_demo.py --dextran --dextran-level quick --dextran-verify none about 1.5 min
```

Simulates the transfer of 3 kDa and 10 kDa fluorescent dextran from the endothelial lumen into and across the collagen
gel (continuum model and particle tracing, with verification), and adds a dextran section to the report. Off by
default, so the flow demo stays quick. In Spyder set `dextran=True` in `SPYDER_SETTINGS`. Inputs are in
`chipcfd/params.py` (`DextranParams`); every value is labelled PAPER, LITERATURE or ASSUMPTION. **The monolayer
permeability is an assumed input, not a fit**: read `docs/METHODS_DEXTRAN.md` (section 0) before using the numbers.

New files: `chipcfd/dextran.py` (species), `heads.py` (well levels), `transport.py` (continuum), `particles.py`
(particle tracing), `threed.py` (3D check), `verify_dextran.py`, `dextran_study.py`, `dextran_figures.py`,
`dextran_report.py`; outputs `results_dextran.json`, `summary_dextran.txt`, `figures_dextran/` (PNG and mp4).

The run also writes COMSOL-style field plots of the continuum solution (`chipcfd/comsol_style.py`): `c1`–`c6` PNGs
and the field animation `dextran_field.mp4` in `figures_dextran/`. They are plots of this code's finite-volume
solution, not COMSOL output. `--dextran-colours cividis` (or `viridis`, `thermal`) replaces the rainbow colour table
by a colour-blind-safe one. `docs/METHODS_DEXTRAN.md`, section 18, maps the model to COMSOL nodes.

It also writes `output/dextran_interactive.html`: an interactive page with a small live solver (sliders for the
tracer, the monolayer permeability, the pressure head and the gel permeability). Open it in any browser; it needs no
Python. It uses a coarser grid and one size class (section 18.4 of the methods), so quote numbers from the report.

## Changing the model

All inputs are in `chipcfd/params.py`. For example, to test a 400 µm wide perfusion lane, change `w_perf_mm` and
run `python run_demo.py` again. Grid sizes must divide the window length (2.2 mm), gel width (0.35 mm) and
phaseguide width (0.1 mm); 50, 25, 12.5 and 6.25 µm do.
