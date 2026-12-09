# Optional: the 3D OpenFOAM reference

The demo ships the results of a 3D OpenFOAM study (`reference/openfoam_3d_results.json`) and the v3 flow field shown
in the report's 3D viewer (`reference/openfoam_3d_flowfield.json`). You do not need OpenFOAM to run the demo. This page
explains how to rerun the 3D study yourself.

## Requirements

* Linux, or Windows with WSL (Ubuntu): `sudo apt install openfoam` installs OpenFOAM v1912 from the Ubuntu
  repositories; any openfoam.com release from v1912 on should work.
* Python 3 with numpy, scipy and CadQuery (`conda install -c conda-forge cadquery`, or `pip install cadquery`).
* If OpenFOAM is installed elsewhere, set `FOAM_BASHRC` to its `etc/bashrc`.

## Run

```
cd openfoam_3d
./run_all.sh               # flat meniscus on 3 meshes + grid convergence index   (about 8 min on 2 cores)
./run_all.sh semi v3       # also the bulged meniscus (3 meshes) and the wells-and-pins model (~2 h more)
NP=8 ./run_all.sh          # use 8 cores
```

or from the demo folder, `python run_demo.py --openfoam`.

Each case is written to `openfoam_3d/cases/<name>`; the metrics go to `cases/results_flat.json` (and `_semi`, `_v3`)
and are printed with the shipped reference for comparison. Open a case in ParaView through its `case.foam` file.

## What the scripts do

| File | Role |
|---|---|
| `make_case_v2.py <dir> <base_um> [flat\|semi]` | builds the CAD with `cad/make_geometry.py`, writes STL surfaces (fluid with named inlet/outlet regions, gel zone) and all dictionaries |
| `make_case_v3.py <dir> <base_um>` | same with the four wells, the 65 µm capillary bores (5 µm cells inside) and the 250 µm outlet bores |
| `run_case.sh` | blockMesh → surfaceFeatureExtract → snappyHexMesh (parallel) → checkMesh → simpleFoam (parallel) |
| `foamread.py` | reads the ASCII case; computes face and cell geometry and wall shear from the mesh (no post-processing utilities needed) |
| `metrics.py` | flow rates, inlet pressures, probes, patch-averaged wall shear, channel cell size, GCI |

Numerics: simpleFoam with SIMPLEC (`consistent yes`), second-order bounded linear-upwind convection, limited corrected
Laplacian, residual targets 10⁻⁶ (p) and 10⁻⁷ (U). The gel is a snapped cell zone with an `explicitPorositySource`
of type DarcyForchheimer, d = 1/k, f = 0. Base cell sizes 160, 113 and 80 µm give 40, 28 and 20 µm cells in the
channels (refinement level 2).

## Reference values (flat meniscus)

| Mesh | Cells | Channel cell | Cross-flow (µL/min) | Transmural (Pa) | Top inlet (Pa) | Floor shear (dyn/cm²) |
|---|---|---|---|---|---|---|
| f160 | 63 724 | 39.6 µm | 0.0719 | 11.39 | 24.86 | 1.672 |
| f113 | 167 696 | 28.6 µm | 0.0742 | 11.77 | 25.72 | 1.772 |
| f80 | 436 624 | 20.1 µm | 0.0753 | 12.01 | 26.24 | 1.836 |
| extrapolated | | 0 | 0.0761 ± 1.4 % | 12.31 ± 3.1 % | 26.90 ± 3.2 % | 1.931 ± 6.4 % |

These scripts were rerun from scratch for this package and reproduce the table: extrapolated cross-flow 0.0761 µL/min,
transmural pressure 12.31 Pa, top inlet pressure 26.90 Pa, with identical cell counts. The floor shear comes out at
1.924 dyn/cm² (± 6.0 %) instead of 1.931, because `foamread.py` evaluates the wall gradient slightly differently from
the original post-processing; both agree with exact theory (1.935) within their uncertainty.
