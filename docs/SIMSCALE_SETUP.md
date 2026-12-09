# Running the same simulation in SimScale

The 3D chip is set up in the SimScale project *Microfluidic 3-lane chip – laminar perfusion with porous gel*
(https://www.simscale.com/workbench/?pid=5060746448777555456). This page lists the settings so the setup can be
checked or rebuilt, and explains how SimScale results get into the report.

## Geometry

Upload `cad/step/OrganoPlate3L40_chip_v2b_flat_cellzone.step` (chip only) or
`OrganoPlate3L40_chip_v3b_flat_cellzone.step` (with wells and pins). Each file has two bodies:

| Body | Use |
|---|---|
| `FLOW` | all fluid: both perfusion lanes, gel lane, holes (and wells, pin bores in v3). The 0.2 × 0.1 mm floor and ceiling patches at the window centre are imprinted as separate faces for the shear average. |
| `GEL_ZONE` | the gel lane plus the gel above the phaseguides, extended 25–50 µm into the solid around it. Used only to define the porous cell zone. |

Why two bodies: SimScale's incompressible solver needs a single fluid region. The porous gel is a *cell zone* inside
it. Extending the zone body slightly into the solid keeps its surface away from the chip walls, so the only zone
surface inside the fluid is the gel/medium interface (coincident faces made the standard mesher fail).

SimScale rejects entity names containing `/`, `=` or `,`.

## Physics

| Setting | Value |
|---|---|
| Analysis type | Incompressible, steady state, laminar |
| Material (assigned to FLOW) | custom fluid: density 1007 kg/m³, kinematic viscosity 7.448 × 10⁻⁷ m²/s (μ = 0.75 mPa·s) |
| Porous medium | Darcy–Forchheimer on the GEL_ZONE cell zone: d = 1 × 10¹³ m⁻² in x, y, z (= 1/k), f = 0 |
| Top-lane inlet (top face of the hole at x = −4.5, y = +4.5 mm) | velocity inlet, volumetric flow rate 4.333 × 10⁻¹⁰ m³/s (26 µL/min) |
| Bottom-lane inlet (x = −4.5, y = −4.5 mm) | velocity inlet, 3.333 × 10⁻¹¹ m³/s (2 µL/min) |
| Outlets (x = +4.5, y = ±4.5 mm) | pressure outlet, 0 Pa |
| Gel inlet/outlet holes and all other faces | no-slip wall |
| v3 only: liquid surfaces in the wells | slip wall; inlets and outlets are the top faces of the pin bores |

## Mesh

Standard mesher, with a refinement region covering the channel layer (z = 0–0.23 mm) and the imprinted patches.
For the convergence study, run three meshes with channel cell sizes of about 40, 28 and 20 µm (the OpenFOAM
reference used the same sizes) and keep everything else fixed.

## Result controls

| Output | Definition |
|---|---|
| Flow through each inlet/outlet | surface data, volumetric flux on the four inlet/outlet faces; gel cross-flow = flow into top inlet − flow out of top outlet |
| Inlet pressures | area average of pressure on the two inlet faces |
| Transmural pressure | probe points at (0, +0.425, 0.11) mm and (0, −0.425, 0.11) mm; difference of the two |
| Floor / ceiling shear | area average of wall shear stress on the imprinted floor and ceiling patches |

## Putting SimScale numbers into the report

Copy `reference/simscale_results.template.json` to `reference/simscale_results.json`, fill in the extrapolated
values (or the finest mesh) and run `python run_demo.py` again. The SimScale column of the validation table is then
filled and the chip at the top of the report changes from *pending* to *results loaded*.
