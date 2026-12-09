# Methods

This document describes what `run_demo.py` computes, how, and how far the numbers can be trusted.
The same content, with the numbers of the latest run filled in, is in the *Documentation* section of
`output/report.html`.

## 1. Problem

One chip of the MIMETAS OrganoPlate 3-lane 40 under the V2 pressure lid:

* **Geometry** (MIMETAS specification sheet and layout drawing). Perfusion lanes 300 × 220 µm, gel (ECM) lane
  350 × 220 µm, phaseguides 100 µm wide with a 55 µm ridge between the lanes, contact window 2.2 mm long, window
  width 300 + 100 + 350 + 100 + 300 = 1150 µm. Lane ends on a 3 × 3 grid of wells at 4.5 mm pitch; the lane ends are
  modelled as Ø0.8 mm circles (an assumption; the hole size is not in the specification and has little effect).
  Each perfusion lane runs diagonally from its inlet well to the window, along the gel, and diagonally to its outlet
  well; the bends are mitred and placed so the lane wall is straight exactly over the window. The centreline is
  12.765 mm long.
* **Medium**: Newtonian, ρ = 1007 kg/m³, μ = 0.75 mPa·s (culture medium at 37 °C).
* **Gel**: rigid porous medium obeying Darcy's law, permeability k = 1 × 10⁻¹³ m² (collagen-type gels lie between
  about 10⁻¹⁴ and 10⁻¹² m²; measure yours if the gel flow matters).
* **Operating point**: 26 µL/min into the top lane and 2 µL/min into the bottom lane (set by the lid capillaries),
  both outlets at the same pressure (0 Pa gauge). The gel inlets are closed. No-slip walls.
* **Flow regime**: Reynolds number about 2 in the top lane (mean speed 6.6 mm/s, hydraulic diameter 254 µm), so the
  flow is steady, laminar and inertia is negligible.

## 2. Model 1 – whole chip in plan view (`chipcfd/planform.py`)

The chip is 0.22 mm deep and about 10 mm across, so the flow is resolved in the plane and integrated over the depth.
With q the volume flux per unit width (m²/s):

    q = −(T / μ) ∇p,        ∇·q = s

T is the local transmissivity (m³):

| Region | T | Reason |
|---|---|---|
| Perfusion lane | h³ φ / 12 | fully developed duct flow; φ = 0.5503 is the exact shape factor of a 300 × 220 µm duct, so the side walls are included |
| Gel lane | k h | Darcy flow through the full 220 µm |
| Phaseguide strip | k (h − 55 µm) | gel above the ridge |

Discretisation: cell-centred finite volumes on a Cartesian grid whose faces fall exactly on the gel and phaseguide
edges and the window ends, so the 350 µm gel and 100 µm strips are exact on every grid. Each cell takes the
area-weighted transmissivity of the materials it contains (3 × 3 sub-sampling of the CAD outline), so diagonal walls
and the round lane ends converge with refinement. Face transmissivities are harmonic means, which is exact for layers
in series (lane → phaseguide strip → gel). The inflow is distributed over the inlet circle; the outlet circle is held
at the outlet pressure. The sparse linear system is solved directly (SciPy `spsolve`). Mass is conserved to machine
precision.

Outputs: gel cross-flow (flow entering the top lane minus flow leaving it), pressures at the inlets and on the lane
centrelines at the window centre (their difference is the transmural pressure across the gel), mean gel speed, and
the flow in the top lane at the window (input to Model 2).

Grids: 50, 25 and 12.5 µm (6 000, 23 000 and 88 000 fluid cells), plus 6.25 µm with `--fine`.

## 3. Model 2 – lane cross-section (`chipcfd/cross_section.py`)

Fully developed flow along the top lane at the window centre:

    μ (∂²u/∂y² + ∂²u/∂z²) = dp/dx

on the 300 × 220 µm section. Floor, ceiling and outer wall are no-slip. The wall facing the gel is no-slip on the
55 µm phaseguide ridge and a porous interface above it, modelled with the Beavers–Joseph–Saffman slip condition
u = √k ∂u/∂n (√k = 0.32 µm, so the slip velocity is about 0.1 % of the centreline speed). Vertex-centred
second-order finite differences, grids 10, 5 and 2.5 µm, sparse direct solve. The pressure gradient is scaled so the
lane carries the flow found by Model 1 (25.96 µL/min: 0.04 µL/min leaves through the gel before the window centre).

Wall shear uses a second-order one-sided difference, τ = μ (4u₁ − u₂) / (2Δ), and is averaged over the central
100 µm of the floor (the patch where cells are imaged). Result: 1.935 dyn/cm². The parallel-plate formula
6μQ/(wh²) gives 1.34 dyn/cm², about 30 % low, because it ignores the side walls.

## 4. Model 3 – pressure-lid network (`chipcfd/lid_network.py`)

Each lane is a series circuit: inlet capillary → chip → outlet pin. Round-bore Poiseuille resistance
R = 8 μ L / (π r⁴):

| Element | Bore | Length | R (Pa·s/m³) | Δp at 26 µL/min |
|---|---|---|---|---|
| Inlet capillary | 65 µm | 12.75 mm | 2.18 × 10¹³ | 9458 Pa |
| Chip (Model 1) | – | – | 6.2 × 10¹⁰ | 26.8 Pa |
| Outlet pin | 250 µm | 12.75 mm | 9.97 × 10¹⁰ | 43.2 Pa |

The capillary takes 99.3 % of the supply pressure, so it fixes the flow; a 1 Pa supply error changes the top-lane
flow by 0.01 %. The outlet pins, however, carry 26 µL/min on top but 2 µL/min below, so the top outlet well sits
about 40 Pa above the bottom one. Model 1 is linear, so the effect follows from one extra solve with an outlet
offset: 6.4 nL/min of gel cross-flow per pascal. Uncompensated, the pin bias raises the gel cross-flow from 0.078 to
0.33 µL/min and the transmural pressure from 12 to 52 Pa. Setting the top outlet compartment 40 Pa below the bottom
one cancels it; 12 Pa below stops net gel flow altogether.

## 5. Verification and validation

**Grid convergence.** Every reported number is computed on three grids with refinement ratio 2 and extrapolated to
zero grid spacing (Richardson extrapolation); the uncertainty is the fine-grid convergence index with safety factor
1.25 (Celik et al. 2008). Observed orders: about 1 for the plan view (partly filled cells at diagonal and curved
walls are first-order) and about 2 for the cross-section, as expected for the schemes. GCI: 2.3 % (plan view),
0.02 % (shear).

**Exact theory.** The cross-section reproduces the series solution for a rectangular duct (White, *Viscous Fluid
Flow*, eq. 3-48) to 0.02 % in shear and 0.15 % in pressure gradient (the small difference is the slip at the gel
face, which the all-solid exact solution does not have).

**Independent 3D simulation.** The same CAD solved in 3D with OpenFOAM v1912 (simpleFoam, SIMPLEC, snappyHexMesh
with the gel as a cell zone, Darcy porosity source; 64 000, 168 000 and 437 000 cells, extrapolated) gives cross-flow
0.0761 µL/min, transmural pressure 12.31 Pa, top inlet pressure 26.90 Pa and floor shear 1.931 dyn/cm². The
Python models agree to 3.1 %, 1.4 %, 0.3 % and 0.2 %.

## 6. What the Python model leaves out

* **Meniscus shape.** The gel surface is taken as flat (vertical) at the phaseguide edge. A fully bulged,
  semicircular meniscus (which reproduces the 0.57 mm² interface area of the specification) narrows the lane by
  about 16 % beside the window; the 3D model shows floor shear 2.4–3.0 dyn/cm² instead of 1.9 in that case.
* **Wells and pins.** The 3D v3 model includes the medium wells and the first millimetre of each pin; the outlet pin
  bore alone raises the transmural pressure by about 3 Pa. The full 12.75 mm pins are in Model 3.
* **Entrance and bend effects** in the lanes (small at Re ≈ 2), gravity and hydrostatic differences between wells,
  evaporation, gel compaction or swelling, and cells on the gel.

## 7. References

* Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H., Raad, P. E. (2008). Procedure for estimation
  and reporting of uncertainty due to discretization in CFD applications. *J. Fluids Eng.* 130, 078001.
* White, F. M. *Viscous Fluid Flow*, McGraw-Hill (rectangular duct, eq. 3-48).
* Shah, R. K., London, A. L. (1978). *Laminar Flow Forced Convection in Ducts*. Academic Press.
* Beavers, G. S., Joseph, D. D. (1967). Boundary conditions at a naturally permeable wall. *J. Fluid Mech.* 30, 197–207.
* MIMETAS. OrganoPlate 3-lane 40 specification sheet and layout drawing.
