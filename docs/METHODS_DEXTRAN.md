# Methods: 3 kDa and 10 kDa dextran transfer in the OrganoPlate 3-lane 40 chip

This document describes what `python run_demo.py --dextran` computes, with every equation, boundary condition,
material property and solver setting, so that the methods can be written for a paper and the results reproduced.

## 0. Status: read this first

* **The methods section of the paper, the measured dextran data and the product sheets were not available.** Every
  assay condition that could not be sourced is a stated default, labelled ASSUMPTION, and can be changed in
  `chipcfd/params.py` (`DextranParams`) without touching the solvers.
* **Nothing is fitted.** The monolayer permeability P_e is an assumed input (10⁻⁶ cm/s for the 10 kDa mode). All
  monolayer results are predictions for that value. Section 9 gives the curve that converts a measured Papp into P_e.
* Status labels: **PAPER** (from the paper or confirmed by the authors), **LITERATURE** (cited source), **MEASURED**,
  **ASSUMPTION** (default to be replaced), **MISSING** (needed from the authors).
* Three points of the task brief were corrected against the sources (section 12).

## 1. Conditions

| Item | Value used | Source | Status |
|---|---|---|---|
| Plate | OrganoPlate 3-lane 40 (4004-400-B) | pressure-lid drawings are for this plate; not confirmed for the paper | ASSUMPTION |
| Lanes | perfusion 300 × 220 µm, gel 350 × 220 µm, phaseguide 100 × 55 µm, window 2.2 mm | MIMETAS specification sheet 3-lane 40 (2023) | LITERATURE |
| Lumen | one perfusion lane; monolayer on the gel face | authors: "monolayer" | PAPER (which lane, cell type: MISSING) |
| Collagen I in the gel | 7.38 mg/mL | authors | PAPER |
| Collagen source, neutralisation, gelation | – | – | MISSING (affects k and D_gel) |
| Medium, serum, buffer | viscosity 0.75 mPa·s (1.085 × water at 37 °C) | existing flow model | ASSUMPTION |
| Temperature (incubation and imaging) | 37 °C | – | ASSUMPTION |
| pH during imaging | 7.4 in lumen and gel | – | ASSUMPTION |
| Dextrans | "3 kDa" and "10 kDa"; fluorescein label assumed (pH-sensitive, worst case) | catalogue numbers, labels, charge, CoA | MISSING |
| Dextran concentration | 0.1 mg/mL | value of Wevers et al. 2018 (20 kDa FITC-dextran) | ASSUMPTION |
| Well volumes | lumen inlet 40 µL, outlet 30 µL; opposite lane 20 µL per well | Wevers et al. 2018 | ASSUMPTION |
| Well cross-section | 3.6 mm square (12.96 mm²) | value in `cad/make_geometry.py`; MIMETAS well dimensions not published in the sheet | ASSUMPTION |
| Rocker during the assay | none (static, plate on the microscope) | – | ASSUMPTION |
| Duration, imaging interval | 30 min, every 1 min | – | ASSUMPTION |
| Imaging | widefield (depth-integrated signal) | – | ASSUMPTION |
| ROIs | lumen: central 200 µm of the lane; gel: the 350 µm gel lane; opposite lane: central 200 µm | – | ASSUMPTION |
| Papp formula | Papp = d(F_gel/F_lumen)/dt · V_gel / A, linear fit over 0–30 min | form of Wevers et al. 2018 applied to the fluorescence ratio | ASSUMPTION |
| A, V in Papp | A = 0.363 mm² (2.2 mm × 0.165 mm, flat gel face), V = 0.169 µL (gel lane in the window) | geometry | ASSUMPTION (MIMETAS sheet gives 0.57 mm²: reported as an alternative) |
| Measured Papp, exclusion criterion | – | – | MISSING |

## 2. Geometry and dimensionality

The transport model is the **cross-section of the chip at the contact window** (y across the lanes, z over the
depth): lumen lane 300 µm | gel over the phaseguide ridge 100 µm | gel lane 350 µm | gel over the ridge 100 µm |
opposite lane 300 µm, height 220 µm; the two ridges (100 × 55 µm) are solid. Two meniscus shapes:

* **flat**: the gel face is vertical at the phaseguide edge; interface 165 µm high, 0.363 mm² over the window;
* **bulged**: the gel bulges into both lanes as a semicircle of radius 82.5 µm; arc length 259 µm, 0.570 mm² over the
  window, which reproduces the 0.57 mm² of the MIMETAS sheet.

Why a depth-resolved cross-section and not the depth-averaged plan view: vertical diffusion over 220 µm takes
h²/D₀ = 2.4 min (3 kDa) and 5.6 min (10 kDa), comparable to the assay, and the interface covers only the
upper 165 µm of the depth. Why 2D: the window (2.2 mm) is long compared with the diffusion length across the gel.
The neglected effect is spreading along the gel lane beyond the window ends; it is quantified by the 3D check in
section 8.

The plan-view flow model of the existing package (`chipcfd/planform.py`) supplies the transmural pressure from the
well levels (section 4.1).

## 3. Mesh

| Model | Generator | Cells | Size | Notes |
|---|---|---|---|---|
| Cross-section, production | `transport.build_grid` (structured, in-house) | 460 × 88 = 40 480, of which 38 720 fluid or gel | 2.5 µm squares | faces coincide with every interface (lane/gel, ridge top and sides, gel/lane) |
| Cross-section, grid study | same | 9 680 / 38 720 / 154 880 | 5 / 2.5 / 1.25 µm | refinement ratio 2 |
| Particles (flow interpolation only) | same | 9 680 | 5 µm | particles themselves are mesh-free |
| 3D check | `threed.run` (structured) | 79 200 | 50 × 10 × 11 µm (x, y, z) | half domain, x ≤ 3.3 mm |
| Plan view (heads) | `geometry.rasterise` (existing) | about 23 000 | 25 µm | unchanged from the flow model |

All cells are rectangles (cuboids in 3D): non-orthogonality 0°, skewness 0, aspect ratio 1 (cross-section) and up
to 5 (3D check). There are no refinement zones; the grid is uniform. The curved meniscus is represented as a
staircase; the membrane area of each staircase face is corrected (section 4.3).

OpenFOAM was **not** used for the transport: `scalarTransportFoam` in v1912 has one constant diffusivity and no
membrane condition, and a custom solver could not be compiled and validated in this pass. The 3D check is a Python
finite-volume solver instead. The existing OpenFOAM flow cases are unchanged. See section 12.

## 4. Governing equations

### 4.1 Flow

* Reynolds number: 0.61 in the lumen during the 42 s in which the two lumen wells level
  (peak 7.1 µL/min), about 10⁻⁶ in the gel (pore scale √k). Steady Stokes flow is adequate (creeping flow).
* Gel: Darcy's law (Darcy 1856), u = −(k/μ)∇p, ∇·u = 0, the high-resistance limit of the Brinkman equation
  (Brinkman 1949); u is the superficial velocity, the interstitial velocity is u/ε. The Brinkman boundary layer at
  the gel face is √k ≈ 0.3 µm thick, far below the 2.5 µm cells, so it is not resolved in the transport model. The
  existing lane cross-section model keeps the Beavers–Joseph–Saffman slip condition (Beavers & Joseph 1967; Saffman
  1971) for the wall shear.
* Lanes: uniform pressure in the cross-section (lane resistance is 294 times lower than the gel's).
  Solid walls: no-slip and impermeable. The gel face passes normal flow.
* Hydrostatics (new; gravity was missing before): each well is at p = ρ g V / A_well. `chipcfd/heads.py` computes the
  4-port conductance matrix of the chip from four unit solutions of the linear plan-view model and integrates
  dV/dt = −Q exactly (matrix exponential). Result for the default volumes: the lumen wells level with a time
  constant of 42 s; the transmural pressure is 11.3 Pa at dosing and 9.8 Pa after 30 min
  (time constant 3.4 h without cells). The transport runs use the time average, 10.6 Pa, as a constant
  (the variation over the assay is ±7 %; the head is also swept, section 10).
* A rocker tilt can be added as a pressure offset per port (`heads.well_levels(..., tilt_Pa=...)`); it was not run
  because the assay is assumed static.
* Monolayer (Kedem & Katchalsky 1958): J_v = L_p (Δp_m − σ ΔΠ) on the membrane faces, in series with the gel.
  The osmotic pressure is van 't Hoff's, Π = (c/M_n) R T with the number-average molecular weight:
  125 Pa (3 kDa, M_n = 2058) and 27 Pa (10 kDa, M_n = 9702) at 0.1 mg/mL and 37 °C. It is
  applied at its upper bound (full dosing concentration across the membrane for the whole assay), i.e. the driving
  pressure is Δp − σΠ = 4.3 Pa (3 kDa) and 9.3 Pa (10 kDa) for σ = 0.05.
* Outflow: the fluid that crosses the gel leaves the opposite lane along its axis. In the cross-section this is a
  uniform volumetric sink with a potential in-plane velocity field (ASSUMPTION; it only affects how the tracer is
  distributed inside the opposite lane).

### 4.2 Gel properties at 7.38 mg/mL

* Solid fraction φ = c · v̄ = 7.38 mg/mL × 0.73 mL/g = 0.0054; porosity ε = 1 − φ = 0.9946.
* Permeability k = 1 × 10⁻¹³ m² (ASSUMPTION), range 3 × 10⁻¹⁴ to 1 × 10⁻¹² m². Basis: Avendano et al. (2020)
  measured 4.72 × 10⁻¹³ m² at 3 mg/mL and 1.22 × 10⁻¹³ m² at 6 mg/mL (rat-tail collagen I, pH 7.4, microfluidic);
  a power law through the two points gives 0.8 × 10⁻¹³ m² at 7.38 mg/mL (extrapolation). Moreno-Arotzena et al.
  (2015) report 1.0 × 10⁻¹² m² at 2 mg/mL. The fibre model of Jackson & James (1986),
  k = a² (3/(20φ)) (−ln φ − 0.931), gives 1.2e-12 m² for a = 100 nm (fibre radius of Avendano et al.), the upper
  end of the range. The values of Ramanujan et al. (2002) could not be extracted (full text not accessible).
* Hindered diffusion: D_gel = H · D₀ with the fibre-matrix model of Ogston et al. (1973),
  H = exp(−√φ (1 + R_h/r_f)) = 0.93 for both dextrans (LITERATURE model, ASSUMPTION for this gel). Consistent with
  0.96 at 2.1 mg/mL (Kihara et al. 2013). Swept from 0.6 to 1.0.
* Partition coefficient Φ = 1 (ASSUMPTION, inert solute); swept 0.8–1.2.

### 4.3 Solute transport

For each size class (ψ = concentration that free medium would have in equilibrium with the point; pore
concentration Φψ in the gel):

    S ∂ψ/∂t = ∇·(ε D Φ ∇ψ) − ∇·(u c_carried) − s ψ,   S = εΦ and D = D_gel in the gel, S = 1 and D = D₀ in medium

Membrane faces (Kedem & Katchalsky 1958): J_s = P_e (ψ_lumen − ψ_gel) + (1 − σ) J_v (ψ_lumen + ψ_gel)/2
(arithmetic mean concentration). Walls: zero flux. s is the sink of section 4.1 (opposite lane only).

* Free diffusivity: Stokes–Einstein (Einstein 1905), D₀ = k_B T / (6π μ_w R_h), with the viscosity of **water** at
  the assay temperature (IAPWS R12-08, Huber et al. 2009: 0.8900 mPa·s at 25 °C, 0.6913 mPa·s at 37 °C, reproduced by
  `dextran.mu_water`). The serum-raised bulk viscosity is used for the flow only.
* Hydrodynamic radius: power law through the two Stokes radii of the Sigma-Aldrich FITC-dextran information (14 Å at
  4 kDa, 23 Å at 10 kDa): R_h = 14 Å (M/4000)^0.542 (LITERATURE; extrapolation below 4 kDa is an ASSUMPTION).
* Lumen: either **flushed** (held at the donor concentration; used for the main cases) or **static** (resolved, closed
  cross-section; used as a sensitivity case and for the particle comparison). Justification of the flushed lumen:
  without cells the transmural leak itself draws fresh medium along the lumen at 8 µm/s (axial Péclet number
  62); with the monolayer the lumen loses only 4.3 % (10 kDa) of its content in 30 min, so the choice
  changes Papp by about 1 %. Depletion of the dosing wells (70 µL against 0.17 µL of gel in the window) is below
  0.3 % and is neglected.
* Initial condition: ψ = 1 in the lumen, 0 elsewhere.

## 5. The five assay factors

1. **Molecular weight and polydispersity.** Each dextran is seven equal-mass classes of a log-normal mass
   distribution. 3 kDa: 10th–90th mass percentiles 1 500–3 000 Da (Molecular Probes handbook: "predominantly
   1 500–3 000"; the percentile reading is an ASSUMPTION), mode 2121 Da. 10 kDa: same relative width around
   10 000 Da (ASSUMPTION). Each class has its own R_h, D₀, D_gel and P_e. Signal weight: proportional to mass (dyes
   per chain proportional to chain length); "one dye per chain" is a sensitivity case.
2. **pH.** Fluorescein: dianion fraction 1/(1 + 10^(6.43 − pH)), quantum yields 0.93 (dianion) and 0.37 (monoanion)
   (Sjöback et al. 1995). A uniform pH shift cancels in the gel/lumen ratio; a **difference** between lumen and gel
   does not (section 10). pH-insensitive labels are unaffected.
3. **Temperature.** μ_w(T) acts on D₀ and on the flow. P_e is scaled with D₀ (ASSUMPTION: paracellular diffusion).
4. **Tracer purity.** Free fluorescein (389 g/mol, D = 4.25 × 10⁻¹⁰ m²/s at 25 °C, Culbertson et al. 2002, scaled to
   the assay temperature) is a separate species. `w_free` is the share of the **fluorescence** it carries. Per unit
   mass, free dye is about 42 times brighter than a conjugate with 0.01 mol dye per mol glucose, so 1 % by mass
   can be about 30 % of the signal.
5. **Barrier integrity.** P_e carries the barrier; L_p and σ carry the convective part. Without a measured
   chip-to-chip spread no distribution could be propagated; section 9 shows Papp over four decades of P_e and the
   cell-free limit instead.

## 6. Boundary and interface conditions

| Boundary | Flow | Solute |
|---|---|---|
| Glass walls, ridge surfaces | no-slip, impermeable | zero flux (particles: specular reflection) |
| Lumen | uniform pressure = transmural pressure from the well levels | flushed: ψ = 1; static: resolved, zero-flux walls |
| Lumen/gel face with monolayer | J_v = L_p (Δp_m − σΠ) | Kedem–Katchalsky flux, P_e per size class |
| Lumen/gel face without cells | continuity of pressure and normal flux | continuity of ψ and of the flux (D jump) |
| Gel/opposite-lane face | continuity | continuity (no cells on this side by default) |
| Opposite lane | uniform pressure 0; uniform sink for the cross-flow | sink removes solute at the local concentration |
| Initial condition | – | ψ = 1 in the lumen, 0 elsewhere |

## 7. Numerical methods

**Continuum (`chipcfd/transport.py`).** Cell-centred finite volumes; harmonic face conductances (exact for layers in
series), membrane resistance added in series on membrane faces; central differencing for convection (cell Péclet
number at most 0.16); BDF2 in time, started with one backward-Euler step, Δt = 5 s; sparse LU (SciPy `splu`),
factorised once per species. Curved meniscus: the permeability of each staircase face is multiplied by
1/(|n_y| + |n_z|) (n = circle normal) and normalised so that the total membrane length is the arc length.

**Flow in the cross-section (`transport.darcy_unit_flow`).** Same grid; Darcy conductances, membrane conductance L_p
in series; direct solve; the solution for 1 Pa is scaled (linear problem).

**Particles (`chipcfd/particles.py`).** Itô equation dX = (u/ε) dt + √(2D) dW with Gaussian steps (Euler–Maruyama),
Δt = 0.2 s. D is piecewise constant, so ∇D vanishes inside each region; the jump is treated at the interface:

* interface without cells: skew-diffusion rule. A path that touches the interface in a step (its end point lies
  across, or the Brownian bridge touched it, probability exp(−s₀s₁/(DΔt))) ends on side j with probability
  a_j/(a_i + a_j), a = εΦ√D, at the mirrored distance rescaled by √(D_j/D_i). This is the exact transition law for
  piecewise-constant D in one dimension and belongs to the reflection schemes reviewed by Schmidt et al. (2020); it
  solves the local mass-conservation problem of naive random walks (LaBolle et al. 1996, 2000);
* membrane: transit probability p_i = P_e √(πΔt/D_i)/S_i, otherwise specular reflection. For Gaussian steps this
  yields the flux P_e (ψ_i − ψ_j) and balances across a D jump. It is the Gaussian-step form of the model of
  Fieremans et al. (2010) and Lee et al. (2020) as extended by Alemany et al. (arXiv:2201.09609); those papers print
  the formula for fixed-length steps (p = 2κδx/(D + 2κδx) in the brief). **The prefactor used here was derived for
  Gaussian steps and validated by test; the three papers could not be opened to compare.** p = 6.6e-04 in the
  production case, far below the 0.01 limit;
* walls reflect; with flow, particles drift with the finite-volume face fluxes interpolated linearly in each cell
  (Pollock 1988), are injected at the lumen face in proportion to flux × concentration, and are removed in the
  opposite lane at the sink rate; a flushed lumen is re-seeded uniformly each step.
* Seeds are fixed (`numpy.random.default_rng(seed)`); confidence intervals come from independent seeds (Student t).

**3D check (`chipcfd/threed.py`).** Explicit finite volumes, Δt at 0.8 of the stability limit, same conductance
rules. Run on the same grid with and without the x direction; the ratio isolates the end effect.

**Software.** Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2. No OpenFOAM in this study.

## 8. Verification

All 18 of 18 analytical checks pass (`python -m chipcfd.verify_dextran full`).

| Check | Value | Reference | Error | Note |
|---|---|---|---|---|
| water viscosity 25 C (mPa s) | 0.89 | 0.89 | 3.6e-06 | IAPWS R12-08 |
| water viscosity 37 C (mPa s) | 0.6913 | 0.6913 | 4.9e-06 | IAPWS R12-08 |
| semi-infinite slab, max profile error vs erfc (d=5.0 um) | 1.8638e-05 | 0 | 1.9e-05 | absolute error, concentration units |
| semi-infinite slab, max profile error vs erfc (d=2.5 um) | 7.0788e-06 | 0 | 7.1e-06 | absolute error, concentration units |
| finite slab uptake at 30 min vs Fourier series | 0.00057368 | 0.00057368 | 1.8e-06 |  |
| steady flux, membrane + two layers vs 1/P = 1/kappa + L1/D1 + L2/D2 | 4.5075e-08 | 4.5075e-08 | 8.7e-14 |  |
| mass conservation, closed cross-section (relative drift) | 1 | 1 | 3.1e-13 |  |
| mass conservation with flow: content + outflow vs input | 1 | 1 | 1.5e-14 |  |
| volume conservation of the Darcy solution: outflow / inflow | 1 | 1 | 5.0e-13 |  |
| curved meniscus: membrane-limited flux / kappa = arc length (d=5.0 um), um | 259.18 | 259.18 | 3.7e-06 | normalised staircase factor; 4 r = 330 um without it |
| curved meniscus: membrane-limited flux / kappa = arc length (d=2.5 um), um | 259.18 | 259.18 | 3.6e-06 | normalised staircase factor; 4 r = 330 um without it |
| curved meniscus: membrane-limited flux / kappa = arc length (d=1.25 um), um | 259.18 | 259.18 | 3.5e-06 | normalised staircase factor; 4 r = 330 um without it |
| uniform stays uniform, lumen (depth-averaged concentration) | 0.999 | 1 | 1.0e-03 | D_gel/D0 = 0.5, eps = 0.9, Phi = 0.8; statistical s.d. 0.0032 |
| uniform stays uniform, gel_over_ridge (depth-averaged concentration) | 0.54748 | 0.54 | 1.4e-02 | D_gel/D0 = 0.5, eps = 0.9, Phi = 0.8; statistical s.d. 0.0053 |
| uniform stays uniform, gel_lane (depth-averaged concentration) | 0.71845 | 0.72 | 2.2e-03 | D_gel/D0 = 0.5, eps = 0.9, Phi = 0.8; statistical s.d. 0.0035 |
| uniform stays uniform, far_lane (depth-averaged concentration) | 0.99331 | 1 | 6.7e-03 | D_gel/D0 = 0.5, eps = 0.9, Phi = 0.8; statistical s.d. 0.0032 |
| particles: steady flux through gel + medium layers, no membrane, vs exact series (m/s) | 3.4077e-07 | 3.4615e-07 | 1.6e-02 | statistical s.d. 0.43 % (54524 particles absorbed) |
| particles: steady flux through gel + medium layers, membrane, vs exact series (m/s) | 1.5907e-07 | 1.6071e-07 | 1.0e-02 | transit probabilities 0.0043 / 0.0068; statistical s.d. 0.67 % (22270 particles absorbed) |

In the uniformity test the largest deviation (gel over the ridges) is within three statistical standard deviations.

**Regression.** `python run_demo.py` reproduces the reference results of the flow model unchanged: floor shear 1.9354 dyn/cm², gel cross-flow 0.0784 µL/min ± 2.26 %, transmural pressure 12.130 Pa.

**Mass conservation.** Closed cross-section: relative drift of the total below 10⁻¹². With flow: content + outflow equals the input to 10⁻¹³ (the input is integrated with the same BDF2 recursion, so this checks the assembled operator; time accuracy is checked separately below).

**Grid convergence** (5, 2.5, 1.25 µm; Richardson extrapolation and GCI with safety factor 1.25, Celik et al. 2008; 10 kDa mode):

| Case | Quantity | 5 µm | 2.5 µm | 1.25 µm | Extrapolated | Observed order | GCI (fine grid) |
|---|---|---|---|---|---|---|---|
| monolayer | gel_roi_30min | 0.0201934 | 0.0201937 | 0.020194 | 0.0201947 | 0.50 | 0.004 % |
| monolayer | papp | 5.33134e-09 | 5.33117e-09 | 5.33115e-09 | 5.33115e-09 | 3.06 | 0.000 % |
| monolayer | gel_roi_5min | 0.00355282 | 0.00355397 | 0.00355445 | 0.0035548 | 1.25 | 0.012 % |
| acellular | gel_roi_30min | 0.691163 | 0.692812 | 0.693627 | 0.694422 | 1.02 | 0.143 % |
| acellular | papp | 1.50759e-07 | 1.50788e-07 | 1.50802e-07 | 1.50813e-07 | 1.12 | 0.010 % |
| acellular | gel_roi_5min | 0.307564 | 0.309655 | 0.310692 | 0.311709 | 1.01 | 0.409 % |
| acellular_flow | gel_roi_30min | 0.994613 | 0.994613 | 0.994613 | 0.994613 | 0.58 | 0.000 % |
| acellular_flow | papp | 1.07347e-07 | 1.07055e-07 | 1.06914e-07 | 1.06783e-07 | 1.05 | 0.153 % |
| acellular_flow | gel_roi_5min | 0.952114 | 0.952517 | 0.952707 | 0.952877 | 1.08 | 0.022 % |

The cell-free cases are first-order (the flushed-lumen value is imposed at the cell centre, half a cell from the face); the production grid (2.5 µm) is within 0.3 % of the extrapolated value in every case.

**Time step** (10, 5, 2.5 s; gel ROI at 5 min): monolayer: 0.003553 / 0.003554 / 0.003554; acellular: 0.309607 / 0.309655 / 0.309667. Δt = 5 s changes the result by less than 0.01 %.

**Particles against the continuum model** (10 kDa mode, 5, 15 and 30 min; mean of independent seeds ± 95 % CI):

| Case | Quantity | Continuum | Particles | 95 % CI | Seeds × N | Inside CI |
|---|---|---|---|---|---|---|
| monolayer, 5 min | solute beyond the membrane (m2) | 4.8527e-10 | 4.846e-10 | ± 1.5e-11 | 8 × 50000 | yes |
| monolayer, 15 min | solute beyond the membrane (m2) | 1.4346e-09 | 1.4517e-09 | ± 3.1e-11 | 8 × 50000 | yes |
| monolayer, 30 min | solute beyond the membrane (m2) | 2.8192e-09 | 2.8548e-09 | ± 6.5e-11 | 8 × 50000 | yes |
| acellular, 5 min | gel ROI mean | 0.17019 | 0.17014 | ± 0.00087 | 8 × 50000 | yes |
| acellular, 15 min | gel ROI mean | 0.25926 | 0.26072 | ± 0.00097 | 8 × 50000 | no |
| acellular, 30 min | gel ROI mean | 0.27137 | 0.27209 | ± 0.0018 | 8 × 50000 | yes |
| acellular_flow, 5 min | gel ROI mean | 0.95245 | 0.95978 | ± 0.0051 | 4 × 25000 | no |
| acellular_flow, 15 min | gel ROI mean | 0.99457 | 0.99765 | ± 0.0094 | 4 × 25000 | yes |
| acellular_flow, 30 min | gel ROI mean | 0.99461 | 1.0018 | ± 0.0066 | 4 × 25000 | no |

Particles and continuum agree within 1.3 % in all nine comparisons; 6 of 9 lie inside the 95 % confidence interval, the others exceed it by at most a factor 1.5, which points to a residual time-step bias of the particle scheme below 1 %.

**Particle convergence** (monolayer, solute beyond the membrane at 30 min, relative to the continuum value):

| Δt (s) | N per seed | Seeds | Difference | 95 % CI | Transit probability | Run time (s, 2 cores) |
|---|---|---|---|---|---|---|
| 0.4 | 50000 | 6 | +0.66 % | ± 2.18 % | 9.4e-04 | 29 |
| 0.2 | 50000 | 6 | -0.72 % | ± 2.20 % | 6.6e-04 | 56 |
| 0.1 | 50000 | 6 | +0.81 % | ± 2.32 % | 4.7e-04 | 110 |
| 0.2 | 25000 | 6 | +0.71 % | ± 3.50 % | 6.6e-04 | 26 |
| 0.2 | 100000 | 6 | -1.37 % | ± 1.17 % | 6.6e-04 | 125 |

Halving Δt does not change the result beyond the statistical error; the error falls as 1/√N. **Precision limit:** with the monolayer only about 4 % of the particles cross in 30 min, so 6 × 100 000 particles give ± 1.2 %, against a grid uncertainty of the continuum model below 0.01 %. The reported numbers therefore come from the continuum model; particles are used for verification, figures and the animation.

**3D check of the 2D cross-section** (flushed lumen, no flow; gel ROI inside the window, 3D / 2D):

| Case | 5 min | 15 min | 30 min | Slope of the ROI curve, 3D / 2D |
|---|---|---|---|---|
| 3k_acellular_noflow | 0.939 | 0.936 | 0.938 | 0.934 |
| 3k_monolayer | 0.923 | 0.878 | 0.840 | 0.833 |
| 10k_acellular_noflow | 0.952 | 0.937 | 0.936 | 0.927 |
| 10k_monolayer | 0.951 | 0.914 | 0.886 | 0.879 |

Spreading along the gel beyond the window lowers the gel ROI signal by up to 16 % at 30 min. The 2D numbers are an upper bound by that amount; apply the factor, or use the 3D model, when comparing with data.


## 9. Results (run of 2026-11-30; regenerate with `python run_demo.py --dextran`)

| Quantity | 3 kDa | 10 kDa |
|---|---|---|
| Mode of the size distribution (Da) | 2121 | 10000 |
| Hydrodynamic radius of the mode (nm) | 0.99 | 2.30 |
| D0 in medium, D in gel (10⁻¹⁰ m²/s) | 3.31, 3.07 | 1.43, 1.33 |
| Monolayer Pe put in (cm/s) — ASSUMPTION, not fitted | 2.32e-06 | 1.00e-06 |
| Monolayer: Papp, assay formula, 0–30 min (cm/s) | 1.06e-06 | 5.38e-07 |
| Monolayer: P_eff at the membrane, 30 min (cm/s) | 2.21e-06 | 9.78e-07 |
| Monolayer: single-size equivalent Papp (cm/s) | 1.06e-06 | 5.36e-07 |
| Monolayer: lumen content transferred in 30 min (%) | 10.14 | 4.45 |
| No cells: Papp, same 30-min fit (cm/s) — saturated | 1.09e-05 | 1.10e-05 |
| No cells: Papp, steepest slope (cm/s) | 2.01e-04 | 2.03e-04 |
| No cells, flow off: Papp, steepest slope (cm/s) | 9.85e-05 | 5.49e-05 |
| Gel Péclet number, no cells / monolayer | 5.2 / 0.0002 | 12.1 / 0.0004 |
| Time to 50 % gel equilibration: monolayer (h) | 8.9 | 20.7 |
| Time to 50 % gel equilibration: no cells, with head / flow off (min) | 2.2 / 5.6 | 2.3 / 12.1 |
| Osmotic pressure of the dosing solution (Pa) | 125 | 27 |

* 3 kDa / 10 kDa: D₀ ratio 2.32; Papp ratio with the monolayer 1.98 (by construction the monolayer has no size selectivity beyond D₀; a measured ratio above the D₀ ratio would indicate selectivity).
* The assay formula returns 0.54 × P_e (10 kDa) and 0.46 × P_e (3 kDa): part of what crosses is in the gel over the ridge and in the opposite lane, outside the gel ROI, and the ratio starts with a lag.
* Polydispersity changes Papp by +0.5 % (10 kDa) and +0.8 % (3 kDa) against the single-size equivalent.
* Convection through the monolayer (L_p, σ, osmotic term) changes Papp by +0.45 % (10 kDa): negligible for an intact monolayer at these pressures. A static instead of a flushed lumen changes it by +1.0 %.
* Without cells, 80 % of the tracer that entered the gel in 30 min was carried on into the opposite lane by flow. Cell-free / monolayer Papp (10 kDa): 20-fold by the 30-min fit, 378-fold by the steepest slope (itself limited by the 1-min imaging interval).

**Calibration (Papp returned by the assay formula for a given P_e of the mode, cm/s):**

| P_e | 3.2e-08 | 1.0e-07 | 3.2e-07 | 1.0e-06 | 3.2e-06 | 1.0e-05 | 3.2e-05 | 1.0e-04 | 3.2e-04 | no cells (30-min fit) |
|---|---|---|---|---|---|---|---|---|---|---|
| Papp, 3 kDa | 1.6e-08 | 4.8e-08 | 1.5e-07 | 4.7e-07 | 1.4e-06 | 4.0e-06 | 9.3e-06 | 1.5e-05 | 1.7e-05 | 1.1e-05 |
| Papp, 10 kDa | 2.0e-08 | 5.7e-08 | 1.7e-07 | 5.4e-07 | 1.6e-06 | 4.3e-06 | 9.1e-06 | 1.3e-05 | 1.5e-05 | 1.1e-05 |

Below about 10⁻⁵ cm/s Papp is proportional to P_e; above it the gel and the fit window limit the reading.

## 10. Sensitivity (10 kDa, one parameter at a time, change of Papp from the baseline)

| Parameter | Low | High | Monolayer: low / high | No cells: low / high |
|---|---|---|---|---|
| Gel permeability k | 3e-14 m2 | 1e-12 m2 | -0.0 % / +0.0 % | -53.1 % / +27.0 % |
| Gel hindrance D_gel/D0 | 0.6 | 1.0 | +6.9 % / -1.1 % | +2.0 % / -0.3 % |
| Partition coefficient | 0.8 | 1.2 | -3.6 % / +2.9 % | -19.1 % / +18.9 % |
| Monolayer Pe | x 0.5 | x 2 | -49.1 % / +94.6 % | +0.0 % / +0.0 % |
| Monolayer Lp | 1e-12 | 1e-10 m/s/Pa | -0.4 % / +4.0 % | +0.0 % / +0.0 % |
| Reflection coefficient | 0 | 0.5 | +0.1 % / -0.5 % | +0.0 % / +0.0 % |
| Medium viscosity (flow) | water | 20 % FBS (x 2.07) | +0.0 % / -0.0 % | +4.8 % / -35.2 % |
| Temperature | 25 C | 37 C | -20.5 % / +0.0 % | -15.6 % / +0.0 % |
| pH of the gel (lumen 7.4) | 7.0 | 7.6 | -7.4 % / +2.1 % | -7.4 % / +2.1 % |
| Free dye (share of signal) | 0 | 5 % | +0.0 % / +10.9 % | +0.0 % / -0.0 % |
| Size distribution | single size | 7 classes | +0.0 % / +0.5 % | +0.0 % / +0.0 % |
| Dyes per chain | ~ chain mass | one per chain | +0.5 % / +3.1 % | +0.0 % / -0.1 % |
| Radius relation R_h(M) | Sigma fit | 0.33 M^0.463 | +0.0 % / -1.6 % | +0.0 % / +0.1 % |
| Meniscus | flat | bulged | +0.0 % / +50.0 % | +0.0 % / -16.2 % |
| Transmural head (well volumes) | 0 Pa | x 2 | -0.4 % / +0.5 % | -73.3 % / +26.1 % |
| Lumen | static, no flow | flushed | +1.0 % / +0.0 % | -79.5 % / +0.0 % |

Monolayer column: assay formula (30-min fit). No-cells column: steepest slope of the ratio, because the 30-min fit
is saturated without cells.

## 11. Post-processing

* Signal: F(y, t) = Σ_classes w_s b(pH) · depth-average of the total concentration over the full 220 µm (widefield),
  w_s = fluorescence share of the class, b = relative brightness. ROI means are area averages of F.
* Papp = slope of F_gel/F_lumen over 0–30 min × V/A, per unit chip length V/A = (350 µm × 220 µm)/165 µm = 467 µm.
  With the MIMETAS interface area (0.57 mm²) Papp is 0.64 times this.
* Steepest-slope Papp: largest slope of the ratio over three consecutive images, same V/A.
* P_eff = solute flux across the lumen/gel interface / (interface length × donor concentration) at 30 min.
* Saturation limit of the 30-min fit: Papp cannot exceed V/A/30 min = 2.6e-05 cm/s.

## 12. Deviations from the task brief, and problems

1. **Wevers et al. (2018) is not a dextran Papp reference.** Their dextran was 20 kDa FITC, read out as a gel/medium
   fluorescence ratio; the Papp formula and the ">500-fold without cells" belong to their antibody assay (MSD), and
   they give no values for A or V. The formula is applied here to the fluorescence ratio as an assumption.
2. **Geometry.** Wevers et al. state 400 × 220 µm channels; the MIMETAS sheet for the 3-lane 40 gives 300 µm side
   channels and a 350 µm middle channel (used here). The 3-lane 64 has 425/300 µm.
3. **Cell-free Papp is not a diffusion measurement under the assumed volumes.** The 15 µL level difference drives
   about 11 Pa across the gel; the gel Péclet number is 5–12, the gel ROI fills in about
   2 min, and a 30-min linear fit saturates at 2.6e-05 cm/s for both dextrans. A cell-free/monolayer
   ratio from such fits measures the fit window, not the barrier.
4. **OpenFOAM transport and the bulged-meniscus particle model were not built.** Region-dependent diffusivity and the
   membrane condition need a custom OpenFOAM solver; the bulged meniscus is covered by the continuum model only.
5. **Rocker**: implemented as an option of the head model, not run in the transport (static assay assumed).
6. **Barrier-integrity distribution**: not propagated (no measured spread).
7. **Particle interface scheme.** The first implementation (placing only end-point crossers with probability
   a_j/(a_i + a_j)) keeps a uniform field uniform but would reflect half of the crossers between equal media; it was
   replaced by the skew-diffusion rule. Uniformity alone is not a sufficient test; the steady-flux test is run too.
8. **Citations not re-checked here** (bibliographic details taken from the brief or from memory): Ogston et al. 1973,
   Pollock 1988, Fieremans et al. 2010, Lee et al. 2020, Alemany et al., Culbertson et al. 2002 (value of D),
   Granath & Kvist 1967 (alternative radius relation), Sjöback et al. 1995, Hoteit-type reflection schemes.
   Checked in this session: MIMETAS sheets, Wevers et al. 2018 (full text), Avendano et al. 2020 (full text),
   Molecular Probes dextran information (MW range), Ramanujan et al. 2002 (abstract only).

## 13. Workflow

    paper conditions (params.py: DextranParams, each value labelled)
        │
        ├─ dextran.py      size classes, R_h, D0, D_gel, P_e, osmotic pressure, brightness
        ├─ heads.py        well levels → 4-port conductances (plan-view model) → transmural pressure(t)
        │
        ├─ transport.py    cross-section grid → Darcy/membrane flow → transport per size class (continuum)
        │                    → fluorescence-weighted ROI curves → Papp, P_eff, fluxes        [reported numbers]
        ├─ particles.py    Brownian particles on the same geometry                            [verification, figures, mp4]
        ├─ threed.py       3D diffusion check of the 2D assumption
        ├─ verify_dextran.py  analytical tests, grid/time-step/particle convergence
        └─ dextran_study.py → output/results_dextran.json, summary_dextran.txt, figures_dextran/, report.html

| Command | What it runs | Time (2 cores) |
|---|---|---|
| `python run_demo.py` | flow demo only (unchanged) | 5 s |
| `python run_demo.py --dextran --dextran-level quick --dextran-verify none` | 5 µm grid, no particles, no 3D check | about 1.5 min |
| `python run_demo.py --dextran` | 2.5 µm grid, particles, 3D check, quick verification | about 15 min |
| `python run_demo.py --dextran --dextran-verify full` | as above with the full particle convergence study | about 40 min (25 min with `CHIPCFD_WORKERS=2`) |
| `python -m chipcfd.verify_dextran full` | verification only | about 25 min |

In Spyder: set `dextran=True` in `SPYDER_SETTINGS` of `run_demo.py` and press F5.

## 14. Draft methods paragraph

*Transport of fluorescent dextrans from the endothelial lumen into the collagen gel was simulated in the
cross-section of one OrganoPlate 3-lane 40 chip at the contact window (lumen lane 300 × 220 µm, gel lane
350 × 220 µm, two 100 × 55 µm phaseguides; MIMETAS specification). The lumen was treated as free medium and the
collagen I gel (7.38 mg/mL; solid fraction 0.0054) as a rigid porous medium obeying Darcy's law (permeability
1 × 10⁻¹³ m², range 3 × 10⁻¹⁴–1 × 10⁻¹² m²); solid walls were impermeable and no-slip. The endothelial monolayer was
represented as a thin membrane on the lumen/gel interface with Kedem–Katchalsky fluxes (diffusive permeability P_e,
hydraulic conductivity L_p, reflection coefficient σ; osmotic pressure from van 't Hoff's law with the
number-average molecular weight). Well levels were converted into hydrostatic pressures and the resulting
quasi-steady flow obtained from a depth-integrated model of the whole chip. Each dextran was represented by seven
size classes of a log-normal molecular-weight distribution; hydrodynamic radii were taken from the supplier's Stokes
radii, free diffusivities from the Stokes–Einstein relation with the viscosity of water at 37 °C (IAPWS), and
diffusivities in the gel from the fibre-matrix model of Ogston et al. The advection–diffusion equation was solved for
every class by finite volumes on a uniform 2.5 µm grid (38 720 cells) with harmonic interface conductances and
second-order backward differentiation in time (Δt = 5 s). The same problem was solved by particle tracing (Brownian
particles, Gaussian steps, Δt = 0.2 s), with a skew-diffusion rule at diffusivity jumps and a transit probability at
the membrane; particle and continuum results agreed within 1.5 %.
Numerical uncertainty was estimated with the grid convergence index on three grids. Simulated fluorescence was the
depth-averaged, brightness-weighted concentration in the lumen and gel regions of interest, and the apparent
permeability was computed from the slope of the gel-to-lumen fluorescence ratio as in the experiments. A
three-dimensional finite-volume calculation quantified tracer spreading along the gel beyond the window. Models were
implemented in Python (NumPy, SciPy); code, parameters and verification tests are provided.*

(≈ 330 words. To be completed with: cell type, medium, dextran products and labels, assay volumes, imaging and the
fitted P_e once the data are available. Statements about agreement must be re-checked against section 8 of the final
run.)

## 15. Figure legends (draft)

* **Fig. A, geometry and mesh.** Cross-section of the chip at the contact window with the structured 2.5 µm grid.
  Orange, lumen; blue, collagen gel; green, opposite lane; dark, phaseguide ridges; magenta, membrane faces
  (monolayer). Lower panels: close-ups for the flat and the bulged meniscus.
* **Fig. B, flow.** Left: transmural pressure from the well levels after dosing. Right: Darcy flux through the gel
  of a chip without cells at the mean transmural pressure; arrows, direction.
* **Fig. C, concentration maps.** Tracer concentration relative to the donor at 1, 5, 15 and 30 min: monolayer
  (colour scale 0–0.05), no cells with the head, no cells with flow off.
* **Fig. D, intensity curves.** Simulated gel/lumen fluorescence ratio for 3 kDa and 10 kDa dextran with the
  monolayer (left) and without cells (right; dashed, flow off).
* **Fig. E, permeabilities.** Monolayer: P_e put into the model, Papp returned by the assay formula and P_eff at the
  membrane. No cells: Papp by the 30-min fit and by the steepest slope, with and without flow.
* **Fig. F, verification.** Particle tracing (mean and 95 % confidence interval of independent seeds) against the
  continuum solution.
* **Fig. G, sensitivity.** Change of Papp (10 kDa) for one-at-a-time parameter changes.
* **Fig. H, calibration.** Papp returned by the assay formula against P_e; dashed lines, cell-free chips.
* **Movie.** Brownian particles (10 kDa) in the cross-section over 30 min: monolayer (top; drawn with ten times
  the assumed permeability so that crossings are visible) and no cells with the head (bottom).

## 16. Open questions for the senior authors

1. Which plate (3-lane 40 or 64), which lane carries the tube, which cells, and do cells also cover the far gel face?
2. Collagen: supplier, neutralisation recipe and pH, gelation temperature and time. Was k or D ever measured?
3. Dextrans: catalogue numbers, labels (fluorescein or pH-insensitive), charge, CoA (free dye, degree of labelling).
4. Assay: volumes in all wells, static or on the rocker, duration and interval, temperature and CO₂ during imaging.
5. Imaging and analysis: widefield or confocal, ROIs, the exact Papp formula with its A and V, the fit window.
6. Data: intensity time series per chip, with cell-free chips, and the criterion used to exclude leaky chips.
7. Should the comparison with cell-free chips be made at equal well levels? The assumed volumes drive flow through
   the gel that dominates the cell-free signal.
8. Is a size-selective monolayer expected (ratio of Papp above the D₀ ratio of 2.3)?

## 17. References

Checked in this session (✓), taken from the brief as checked there (b), or not re-checked (–).

* (b) Alemany I, Rose JN, Garnier-Brun J, Scott AD, Doorly DJ. Random walk diffusion simulations in semi-permeable layered media with varying diffusivity. arXiv:2201.09609.
* (✓) Avendano A, Chang JJ, Cortes-Medina MG, et al., Song JW. Integrated biophysical characterization of fibrillar collagen-based hydrogels. ACS Biomater Sci Eng 2020. doi:10.1021/acsbiomaterials.9b01873
* (b) Beavers GS, Joseph DD. J Fluid Mech 1967;30:197–207.
* (–) Brinkman HC. Appl Sci Res 1949;A1:27–34.
* (–) Celik IB, et al. J Fluids Eng 2008;130:078001.
* (–) Culbertson CT, Jacobson SC, Ramsey JM. Diffusion coefficient measurements in microfluidic devices. Talanta 2002.
* (–) Darcy H. Les fontaines publiques de la ville de Dijon. 1856.
* (–) Einstein A. Ann Phys 1905;17:549–560.
* (–) Fieremans E, et al. 2010; Lee HH, et al. 2020 (transit-probability model; cited via Alemany et al.).
* (–) Huber ML, et al. J Phys Chem Ref Data 2009;38:101–125 (IAPWS R12-08).
* (b) Jackson GW, James DF. Can J Chem Eng 1986;64:364–374.
* (b) Kedem O, Katchalsky A. Biochim Biophys Acta 1958;27:229–246.
* (b) Kihara T, Ito J, Miyake J. PLoS ONE 2013;8:e82382.
* (b) LaBolle EM, Fogg GE, Tompson AFB. Water Resour Res 1996;32. LaBolle EM, Quastel J, Fogg GE, Gravner J. Water Resour Res 2000;36.
* (✓) MIMETAS. OrganoPlate 3-lane 40 specification sheet (2023); OrganoPlate 3-lane 64 product specifications (2022).
* (b) Moreno-Arotzena O, et al. Materials 2015;8:1636–1651.
* (–) Ogston AG, Preston BN, Wells JD. Proc R Soc Lond A 1973;333:297–316.
* (–) Pollock DW. Ground Water 1988;26:743–750.
* (b) Poon C. J Mech Behav Biomed Mater 2022;105024.
* (✓ abstract only) Ramanujan S, et al. Biophys J 2002;83:1650–1660.
* (b) Saffman PG. Stud Appl Math 1971;50:93–101.
* (b) Schmidt MJ, Engdahl NB, Pankavich SD, Bolster D. Adv Water Resour 2020;140:103577.
* (b) Sigma-Aldrich. Fluorescein isothiocyanate–dextran, product information.
* (b) Sjöback R, Nygren J, Kubista M. Spectrochim Acta A 1995.
* (✓) Thermo Fisher Scientific. Dextran conjugates, product information (MW ranges, charge).
* (✓) Wevers NR, et al. Fluids Barriers CNS 2018;15:23.

## 18. COMSOL-style field plots, and the same model in COMSOL

### 18.1 What the `c*` figures are

Figures `c1`–`c6` and `dextran_field.mp4` show the continuum (finite-volume) solution of sections 4–7 in the layout of
COMSOL plot groups: surface, contour, arrow, streamline, slice and line plots with a colour legend, titled
"Time=… s  Surface: …". **They are not COMSOL output and no COMSOL model was run.** The numbers are the ones of
sections 9 and 10; only the presentation differs. Each figure carries a footnote that says so. In a paper the solver
must be named as in section 14 (custom finite-volume code), not as COMSOL.

| File | COMSOL plot type it follows | Data |
|---|---|---|
| `c1_planview_flow.png` | 2D Surface (pressure); Surface + Streamline (velocity) | plan-view depth-averaged flow model (`planform.py`, 25 µm grid) driven by the well levels 5 min after dosing, when the two lumen wells have levelled |
| `c2_xsection_flow.png` | 2D Surface + Contour + Arrow Surface | Darcy flow in the gel of the cross-section (`transport.darcy_unit_flow`) at the mean transmural pressure, without cells and with the monolayer |
| `c3_concentration_10k/3k.png` | 2D Surface + Contour at four output times | signal-weighted sum of the seven size classes (`transport.simulate`) |
| `c4_line_graphs.png` | 1D Line Graph along a cut line, one line per output time | depth average over the full 220 µm (widefield) |
| `c5_topview_3d.png` | Surface of a depth-averaged quantity | 3D check model (`threed.py`, diffusion only), mirrored about the window centre |
| `c6_slices_3d.png` | 3D Slice plot | same 3D model, no cells, flow off, 30 min |
| `dextran_field.mp4` | Animation of a 2D plot group with a Probe plot | 10 kDa field every 10 s for 300 s, then every 30 s |

Colour table: `--dextran-colours rainbow` (default, the classic COMSOL look) or `cividis`, `viridis`, `thermal`
(`dextran_colours` in `SPYDER_SETTINGS`). The rainbow table is not perceptually uniform and not colour-blind safe;
for a journal figure one of the other three is the safer choice. The 1D line colours are the classic blue, green, red,
cyan cycle; each line is also named in the legend.

Two reading aids: the monolayer panels use a colour range of 0–0.05 (the lumen, c/c₀ = 1, is off that scale), and the
monolayer row of `c2` is in nm/s while the cell-free row is in µm/s.

### 18.2 Rebuilding the model in COMSOL Multiphysics (not built, not tested)

COMSOL was not available, so there is no `.mph` file and nothing below has been run. The table maps each part of this
model to the COMSOL node that represents it. Status: CHECKED = node name and behaviour read in the COMSOL 6.3/6.4
documentation on 2026-11-30; MEMORY = from memory, check in your installed version.

| This model | COMSOL node | Status and note |
|---|---|---|
| Cross-section: 1150 × 220 µm, two 100 × 55 µm ridges removed, interior boundaries at y = 300 and 850 µm | 2D component, rectangles and Difference | MEMORY |
| Stokes flow in the lanes, Darcy/Brinkman flow in the gel (k = 1e-13 m²) | *Free and Porous Media Flow, Brinkman* (fp) with a *Porous Medium* node on the gel; "Neglect inertial term (Stokes flow)" on | CHECKED (interface, Porous Medium node, Stokes option). This model uses Darcy with the lanes at uniform pressure; the Brinkman layer it leaves out is √k ≈ 0.3 µm thick, against 2.5 µm cells |
| Alternative for the flow | *Free and Porous Media Flow, Darcy* multiphysics coupling (introduced in 6.2) | CHECKED (existence only) |
| Monolayer hydraulic conductivity L_p (pressure jump at the lumen/gel boundary) | no built-in node identified; a resolved thin porous layer of thickness d with k_layer = L_p µ d gives the same resistance | NOT CHECKED |
| Solute transport, gel as porous medium (ε, D_gel) | *Transport of Diluted Species* (tds) with *Fluid* nodes on the lanes and a *Porous Medium* node on the gel | CHECKED (node names) |
| Monolayer solute permeability P_e | *Thin Diffusion Barrier* on the interior boundary with D_s/d_s = P_e | CHECKED: the node transports by diffusion only, so the solvent-drag term (1 − σ)J_v c̄ of section 4.3 is not in it. With the defaults its Péclet number is 0.002 (3 kDa) and 0.009 (10 kDa), so the omission changes the flux by less than 1 % |
| Partition coefficient Φ at the gel boundaries | *Partition Condition* | CHECKED (node exists) |
| Flushed lumen (c = c₀) | *Concentration* constraint on the lumen | MEMORY |
| Opposite lane as a sink at uniform pressure | *Outflow* on a lane boundary, or a *Reactions* sink on the lane | MEMORY; the lane sink of this model is a uniform volumetric sink (section 6) |
| Well levels over time | *Global ODEs and DAEs* (ge) for the four well volumes, coupled to pressure boundary conditions | MEMORY |
| Seven size classes per dextran | one tds species per class, summed with the signal weights in a variable | MEMORY |
| Particle tracing | *Particle Tracing for Fluid Flow* (fpt) with *Drag Force* and *Brownian Force* | MEMORY; needs the Particle Tracing Module |

Which add-on modules a licence needs for these nodes is listed on comsol.com/products/specifications; that was not
checked here.

Benchmarks a COMSOL rebuild should reproduce (defaults of section 1): Darcy flux through the gel 2.92 µm/s at
10.59 Pa without cells and 1.06e-4 µm/s with the monolayer; 63.6 nL/min through the gel of the 2.2 mm window; the
Papp values of section 9; and the analytical checks of section 8.

COMSOL documentation pages used: Thin Diffusion Barrier
(doc.comsol.com/6.3/doc/com.comsol.help.cfd/cfd_ug_chemsptrans.11.028.html); nodes of the Transport of Diluted
Species interface (doc.comsol.com/6.4/doc/com.comsol.help.fce/fce_ug_chemsptrans.08.004.html); Free and Porous Media
Flow, Brinkman (doc.comsol.com/6.3/doc/com.comsol.help.cfd/cfd_ug_fluidflow_porous.10.055.html); Microfluidics Module
6.2 release notes (www.comsol.com/release/6.2/microfluidics-module).

### 18.3 Figure legends (draft) for the COMSOL-style set

- **c1.** Pressure (left) and depth-averaged velocity magnitude with streamlines at the contact window (right) in the
  plan-view model, 300 s after dosing with the assumed well volumes (40/30/20/20 µL). Medium enters the lumen lane
  from both wells, crosses the gel and leaves through the opposite lane.
- **c2.** Darcy velocity magnitude (colour), pressure (white contours) and flow direction (arrows of equal length) in
  the gel and the opposite lane at the contact window, without cells (µm/s) and with the monolayer (nm/s). With the
  assumed L_p the monolayer takes 99.996 % of the pressure difference.
- **c3.** Concentration of 10 kDa (or 3 kDa) dextran relative to the dosing solution in the cross-section at 60, 300,
  900 and 1800 s. Rows: monolayer (colour range 0–0.05), no cells with the well-level head, no cells with flow off.
- **c4.** Depth-averaged concentration across the chip at the same four times. The steps at 300–400 µm and
  750–850 µm are the phaseguide ridges, which displace a quarter of the depth.
- **c5.** 3D model seen from above: depth-averaged concentration of 10 kDa dextran at 300, 900 and 1800 s with the
  monolayer and without cells (flow off). Tracer spreads along the gel lane beyond the 2.2 mm contact window, which
  is why the 2D cross-section overestimates the gel signal (section 9).
- **c6.** Cross-sectional slices of the same 3D model without cells at 1800 s.
- **Animation.** Concentration of 10 kDa dextran in the cross-section over 30 min, with the monolayer (top) and
  without cells under the well-level head (bottom); right, the gel/lumen ratio a region-of-interest readout gives.

### 18.4 Interactive page (`output/dextran_interactive.html`)

`chipcfd/interactive.py` writes one self-contained HTML page (template: `chipcfd/interactive_template.html`) that
solves the cross-section model in the browser, so the tracer, the barrier (monolayer or none), the monolayer
permeability P_e, the pressure head and the gel permeability can be changed and the result seen at once. It shows the
concentration surface with a time slider and a pointer readout, a line graph across the chip, the gel/lumen probe
with the 30-min fit, and the derived values (Papp from the assay formula, Papp/P_e, Darcy flux, gel Péclet number).

It is an exploration tool; the numbers of record are those of the Python model (section 9). Differences from it:

| | Interactive page | Python model |
|---|---|---|
| Grid | 10 × 11 µm (115 × 20 cells) | 2.5 µm (5 µm at the quick level) |
| Size distribution | one class, the mode | seven classes per dextran |
| Time integration | explicit Euler, step from the diffusion and convection limits (0.07–0.15 s at the defaults) | BDF2, 5 s |
| Convection | central; upwind on faces with a cell Péclet number above 2 | central |
| Lumen | held at c₀ | held at c₀, or resolved |
| L_p, σ, viscosity, hindrance, partition | fixed at the defaults | parameters |

Check of the JavaScript solver against `transport.py` run with one size class on the 5 µm grid (3 and 10 kDa; with
the monolayer, without cells, and without cells and flow): Papp within 0.6 %, gel/lumen ratio at 30 min within 0.5 %
and at 5 min within 1.4 %; Darcy flux 2.914 against 2.918 µm/s. At the default settings the page gives
5.36e-7 cm/s (10 kDa, monolayer), against 5.38e-7 cm/s for the full model with seven size classes. The check is not
part of the automated verification (it needs Node.js); it was run by hand on 2026-11-30.
