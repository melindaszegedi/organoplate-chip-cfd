"""OpenFOAM case for the v2 chip (lanes + gel, no wells): identical CAD to cad/make_geometry.py, snappyHexMesh with the
gel as a snapped cellZone, simpleFoam (laminar, SIMPLEC) with a Darcy porosity source in the gel.
Usage: python make_case_v2.py <case_dir> <base_cell_um> [flat|semi]
       channel cells = base / 4 (refinement level 2); the reference used 160, 113 and 80 um (40, 28 and 20 um cells)."""
import math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cad"))
ARGS = sys.argv[1:]
if len(ARGS) < 2:
    sys.exit(__doc__)
VARIANT = ARGS[2] if len(ARGS) > 2 else "flat"
import make_geometry as mg                       # noqa: E402  (the same CAD as cad/make_cad.py)
from make_geometry import *                      # noqa: E402,F401,F403
mg.FLAT = VARIANT == "flat"
import cadquery as cq                            # noqa: E402
case, base = os.path.abspath(ARGS[0]), float(ARGS[1]) * 1e-3          # mm
os.makedirs(f"{case}/constant/triSurface", exist_ok=True); os.makedirs(f"{case}/system", exist_ok=True); os.makedirs(f"{case}/0", exist_ok=True)
RHO, MU = 1007.0, 0.75e-3; NU = MU / RHO; KGEL = 1e-13
QT, QB = 26 / 6e10, 2 / 6e10

top_s, gel_s, bot_s = lane(1), gel(), lane(-1)
flow = top_s.fuse(gel_s).fuse(bot_s).clean()
if VARIANT == "flat":       # zone surface extended 25-50 um into the solid (same as the SimScale GEL_ZONE body)
    E = 0.025
    parts = [box(-P, P, -WG / 2 - E, WG / 2 + E, -2 * E, H + 2 * E)]
    for x in (-P, P): parts.append(cyl(x, 0, -2 * E, H + H_HOLE + 2 * E, D_END / 2 + E))
    for sg in (1, -1): parts.append(box(-LW / 2 - E, LW / 2 + E, *sorted((sg * WG / 2, sg * YW)), PGH - E, H + 2 * E))
    gel_zone = fuse(*parts)
else:
    gel_zone = gel_s

def stl_solid(shape, name, tol=0.0015, ang=0.1):
    verts, tris = shape.tessellate(tol, ang)
    out = [f"solid {name}"]
    for t in tris:
        p = [verts[i] for i in t]
        n = (p[1] - p[0]).cross(p[2] - p[0]); l = n.Length or 1.0; n = n / l
        out.append(f" facet normal {n.x:.6e} {n.y:.6e} {n.z:.6e}\n  outer loop")
        for q in p: out.append(f"   vertex {q.x * 1e-3:.9e} {q.y * 1e-3:.9e} {q.z * 1e-3:.9e}")
        out.append("  endloop\n endfacet")
    out.append(f"endsolid {name}")
    return "\n".join(out) + "\n"

groups = {"inTop": [], "outTop": [], "inBot": [], "outBot": [], "walls": []}
ZTOP = H + H_HOLE
for f in flow.Faces():
    c = f.Center(); n = f.normalAt()
    tag = "walls"
    if abs(c.z - ZTOP) < 1e-6 and abs(abs(c.y) - P) < 1e-6:
        tag = ("in" if c.x < 0 else "out") + ("Top" if c.y > 0 else "Bot")
    groups[tag].append(f)
assert all(len(groups[k]) == 1 for k in ("inTop", "outTop", "inBot", "outBot")), {k: len(v) for k, v in groups.items()}
with open(f"{case}/constant/triSurface/flow.stl", "w") as fh:
    for k, fl in groups.items(): fh.write(stl_solid(cq.Compound.makeCompound(fl), k))
with open(f"{case}/constant/triSurface/gel.stl", "w") as fh:
    fh.write(stl_solid(gel_zone, "gel"))

HDR = lambda cls, obj: f"FoamFile {{ version 2.0; format ascii; class {cls}; object {obj}; }}\n"
X0, X1, Y0, Y1, Z0, Z1 = -5.0, 5.0, -5.0, 5.0, -0.02, ZTOP + 0.02
nx, ny, nz = (int(math.ceil((b - a) / base)) for a, b in ((X0, X1), (Y0, Y1), (Z0, Z1)))
open(f"{case}/system/blockMeshDict", "w").write(HDR("dictionary", "blockMeshDict") + f"""convertToMeters 0.001;
vertices ( ({X0} {Y0} {Z0}) ({X1} {Y0} {Z0}) ({X1} {Y1} {Z0}) ({X0} {Y1} {Z0}) ({X0} {Y0} {Z1}) ({X1} {Y0} {Z1}) ({X1} {Y1} {Z1}) ({X0} {Y1} {Z1}) );
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges (); boundary ( bg {{ type wall; faces ( (0 3 2 1) (4 5 6 7) (0 1 5 4) (2 3 7 6) (0 4 7 3) (1 2 6 5) ); }} ); mergePatchPairs ();
""")
open(f"{case}/system/surfaceFeatureExtractDict", "w").write(HDR("dictionary", "surfaceFeatureExtractDict") + """
flow.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }
gel.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }
""")
# point inside the top lane, half-way down its first diagonal
lx, ly = (A[0] + B[0]) / 2e3, (A[1] + B[1]) / 2e3
open(f"{case}/system/snappyHexMeshDict", "w").write(HDR("dictionary", "snappyHexMeshDict") + f"""
castellatedMesh true; snap true; addLayers false;
geometry
{{
  flow.stl {{ type triSurfaceMesh; name flow; }}
  gel.stl {{ type triSurfaceMesh; name gel; }}
  channelLayer {{ type searchableBox; min (-5e-3 -5e-3 -1e-5); max (5e-3 5e-3 {(H + 0.01) * 1e-3}); }}
}};
castellatedMeshControls
{{
  maxLocalCells 4000000; maxGlobalCells 12000000; minRefinementCells 0; maxLoadUnbalance 0.1; nCellsBetweenLevels 3;
  features ( {{ file "flow.eMesh"; level 2; }} {{ file "gel.eMesh"; level 2; }} );
  refinementSurfaces
  {{
    flow {{ level (1 1); regions {{ inTop {{ level (2 2); patchInfo {{ type patch; }} }} outTop {{ level (2 2); patchInfo {{ type patch; }} }}
                                   inBot {{ level (2 2); patchInfo {{ type patch; }} }} outBot {{ level (2 2); patchInfo {{ type patch; }} }}
                                   walls {{ level (1 1); patchInfo {{ type wall; }} }} }} }}
    gel {{ level (2 2); faceZone gel; cellZone gel; cellZoneInside inside; }}
  }}
  resolveFeatureAngle 30;
  refinementRegions {{ channelLayer {{ mode inside; levels ((1e15 2)); }} }}
  locationInMesh ({lx:.6e} {ly:.6e} {H / 2e3:.6e});
  allowFreeStandingZoneFaces true;
}}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 200; nRelaxIter 8; nFeatureSnapIter 15; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap true; }}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1.2; finalLayerThickness 0.5; minThickness 0.1; nGrow 0; featureAngle 60;
  nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;
  minMedianAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; }}
meshQualityControls {{ maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-30; minTetQuality 1e-15;
  minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; }}
mergeTolerance 1e-6;
""")
open(f"{case}/system/decomposeParDict", "w").write(HDR("dictionary", "decomposeParDict") + "numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }\n")
open(f"{case}/system/controlDict", "w").write(HDR("dictionary", "controlDict") + """application simpleFoam; startFrom latestTime; startTime 0;
stopAt endTime; endTime 6000; deltaT 1; writeControl timeStep; writeInterval 6000; purgeWrite 1; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
""")
open(f"{case}/system/fvSchemes", "w").write(HDR("dictionary", "fvSchemes") + """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited corrected 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited corrected 0.5; }
wallDist { method meshWave; }
""")
open(f"{case}/system/fvSolution", "w").write(HDR("dictionary", "fvSolution") + """solvers
{
  p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }
  U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 2; consistent yes; residualControl { p 1e-6; U 1e-7; } }
relaxationFactors { equations { U 0.9; } fields { p 1; } }
""")
open(f"{case}/constant/transportProperties", "w").write(HDR("dictionary", "transportProperties") + f"transportModel Newtonian;\nnu {NU:.6e};\n")
open(f"{case}/constant/turbulenceProperties", "w").write(HDR("dictionary", "turbulenceProperties") + "simulationType laminar;\n")
open(f"{case}/system/fvOptions", "w").write(HDR("dictionary", "fvOptions") + f"""gelPorosity
{{
  type explicitPorositySource; active true;
  explicitPorositySourceCoeffs
  {{
    type DarcyForchheimer; selectionMode cellZone; cellZone gel;
    DarcyForchheimerCoeffs {{ d d [0 -2 0 0 0 0 0] ({1/KGEL:.4e} {1/KGEL:.4e} {1/KGEL:.4e}); f f [0 -1 0 0 0 0 0] (0 0 0);
      coordinateSystem {{ origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }} }}
  }}
}}
""")
open(f"{case}/0/U", "w").write(HDR("volVectorField", "U") + f"""dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{{
  flow_inTop {{ type flowRateInletVelocity; volumetricFlowRate {QT:.8e}; value uniform (0 0 0); }}
  flow_inBot {{ type flowRateInletVelocity; volumetricFlowRate {QB:.8e}; value uniform (0 0 0); }}
  flow_outTop {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}
  flow_outBot {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}
  flow_walls {{ type noSlip; }}
  "(bg|gel.*)" {{ type noSlip; }}
}}
""")
open(f"{case}/0/p", "w").write(HDR("volScalarField", "p") + """dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
  flow_inTop { type zeroGradient; } flow_inBot { type zeroGradient; }
  flow_outTop { type fixedValue; value uniform 0; } flow_outBot { type fixedValue; value uniform 0; }
  flow_walls { type zeroGradient; }
  "(bg|gel.*)" { type zeroGradient; }
}
""")
print("variant", VARIANT, "case", case, "base", base * 1e3, "um, channel", base * 250, "um, background", nx, ny, nz)
