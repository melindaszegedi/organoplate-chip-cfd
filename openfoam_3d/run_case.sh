#!/bin/bash
# Build, mesh and solve one OpenFOAM case (metrics.py then reads it).
#   ./run_case.sh <case_dir> <base_um> <flat|semi|v3>       e.g. ./run_case.sh cases/f160 160 flat
# Environment: NP = number of cores (default: all), FOAM_BASHRC = OpenFOAM bashrc (default: the Debian/Ubuntu package path)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
CASE="$1"; BASE="$2"; VAR="${3:-flat}"
NP="${NP:-$(nproc)}"
[ -z "$CASE" ] || [ -z "$BASE" ] && { echo "usage: $0 <case_dir> <base_um> <flat|semi|v3>"; exit 1; }
set +u
FOAM_BASHRC="${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}"
[ -f "$FOAM_BASHRC" ] && source "$FOAM_BASHRC" > /dev/null 2>&1 || true
command -v simpleFoam > /dev/null || { echo "OpenFOAM not found: set FOAM_BASHRC to your OpenFOAM etc/bashrc"; exit 1; }
MPI="mpirun --oversubscribe -np $NP"
[ "$(id -u)" = 0 ] && MPI="mpirun --allow-run-as-root --oversubscribe -np $NP"

if [ "$VAR" = "v3" ]; then
  python3 "$HERE/make_case_v3.py" "$CASE" "$BASE" > "$CASE.make.log" 2>&1 || { mkdir -p "$CASE"; python3 "$HERE/make_case_v3.py" "$CASE" "$BASE"; }
else
  python3 "$HERE/make_case_v2.py" "$CASE" "$BASE" "$VAR" > "$CASE.make.log" 2>&1 || python3 "$HERE/make_case_v2.py" "$CASE" "$BASE" "$VAR"
fi
cd "$CASE"
# match the decomposition to the core count
sed -i "s/numberOfSubdomains [0-9]*; method simple; simpleCoeffs { n ([0-9]* 1 1)/numberOfSubdomains $NP; method simple; simpleCoeffs { n ($NP 1 1)/" system/decomposeParDict
echo "[$CASE] mesh ($NP cores)"
blockMesh > log.blockMesh 2>&1
surfaceFeatureExtract > log.sfe 2>&1
if [ "$NP" -gt 1 ]; then
  decomposePar -force > log.decompose0 2>&1
  $MPI snappyHexMesh -parallel -overwrite > log.snappy 2>&1
  reconstructParMesh -constant > log.reconstructMesh 2>&1
  rm -rf processor*
else
  snappyHexMesh -overwrite > log.snappy 2>&1
fi
checkMesh -constant > log.checkMesh 2>&1 || true
grep -m1 "cells:" log.checkMesh || true
echo "[$CASE] solve"
if [ "$NP" -gt 1 ]; then
  decomposePar -force > log.decompose 2>&1
  $MPI simpleFoam -parallel > log.simpleFoam 2>&1
  reconstructPar -latestTime > log.reconstruct 2>&1
  rm -rf processor*
else
  simpleFoam > log.simpleFoam 2>&1
fi
grep -q "SIMPLE solution converged" log.simpleFoam && echo "[$CASE] converged" || echo "[$CASE] stopped at endTime (check log.simpleFoam)"
touch case.foam                     # lets ParaView open the case
echo "[$CASE] done (metrics.py computes wall shear, cell centres and volumes from the mesh; no post-processing utilities needed)"
