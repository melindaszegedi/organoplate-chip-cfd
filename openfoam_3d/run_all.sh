#!/bin/bash
# Optional 3D reference with OpenFOAM (Linux, or Windows through WSL). Runs the flat-meniscus chip on three meshes and
# computes the grid convergence index; add "semi" and/or "v3" to also run the bulged meniscus and the wells-and-pins model.
#   ./run_all.sh              flat meniscus, 3 meshes (about 8 min on 2 cores)
#   ./run_all.sh semi v3      + bulged meniscus (3 meshes) + wells and pins (1 mesh, about 2 h on 2 cores)
# Needs: OpenFOAM v1912 or newer (openfoam.com), Python 3 with numpy, scipy and cadquery.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
CASES="$HERE/cases"; mkdir -p "$CASES"
run_set () {        # $1 = prefix, $2 = variant
  for B in 160 113 80; do "$HERE/run_case.sh" "$CASES/$1$B" "$B" "$2"; done
  python3 "$HERE/metrics.py" v2 "$CASES/${1}160" "$CASES/${1}113" "$CASES/${1}80" --out "$CASES/results_$2.json"
}
run_set f flat
for V in "$@"; do
  case "$V" in
    semi) run_set s semi ;;
    v3)   "$HERE/run_case.sh" "$CASES/v3_160" 160 v3; python3 "$HERE/metrics.py" v3 "$CASES/v3_160" --out "$CASES/results_v3.json" ;;
  esac
done
echo "Results in $CASES/results_*.json; open the case folders in ParaView (touch case.foam) for the full fields."
