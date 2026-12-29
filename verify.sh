#!/usr/bin/env bash
set -euo pipefail

if [[ "${PYTHONOPTIMIZE:-}" != "" ]]; then
  echo "ERROR: PYTHONOPTIMIZE must not be set (python3 -O is refused)." >&2
  exit 1
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

# 1. Strictly compile zero-dependency ISO C++17 engine and verify byte-identical deterministic rebuild
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$SCRIPT_DIR/src/srtio3_multiband.cpp" -o "$TMPDIR_BUILD/srtio3_multiband"
"$TMPDIR_BUILD/srtio3_multiband" "$TMPDIR_BUILD/sim_out" >/dev/null

for f in cpp_gauge_invariance.json cpp_t2g_bands.csv cpp_t2g_projections.csv \
         cpp_phase_diagram_3band.csv cpp_trsb_curves.csv cpp_suppression_test.csv \
         cpp_dirty_scba_3band.csv cpp_dirty_scba_crossover.csv cpp_dynamic_3mode.csv cpp_summary.json; do
    diff -u "$SCRIPT_DIR/data/$f" "$TMPDIR_BUILD/sim_out/$f"
done
echo "CPP17_DETERMINISTIC_REBUILD=10/10_BYTE_IDENTICAL"

# 2. Run strict Python verifier (refuses python3 -O / PYTHONOPTIMIZE)
python3 -B "$SCRIPT_DIR/verify.py" "$@"
