#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cxx=${CXX:-g++}
"$cxx" -O3 -std=c++17 code/patterns.cpp -lgmpxx -lgmp -o "$build/patterns"
"$cxx" -O3 -std=c++17 code/split_check.cpp -lgmpxx -lgmp -o "$build/split_check"
"$cxx" -O3 -std=c++17 parent/parent/code/splits.cpp -lgmpxx -lgmp -o "$build/scalar"
python3 -B code/check_parent.py
python3 -B code/enumerate.py "$build/patterns" "$build/split_check" "$build/scalar"
python3 -B code/aggregate.py
python3 -B code/check_formulas.py
python3 -B code/check_refinement.py
python3 -B code/check_width.py
python3 -B code/check_select.py
if [ "${1:-}" = full ]; then
    bash parent/run.sh full
fi
