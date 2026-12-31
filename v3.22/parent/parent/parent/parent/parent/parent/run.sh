#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cxx=${CXX:-g++}
"$cxx" -O3 -std=c++17 code/splits.cpp -lgmpxx -lgmp -o "$dir/splits"
"$cxx" -O3 -std=c++17 code/direct.cpp -lgmpxx -lgmp -o "$dir/direct"
python3 -B code/check_parent.py
python3 -B code/count.py "$dir/splits"
python3 -B code/check_direct.py "$dir/direct"
python3 -B code/aggregate.py
python3 -B code/identities.py
python3 -B code/independent_sum.py
python3 -B code/check_examples.py "$dir/splits"
if [ "${1:-}" = full ]; then
    python3 -B code/low.py
    python3 -B code/check_parent.py --run
fi
