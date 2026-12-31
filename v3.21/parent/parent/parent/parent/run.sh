#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B code/check_parent.py
python3 -B code/exclusion.py
python3 -B code/boxes.py
if [ "${1:-}" = full ]; then
    python3 -B code/construct.py --all
else
    python3 -B code/construct.py
fi
python3 -B code/shapes.py
python3 -B code/crosscheck.py
python3 -B code/overlap.py
python3 -B code/intersections.py
python3 -B code/test_select.py
if [ "${1:-}" = full ]; then
    bash parent/run.sh full
fi
