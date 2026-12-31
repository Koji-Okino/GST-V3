#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B code/check_parent.py
bash parent/run.sh
python3 -B code/count_histories.py
python3 -B code/check_cross.py
python3 -B code/check_histories.py
if [ "${1:-}" = full ]; then
    bash parent/parent/run.sh full
fi
