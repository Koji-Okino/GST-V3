#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B code/check_parent.py
case "${1:-default}" in
  default) bash parent/run.sh ;;
  full) bash parent/run.sh full ;;
  local) ;;
  *) echo 'Usage: bash run.sh [local|full]' >&2; exit 2 ;;
esac
python3 -B code/census.py
python3 -B code/examples.py
python3 -B code/check_local.py
python3 -B code/check_global.py
python3 -B code/check_product.py
python3 -B code/check_selector.py
