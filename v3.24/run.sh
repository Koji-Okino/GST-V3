#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B code/check_parent.py
case "${1:-default}" in
  local) ;;
  default) bash parent/run.sh ;;
  full) bash parent/run.sh full ;;
  *) echo 'Usage: bash run.sh [local|full]' >&2; exit 2 ;;
esac
python3 -B code/proof.py
python3 -B validation/check.py
