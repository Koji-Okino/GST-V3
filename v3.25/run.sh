#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
python3 -B code/model.py
python3 -B code/certify.py
python3 -B code/verify.py
python3 -B code/blocks.py
python3 -B code/extremes.py
python3 -B code/recount.py
case "${1:-all}" in
 proofs) ;;
 all) python3 -B code/direct.py
      python3 -B code/block_search.py ;;
 *) echo 'Usage: bash run.sh [proofs|all]' >&2;exit 2 ;;
esac
