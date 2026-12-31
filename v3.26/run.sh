#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
for m in inputs classify walks gaps details; do python3 -B "code/$m.py"; done
case "${1:-all}" in
 proofs) ;;
 all) python3 -B code/check_gaps.py
      python3 -B code/direct.py
      python3 -B code/full_words.py ;;
 *) echo "Usage: bash run.sh [proofs|all]" >&2; exit 2 ;;
esac
