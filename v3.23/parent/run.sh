#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
python3 -B code/check_parent.py
case "${1:-default}" in
  default) bash parent/run.sh ;;
  full) bash parent/run.sh full ;;
  local) ;;
  *) echo 'Usage: bash run.sh [local|full]' >&2; exit 2 ;;
esac
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
"${CXX:-g++}" -std=c++17 -O3 validation/scan.cpp -o "$build/scan"
python3 -B code/proof.py
python3 -B code/examples.py
python3 -B validation/check.py "$build/scan"
