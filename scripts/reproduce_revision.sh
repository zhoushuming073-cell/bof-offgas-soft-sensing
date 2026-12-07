#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p data/cache results/revision
cp experiments/claim2_matched/{prepare,run}.py data/cache/
python data/cache/prepare.py "${1:?BOF archive}"
python scripts/revision_bof.py "$1"
python scripts/revision_prefix.py "$1"
g++ -O3 -fPIC -shared scripts/rate_oracle.cpp -o data/oracle.so
python scripts/revision_bounds.py
python scripts/revision_zenodo.py "${2:?flame archive}"
python scripts/stage4_falsification.py "$2" | tee results/revision/stress.log
python -m pytest -q
python experiments/falsification/test_falsification_integrity.py
