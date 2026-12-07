#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
mkdir -p data/cache results/refocus
cp experiments/claim2_matched/{prepare,run}.py data/cache/
python data/cache/prepare.py "${1:?Data.zip}"
python -u scripts/refocus.py "$1" "${2:?Hall CSV}" "${3:?Zenodo archive}"
python scripts/refocus_summary.py
python scripts/refocus_patterns.py
python -m pytest -q scripts/test_refocus.py
