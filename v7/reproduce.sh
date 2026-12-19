#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p results
python src/test_optimal.py > results/optimal_check.txt
python src/edge.py
python src/haar_check.py > results/haar_check.txt
python src/haar.py
python src/haar_reference.py > results/haar_reference.csv
python src/sharp.py
python src/checksharp.py
python src/checksharp_repeat.py
python src/figures.py
if [[ ${1:-} != --numeric-only ]]; then
  (cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex)
fi

