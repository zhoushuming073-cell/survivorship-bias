#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
out=${1:?Pass a new directory outside the checkout}
mkdir "$out"
out=$(cd "$out" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$root"
python test_v6.py -v
python check.py --out "$out/endpoint.csv" --workers "${WORKERS:-2}"
python verify.py "$out/endpoint.csv"
