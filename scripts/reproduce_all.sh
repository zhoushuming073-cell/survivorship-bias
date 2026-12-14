#!/usr/bin/env bash
set -euo pipefail

MODE="${1:---smoke}"
echo "============================================================"
echo "Survivorship Bias & Ex-Post Selection Reproducibility Runner"
echo "Mode: ${MODE}"
echo "============================================================"

echo "[1/5] Running mandatory invariant & pipeline unit tests..."
PYTHONPATH=. pytest -v

if [[ "${MODE}" == "--smoke" ]]; then
  echo "[2/5] Running smoke Monte Carlo suite (configs/exp_smoke.yaml)..."
  PYTHONPATH=. python3 -m src.run_mc --config configs/exp_smoke.yaml
  echo "[3/5] Running smoke Kenneth French 49-Industry validation (configs/exp_empirical_kf49_smoke.yaml)..."
  PYTHONPATH=. python3 -m src.run_empirical_kf49 --config configs/exp_empirical_kf49_smoke.yaml
  echo "[4/5] Generating figures in results_smoke/figures/..."
  PYTHONPATH=. python3 -m src.plots --results-dir results_smoke
  echo "[5/5] Verifying end-to-end consistency on results_smoke/..."
  PYTHONPATH=. python3 scripts/verify_consistency.py --results-dir results_smoke
  echo "SMOKE REPRODUCTION COMPLETE (see results_smoke/)."
elif [[ "${MODE}" == "--full" ]]; then
  echo "[2/5] Running full pre-registered Monte Carlo suite (configs/exp_main_v1.yaml)..."
  PYTHONPATH=. python3 -m src.run_mc --config configs/exp_main_v1.yaml
  echo "[3/5] Running full Kenneth French 49-Industry empirical validation (configs/exp_empirical_kf49.yaml)..."
  PYTHONPATH=. python3 -m src.run_empirical_kf49 --config configs/exp_empirical_kf49.yaml
  echo "[4/5] Generating publication figures in results/figures/..."
  PYTHONPATH=. python3 -m src.plots --results-dir results
  echo "[5/5] Verifying end-to-end consistency on results/..."
  PYTHONPATH=. python3 scripts/verify_consistency.py --results-dir results
  echo "FULL REPRODUCTION COMPLETE (see results/)."
else
  echo "Usage: bash scripts/reproduce_all.sh [--smoke | --full]"
  exit 1
fi
