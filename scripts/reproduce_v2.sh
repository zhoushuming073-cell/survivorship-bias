#!/usr/bin/env bash
set -euo pipefail

# One-click reproduction script for v2 Finite-Sample Audit, Theory Verification,
# WP-C Finite-N Double Crossing & LO-MOM Study, WP-D KF49 3-Tier Re-Evaluation,
# Figures, Consistency Checks, and Candidate Paper PDF Build.
#
# Usage:
#   bash scripts/reproduce_v2.sh --smoke    # Fast clean-environment smoke verification (~25s)
#   bash scripts/reproduce_v2.sh --full     # Full v2 research pipeline + paper PDF

MODE="${1:---smoke}"
export PYTHONPATH=.

echo "=== [reproduce_v2.sh] Mode: ${MODE} ==="
echo "Python: $(python3 --version)"
echo "Git HEAD: $(git rev-parse --short HEAD)"

echo "--- [1/5] Running full pytest suite (original + WP-A slow ref + WP-B/C v2 tests) ---"
pytest -v

if [[ "${MODE}" == "--smoke" ]]; then
  OUT_DIR="results-v2_smoke"
  mkdir -p "${OUT_DIR}/tables" "${OUT_DIR}/figures" "${OUT_DIR}/logs"
  echo "--- [2/5] Running WP-C finite-N & LO-MOM study (smoke) ---"
  python3 -u -m src.run_finite_n_study --config configs/exp_finite_n_v2.yaml --out-dir "${OUT_DIR}/tables" --smoke
  echo "--- [3/5] Running WP-D KF49 re-evaluation & bounded compounding (smoke) ---"
  python3 -u -m src.run_empirical_kf49_v2 --out-dir "${OUT_DIR}/tables" --smoke
  echo "--- [4/5] Verifying v2 consistency against committed results-v2/ & audit/claims.csv ---"
  python3 -u scripts/verify_v2_consistency.py
  echo "--- [5/5] Verifying candidate paper PDF build ---"
  python3 -u paper/build_paper_pdf.py
  rm -rf "${OUT_DIR}"
  echo "=== [reproduce_v2.sh --smoke] ALL CHECKS PASSED ==="
elif [[ "${MODE}" == "--full" ]]; then
  echo "--- [2/5] Running WP-C finite-N & LO-MOM study (full) ---"
  python3 -u -m src.run_finite_n_study --config configs/exp_finite_n_v2.yaml --out-dir results-v2/tables
  echo "--- [3/5] Running WP-D KF49 re-evaluation & bounded compounding (full) ---"
  python3 -u -m src.run_empirical_kf49_v2 --out-dir results-v2/tables --stages d1,d2
  python3 -u -m src.run_empirical_kf49_v2 --out-dir results-v2/tables --stages d3,d4,d5
  echo "--- [4/5] Generating publication figures (results-v2/figures/) & paper tables ---"
  python3 -u -m src.plots_v2
  python3 -u paper/generate_tables_v2.py
  echo "--- [5/5] Verifying consistency & building paper/manuscript.pdf ---"
  python3 -u scripts/verify_v2_consistency.py
  python3 -u paper/build_paper_pdf.py
  echo "=== [reproduce_v2.sh --full] ALL OUTPUTS REPRODUCED & VERIFIED ==="
else
  echo "Unknown mode: ${MODE}. Use --smoke or --full." >&2
  exit 1
fi
