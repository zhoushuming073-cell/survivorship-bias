#!/usr/bin/env bash
set -euo pipefail

# V3 Full / Smoke End-to-End Reproduction Script
# Usage:
#   bash scripts/reproduce_v3.sh          # Full V3 reproduction -> results-v3/
#   bash scripts/reproduce_v3.sh --smoke  # Fast clean smoke verification -> results-v3_smoke/

MODE="${1:-full}"
if [[ "$MODE" == "--smoke" ]]; then
  OUT_BASE="results-v3_smoke"
  SMOKE_FLAG="--smoke"
  echo "=== Running V3 CLEAN SMOKE Verification -> ${OUT_BASE}/ ==="
else
  OUT_BASE="results-v3"
  SMOKE_FLAG=""
  echo "=== Running V3 FULL Reproduction -> ${OUT_BASE}/ ==="
fi

mkdir -p "${OUT_BASE}/tables" "${OUT_BASE}/figures"

echo "[1/5] Running full pytest suite (original 29 + V3 regression tests)..."
PYTHONPATH=. pytest -v

echo "[2/5] Running WP-A/B/C exhaustive finite-N, phase diagram, mpmath, fixed-B MC, and 6A/6C verification..."
PYTHONPATH=. python3 src/run_phase_diagram_v3.py --out-dir "${OUT_BASE}/tables" ${SMOKE_FLAG}

echo "[3/5] Running WP-D paired CRN bootstrap decomposition, compound/IVOL calibration, unified-coordinate rolling TC..."
PYTHONPATH=. python3 src/run_empirical_kf49_v3.py --out-dir "${OUT_BASE}/tables" ${SMOKE_FLAG}

echo "[4/5] Generating V3 figures..."
PYTHONPATH=. python3 src/plots_v3.py --tables-dir "${OUT_BASE}/tables" --fig-dir "${OUT_BASE}/figures"

if [[ "$MODE" != "--smoke" ]]; then
  echo "[5/5] Regenerating paper tables, PDF V3, and consistency checks..."
  PYTHONPATH=. python3 paper-v3/generate_tables_v3.py
  PYTHONPATH=. python3 paper-v3/build_paper_v3_pdf.py
  PYTHONPATH=. python3 scripts/verify_v3_consistency.py
else
  echo "[5/5] Smoke verification complete in ${OUT_BASE}/"
fi
