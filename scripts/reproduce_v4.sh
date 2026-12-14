#!/usr/bin/env bash
# End-to-end deterministic reproduction pipeline for V4 (protocol-v4/protocol-v4.0.json).
# Usage:
#   bash scripts/reproduce_v4.sh --smoke    # Fast end-to-end verification in results-v4_smoke/
#   bash scripts/reproduce_v4.sh --full     # Full protocol-v4.0.json reproduction in results-v4/

set -euo pipefail

MODE="${1:---smoke}"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"
export PYTHONPATH="$ROOT_DIR"

echo "=== V4 Reproduction Pipeline (mode=${MODE}) ==="
python3 --version

if [[ "$MODE" == "--smoke" ]]; then
    OUT_BASE="results-v4_smoke"
    rm -rf "$OUT_BASE"
    mkdir -p "$OUT_BASE/tables" "$OUT_BASE/figures"

    echo "[1/4] Running full pytest suite..."
    pytest -q

    echo "[2/4] Running Part A & Part B theory/phase verification (smoke)..."
    python3 -u src/run_phase_diagram_v4.py --out-dir "$OUT_BASE/tables" --smoke

    echo "[3/4] Running Part C & Part D empirical & calibration suite (smoke)..."
    python3 -u src/run_empirical_kf49_v4.py --out-dir "$OUT_BASE/tables" --stages d1,d2,d3 --smoke

    echo "[4/4] Generating V4 figures from smoke tables..."
    python3 -u src/plots_v4.py --tables-dir "$OUT_BASE/tables" --out-dir "$OUT_BASE/figures" --smoke

    echo "=== V4 SMOKE REPRODUCTION PASSED (${OUT_BASE}/) ==="
elif [[ "$MODE" == "--full" ]]; then
    OUT_BASE="results-v4"
    mkdir -p "$OUT_BASE/tables" "$OUT_BASE/figures"

    echo "[1/6] Running full pytest suite..."
    pytest -v

    echo "[2/6] Running Part A & Part B full theory & 31,320-point phase recheck..."
    python3 -u src/run_phase_diagram_v4.py --out-dir "$OUT_BASE/tables"

    echo "[3/6] Running Part C & Part D full KF49 empirical & 6-scenario D2 calibration..."
    python3 -u src/run_empirical_kf49_v4.py --out-dir "$OUT_BASE/tables" --stages d1,d2,d3

    echo "[4/6] Generating V4 publication figures & verifying rendered Fig 2 nodes..."
    python3 -u src/plots_v4.py --tables-dir "$OUT_BASE/tables" --out-dir "$OUT_BASE/figures"

    echo "[5/6] Regenerating programmatic tables & PDF..."
    python3 -u paper-v4/generate_tables_v4.py
    python3 -u paper-v4/build_paper_v4_pdf.py

    echo "[6/6] Running full cross-file consistency audit..."
    python3 -u scripts/verify_v4_consistency.py

    echo "=== V4 FULL REPRODUCTION PASSED ==="
else
    echo "Usage: bash scripts/reproduce_v4.sh [--smoke | --full]" >&2
    exit 2
fi
