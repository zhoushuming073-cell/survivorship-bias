# Reproducing V3 Results (PR #3 Major Revision)

This document explains how to reproduce all V3 mathematical checks, exhaustive 180-point phase diagrams, fixed-sample-size Monte Carlo validations, paired CRN bootstrap variance decompositions, compound/IVOL coverage calibrations, unified-coordinate cross-window rolling transaction cost tables, figures, and Paper V3 PDF from scratch.

All prior versions (`results/`, `results-v2/`, `theory/`, `theory-v2/`, `protocol/`, `protocol-v2/`, `paper/`) are preserved untouched alongside the V3 outputs (`results-v3/`, `theory-v3/`, `protocol-v3/`, `paper-v3/`).

## 1. Environment & Data Integrity
- Tested environment: `Python 3.12.16`, `NumPy 2.5.5`, `SciPy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `mpmath 1.4.1`, `weasyprint 70.0`, `pytest 9.2.0` (exact freeze in [requirements-lock.txt](protocol-v3/requirements-lock.txt)).
- Local Kenneth French 49 Industry Portfolios data (identical to PR #2 & PR #3, verified via SHA-256):
  - `data/raw/49_Industry_Portfolios_CSV.zip`: `13935b0f6e099f8c37561e111a9c4c4e8658b9be53e52db540f96ff3c8c1522e`
  - `data/processed/kf49_vw_monthly.csv`: `e28b6bd8d3a5f5c566b1c7b709aaae08990a3a25d277296805934088e6e757db`
  - `data/processed/kf49_ew_monthly.csv`: `88451aa389d0e5f3ab687dbbee29a2fd1a7e8ea97225cd8602dc3793a861273c`
  - If `data/` is absent in a fresh clone, run `PYTHONPATH=. python3 src/fetch_kf49.py` first.

## 2. Quick Clean Smoke Verification (~30 seconds)
Runs the entire pytest suite (original 29 tests + V3 regression suite) plus smoke-scale executions into `results-v3_smoke/` without modifying `results-v3/`:
```bash
bash scripts/reproduce_v3.sh --smoke
```

## 3. Full End-to-End V3 Reproduction (~4–5 minutes)
```bash
bash scripts/reproduce_v3.sh
```

Or step-by-step:
```bash
# 1. Run all unit & regression tests (including R1–R6 regression guards)
PYTHONPATH=. pytest -v

# 2. WP-A/B/C: Exact high-SNR discriminants, R3 error separation, exhaustive 180-point
#    all-K phase diagram, 50-digit mpmath checks, fixed-B=200k MC, Universal 6A & 6C
PYTHONPATH=. python3 src/run_phase_diagram_v3.py --out-dir results-v3/tables

# 3. WP-D: Paired CRN bootstrap decomposition, M_sub convergence sweep, compound/IVOL
#    coverage calibration, unified-coordinate cross-window rolling TC, lognormal extension
PYTHONPATH=. python3 src/run_empirical_kf49_v3.py --out-dir results-v3/tables

# 4. Generate all V3 figures (with zero-conflict Figure 2 node verification)
PYTHONPATH=. python3 src/plots_v3.py --tables-dir results-v3/tables --fig-dir results-v3/figures

# 5. Generate Markdown tables, build Paper V3 PDF, and run consistency verification
PYTHONPATH=. python3 paper-v3/generate_tables_v3.py
PYTHONPATH=. python3 paper-v3/build_paper_v3_pdf.py
PYTHONPATH=. python3 scripts/verify_v3_consistency.py
```

## 4. Key V3 Deliverables Map
- **Point-by-Point Peer Review Response**: `RESPONSE.md`
- **One-Page Final Decision**: `DECISION-V3.md`
- **Execution Status & Artifact Inventory**: `STATUS-V3.md`
- **Frozen Protocol & Changelog**: `protocol-v3/experiment-protocol-v3.0.md`, `protocol-v3/changelog-v3.md`
- **Rebuilt Zero-Gap Proofs & Counterexample Register**: `theory-v3/rebuilt-proofs-v3.md`, `theory-v3/counterexamples-and-open-v3.md`
- **Machine-Readable V3 Tables & Figures**: `results-v3/tables/`, `results-v3/figures/`
- **Paper V3 Source & Rendered PDF**: `paper-v3/manuscript-v3.md`, `paper-v3/manuscript-v3.pdf`
- **Claim-to-Evidence Audit Matrix**: `audit/claims-v3.csv`
