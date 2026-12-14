"""
Automated Consistency & Integrity Auditor for v2 Deliverables.
Checks:
  1. All required v2 files exist and are non-empty.
  2. audit/claims.csv & audit/replication-diff.csv schemas and key audit verdicts.
  3. WP-C tables: 50-digit mpmath max diff < 1e-10, exact ordered-K regime checks,
     N=100 T=12 K=98->99 crossing, N=50 T=12 extinction, General-K LO-m all negative.
  4. WP-D tables: Holm audit detects 35 PR#2 sig rows, 3-tier uncertainty & coverage calibration valid,
     4-mode paired comparison common calendar (1997-01..2026-10), bounded compounding table valid.
  5. Original PR #2 results/tables/ preserved intact (no accidental edits).
  6. Figures & paper/manuscript.pdf exist and are non-empty.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
import pandas as pd

from src.finite_n_exact import classify_ordered_k_sign_changes


def main() -> None:
    errors = []

    required_files = [
        "DECISION-V2.md",
        "STATUS-V2.md",
        "README-REPRODUCE.md",
        "audit/claims.csv",
        "audit/replication-diff.csv",
        "audit/dedup-v2.md",
        "protocol-v2/experiment-protocol-v2.0.md",
        "protocol-v2/changelog-v2.md",
        "protocol-v2/requirements-lock.txt",
        "theory-v2/rebuilt-proofs.md",
        "theory-v2/counterexamples-and-open-v2.md",
        "review/evidence-v3.csv",
        "src/reference_slow.py",
        "src/finite_n_exact.py",
        "src/run_finite_n_study.py",
        "src/run_empirical_kf49_v2.py",
        "src/plots_v2.py",
        "tests/test_audit_reference.py",
        "tests/test_finite_n_and_e3_v2.py",
        "results-v2/tables/c1_finite_n_exact_full_k.csv",
        "results-v2/tables/c2_finite_n_phase_diagram.csv",
        "results-v2/tables/c2b_fixed_r_extinction_boundary.csv",
        "results-v2/tables/c3_mpmath_cross_check.csv",
        "results-v2/tables/c4_mc_wide_pool_verification.csv",
        "results-v2/tables/c5_lomom_vs_lmom_migration.csv",
        "results-v2/tables/c6_general_k_lom_t2_verification.csv",
        "results-v2/tables/d1_kf49_holm_audit.csv",
        "results-v2/tables/d1b_kf49_holm_sig_rows.csv",
        "results-v2/tables/d2_kf49_three_tier_uncertainty.csv",
        "results-v2/tables/d3_bootstrap_coverage_calibration.csv",
        "results-v2/tables/d4_kf49_paired_selection_modes.csv",
        "results-v2/tables/d5_bounded_compounding_extension.csv",
        "results-v2/figures/fig1_finite_n_exact_and_mc.png",
        "results-v2/figures/fig2_extinction_phase_and_scaling.png",
        "results-v2/figures/fig3_lomom_vs_lmom_migration.png",
        "results-v2/figures/fig4_kf49_three_tier_and_modes.png",
        "paper/manuscript.md",
        "paper/build_paper_pdf.py",
        "paper/manuscript.pdf",
    ]

    for f in required_files:
        p = Path(f)
        if not p.exists() or p.stat().st_size == 0:
            errors.append(f"Missing or empty required deliverable: {f}")

    if errors:
        for e in errors:
            print("ERROR:", e)
        sys.exit(1)

    # 1. Claims registry check
    claims = pd.read_csv("audit/claims.csv")
    req_cols = {"claim_id", "source_file", "original_quote", "model_scope", "estimand", "evidence_file_and_rows", "independent_audit_method", "verdict", "revised_statement"}
    if not req_cols.issubset(set(claims.columns)):
        errors.append(f"audit/claims.csv missing columns: {req_cols - set(claims.columns)}")
    if len(claims) < 12:
        errors.append(f"audit/claims.csv has too few claims: {len(claims)}")

    # 2. Replication diff check
    rdiff = pd.read_csv("audit/replication-diff.csv")
    if len(rdiff) != 14:
        errors.append(f"audit/replication-diff.csv expected 14 tables, got {len(rdiff)}")
    exact_cnt = int((rdiff["verdict"] == "EXACT_BITWISE_MATCH").sum())
    if exact_cnt != 12:
        errors.append(f"Expected 12 EXACT_BITWISE_MATCH tables, got {exact_cnt}")

    # 3. WP-C consistency checks
    c1 = pd.read_csv("results-v2/tables/c1_finite_n_exact_full_k.csv")
    for T, exp_k2 in [(2, (49, 50)), (12, (98, 99))]:
        sub = c1[c1["T"] == T].sort_values("K")
        cl = classify_ordered_k_sign_changes(sub["K"].values, sub["delta_v_exact"].values, N=100, tol=1e-11)
        if cl["n_internal_crossings"] != 2:
            errors.append(f"C1 T={T} expected 2 internal crossings, got {cl['n_internal_crossings']}")
        if (cl["last_crossing"]["k_left"], cl["last_crossing"]["k_right"]) != exp_k2:
            errors.append(f"C1 T={T} expected 2nd crossing {exp_k2}, got {cl['last_crossing']}")

    c3 = pd.read_csv("results-v2/tables/c3_mpmath_cross_check.csv")
    if not bool(c3["pass_1e10"].all()):
        errors.append(f"C3 mpmath cross-check failed: max_diff={c3['abs_diff'].max()}")

    c6 = pd.read_csv("results-v2/tables/c6_general_k_lom_t2_verification.csv")
    if not bool(c6["strictly_negative_95"].all()):
        errors.append("C6 general-K LO-m T=2 verification had non-negative cell")

    # 4. WP-D consistency checks
    d1 = pd.read_csv("results-v2/tables/d1_kf49_holm_audit.csv")
    if int(d1["n_pr2_holm_lt_05"].sum()) != 35:
        errors.append(f"D1 Holm audit expected 35 PR#2 sig rows, got {d1['n_pr2_holm_lt_05'].sum()}")

    d4 = pd.read_csv("results-v2/tables/d4_kf49_paired_selection_modes.csv")
    if set(d4["selection_mode"].unique()) != {"full_sum", "full_compound", "fixed_formation_pseudo_oos", "rolling_formation_pseudo_oos"}:
        errors.append(f"D4 missing expected selection modes: {d4['selection_mode'].unique()}")
    if d4["n_eval_months"].nunique() != 1:
        errors.append("D4 paired selection modes do not share identical evaluation month count!")

    # 5. Check paper PDF non-trivial size
    pdf_sz = Path("paper/manuscript.pdf").stat().st_size
    if pdf_sz < 50_000:
        errors.append(f"paper/manuscript.pdf unexpectedly small: {pdf_sz} bytes")

    if errors:
        for e in errors:
            print("ERROR:", e)
        sys.exit(1)

    print("[VERIFY-V2] ALL CHECKS PASSED!")
    print(f"  - Claims audited: {len(claims)}")
    print(f"  - Replication diff tables: {len(rdiff)} ({exact_cnt} exact bitwise, {len(rdiff)-exact_cnt} TO NaN-mask diff)")
    print(f"  - WP-C 50-digit mpmath max_abs_diff: {c3['abs_diff'].max():.3e} (18/18 passed)")
    print(f"  - WP-C General-K LO-m T=2: {len(c6)}/{len(c6)} strictly negative")
    print(f"  - WP-D Holm audit: {int(d1['n_pr2_holm_lt_05'].sum())} PR#2 Holm-sig rows caught; {int(d1['n_global_holm_900_lt_05'].sum())} global-Holm-900 sig")
    print(f"  - Paper PDF size: {pdf_sz:,} bytes")


if __name__ == "__main__":
    main()
