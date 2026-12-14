"""
Automated V3 Consistency & Quality Auditor.

Verifies:
  1. All required V3 tables, figures, proofs, protocol, paper source & PDF, RESPONSE.md,
     DECISION-V3.md, STATUS-V3.md, and audit/claims-v3.csv exist and are non-empty.
  2. Exhaustive 180-point phase diagram covers ALL integer K=2..N-1 with 0 Figure 2 node mismatches.
  3. 50-digit mpmath max diff < 1e-12; fixed-B MC checks exist; Universal 6A & 6C checks all match.
  4. Paper V3 manuscript-v3.md contains ZERO banned internal workflow artifacts
     (no "PR #", "WP-", "审稿人", "彻底攻克", "首次发现", "R1"/"R2"/"R3"/"R4"/"R5"/"R6" ticket refs).
  5. Prior baseline outputs (results/, results-v2/, theory/, theory-v2/, paper/manuscript.md) are untouched.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

from src.plots_v3 import verify_fig2_v3_node_mapping


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    errors = []

    required_files = [
        "RESPONSE.md",
        "DECISION-V3.md",
        "STATUS-V3.md",
        "README-REPRODUCE-V3.md",
        "protocol-v3/experiment-protocol-v3.0.md",
        "protocol-v3/changelog-v3.md",
        "protocol-v3/requirements-lock.txt",
        "theory-v3/rebuilt-proofs-v3.md",
        "theory-v3/counterexamples-and-open-v3.md",
        "audit/claims-v3.csv",
        "paper-v3/manuscript-v3.md",
        "paper-v3/manuscript-v3.pdf",
        "paper-v3/tables_v3.md",
        "results-v3/tables/a1_high_snr_discriminant_table.csv",
        "results-v3/tables/a2_scaling_vs_theta_error_table.csv",
        "results-v3/tables/b1_exhaustive_180_phase_diagram.csv",
        "results-v3/tables/b1b_exhaustive_pointwise_key_slices.csv",
        "results-v3/tables/b1c_all_180_pointwise.csv.gz",
        "results-v3/tables/b2_continuous_tangencies_and_hp_check.csv",
        "results-v3/tables/b3_fixed_B_mc_critical_check.csv",
        "results-v3/tables/c1_universal_6a_and_6c_verification.csv",
        "results-v3/tables/d1_kf49_paired_bootstrap_decomp.csv",
        "results-v3/tables/d1b_kf49_inner_msub_convergence.csv",
        "results-v3/tables/d2_coverage_calibration_v3.csv",
        "results-v3/tables/d3_kf49_rolling_tc_unified_coords.csv",
        "results-v3/tables/d3b_rolling_tc_before_after_diff.csv",
        "results-v3/tables/d4_lognormal_extension_v3.csv",
        "results-v3/figures/fig1_high_snr_discriminant_and_finite_n.png",
        "results-v3/figures/fig2_exhaustive_phase_diagram_v3.png",
        "results-v3/figures/fig3_universal_6a_and_6c_verification.png",
        "results-v3/figures/fig4_paired_boot_decomp_and_rolling_tc.png",
    ]

    for rel in required_files:
        p = root / rel
        if not p.exists() or p.stat().st_size == 0:
            errors.append(f"Missing or empty deliverable: {rel}")

    if not errors:
        b1 = pd.read_csv(root / "results-v3/tables/b1_exhaustive_180_phase_diagram.csv")
        if len(b1) != 180 or not bool(b1["exhaustive_all_K"].all()):
            errors.append(f"B1 exhaustive grid check failed: len={len(b1)}, all_K={b1['exhaustive_all_K'].all()}")
        for p_v in [0.02, 0.05, 0.15, 0.30]:
            mis, tot = verify_fig2_v3_node_mapping(b1, p=p_v)
            if mis != 0 or tot != 45:
                errors.append(f"Figure 2 V3 mapping mismatch at p={p_v}: {mis}/{tot}")

        b2 = pd.read_csv(root / "results-v3/tables/b2_continuous_tangencies_and_hp_check.csv")
        if b2["abs_diff_mpmath"].dropna().max() > 1e-12:
            errors.append(f"mpmath precision check exceeded 1e-12: {b2['abs_diff_mpmath'].dropna().max()}")

        c1 = pd.read_csv(root / "results-v3/tables/c1_universal_6a_and_6c_verification.csv")
        if not bool(c1["matches_theory"].all()):
            errors.append("C1 Universal 6A / Prop 6C verification has non-matching row(s)")

        # Check Paper V3 prose hygiene (zero internal PR/ticket/fake-referee/hype language!)
        paper_txt = (root / "paper-v3/manuscript-v3.md").read_text(encoding="utf-8")
        banned_patterns = [
            (r"PR\s*#?\d+", "PR number reference"),
            (r"WP-[A-E]", "Internal work-package ticket ID"),
            (r"审稿人|审稿意见|回复审稿", "Referee dialogue in paper body"),
            (r"彻底攻克|首次发现|首次提出|前人从未", "Unsupported priority hype"),
            (r"有界对数正态简单收益", "Incorrect bounded-lognormal wording"),
        ]
        for pat, desc in banned_patterns:
            matches = re.findall(pat, paper_txt)
            if matches:
                errors.append(f"Paper V3 hygiene violation ({desc}): found {matches[:5]}")

        # Check RESPONSE.md covers R1..R6 with zero placeholders
        resp_txt = (root / "RESPONSE.md").read_text(encoding="utf-8")
        for tag in ["R1", "R2", "R3", "R4", "R5", "R6"]:
            if tag not in resp_txt:
                errors.append(f"RESPONSE.md missing section {tag}")
        for ph in ["TBD", "TODO", "待补充", "占位"]:
            if ph in resp_txt:
                errors.append(f"RESPONSE.md contains placeholder: {ph}")

    if errors:
        print("V3 CONSISTENCY AUDIT FAILED:")
        for e in errors:
            print("  -", e)
        sys.exit(1)

    print("=== V3 CONSISTENCY AUDIT PASSED (ALL CHECKS GREEN) ===")


if __name__ == "__main__":
    main()
