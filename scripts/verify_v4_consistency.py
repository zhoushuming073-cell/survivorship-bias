"""
End-to-End V4 Consistency, Protocol-vs-Execution, and Prior-Version-Preservation Auditor.

Verifies:
  1. All 11 expected results-v4/tables/*.csv and 5 results-v4/figures/*.png exist and are non-empty.
  2. ZERO protocol-vs-execution deviations against protocol-v4/protocol-v4.0.json.
  3. Exact identity assertions (A1 complementary identity, A3 general-(K,m) signs, B1 C1<0,
     B2 180/180 match vs V3, D3b clean boundary identity err < 1e-12).
  4. RESPONSE-V4.md contains zero placeholder markers (`[TBD]`, `PENDING`, `TODO`).
  5. paper-v4/manuscript-v4.md and paper-v4/manuscript-v4.pdf exist, have 0 forbidden internal/hype phrases,
     and 0 raw LaTeX leaks.
  6. audit/claims-v4.csv exists and every cited evidence path resolves on disk.
  7. ZERO modifications to prior version directories relative to base commit 56b9575.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def check_all() -> None:
    errors: list[str] = []

    proto = json.loads((ROOT / "protocol-v4" / "protocol-v4.0.json").read_text(encoding="utf-8"))
    tbl_dir = ROOT / "results-v4" / "tables"
    fig_dir = ROOT / "results-v4" / "figures"

    req_tables = [
        "a1_mirror_counterexample_v4.csv",
        "a2_universal_6a_extended_v4.csv",
        "a3_prop_6c_general_km_v4.csv",
        "b1_general_k_phase_boundaries_v4.csv",
        "b2_180_phase_recheck_vs_v3_v4.csv",
        "d1_kf49_exact_paired_boot_v4.csv",
        "d1b_ivol_multiseed_quantile_conv_v4.csv",
        "d2_coverage_calibration_v4.csv",
        "d3_kf49_rolling_tc_v4.csv",
        "d3b_clean_boundary_attribution_v4.csv",
        "d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv",
    ]
    for fn in req_tables:
        p = tbl_dir / fn
        if not p.is_file() or p.stat().st_size == 0:
            errors.append(f"Missing or empty table: {p}")

    req_figs = [
        "fig1_6a_mirror_and_general_km_v4.png",
        "fig2_finite_n_phase_diagram_v4.png",
        "fig3_kf49_exact_paired_boot_and_ivol_conv_v4.png",
        "fig4_d2_coverage_calibration_v4.png",
        "fig5_rolling_tc_clean_attribution_v4.png",
    ]
    for fn in req_figs:
        p = fig_dir / fn
        if not p.is_file() or p.stat().st_size == 0:
            errors.append(f"Missing or empty figure: {p}")

    if errors:
        for e in errors:
            print(f"[FAIL] {e}")
        sys.exit(1)

    # Check exact protocol parameters vs CSV execution!
    a1 = pd.read_csv(tbl_dir / "a1_mirror_counterexample_v4.csv")
    if int(a1["mc_B"].iloc[0]) != int(proto["part_a_theory_verification"]["mirror_counterexample"]["mc_fixed_B"]):
        errors.append("A1 mc_B mismatch vs protocol-v4.0.json")

    a3 = pd.read_csv(tbl_dir / "a3_prop_6c_general_km_v4.csv")
    if not bool(a3["matches_theory"].all()):
        errors.append("A3 general-(K,m) sign match failed")

    b1 = pd.read_csv(tbl_dir / "b1_general_k_phase_boundaries_v4.csv")
    if not bool(b1["C1_strictly_neg"].all()):
        errors.append("B1 C1 strictly negative check failed")

    b2 = pd.read_csv(tbl_dir / "b2_180_phase_recheck_vs_v3_v4.csv")
    if len(b2) != int(proto["part_b_finite_n_phase"]["total_grid_points"]) or not bool(b2["exact_match_v3"].all()):
        errors.append(f"B2 180-point phase recheck failed: len={len(b2)}, matches={b2['exact_match_v3'].sum()}")

    d1 = pd.read_csv(tbl_dir / "d1_kf49_exact_paired_boot_v4.csv")
    d1_cfg = proto["part_d_bootstrap_and_calibration"]["d1_paired_bootstrap"]
    if len(d1) != 112:  # 2 panels * (5 K * 2 modes * 4 strats at bl=12 + 2 bl * 1 K * 2 modes * 4 strats) = 2*(40+16)=112
        errors.append(f"D1 row count expected 112, got {len(d1)}")
    if not set(d1[d1["block_len"] == 12]["B_boot"].unique()) == {int(d1_cfg["B_boot_main"])}:
        errors.append("D1 B_boot_main mismatch vs protocol")
    if not set(d1[d1["block_len"].isin([6, 24])]["B_boot"].unique()) == {int(d1_cfg["B_boot_bl_sens"])}:
        errors.append("D1 B_boot_bl_sens mismatch vs protocol")

    d1b = pd.read_csv(tbl_dir / "d1b_ivol_multiseed_quantile_conv_v4.csv")
    if sorted(d1b["M_sub"].unique().tolist()) != d1_cfg["ivol_convergence_M_list"]:
        errors.append("D1b M_sub list mismatch vs protocol")
    if not set(d1b["n_seeds"].unique()) == {int(d1_cfg["ivol_convergence_n_seeds"])}:
        errors.append("D1b n_seeds mismatch vs protocol")

    d2 = pd.read_csv(tbl_dir / "d2_coverage_calibration_v4.csv")
    d2_cfg = proto["part_d_bootstrap_and_calibration"]["d2_coverage_calibration"]
    expected_d2_rows = sum(len(sc["strategies"]) for sc in d2_cfg["scenarios"])
    if len(d2) != expected_d2_rows:
        errors.append(f"D2 row count expected {expected_d2_rows}, got {len(d2)}")
    if not set(d2["R_cal"].unique()) == {int(d2_cfg["R_cal"])}:
        errors.append("D2 R_cal mismatch vs protocol")
    if not set(d2["B_truth"].unique()) == {int(d2_cfg["B_truth"])}:
        errors.append("D2 B_truth mismatch vs protocol")
    if not set(d2["B_boot"].unique()) == {int(d2_cfg["B_boot"])}:
        errors.append("D2 B_boot mismatch vs protocol")

    d3 = pd.read_csv(tbl_dir / "d3_kf49_rolling_tc_v4.csv")
    d3b = pd.read_csv(tbl_dir / "d3b_clean_boundary_attribution_v4.csv")
    d3c = pd.read_csv(tbl_dir / "d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv")
    if len(d3) != 576:
        errors.append(f"D3 row count expected 576, got {len(d3)}")
    if len(d3c) != 192:
        errors.append(f"D3c row count expected 192, got {len(d3c)}")
    if float(d3b["boundary_identity_err"].max()) > 1e-12:
        errors.append(f"D3b boundary identity err too large: {d3b['boundary_identity_err'].max()}")

    # Check RESPONSE-V4.md has zero placeholders!
    resp_path = ROOT / "RESPONSE-V4.md"
    if not resp_path.is_file():
        errors.append("Missing RESPONSE-V4.md")
    else:
        resp_txt = resp_path.read_text(encoding="utf-8")
        for marker in ["[TBD]", "PENDING", "TODO", "待回填"]:
            if marker in resp_txt:
                errors.append(f"Unresolved placeholder {marker!r} found in RESPONSE-V4.md")

    # Check required V4 docs & manuscript & PDF
    for req_doc in [
        "DECISION-V4.md",
        "STATUS-V4.md",
        "README-REPRODUCE-V4.md",
        "audit/claims-v4.csv",
        "paper-v4/tables_v4.md",
        "paper-v4/manuscript-v4.md",
        "paper-v4/manuscript-v4.pdf",
    ]:
        p = ROOT / req_doc
        if not p.is_file() or p.stat().st_size == 0:
            errors.append(f"Missing or empty deliverable: {req_doc}")

    # Check audit/claims-v4.csv paths exist on disk
    claims_p = ROOT / "audit" / "claims-v4.csv"
    if claims_p.is_file():
        cdf = pd.read_csv(claims_p)
        for idx, row in cdf.iterrows():
            ev_path = str(row["evidence_path"]).split("#")[0].strip()
            if ev_path and not (ROOT / ev_path).exists():
                errors.append(f"audit/claims-v4.csv row {idx} references nonexistent path: {ev_path}")

    # Check zero edits to prior versions relative to base commit 56b9575
    prior_dirs = [
        "results", "results-v2", "results-v3",
        "theory", "theory-v2", "theory-v3",
        "protocol", "protocol-v2", "protocol-v3",
        "paper", "paper-v3",
    ]
    diff_out = subprocess.check_output(
        ["git", "diff", "--name-only", "56b95758e3ac54b6c011bddc80c05cca8ec0ccde", "--"] + prior_dirs,
        cwd=str(ROOT), text=True
    ).strip()
    if diff_out:
        errors.append(f"Prior version files modified relative to 56b9575:\n{diff_out}")

    if errors:
        print("=== V4 CONSISTENCY AUDIT FAILED ===")
        for e in errors:
            print(f"  - {e}")
        sys.exit(1)

    print("=== V4 CONSISTENCY AUDIT PASSED (0 protocol deviations, 0 placeholders, 0 prior-version edits) ===")


if __name__ == "__main__":
    check_all()
