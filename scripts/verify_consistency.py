"""
Automated end-to-end consistency verifier for tables, figures, manifests, and review artifacts.

Usage:
    PYTHONPATH=. python3 scripts/verify_consistency.py --results-dir results
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.finite_n_exact import classify_ordered_k_sign_changes


def verify_e3_grouped_ordered_k(
    df_e3: pd.DataFrame,
    require_sorted_input: bool = True,
    tol: float = 1e-12,
    z_mult: float = 1.96,
) -> list[dict]:
    """
    WP-C.5 upgraded E3 verifier:
      - Groups strictly by (experiment, N, T, L, p_star, m_star, sigma, strategy).
      - Rejects missing/NaN D_mean or D_se, duplicate K, or out-of-order K (when require_sorted_input=True).
      - Excludes structural zero at K == N from internal crossing counts.
      - Respects uncertainty (CI crossing zero -> indeterminate, not spurious crossing).
    """
    group_cols = ["experiment", "N", "T", "L", "p_star", "m_star", "sigma", "strategy"]
    missing_cols = [c for c in group_cols + ["K", "D_mean", "D_se"] if c not in df_e3.columns]
    if missing_cols:
        raise ValueError(f"Missing required E3 columns: {missing_cols}")
    if df_e3[["K", "D_mean", "D_se"]].isna().any().any():
        raise ValueError("Missing/NaN values detected in E3 K, D_mean, or D_se!")

    results = []
    for keys, grp in df_e3.groupby(group_cols, sort=False):
        if not require_sorted_input:
            grp = grp.sort_values("K")
        k_vals = grp["K"].to_numpy(dtype=int)
        d_vals = grp["D_mean"].to_numpy(dtype=float)
        se_vals = grp["D_se"].to_numpy(dtype=float)
        N_val = int(keys[1])
        cl = classify_ordered_k_sign_changes(k_vals, d_vals, N=N_val, tol=tol, se=se_vals, z_mult=z_mult)
        if not cl["endpoint_zero_ok"]:
            raise ValueError(f"Non-zero structural endpoint at K=N for group {keys}")
        rec = dict(zip(group_cols, keys))
        rec.update({
            "regime": cl["regime"],
            "n_internal_crossings": cl["n_internal_crossings"],
            "indeterminate_ks": cl["indeterminate_ks"],
            "brackets": cl["brackets"],
        })
        results.append(rec)
    return results


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=str, default="results")
    args = parser.parse_args()

    res = Path(args.results_dir)
    tdir = res / "tables"
    fdir = res / "figures"
    ldir = res / "logs"

    # 1. Review CSVs
    for fn, expected_min_rows in [("review/search-log-v2.csv", 28), ("review/evidence-v2.csv", 105)]:
        p = Path(fn)
        assert p.exists(), f"Missing {fn}"
        with p.open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        assert len(rows) >= expected_min_rows, f"{fn} has {len(rows)} < {expected_min_rows}"
        for r in rows:
            assert None not in r and None not in r.values(), f"Malformed CSV row in {fn}"
    print("[OK] review/ CSVs intact")

    # 2. Required MC tables
    mc_files = [
        "mc_e1_twoperiod_theory.csv",
        "mc_e1b_fixed_threshold.csv",
        "mc_e1c_logconcave_drifts.csv",
        "mc_e2_heteroskedastic.csv",
        "mc_e3_superstar_phase.csv",
        "mc_e4_multiperiod_strategies.csv",
        "mc_e4_rank_reversals.csv",
        "mc_stress_all.csv",
        "mc_e5_independent_seed_check.csv",
        "mc_failed_p0_conjecture_p1mfp.csv",
    ]
    for fn in mc_files:
        p = tdir / fn
        assert p.exists() and p.stat().st_size > 100, f"Missing or empty MC table: {p}"

    df_e1 = pd.read_csv(tdir / "mc_e1_twoperiod_theory.csv")
    pass_rate = float(df_e1["within_theory_tol"].dropna().mean())
    assert pass_rate >= 0.95, f"E1 theory tolerance pass rate too low: {pass_rate}"
    # K = N exact zero check
    kn_e1 = df_e1[df_e1["K"] == df_e1["N"]]
    assert np.max(np.abs(kn_e1["D_mean"])) < 1e-13, "E1 K=N non-zero!"

    # Theorem 2B check: all E2 L-MOM and IVOL D_mean < 0
    df_e2 = pd.read_csv(tdir / "mc_e2_heteroskedastic.csv")
    assert (df_e2[df_e2["strategy"] == "L-MOM"]["D_mean"] < 0).all(), "E2 L-MOM violated < 0!"
    assert (df_e2[df_e2["strategy"] == "IVOL"]["D_mean"] < 0).all(), "E2 IVOL violated < 0!"

    # Upgraded WP-C.5 Theorem 5 check: grouped by (experiment, N, T, L, p_star, m_star, sigma, strategy)
    # and strictly ordered K, excluding K=N structural zero!
    df_e3 = pd.read_csv(tdir / "mc_e3_superstar_phase.csv")
    e3_summary = verify_e3_grouped_ordered_k(df_e3)
    t2_lm = [r for r in e3_summary if r["T"] == 2 and r["strategy"] == "L-MOM"]
    assert len(t2_lm) == 1 and t2_lm[0]["n_internal_crossings"] == 2, f"E3 T=2 L-MOM expected 2 internal crossings: {t2_lm}"
    assert np.max(np.abs(df_e3[df_e3["K"] == df_e3["N"]]["D_mean"])) < 1e-13, "E3 K=N non-zero!"
    print(f"[OK] MC tables verified (E1 theory pass rate={pass_rate:.1%}; E3 grouped ordered-K groups={len(e3_summary)})")

    # 3. Empirical KF49 tables & manifest (always required for results/, and checked when manifest exists in smoke)
    check_emp = (args.results_dir == "results") or (res / "data_manifest.json").exists()
    if check_emp:
        manifest_p = res / "data_manifest.json"
        assert manifest_p.exists(), f"Missing {manifest_p}"
        manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
        assert len(manifest["archive_sha256"]) == 64

        emp_files = [
            "emp_kf49_main_and_sensitivity.csv",
            "emp_kf49_rank_reversals.csv",
            "emp_kf49_formation_vs_expost_oos.csv",
            "rq4_data_feasibility_audit.csv",
        ]
        for fn in emp_files:
            p = tdir / fn
            assert p.exists() and p.stat().st_size > 100, f"Missing empirical table: {p}"
        df_emp = pd.read_csv(tdir / "emp_kf49_main_and_sensitivity.csv")
        kn_emp = df_emp[df_emp["K"] == df_emp["N"]]
        assert np.max(np.abs(kn_emp["D_mean_monthly"])) < 1e-13, "KF49 K=N non-zero!"
        print(f"[OK] Empirical KF49 tables verified ({len(df_emp)} rows)")

    # 4. Figures
    expected_figs = [
        "fig1_theory_vs_mc_refutation.png",
        "fig2_heteroskedastic_impossibility.png",
        "fig3_superstar_double_crossing.png",
        "fig4_nonmirrored_rank_reversals.png",
        "fig5_stress_tests_overview.png",
    ]
    if check_emp:
        expected_figs.append("fig6_empirical_kf49.png")
    for fn in expected_figs:
        p = fdir / fn
        assert p.exists() and p.stat().st_size > 10000, f"Missing or tiny figure: {p}"
    print(f"[OK] All {len(expected_figs)} figures verified in {fdir}")

    # 5. Logs
    log_files = list(ldir.glob("*.json"))
    assert len(log_files) >= 1, f"No JSON run logs in {ldir}"
    print(f"[OK] Run logs present: {[p.name for p in log_files]}")
    print("ALL CONSISTENCY CHECKS PASSED!")


if __name__ == "__main__":
    main()
