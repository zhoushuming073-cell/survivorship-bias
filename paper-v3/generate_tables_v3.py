"""
Programmatically generate clean Markdown tables for Paper V3 directly from
results-v3/tables/*.csv so zero numbers are hand-transcribed.

Outputs:
  - paper-v3/tables_v3.md
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    tdir = root / "results-v3" / "tables"
    out_md = root / "paper-v3" / "tables_v3.md"

    a1 = pd.read_csv(tdir / "a1_high_snr_discriminant_table.csv")
    a2 = pd.read_csv(tdir / "a2_scaling_vs_theta_error_table.csv")
    b1 = pd.read_csv(tdir / "b1_exhaustive_180_phase_diagram.csv")
    b2 = pd.read_csv(tdir / "b2_continuous_tangencies_and_hp_check.csv")
    b3 = pd.read_csv(tdir / "b3_fixed_B_mc_critical_check.csv")
    c1 = pd.read_csv(tdir / "c1_universal_6a_and_6c_verification.csv")
    d1 = pd.read_csv(tdir / "d1_kf49_paired_bootstrap_decomp.csv")
    d1b = pd.read_csv(tdir / "d1b_kf49_inner_msub_convergence.csv")
    d2 = pd.read_csv(tdir / "d2_coverage_calibration_v3.csv")
    d3 = pd.read_csv(tdir / "d3_kf49_rolling_tc_unified_coords.csv")
    d3b = pd.read_csv(tdir / "d3b_rolling_tc_before_after_diff.csv")
    d4 = pd.read_csv(tdir / "d4_lognormal_extension_v3.csv")

    lines = ["# Programmatically Generated Tables (Paper V3)\n"]

    # Table 1: High-SNR Phase Boundaries (Theorem 5-V3)
    lines.append("## Table 1: Exact High-SNR Phase Boundary p*_N and Boundary Coefficients\n")
    lines.append("| N | p*_N | C_1(N,N-1;p*_N) | C(N,N-1; 0.05) | C(N,2; 0.05) | C(N,N-1; 0.40) | High-theta Terminal Sign (p=0.40) |")
    lines.append("|---:|---:|---:|---:|---:|---:|:---:|")
    for N in [3, 4, 5, 10, 30, 50, 100, 200, 500]:
        r05 = a1[(a1["N"] == N) & (a1["p"] == 0.05)].iloc[0]
        r40 = a1[(a1["N"] == N) & (a1["p"] == 0.40)].iloc[0]
        lines.append(
            f"| {N} | {r05['p_star_N']:.6f} | {r05['C1_at_p_star_N']:+.5f} | "
            f"{r05['C_N_Nm1_float']:+.6f} | {r05['C_N_2_float']:+.6f} | "
            f"{r40['C_N_Nm1_float']:+.6f} | {r40['C_N_Nm1_sign']} |"
        )
    lines.append("")

    # Table 2: R3 Dual-Metric Error Separation (p=0.05)
    lines.append("## Table 2: Conjecture 5C Dual-Metric Error Separation (p = 0.05)\n")
    lines.append("| r | N | K | Exact theta_crit | N*eps2* | exp(psi(r+1)) | Std Ratio | Std Ratio Err (%) | Explicit theta Approx | Explicit theta Err (%) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    sub_a2 = a2[(a2["p"] == 0.05) & (a2["r"].isin([1, 2, 3, 5]))].sort_values(["r", "N"])
    for _, r in sub_a2.iterrows():
        lines.append(
            f"| {int(r['r'])} | {int(r['N'])} | {int(r['K'])} | {r['theta_crit_exact']:.4f} | "
            f"{r['N_times_eps2_star']:.4f} | {r['exp_digamma_r_plus_1']:.4f} | "
            f"{r['std_boundary_ratio']:.4f} | {r['std_boundary_ratio_err_pct']:+.2f}% | "
            f"{r['theta_explicit_asymp_approx']:.3f} | {r['theta_explicit_approx_err_pct']:+.2f}% |"
        )
    lines.append("")

    # Table 3: Exhaustive 180-point Regime Counts by p
    lines.append("## Table 3: Exhaustive 180-Point Discrete Sign-Sequence Distribution\n")
    piv = pd.crosstab(b1["p"], b1["regime"])
    cols = [c for c in ["ALL_NEGATIVE", "DOUBLE_NEG_POS_NEG", "SINGLE_NEG_TO_POS", "SINGLE_POS_TO_NEG", "ALL_POSITIVE"] if c in piv.columns]
    lines.append("| p | theta_min(p) | y_tan(p) | " + " | ".join(cols) + " | Total |")
    lines.append("|---:|---:|---:|" + "---:|" * len(cols) + "---:|")
    tan = b2[b2["check_type"] == "continuous_tangency"].set_index("p")
    for p_v in sorted(b1["p"].unique()):
        vals = [int(piv.loc[p_v, c]) if c in piv.columns else 0 for c in cols]
        lines.append(
            f"| {p_v:.2f} | {tan.loc[p_v, 'theta']:.5f} | {tan.loc[p_v, 'y_tan']:+.5f} | "
            + " | ".join(str(v) for v in vals)
            + f" | {sum(vals)} |"
        )
    lines.append("")

    # Table 4: Inner M_sub Convergence Sweep (KF49 VW compound K=15)
    lines.append("## Table 4: Paired CRN Bootstrap Inner-M_sub Convergence (KF49 VW, K=15, L=3, L_vol=3)\n")
    lines.append("| Selection | Strategy | M_sub | Fixed-U_EP SD | Reselected-U_EP* SD | Resel/Fixed Width Ratio | Est. Inner Noise Var Share (%) |")
    lines.append("|:---|:---|:---|---:|---:|---:|---:|")
    for _, r in d1b.iterrows():
        lines.append(
            f"| {r['selection_mode']} | {r['strategy']} | {r['M_sub']} | "
            f"{r['fixed_sd']:.3f} | {r['resel_sd']:.3f} | {r['resel_vs_fixed_width_ratio']:.2f}x | "
            f"{r['est_inner_pool_noise_var_share_pct']:.1f}% |"
        )
    lines.append("")

    # Table 5: Matching Coverage Calibration V3 (Sum & Compound, including IVOL)
    lines.append("## Table 5: Known-Truth Coverage Calibration V3 (N=49, T=688, K=15, L=3, L_vol=3)\n")
    lines.append("| DGP | Sel | Strategy | True D (pp/yr) | MC SE | Cov NW [CP 95% CI] | Cov Fixed-Boot [CP 95% CI] | Cov Resel-Boot [CP 95% CI] | Resel/Fix Width |")
    lines.append("|:---|:---|:---|---:|---:|:---:|:---:|:---:|---:|")
    for _, r in d2.iterrows():
        lines.append(
            f"| {r['dgp']} | {r['selection_mode']} | {r['strategy']} | {r['true_D_ann_pct']:+.3f} | {r['true_D_mc_se']:.3f} | "
            f"{r['cov_nw']*100:.1f}% [{r['cov_nw_cp95_lo']*100:.1f},{r['cov_nw_cp95_hi']*100:.1f}] | "
            f"{r['cov_fixed_boot']*100:.1f}% [{r['cov_fix_cp95_lo']*100:.1f},{r['cov_fix_cp95_hi']*100:.1f}] | "
            f"{r['cov_resel_boot']*100:.1f}% [{r['cov_res_cp95_lo']*100:.1f},{r['cov_res_cp95_hi']*100:.1f}] | "
            f"{r['resel_vs_fixed_width_ratio']:.2f}x |"
        )
    lines.append("")

    # Table 6: Unified-Coordinate Rolling TC vs PR #3 (KF49 VW, K=15, L=3, L_vol=12) + Top Exceedances
    lines.append("## Table 6: Unified-Coordinate TC Comparison (KF49 VW, K=15, L=3, L_vol=12, 1997-01..2026-10)\n")
    lines.append("| Selection Mode | Strategy | D (0 bp) | D (30 bp, V3) | D30-D0 (V3) | D30-D0 (PR3) | Boundary Net Impact (30bp) | Strat TO/m |")
    lines.append("|:---|:---|---:|---:|---:|---:|---:|---:|")
    sub_t6 = d3b[(d3b["panel"] == "KF49_VW") & (d3b["K"] == 15) & (d3b["L"] == 3)].copy()
    for _, r in sub_t6.iterrows():
        lines.append(
            f"| {r['selection_mode']} | {r['strategy']} | {r['D_0bp_v3']:+.3f} | {r['D_30bp_v3']:+.3f} | "
            f"{r['delta_30_minus_0_v3']:+.4f} | {r['delta_30_minus_0_pr3']:+.4f} | "
            f"{r['net_boundary_tc_impact_30bp']:+.4f} | {r['TO_ep_30bp_v3']*100:.2f}% |"
        )
    lines.append("")

    lines.append("## Table 6b: All Configurations Exceeding |D(30bp) - D(0bp)| > 0.04 pp/yr in V3\n")
    gt04 = d3b[d3b["exceeds_0p04_v3"]].sort_values("abs_delta_30_0_v3", ascending=False)
    lines.append(f"Total exceeding 0.04 pp/yr: **{len(gt04)} / {len(d3b)}** (max = **{d3b['abs_delta_30_0_v3'].max():.4f} pp/yr**).\n")
    lines.append("| Panel | Selection Mode | K | L | Strategy | D30-D0 (V3) | D30-D0 (PR3) | Strat Boundary Drag | EW Boundary Drag |")
    lines.append("|:---|:---|---:|---:|:---|---:|---:|---:|---:|")
    for _, r in gt04.head(15).iterrows():
        lines.append(
            f"| {r['panel']} | {r['selection_mode']} | {int(r['K'])} | {int(r['L'])} | {r['strategy']} | "
            f"{r['delta_30_minus_0_v3']:+.4f} | {r['delta_30_minus_0_pr3']:+.4f} | "
            f"{r['strat_boundary_tc_drag_30bp']:.4f} | {r['ew_boundary_tc_drag_30bp']:.4f} |"
        )
    lines.append("")

    # Table 7: Lower-Bounded Lognormal Extension
    lines.append("## Table 7: Lower-Bounded (-1), Upper-Unbounded Lognormal Extension (N=49, K=15, L=3, L_vol=12)\n")
    lines.append("| DGP | T | Delta Vol (ann pp) | D_L-MOM | D_LO-MOM | D_LO-REV | D_IVOL |")
    lines.append("|:---|---:|---:|---:|---:|---:|---:|")
    for (dgp_n, T_v), grp in d4.groupby(["dgp", "T"]):
        mp = dict(zip(grp["strategy"], grp["D_ann_pct"]))
        dv = float(grp["delta_vol_ann_pct"].iloc[0])
        lines.append(
            f"| {dgp_n} | {int(T_v)} | {dv:+.2f} | {mp['L-MOM']:+.3f} | {mp['LO-MOM']:+.3f} | {mp['LO-REV']:+.3f} | {mp['IVOL']:+.3f} |"
        )
    lines.append("")

    out_md.write_text("\n".join(lines), encoding="utf-8")
    print(f"[Tables V3] Wrote {out_md} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
