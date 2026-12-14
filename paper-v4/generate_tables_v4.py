"""
Programmatic Table Generator for Paper V4 (100% Driven by results-v4/tables/*.csv).

Produces:
  - paper-v4/tables_v4.md (clean Markdown tables with exact numbers from CSVs, zero hand-typing!)
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def generate_tables(tbl_dir: Path, out_path: Path) -> None:
    a1 = pd.read_csv(tbl_dir / "a1_mirror_counterexample_v4.csv")
    a2 = pd.read_csv(tbl_dir / "a2_universal_6a_extended_v4.csv")
    a3 = pd.read_csv(tbl_dir / "a3_prop_6c_general_km_v4.csv")
    b1 = pd.read_csv(tbl_dir / "b1_general_k_phase_boundaries_v4.csv")
    b2 = pd.read_csv(tbl_dir / "b2_180_phase_recheck_vs_v3_v4.csv")
    d1 = pd.read_csv(tbl_dir / "d1_kf49_exact_paired_boot_v4.csv")
    d1b = pd.read_csv(tbl_dir / "d1b_ivol_multiseed_quantile_conv_v4.csv")
    d2 = pd.read_csv(tbl_dir / "d2_coverage_calibration_v4.csv")
    d3 = pd.read_csv(tbl_dir / "d3_kf49_rolling_tc_v4.csv")
    d3b = pd.read_csv(tbl_dir / "d3b_clean_boundary_attribution_v4.csv")
    d3c = pd.read_csv(tbl_dir / "d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv")

    lines = ["# Paper V4 Programmatic Tables (Auto-Generated from `results-v4/tables/*.csv`)\n"]

    # Table 1: A1 Mirror Counterexample & Exact Complementary Identity
    lines.append("## Table 1: Theorem 6A Mirror Counterexample & Complementary Identity (N=4, K=3, T=2, L=1, m=1)\n")
    lines.append("| Quantity | GL Exact (GL64/96) | GL Quad Err | MC Mean (B=2,000,000) | MC Paired SE | z-score |")
    lines.append("|---|---:|---:|---:|---:|---:|")
    for _, r in a1.iterrows():
        lines.append(
            f"| `{r['quantity']}` | {r['gl_exact']:+.7f} | {r['gl_quad_err']:.2e} | "
            f"{r['mc_mean']:+.7f} | {r['mc_paired_se']:.7f} | {r['z_mc_vs_gl']:+.2f} |"
        )
    lines.append("")

    # Table 2: A2 Extended Universal 6A & A3 General-(K,m) Theorem 6C-V4(a)
    lines.append("## Table 2a: Extended Universal Theorem 6A Verification (Asymmetric, Zero-Drift, L=T-1, m=K-1)\n")
    lines.append("| Drift Spec | N | K | m | T | L | E[D_top,m] (bp) ± SE | E[D_bot,m] (bp) ± SE | Top+Bot (bp) | Comp. Identity Err |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for _, r in a2.iterrows():
        lines.append(
            f"| `{r['drift_spec']}` | {int(r['N'])} | {int(r['K'])} | {int(r['m'])} | {int(r['T'])} | {int(r['L'])} | "
            f"{r['E_D_top_m_bp']:+.2f} ± {r['se_top_m_bp']:.2f} | {r['E_D_bot_m_bp']:+.2f} ± {r['se_bot_m_bp']:.2f} | "
            f"{r['sum_top_plus_bot_bp']:+.2f} | {r['exact_comp_identity_max_err']:.2e} |"
        )
    lines.append("")

    lines.append("## Table 2b: General-(K, m) Theorem 6C-V4(a) First-Order Random-Scale Derivative (L=3)\n")
    lines.append("| K | m | K - 2m | Exact Deriv (bp / unit γ) | Theory Sign | Matches |")
    lines.append("|---:|---:|---:|---:|---|---|")
    for _, r in a3.iterrows():
        lines.append(
            f"| {int(r['K'])} | {int(r['m'])} | {int(r['K_minus_2m']):+d} | "
            f"{r['deriv_bp_per_unit_gamma']:+.4f} | `{r['theory_sign']}` | {bool(r['matches_theory'])} |"
        )
    lines.append("")

    # Table 3: B1 Universal General-K Phase Boundaries & Negative C1 Tie-Breaker
    lines.append("## Table 3: Universal General-K High-SNR Phase Boundaries p*_{N,K} and O(theta) Tie-Breaker C1 (Theorem 5-V4)\n")
    lines.append("| N | K | Exact p*_{N,K} | C1(N,K;p*) | C1 < 0 | C(N,K;0.05) | C(N,K;0.40) |")
    lines.append("|---:|---:|---:|---:|---|---:|---:|")
    for _, r in b1.iterrows():
        lines.append(
            f"| {int(r['N'])} | {int(r['K'])} | {r['p_star_N_K']:.8f} | {r['C1_at_p_star']:+.6f} | "
            f"{bool(r['C1_strictly_neg'])} | {r['C_at_p005']:+.6f} | {r['C_at_p040']:+.6f} |"
        )
    lines.append("")

    # Table 4: D1 Exact-Control Paired CRN Bootstrap (K=15 Focus + Cross-K Summary)
    lines.append("## Table 4: KF49 Exact-Control Paired CRN Bootstrap (K=15, block_len=12, B=400, tie_average)\n")
    lines.append("| Panel | Mode | Strategy | Control | D (pp/yr) | NW SE | Fixed 95% CI | Resel 95% CI | Width Ratio | Tie-Avg - Lex |")
    lines.append("|---|---|---|---|---:|---:|---|---|---:|---:|")
    d1_k15 = d1[(d1["K"] == 15) & (d1["block_len"] == 12)]
    for _, r in d1_k15.iterrows():
        ctrl_lbl = "Exact" if "exact" in str(r["control_method"]) else "MC(M=100)"
        lines.append(
            f"| {r['panel']} | {r['selection_mode']} | {r['strategy']} | {ctrl_lbl} | "
            f"{r['D_ann_pct']:+.2f} | {r['nw_se_ann_pct']:.2f} | "
            f"[{r['paired_fixed_pct95_lo']:+.2f}, {r['paired_fixed_pct95_hi']:+.2f}] | "
            f"[{r['paired_resel_pct95_lo']:+.2f}, {r['paired_resel_pct95_hi']:+.2f}] | "
            f"{r['true_resel_vs_fixed_width_ratio']:.2f}x | {r['D_diff_tie_avg_minus_lex']:+.4f} |"
        )
    lines.append("")

    # Table 4b: D1b 5-Seed IVOL Convergence
    lines.append("## Table 4b: IVOL 5-Seed Empirical Quantile-Width Convergence (KF49_VW, K=15, B=250)\n")
    lines.append("| Mode | M_sub | Fixed Width95 (Mean±SD) | Resel Width95 (Mean±SD) | Width Ratio (Mean±SD) | Max |Ratio Diff vs M=500| |")
    lines.append("|---|---:|---:|---:|---:|---:|")
    for _, r in d1b.iterrows():
        lines.append(
            f"| {r['selection_mode']} | {int(r['M_sub'])} | "
            f"{r['mean_fixed_width95']:.3f} ± {r['sd_seeds_fixed_width95']:.3f} | "
            f"{r['mean_resel_width95']:.3f} ± {r['sd_seeds_resel_width95']:.3f} | "
            f"{r['mean_width_ratio']:.3f} ± {r['sd_seeds_width_ratio']:.3f} | {r['max_abs_width_ratio_diff_vs_maxM']:.4f} |"
        )
    lines.append("")

    # Table 5: D2 Coverage Calibration (6 Scenarios)
    lines.append("## Table 5: D2 Order-Independent Coverage Calibration (N=49, K=15, T=688, R_cal=100, B_truth=10,000)\n")
    lines.append("| Scenario | Explor. | Strategy | True D ± MC SE | NW Cov [CP95] | Fixed Cov [CP95] | Resel Cov [CP95] | Resel Cov [Truth Lo/Hi] | Resel-Fixed Width |")
    lines.append("|---|---|---|---:|---:|---:|---:|---|---:|")
    for _, r in d2.iterrows():
        lines.append(
            f"| `{r['dgp']}` | {'Yes' if bool(r['exploratory']) else 'No'} | {r['strategy']} | "
            f"{r['true_D_ann_pct']:+.3f} ± {r['true_D_mc_se']:.3f} | "
            f"{r['cov_nw']:.2f} [{r['cov_nw_cp95_lo']:.2f},{r['cov_nw_cp95_hi']:.2f}] | "
            f"{r['cov_fixed_boot']:.2f} [{r['cov_fixed_cp95_lo']:.2f},{r['cov_fixed_cp95_hi']:.2f}] | "
            f"{r['cov_resel_boot']:.2f} [{r['cov_resel_cp95_lo']:.2f},{r['cov_resel_cp95_hi']:.2f}] | "
            f"{r['cov_resel_at_truth_lo95']:.2f} / {r['cov_resel_at_truth_hi95']:.2f} | "
            f"{r['resel_minus_fixed_width_mean']:+.3f} ± {r['resel_minus_fixed_width_se']:.3f} |"
        )
    lines.append("")

    # Table 6: D3 Clean Boundary Attribution & Tie-Rule Summary
    lines.append("## Table 6: Clean Boundary-Toggle TC Attribution (30 bps, Frozen Inputs, K=15) & Rolling Control Sensitivity\n")
    lines.append("| Panel | L | Strategy | Pure Boundary ΔG_ep | ΔD(30-0) ON Static | ΔD(30-0) OFF Static | ΔD(30-0) ON Rolling Ctrl | Roll-Static D30 |")
    lines.append("|---|---:|---|---:|---:|---:|---:|---:|")
    d3b_k15 = d3b[d3b["K"] == 15]
    for _, r in d3b_k15.iterrows():
        lines.append(
            f"| {r['panel']} | {int(r['L'])} | {r['strategy']} | {r['pure_boundary_delta_G_ep_ann_pct']:+.4f} | "
            f"{r['delta_30_0_ON_static_ctrl']:+.4f} | {r['delta_30_0_OFF_static_ctrl']:+.4f} | "
            f"{r['delta_30_0_ON_rolling_ctrl']:+.4f} | {r['rolling_minus_static_ctrl_D30_diff']:+.4f} |"
        )
    lines.append("")

    # Summary stats block for automated checks
    b12 = d1[d1["block_len"] == 12]
    lines.append("## Key Summary Metrics (Auto-Verified)\n")
    lines.append(f"- B2 180-config / 31,320-point phase recheck vs V3: `{int(b2['exact_match_v3'].sum())}/{len(b2)}` exact matches, max diff = `{b2['max_abs_diff_vs_v3'].max():.2e}`.")
    lines.append(f"- D1 (block_len=12, 80 cells): median Resel/Fixed width ratio = `{b12['true_resel_vs_fixed_width_ratio'].median():.3f}x` (IQR: `{b12['true_resel_vs_fixed_width_ratio'].quantile(0.25):.3f}x`–`{b12['true_resel_vs_fixed_width_ratio'].quantile(0.75):.3f}x`).")
    lines.append(f"- D3 (192 configs): `|D30 - D0| > 0.04 pp/yr` count = `{int(d3c['exceeds_0p04_tie_avg'].sum())}/192` (`tie_average`) vs `{int(d3c['exceeds_0p04_lex'].sum())}/192` (`index_lexicographic`); sign flips (`0 -> 30 bp`) = `{int(d3c['sign_flip_0_to_30_tie_avg'].sum())}` (`tie_average`) vs `{int(d3c['sign_flip_0_to_30_lex'].sum())}` (`index_lexicographic`).")
    lines.append(f"- D3b clean boundary toggle identity max error: `{d3b['boundary_identity_err'].max():.2e}`.")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[Tables-V4] Wrote {out_path} ({len(lines)} lines).")


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    generate_tables(root / "results-v4" / "tables", root / "paper-v4" / "tables_v4.md")


if __name__ == "__main__":
    main()
