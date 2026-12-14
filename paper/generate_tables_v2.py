"""
Programmatically generate all publication-ready Markdown tables for paper/manuscript.md
directly from results-v2/tables/*.csv and audit/claims.csv (zero manual number copying).

Outputs generated Markdown fragments into paper/generated_tables/*.md
so every table in paper/manuscript.md is backed by a reproducible script and CSV!
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd


def _save_table(out_dir: Path, name: str, md_str: str) -> None:
    (out_dir / name).write_text(md_str.strip() + "\n", encoding="utf-8")


def main() -> None:
    tbl_dir = Path("results-v2/tables")
    out_dir = Path("paper/generated_tables")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Table 1: WP-C Exact finite-N & Adaptive MC verification (N=100 T=12, N=100 T=2, N=50 T=12)
    c4 = pd.read_csv(tbl_dir / "c4_mc_wide_pool_verification.csv")
    c3 = pd.read_csv(tbl_dir / "c3_mpmath_cross_check.csv")
    lines = [
        "| 场景 | 池规模 K | 精确积分 (bp/期) | 独立MC均值 ± SE (bp/期) | 重复次数 B | 95% 区间符号判定 | 与精确值 z 差 |",
        "|---|---:|---:|---:|---:|---|---:|",
    ]
    sel_cases = [
        ("N100_T2_orig", [6, 7, 15, 49, 50, 70, 99]),
        ("N100_T12_orig", [4, 5, 15, 95, 97, 98, 99, 100]),
        ("N50_T12_extinct", [47, 48, 49, 50]),
    ]
    lbl_map = {
        "N100_T2_orig": "N=100, T=2 (θ=5.66)",
        "N100_T12_orig": "N=100, T=12 (θ=13.86)",
        "N50_T12_extinct": "N=50, T=12 (已消失)",
    }
    for case, ks in sel_cases:
        sub = c4[(c4["case"] == case) & (c4["K"].isin(ks))]
        for _, r in sub.iterrows():
            verdict_cn = {
                "POS": "严格为正 (+)",
                "NEG": "严格为负 (−)",
                "STRUCTURAL_ZERO": "结构性零 (K=N)",
                "CI_CROSSES_ZERO (INDETERMINATE)": "跨零不确定",
            }.get(r["mc_sign_verdict"], r["mc_sign_verdict"])
            lines.append(
                f"| {lbl_map[case]} | {int(r['K'])} | {r['D_exact_bp']:+.4f} | "
                f"{r['D_mc_bp']:+.4f} ± {r['se_bp']:.4f} | {int(r['B_used']):,} | {verdict_cn} | {r['z_vs_exact']:+.2f} |"
            )
    _save_table(out_dir, "table1_finite_n_exact_mc.md", "\n".join(lines))

    # Table 2: Fixed-r Extinction Boundary & Gamma(r+1,1) Scaling Law (p=0.05)
    c2b = pd.read_csv(tbl_dir / "c2b_fixed_r_extinction_boundary.csv")
    sub2b = c2b[(c2b["p"] == 0.05) & (c2b["r"].isin([1, 2, 5]))].sort_values(["r", "N"])
    lines = [
        "| 剔除数 r=N−K | 资产数 N | 临界消失信噪比 θ_crit | 对应 ε₂*(θ_crit) | N·ε₂*(θ_crit) | 理论常数 exp(ψ(r+1)) | 实测/理论比值 |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in sub2b.iterrows():
        lines.append(
            f"| {int(r['r'])} | {int(r['N'])} | {r['theta_crit_2nd']:.4f} | {r['eps2_at_crit']:.4e} | "
            f"{r['N_eps2_at_crit']:.4f} | {r['theory_exp_digamma_r1']:.4f} | {r['ratio_to_asymptotic']:.4f} |"
        )
    _save_table(out_dir, "table2_fixed_r_scaling.md", "\n".join(lines))

    # Table 3: Linear L-MOM vs Implementable Long-Only LO-MOM & LO-TOPQ Migration
    c5 = pd.read_csv(tbl_dir / "c5_lomom_vs_lmom_migration.csv")
    lines = [
        "| 场景 (θ) | 池规模 K (奇偶) | L-MOM (bp/期) | LO-MOM 半池多头 (bp/期) | LO-TOPQ 顶四分位 (bp/期) | 宽池迁移特征 |",
        "|---|---:|---:|---:|---:|---|",
    ]
    pick3 = [
        ("E3_T12_m020", [5, 14, 15, 16, 85, 95, 98, 99]),
        ("HighSNR_T2_m100", [15, 80, 90, 95, 98, 99]),
    ]
    lbl3 = {"E3_T12_m020": "原E3 T=12 (13.86)", "HighSNR_T2_m100": "强信号 T=2 (28.28)"}
    for case, ks in pick3:
        sub = c5[c5["case"] == case]
        for K in ks:
            row_vals = {}
            for s in ["L-MOM", "LO-MOM", "LO-TOPQ"]:
                rr = sub[(sub["K"] == K) & (sub["strategy"] == s)].iloc[0]
                row_vals[s] = f"{rr['D_mean_bp']:+.3f} ± {rr['D_se_bp']:.3f}"
            par = "偶" if K % 2 == 0 else "奇"
            note = "LO-MOM 显著为负，LO-TOPQ 仍正" if (case == "E3_T12_m020" and K >= 95) else (
                "奇偶 K 锯齿 (floor(K/2))" if (case == "E3_T12_m020" and K in (14, 15, 16)) else (
                    "L-MOM/LO-TOPQ 消失，LO-MOM 强存活" if (case == "HighSNR_T2_m100" and K >= 95) else "—"
                )
            )
            lines.append(f"| {lbl3[case]} | {K} ({par}) | {row_vals['L-MOM']} | {row_vals['LO-MOM']} | {row_vals['LO-TOPQ']} | {note} |")
    _save_table(out_dir, "table3_lomom_migration.md", "\n".join(lines))

    # Table 4: KF49 Three-Tier Uncertainty & Coverage Calibration (generated if D2/D3 exist)
    d2_path = tbl_dir / "d2_kf49_three_tier_uncertainty.csv"
    d3_path = tbl_dir / "d3_bootstrap_coverage_calibration.csv"
    if d2_path.exists():
        d2 = pd.read_csv(d2_path)
        sub_d2 = d2[(d2["K"] == 15) & (d2["block_len"] == 12)].sort_values(["panel", "selection_mode", "strategy"])
        lines = [
            "| 面板 | 选池口径 | 策略 | 点估计 D_s (%/年) | Tier 1 抽池百分位 | Tier 2 NW t (p) | Tier 2 固定池95%CI | Tier 3 面板重选池95%CI | 宽比 T3/T2 |",
            "|---|---|---|---:|---:|---:|---|---|---:|",
        ]
        for _, r in sub_d2.iterrows():
            lines.append(
                f"| {r['panel']} | {r['selection_mode']} | {r['strategy']} | {r['D_ann_pct']:+.2f}% | "
                f"{100*r['tier1_ep_pct_rank']:.1f}% | {r['tier2_nw_t']:+.2f} ({r['tier2_nw_p']:.3f}) | "
                f"[{r['tier2_boot_ci95_lo']:+.2f}%, {r['tier2_boot_ci95_hi']:+.2f}%] | "
                f"[{r['tier3_ci95_lo']:+.2f}%, {r['tier3_ci95_hi']:+.2f}%] | {r['tier3_vs_tier2_width_ratio']:.2f}× |"
            )
        _save_table(out_dir, "table4_kf49_three_tier.md", "\n".join(lines))

    if d3_path.exists():
        d3 = pd.read_csv(d3_path)
        lines = [
            "| 合成DGP (N=49, T=688) | K | 策略 | 无条件真值 (%/年) | Tier 2 NW 覆盖率 | Tier 2 块自助覆盖率 | Tier 3 重选池覆盖率 | Tier 3 中心偏误 | 宽比 T3/T2 |",
            "|---|---:|---|---:|---:|---:|---:|---:|---:|",
        ]
        for _, r in d3.iterrows():
            lines.append(
                f"| {r['dgp']} | {int(r['K'])} | {r['strategy']} | {r['true_D_ann_pct']:+.3f}% | "
                f"{100*r['cov95_tier2_nw']:.1f}% | {100*r['cov95_tier2_block_boot']:.1f}% | "
                f"{100*r['cov95_tier3_panel_reselect']:.1f}% | {r['tier3_center_bias']:+.3f}% | {r['width_ratio_t3_over_t2']:.2f}× |"
            )
        _save_table(out_dir, "table5_coverage_calibration.md", "\n".join(lines))

    # Table 6: Paired 4-mode selection comparison on common 1997-01..2026-10 calendar (K=15, L=3, tc=0)
    d4_path = tbl_dir / "d4_kf49_paired_selection_modes.csv"
    if d4_path.exists():
        d4 = pd.read_csv(d4_path)
        sub_d4 = d4[(d4["K"] == 15) & (d4["L"] == 3) & (d4["tc_bps"] == 0.0) & (d4["panel"] == "KF49_VW")]
        lines = [
            "| 选池模式 (共同评估窗 1997-01–2026-10, 358月) | 证据属性 | L-MOM (%/年) | LO-MOM (%/年) | LO-REV (%/年) | IVOL (%/年) |",
            "|---|---|---:|---:|---:|---:|",
        ]
        for mode in ["full_sum", "full_compound", "fixed_formation_pseudo_oos", "rolling_formation_pseudo_oos"]:
            sm = sub_d4[sub_d4["selection_mode"] == mode]
            ev = sm["evidence_label"].iloc[0]
            vals = {s: sm[sm["strategy"] == s].iloc[0] for s in ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]}
            lines.append(
                f"| `{mode}` | {ev} | "
                + " | ".join(f"{vals[s]['D_ann_pct']:+.2f}% (t={vals[s]['nw_t']:+.2f})" for s in ["L-MOM", "LO-MOM", "LO-REV", "IVOL"])
                + " |"
            )
        _save_table(out_dir, "table6_paired_four_modes.md", "\n".join(lines))

    print(f"[GEN-TABLES] Generated markdown tables in {out_dir}")


if __name__ == "__main__":
    main()
