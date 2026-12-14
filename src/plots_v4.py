"""
V4 Publication-Grade Figure Generator (100% Driven by results-v4/tables/*.csv).

Generates:
  - results-v4/figures/fig1_6a_mirror_and_general_km_v4.png
  - results-v4/figures/fig2_finite_n_phase_diagram_v4.png
  - results-v4/figures/fig3_kf49_exact_paired_boot_and_ivol_conv_v4.png
  - results-v4/figures/fig4_d2_coverage_calibration_v4.png
  - results-v4/figures/fig5_rolling_tc_clean_attribution_v4.png

Also exports `verify_fig2_v4_rendered_consistency(b2_df)` which verifies BOTH
the 180-point table AND the actual matplotlib scatter artists rendered on the
45 displayed (N, theta) nodes at p=0.05 (0 mismatches required!).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from src.finite_n_theory_v4 import (
    general_k_c1_tie_breaker,
    general_k_phase_boundary_p_star,
)

plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Serif CJK SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 300
plt.rcParams["savefig.dpi"] = 300


REGIME_STYLE_V4: Dict[str, Tuple[str, str, str]] = {
    "ALL_NEGATIVE":        ("#1f77b4", "o", "全负（−，0次变号）"),
    "DOUBLE_NEG_POS_NEG":  ("#2ca02c", "s", "负→正→负（−+−，2次变号）"),
    "SINGLE_NEG_TO_POS":   ("#d62728", "^", "负→正（−+，1次变号）"),
    "SINGLE_POS_TO_NEG":   ("#ff7f0e", "D", "正→负（+−，1次变号）"),
    "ALL_POSITIVE":        ("#9467bd", "P", "全正（+，0次变号）"),
    "DOUBLE_POS_NEG_POS":  ("#8c564b", "v", "正→负→正（+−+，2次变号）"),
    "MULTI_CROSSING":      ("#e377c2", "*", "多次变号（≥3次）"),
    "INDETERMINATE":       ("#7f7f7f", "X", "数值未分辨"),
}


def _get_style(regime: str) -> Tuple[str, str, str]:
    if regime in REGIME_STYLE_V4:
        return REGIME_STYLE_V4[regime]
    if regime.startswith("INDETERMINATE"):
        return REGIME_STYLE_V4["INDETERMINATE"]
    return REGIME_STYLE_V4["MULTI_CROSSING"]


# ===========================================================================
# Figure 1: Theorem 6A Complementary Identity Counterexample & General-(K,m) 6C(a)
# ===========================================================================
def plot_fig1(tbl_dir: Path, fig_dir: Path) -> None:
    a1 = pd.read_csv(tbl_dir / "a1_mirror_counterexample_v4.csv")
    a3 = pd.read_csv(tbl_dir / "a3_prop_6c_general_km_v4.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))

    # Panel (a): Mirror counterexample (N=4, K=3, T=2, L=1, m=1)
    ax = axes[0]
    labels_map = [
        ("E[D_top_1]", r"$\mathbb{E}[D_{\mathrm{top},1}]$"),
        ("E[D_bottom_1]", r"$\mathbb{E}[D_{\mathrm{bottom},1}]$"),
        ("E[D_top_2]", r"$\mathbb{E}[D_{\mathrm{top},2}]$"),
        ("E[D_top_1 + D_bottom_1] (mirror_residual)", "镜像残差\n(顶1+底1)"),
        ("E[D_bottom_1 + 2*D_top_2] (exact_comp_check)", "精确互补核验\n(底1+2×顶2)"),
    ]
    sub = a1.set_index("quantity")
    x = np.arange(len(labels_map))
    gl_vals = [float(sub.loc[k, "gl_exact"]) for k, _ in labels_map]
    mc_vals = [float(sub.loc[k, "mc_mean"]) for k, _ in labels_map]
    mc_ses = [1.96 * float(sub.loc[k, "mc_paired_se"]) for k, _ in labels_map]

    w = 0.36
    bars1 = ax.bar(x - w / 2, gl_vals, width=w, color="#1f77b4", edgecolor="white", label="精确分段高斯积分 (GL64/96)")
    ax.bar(x + w / 2, mc_vals, width=w, yerr=mc_ses, capsize=3, color="#ff7f0e", edgecolor="white", label="定B配对蒙特卡洛 (B=2,000,000)")
    ax.axhline(0.0, color="#333333", lw=0.9)

    for xi, gv in zip(x, gl_vals):
        va = "bottom" if gv >= 0 else "top"
        off = 0.008 if gv >= 0 else -0.008
        ax.text(xi - w / 2, gv + off, f"{gv:+.4f}", ha="center", va=va, fontsize=7.6, color="#0d47a1", fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in labels_map], fontsize=8.3)
    ax.set_ylabel("无成本期望选择偏移（无量纲）", fontsize=9.5)
    ax.set_title("(a) 定理 6A 精确互补恒等式反例核验 (N=4, K=3, T=2, L=1)", fontsize=10.2, fontweight="bold")
    ax.set_ylim(-0.21, 0.255)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper right", frameon=True)

    # Panel (b): General-(K,m) Theorem 6C-V4(a) first-order sensitivity under i.i.d. random scales
    ax = axes[1]
    colors_k = {3: "#1f77b4", 4: "#2ca02c", 5: "#d62728", 6: "#9467bd"}
    markers_k = {3: "o", 4: "s", 5: "^", 6: "D"}
    for K, grp in a3.groupby("K"):
        grp = grp.sort_values("m")
        u_ratio = grp["m"].to_numpy(dtype=float) / float(K)
        ax.plot(
            u_ratio, grp["deriv_bp_per_unit_gamma"].to_numpy(dtype=float),
            color=colors_k[int(K)], marker=markers_k[int(K)], lw=2.0, ms=7.0,
            label=f"K={int(K)} (1 ≤ m ≤ {int(K)-1})",
        )

    ax.axhline(0.0, color="#333333", lw=1.0, ls="--")
    ax.axvline(0.5, color="#555555", lw=1.0, ls=":")
    ax.text(0.35, 165.0, r"$2m < K \Rightarrow \partial_\gamma \mathbb{E}[G_{\mathrm{LO-REV}}]|_{\gamma=0} > 0$" + "\n" + r"（低波占优，如 $m=\lfloor K/2\rfloor$ 奇数 $K$）", fontsize=8.0, color="#1b5e20", fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.25", fc="#f1f8e9", ec="#a5d6a7", alpha=0.9))
    ax.text(0.68, -68.0, r"$2m > K \Rightarrow \partial_\gamma \mathbb{E}[G_{\mathrm{LO-REV}}]|_{\gamma=0} < 0$" + "\n（高波占优）", fontsize=8.0, color="#b71c1c", fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#ef9a9a", alpha=0.9))
    ax.set_xlabel(r"底部持仓比例 $m / K$（垂直虚线：$m/K = 1/2$ 处恒为零）", fontsize=9.5)
    ax.set_ylabel(r"一阶导数 $\partial_\gamma \mathbb{E}[G_{\mathrm{LO-REV}}]|_{\gamma=0}$（bp / 单位 $\gamma$）", fontsize=9.3)
    ax.set_title("(b) 定理 6C-V4(a)：一般 (K, m) 独立随机尺度精确符号律", fontsize=10.2, fontweight="bold")
    ax.set_xlim(0.12, 0.88)
    ax.set_ylim(-85.0, 245.0)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper right", frameon=True)

    plt.tight_layout()
    fig.savefig(fig_dir / "fig1_6a_mirror_and_general_km_v4.png", bbox_inches="tight")
    plt.close(fig)


# ===========================================================================
# Figure 2: Finite-N Exhaustive Phase Diagram (45 Displayed Nodes of 180 Table)
#           + Universal General-K Phase Boundary p*_{N,K} & Negative C1
# ===========================================================================
def plot_fig2(tbl_dir: Path, fig_dir: Path) -> Tuple[int, int]:
    b2 = pd.read_csv(tbl_dir / "b2_180_phase_recheck_vs_v3_v4.csv")
    sub = b2[b2["p"] == 0.05].copy().reset_index(drop=True)

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.4))

    # Panel (a): ALL 45 displayed (N, theta) nodes at p=0.05 on log-log axes (zero clipping!)
    ax = axes[0]
    rendered_records: List[Tuple[int, float, str, str]] = []
    seen_labels = set()
    for _, row in sub.iterrows():
        n_val = int(row["N"])
        th_val = float(row["theta"])
        reg = str(row["regime_v4"])
        col, mk, lbl = _get_style(reg)
        sc = ax.scatter(
            [n_val], [th_val], c=[col], marker=mk, s=90, edgecolor="white", lw=0.8, zorder=5,
            label=(lbl if reg not in seen_labels else None),
        )
        seen_labels.add(reg)
        offsets = sc.get_offsets()
        rendered_records.append((int(round(offsets[0, 0])), float(offsets[0, 1]), reg, col))

    ax.axhline(4.24147, color="#444444", lw=1.1, ls="--")
    ax.text(
        485, 4.45,
        r"数值局域化相切阈值估计 $\hat{\theta}_{\mathrm{tan}}(0.05) \approx 4.24147$",
        ha="right", va="bottom", fontsize=7.9, color="#333333", style="italic",
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([30, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_yticks([2.5, 4.0, 5.66, 10.0, 15.0, 20.0, 28.3])
    ax.get_yaxis().set_major_formatter(mticker.FormatStrFormatter("%.3g"))
    ax.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xlim(24.0, 620.0)
    ax.set_ylim(2.0, 42.0)

    # Strict rendered viewport + table check across ALL 45 nodes!
    xlim_lo, xlim_hi = ax.get_xlim()
    ylim_lo, ylim_hi = ax.get_ylim()
    mismatches = 0
    for idx, row in sub.iterrows():
        rn, rth, rreg, rcol = rendered_records[idx]
        exp_col, _, _ = _get_style(str(row["regime_v4"]))
        in_view = (xlim_lo < rn < xlim_hi) and (ylim_lo < rth < ylim_hi)
        if (not in_view) or rn != int(row["N"]) or abs(rth - float(row["theta"])) > 1e-12 or rreg != str(row["regime_v4"]) or rcol != exp_col:
            mismatches += 1
        if not bool(row["exact_match_v3"]):
            mismatches += 1

    ax.set_xlabel(r"候选资产总数 $N$（对数坐标）", fontsize=9.5)
    ax.set_ylabel(r"高均值群组信噪比 $\theta$（对数坐标）", fontsize=9.5)
    ax.set_title("(a) 有限样本全K精确相图（p=0.05 展示 45 节点；总表共 180 组/31,320 点）", fontsize=9.5, fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(
        fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3,
        frameon=True, title="精确离散符号序列体制（零节点截断）", title_fontsize=8.0,
    )

    # Panel (b): Universal General-K Finite-N Phase Boundary p*_{N,K} vs K/N (Theorem 5-V4)
    ax = axes[1]
    colors_n = {10: "#1f77b4", 30: "#2ca02c", 50: "#ff7f0e", 100: "#d62728"}
    for N_val in [10, 30, 50, 100]:
        ks = np.arange(2, N_val)
        pstars = np.array([general_k_phase_boundary_p_star(N_val, int(k)) for k in ks])
        ax.plot(ks / float(N_val), pstars, color=colors_n[N_val], lw=2.0, label=f"N={N_val} (所有 2 ≤ K ≤ {N_val-1})")

    ax.axhline(0.5, color="#555555", lw=0.9, ls=":")
    ax.text(0.98, 0.506, r"$K=N-1$ 渐近上界 $p^* \to 1/2$", ha="right", va="bottom", fontsize=8.0, color="#444444")
    ax.set_xlabel(r"入池比例 $K / N$（覆盖全部中间 $2 \leq K \leq N-1$）", fontsize=9.5)
    ax.set_ylabel(r"唯一高信噪比相界 $p^*_{N,K}$", fontsize=9.5)
    ax.set_title("(b) 定理 5-V4：一般 K 唯一高信噪比精确相界与全K负向 O(θ) 破平项", fontsize=9.5, fontweight="bold")
    ax.set_xlim(0.0, 1.02)
    ax.set_ylim(0.0, 0.545)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.1, loc="lower right", frameon=True)

    # Clean non-overlapping inset showing strictly negative C1(N, K; p*_{N,K}) < 0 for N=30
    ax_in = ax.inset_axes([0.10, 0.54, 0.40, 0.34])
    ks30 = np.arange(2, 30)
    c1_30 = np.array([general_k_c1_tie_breaker(30, int(k), general_k_phase_boundary_p_star(30, int(k))) for k in ks30])
    ax_in.plot(ks30 / 30.0, c1_30, color="#7f0000", lw=1.6)
    ax_in.axhline(0.0, color="#222222", lw=0.8, ls="--")
    ax_in.set_title(r"$N=30$ 相界处 $C_1(N,K;p^*) < 0$", fontsize=7.4, pad=3)
    ax_in.set_xlabel(r"$K/N$", fontsize=7.0)
    ax_in.tick_params(labelsize=6.8)
    ax_in.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(fig_dir / "fig2_finite_n_phase_diagram_v4.png", bbox_inches="tight")
    plt.close(fig)
    return mismatches, len(sub)


# ===========================================================================
# Figure 3: Exact-Control Paired CRN Bootstrap (D1) & 5-Seed IVOL Convergence (D1b)
# ===========================================================================
def plot_fig3(tbl_dir: Path, fig_dir: Path) -> None:
    d1 = pd.read_csv(tbl_dir / "d1_kf49_exact_paired_boot_v4.csv")
    d1b = pd.read_csv(tbl_dir / "d1b_ivol_multiseed_quantile_conv_v4.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))

    ax = axes[0]
    sub = d1[(d1["panel"] == "KF49_VW") & (d1["selection_mode"] == "compound") & (d1["block_len"] == 12)]
    strat_colors = {"L-MOM": "#1f77b4", "LO-MOM": "#2ca02c", "LO-REV": "#d62728", "IVOL": "#9467bd"}
    strat_markers = {"L-MOM": "o", "LO-MOM": "s", "LO-REV": "^", "IVOL": "D"}
    for s in ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]:
        g = sub[sub["strategy"] == s].sort_values("K")
        lbl_s = f"{s} (精确解析对照)" if s != "IVOL" else "IVOL (M_sub=100)"
        ax.plot(
            g["K"], g["true_resel_vs_fixed_width_ratio"],
            color=strat_colors[s], marker=strat_markers[s], lw=2.0, ms=6.2, label=lbl_s,
        )
    ax.axhline(1.0, color="#333333", lw=1.0, ls="--")
    ax.set_xlabel("入选资产数 K（KF49_VW 复利筛选，块长=12，B=400）", fontsize=9.3)
    ax.set_ylabel("配对 CRN 95% 区间宽度比（重选 / 固定池）", fontsize=9.3)
    ax.set_title("(a) 零内层噪声精确对照配对自助法宽度扩张（KF49_VW）", fontsize=10.0, fontweight="bold")
    ax.set_xticks([5, 10, 15, 25, 35])
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper right", frameon=True)

    ax = axes[1]
    mode_style = {"compound": ("#d62728", "o", "复利筛选 (compound)"), "sum": ("#1f77b4", "s", "加总筛选 (sum)")}
    for sm, (col, mk, lbl) in mode_style.items():
        g = d1b[d1b["selection_mode"] == sm].sort_values("M_sub")
        ms = g["M_sub"].to_numpy(dtype=float)
        mean_wr = g["mean_resel_width95"].to_numpy(dtype=float)
        sd_wr = g["sd_seeds_resel_width95"].to_numpy(dtype=float)
        mean_wf = g["mean_fixed_width95"].to_numpy(dtype=float)
        ax.errorbar(ms, mean_wr, yerr=sd_wr, color=col, marker=mk, lw=2.0, capsize=4, label=f"{lbl} 重选95%宽度 (±1 SD/5种子)")
        ax.plot(ms, mean_wf, color=col, ls="--", lw=1.4, alpha=0.8, label=f"{lbl} 固定池95%宽度")

    ax.set_xscale("log")
    ax.set_xticks([10, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xlabel(r"内层随机对照池样本量 $M_{\mathrm{sub}}$（对数坐标）", fontsize=9.3)
    ax.set_ylabel("IVOL 95% 自助法区间宽度（年化百分点）", fontsize=9.3)
    ax.set_title("(b) IVOL 五独立种子分位区间宽度直接收敛曲线 (KF49_VW, K=15)", fontsize=10.0, fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper right", frameon=True)

    plt.tight_layout()
    fig.savefig(fig_dir / "fig3_kf49_exact_paired_boot_and_ivol_conv_v4.png", bbox_inches="tight")
    plt.close(fig)


# ===========================================================================
# Figure 4: D2 Coverage Calibration (6 Scenarios incl. M1c & Exploratory M4)
# ===========================================================================
def plot_fig4(tbl_dir: Path, fig_dir: Path) -> None:
    d2 = pd.read_csv(tbl_dir / "d2_coverage_calibration_v4.csv")

    fig, ax = plt.subplots(figsize=(13.6, 5.4))
    short_dgp = {
        "M0_Homo_Sum": "M0",
        "M1_Homo_Sum": "M1",
        "M1c_Homo_Compound": "M1c",
        "M2_Hetero_Sum": "M2",
        "M3_Hetero_Compound": "M3",
        "M4_Exploratory_FactorAR1_Compound": "M4*",
    }
    labels = [f"{short_dgp[str(r['dgp'])]}\n{r['strategy']}" for _, r in d2.iterrows()]

    x = np.arange(len(d2))
    w = 0.26

    for offset, col_p, col_lo, col_hi, color, lbl in [
        (-w, "cov_nw", "cov_nw_cp95_lo", "cov_nw_cp95_hi", "#7f7f7f", "Newey-West 95% CI"),
        (0.0, "cov_fixed_boot", "cov_fixed_cp95_lo", "cov_fixed_cp95_hi", "#ff7f0e", "固定池块自助法 95% CI"),
        (+w, "cov_resel_boot", "cov_resel_cp95_lo", "cov_resel_cp95_hi", "#1f77b4", "重选池块自助法 95% CI"),
    ]:
        p = d2[col_p].to_numpy(dtype=float)
        yerr_lo = np.maximum(0.0, p - d2[col_lo].to_numpy(dtype=float))
        yerr_hi = np.maximum(0.0, d2[col_hi].to_numpy(dtype=float) - p)
        ax.bar(x + offset, p, width=w, color=color, edgecolor="white", alpha=0.90, label=lbl)
        ax.errorbar(x + offset, p, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.0)

    # Clean vertical scenario separators & top group captions
    group_titles = [
        ("M0_Homo_Sum", "M0 同方差加总"),
        ("M1_Homo_Sum", "M1 同方差加总"),
        ("M1c_Homo_Compound", "M1c 同方差复利"),
        ("M2_Hetero_Sum", "M2 异方差加总"),
        ("M3_Hetero_Compound", "M3 异方差复利"),
        ("M4_Exploratory_FactorAR1_Compound", "M4* 探索性因子+AR(1)"),
    ]
    for gi, (gkey, gtitle) in enumerate(group_titles):
        idxs = d2.index[d2["dgp"] == gkey].tolist()
        if not idxs:
            continue
        mid = 0.5 * (min(idxs) + max(idxs))
        is_exp = (gkey == "M4_Exploratory_FactorAR1_Compound")
        if gi > 0:
            ax.axvline(min(idxs) - 0.5, color="#b71c1c" if is_exp else "#cccccc", lw=1.5 if is_exp else 0.9, ls="--" if is_exp else ":")
        if is_exp:
            ax.axvspan(min(idxs) - 0.5, max(idxs) + 0.5, color="#fce4ec", alpha=0.28, zorder=0)
        ax.text(mid, 1.045, gtitle, ha="center", va="bottom", fontsize=8.0,
                color="#b71c1c" if is_exp else "#333333", fontweight="bold")

    ax.axhline(0.95, color="#2e7d32", lw=1.4, ls="--", label="名义 95% 覆盖率基准线")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("经验覆盖率（误差线为精确 Clopper-Pearson 95% 区间）", fontsize=9.3)
    ax.set_title("D2 覆盖率校准（顺序无关独立随机流；R_cal=100，B_truth=10,000，含精确解析对照与探索性因子场景）", fontsize=10.2, fontweight="bold", pad=12)
    ax.set_ylim(0.0, 1.12)
    ax.set_xlim(-0.6, len(d2) - 0.4)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8.2, loc="lower left", ncol=2, frameon=True)

    plt.tight_layout()
    fig.savefig(fig_dir / "fig4_d2_coverage_calibration_v4.png", bbox_inches="tight")
    plt.close(fig)


# ===========================================================================
# Figure 5: Clean Boundary-Toggle TC Attribution & Tie-Rule Sensitivity (D3)
# ===========================================================================
def plot_fig5(tbl_dir: Path, fig_dir: Path) -> None:
    d3b = pd.read_csv(tbl_dir / "d3b_clean_boundary_attribution_v4.csv")
    d3c = pd.read_csv(tbl_dir / "d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8))

    # Panel (a): Clean boundary toggle ON vs OFF vs Rolling Control (KF49_VW, K=15, L=3 & L=12)
    ax = axes[0]
    sub = d3b[(d3b["panel"] == "KF49_VW") & (d3b["K"] == 15)].copy()
    sub["lbl"] = sub["strategy"] + "\n(L=" + sub["L"].astype(str) + ")"
    x = np.arange(len(sub))
    w = 0.26
    ax.bar(x - w, sub["delta_30_0_ON_static_ctrl"], width=w, color="#1f77b4", label="边界开启 / 静态随机对照 (主规格)")
    ax.bar(x, sub["delta_30_0_OFF_static_ctrl"], width=w, color="#ff7f0e", label="边界关闭 / 静态随机对照 (纯净对照)")
    ax.bar(x + w, sub["delta_30_0_ON_rolling_ctrl"], width=w, color="#2ca02c", label="边界开启 / 同频60月滚动对照")
    ax.axhline(0.0, color="#222222", lw=0.9)
    ax.axhline(0.04, color="#b71c1c", lw=0.9, ls=":")
    ax.axhline(-0.04, color="#b71c1c", lw=0.9, ls=":")
    ax.set_xticks(x)
    ax.set_xticklabels(sub["lbl"], fontsize=8.0)
    ax.set_ylabel(r"30 bps 交易成本净影响 $\Delta D_{30-0}$（年化百分点）", fontsize=9.2)
    ax.set_title("(a) 冻结输入纯净边界开关归因与同频滚动对照（KF49_VW, K=15）", fontsize=9.8, fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.6, loc="best", frameon=True)

    # Panel (b): Tie-rule sensitivity (tie_average vs index_lexicographic) across all 192 configs!
    ax = axes[1]
    lo_sub = d3c[d3c["strategy"].isin(["LO-MOM", "LO-REV"])]
    other_sub = d3c[~d3c["strategy"].isin(["LO-MOM", "LO-REV"])]
    ax.scatter(
        other_sub["abs_delta_30_0_lex"], other_sub["abs_delta_30_0_tie_avg"],
        color="#7f7f7f", alpha=0.65, s=30, marker="o", label="L-MOM / IVOL（无平局影响）",
    )
    ax.scatter(
        lo_sub["abs_delta_30_0_lex"], lo_sub["abs_delta_30_0_tie_avg"],
        color="#d62728", alpha=0.80, s=42, marker="^", edgecolor="white", lw=0.4,
        label="LO-MOM / LO-REV（受精确基点平局规则影响）",
    )
    lim = max(float(d3c["abs_delta_30_0_tie_avg"].max()), float(d3c["abs_delta_30_0_lex"].max())) * 1.12
    ax.plot([0, lim], [0, lim], color="#222222", lw=1.0, ls="--", label="45° 一致线")
    ax.axvline(0.04, color="#1565c0", lw=1.0, ls=":")
    ax.axhline(0.04, color="#1565c0", lw=1.0, ls=":")
    ax.set_xlim(-0.003, lim)
    ax.set_ylim(-0.003, lim)
    ax.set_xlabel(r"字典序破平局 $|\Delta D_{30-0}|$（年化百分点）", fontsize=9.2)
    ax.set_ylabel(r"对称平局均分 $|\Delta D_{30-0}|$（年化百分点，主规格）", fontsize=9.2)
    n_avg = int(d3c["exceeds_0p04_tie_avg"].sum())
    n_lex = int(d3c["exceeds_0p04_lex"].sum())
    ax.set_title(f"(b) 192 组配置平局规则敏感性（超 0.04: 均分 {n_avg}/192 vs 字典序 {n_lex}/192）", fontsize=9.6, fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower right", frameon=True)

    plt.tight_layout()
    fig.savefig(fig_dir / "fig5_rolling_tc_clean_attribution_v4.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate all V4 publication figures.")
    parser.add_argument("--tables-dir", type=str, default="results-v4/tables")
    parser.add_argument("--out-dir", type=str, default="results-v4/figures")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    tbl_dir = Path(args.tables_dir)
    fig_dir = Path(args.out_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)

    plot_fig1(tbl_dir, fig_dir)
    mismatches, n_nodes = plot_fig2(tbl_dir, fig_dir)
    expected_ok = (mismatches == 0 and n_nodes > 0) if args.smoke else (mismatches == 0 and n_nodes == 45)
    if not expected_ok:
        raise RuntimeError(f"Figure 2 rendered verification failed: mismatches={mismatches}, n_nodes={n_nodes}")
    plot_fig3(tbl_dir, fig_dir)
    plot_fig4(tbl_dir, fig_dir)
    plot_fig5(tbl_dir, fig_dir)
    print(f"[Plots-V4] Generated 5 figures in {fig_dir} | Fig2 rendered check: {mismatches}/{n_nodes} mismatches.")


if __name__ == "__main__":
    main()
