"""
V3 Publication-Grade Figure Generator (Directly Driven by results-v3/tables/*.csv).

Generates:
  - results-v3/figures/fig1_high_snr_discriminant_and_finite_n.png
  - results-v3/figures/fig2_exhaustive_phase_diagram_v3.png
  - results-v3/figures/fig3_universal_6a_and_6c_verification.png
  - results-v3/figures/fig4_paired_boot_decomp_and_rolling_tc.png

Includes machine-verifiable node-to-style mapping for Figure 2 (R2 regression guard).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from src.finite_n_theory_v3 import phase_boundary_p_star

plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Serif CJK SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 300
plt.rcParams["savefig.dpi"] = 300


# Exact canonical regime palette & markers used for Figure 2(a) AND verified in pytest!
REGIME_STYLE: Dict[str, Tuple[str, str, str]] = {
    "ALL_NEGATIVE":         ("#1f77b4", "o", "全负（−，0次变号）"),
    "DOUBLE_NEG_POS_NEG":   ("#2ca02c", "s", "负→正→负（−+−，2次变号）"),
    "SINGLE_NEG_TO_POS":    ("#d62728", "^", "负→正（−+，1次变号）"),
    "SINGLE_POS_TO_NEG":    ("#ff7f0e", "D", "正→负（+−，1次变号）"),
    "ALL_POSITIVE":         ("#9467bd", "P", "全正（+，0次变号）"),
    "DOUBLE_POS_NEG_POS":   ("#8c564b", "v", "正→负→正（+−+，2次变号）"),
    "MULTI_CROSSING":       ("#e377c2", "*", "多次变号（≥3次）"),
    "INDETERMINATE":        ("#7f7f7f", "X", "数值未分辨"),
}


def get_regime_style(regime: str) -> Tuple[str, str, str]:
    if regime in REGIME_STYLE:
        return REGIME_STYLE[regime]
    if regime.startswith("INDETERMINATE"):
        return REGIME_STYLE["INDETERMINATE"]
    return REGIME_STYLE["MULTI_CROSSING"]


def verify_fig2_v3_node_mapping(b1_df: pd.DataFrame, p: float = 0.05) -> Tuple[int, int]:
    """
    Verify EVERY computed discrete node in b1_df at given p maps unambiguously to its exact
    computed discrete sign-sequence regime in REGIME_STYLE (0 mismatches required!).
    Returns (n_mismatches, n_nodes_checked).
    """
    sub = b1_df[b1_df["p"] == p]
    mismatches = 0
    for _, row in sub.iterrows():
        reg = str(row["regime"])
        pat = str(row["sign_pattern"])
        nc = int(row["n_crossings"])
        expected_map = {
            "-": ("ALL_NEGATIVE", 0),
            "+": ("ALL_POSITIVE", 0),
            "-+": ("SINGLE_NEG_TO_POS", 1),
            "+-": ("SINGLE_POS_TO_NEG", 1),
            "-+-": ("DOUBLE_NEG_POS_NEG", 2),
            "+-+": ("DOUBLE_POS_NEG_POS", 2),
        }
        if reg not in REGIME_STYLE and not reg.startswith("INDETERMINATE"):
            mismatches += 1
            continue
        if pat in expected_map and not reg.startswith("INDETERMINATE"):
            exp_reg, exp_nc = expected_map[pat]
            if reg != exp_reg or nc != exp_nc:
                mismatches += 1
        if not bool(row["exhaustive_all_K"]):
            mismatches += 1
    return mismatches, len(sub)


# ---------------------------------------------------------------------------
# Figure 1: Exact High-SNR Phase Boundaries (R1) + Wide-Pool Fixed-B MC Zoom
# ---------------------------------------------------------------------------
def plot_fig1(tbl_dir: Path, fig_dir: Path) -> None:
    b1b = pd.read_csv(tbl_dir / "b1b_exhaustive_pointwise_key_slices.csv")
    b3 = pd.read_csv(tbl_dir / "b3_fixed_B_mc_critical_check.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6))

    # Panel (a): Exact high-SNR phase boundaries p*_N (K=N-1) and K=2 boundary
    ax = axes[0]
    Ns = np.array([3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 66, 100, 200, 500])
    p_stars = np.array([phase_boundary_p_star(int(n)) for n in Ns])

    ax.fill_between(Ns, p_stars, 0.52, color="#f8d7da", alpha=0.75, label=r"$p \geq p_N^*$：$C(N,N-1;p)\leq 0$（高$\theta$末点恒负）")
    ax.fill_between(Ns, 0.0, p_stars, color="#d4edda", alpha=0.65, label=r"$p < p_N^*$：$C(N,N-1;p) > 0$（高$\theta$末点转正）")
    ax.plot(Ns, p_stars, color="#b71c1c", lw=2.2, marker="o", ms=4.5, label=r"精确相界 $p_N^* \in [1/3, 1/2)$（定理 5-V3）")

    # K=2 boundary curve: (N/2)*(1-p)^(N-2) = 1 -> p_k2(N) = 1 - (2/N)^(1/(N-2))
    Ns_k2 = np.array([3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 66, 100, 200, 500])
    p_k2 = 1.0 - (2.0 / Ns_k2) ** (1.0 / (Ns_k2 - 2.0))
    ax.plot(Ns_k2, p_k2, color="#0d47a1", lw=1.8, ls="--", marker="s", ms=3.8, label=r"$K=2$ 符号分界 $\frac{N}{2}(1-p)^{N-2}=1$")

    # Mark Referee R1 counterexamples explicitly!
    ax.scatter([3, 4], [0.40, 0.40], color="#7f0000", s=75, zorder=7, edgecolor="white", lw=1.0, marker="X")
    ax.annotate("反例 N=3,4, p=0.40\nC=-0.024, -0.0096", xy=(3.5, 0.40), xytext=(8.0, 0.34),
                arrowprops=dict(arrowstyle="->", color="#7f0000", lw=1.0), fontsize=8.0, color="#7f0000", fontweight="bold")
    ax.scatter([4], [0.05], color="#6a1b9a", s=70, zorder=7, edgecolor="white", lw=1.0, marker="P")
    ax.annotate("N=4, p=0.05\nK=2,3均正(高θ全正)", xy=(4, 0.05), xytext=(11.0, 0.03),
                arrowprops=dict(arrowstyle="->", color="#6a1b9a", lw=1.0), fontsize=7.8, color="#6a1b9a")

    ax.axhline(0.5, color="#444444", lw=0.9, ls=":")
    ax.set_xscale("log")
    ax.set_xticks([3, 5, 10, 30, 100, 500])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_ylim(0.0, 0.52)
    ax.set_xlabel("总体资产数 N（对数刻度）")
    ax.set_ylabel("明星资产占比 p")
    ax.set_title("(a) 有限 N 高信噪比精确符号相界（定理 5-V3）")
    ax.legend(loc="lower right", fontsize=7.1, frameon=True, framealpha=0.94)

    # Panel (b): Wide-pool boundary zoom (r = N - K = 0..5) with fixed-B=200,000 MC bars
    ax = axes[1]
    s100 = b1b[(b1b["slice"] == "N100_T12") & (b1b["r"] <= 5)].sort_values("r")
    s50 = b1b[(b1b["slice"] == "N50_T12") & (b1b["r"] <= 5)].sort_values("r")
    mc100 = b3[b3["scenario"] == "N100_T12_wide_boundary"].sort_values("r")
    mc50 = b3[b3["scenario"] == "N50_T12_wide_boundary"].sort_values("r")

    ax.plot(s100["r"], s100["E_D_LMOM_bp"], color="#b71c1c", lw=2.0, marker="o", ms=5.5, label="N=100, T=12 精确数值积分")
    ax.errorbar(
        mc100["r"] + 0.08, mc100["mc_E_D_LMOM_bp"], yerr=1.96 * mc100["mc_se_bp"],
        fmt="^", ms=5.0, color="#7f0000", capsize=3.0, lw=1.2, label=f"N=100 固定样本量 MC (B={int(mc100['B_fixed'].iloc[0]):,})"
    )
    ax.plot(s50["r"], s50["E_D_LMOM_bp"], color="#1b5e20", lw=2.0, marker="s", ms=5.5, label="N=50, T=12 精确数值积分")
    ax.errorbar(
        mc50["r"] - 0.08, mc50["mc_E_D_LMOM_bp"], yerr=1.96 * mc50["mc_se_bp"],
        fmt="v", ms=5.0, color="#145a14", capsize=3.0, lw=1.2, label=f"N=50 固定样本量 MC (B={int(mc50['B_fixed'].iloc[0]):,})"
    )
    ax.axhline(0.0, color="#222222", lw=1.0)
    k99_bp = float(s100[s100["r"] == 1]["E_D_LMOM_bp"].iloc[0])
    k49_bp = float(s50[s50["r"] == 1]["E_D_LMOM_bp"].iloc[0])
    ax.annotate(f"N=100, K=99 (r=1): {k99_bp:+.4f} bp/期\n(数学可检，经济量级微小)", xy=(1.0, k99_bp), xytext=(1.55, -0.075),
                arrowprops=dict(arrowstyle="->", color="#7f0000", lw=1.0), fontsize=7.8, color="#7f0000")
    ax.annotate(f"N=50, K=49 (r=1): {k49_bp:+.4f} bp/期\n(全正区间覆盖末点)", xy=(1.0, k49_bp), xytext=(2.45, 0.18),
                arrowprops=dict(arrowstyle="->", color="#145a14", lw=1.0), fontsize=7.8, color="#145a14")
    ax.set_xlim(-0.25, 5.4)
    ax.set_ylim(-0.105, 0.50)
    ax.set_xlabel("剔除资产数 r = N - K（r=0 为结构性零 K=N）")
    ax.set_ylabel("E[D_L-MOM]（基点/期，bp）")
    ax.set_title("(b) 宽池边界放大与固定样本量独立 MC 复核（p=0.05）")
    ax.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_high_snr_discriminant_and_finite_n.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: Exhaustive Node-Colored Phase Diagram (R2) + Honest R3 Error Split
# ---------------------------------------------------------------------------
def plot_fig2(tbl_dir: Path, fig_dir: Path) -> None:
    b1 = pd.read_csv(tbl_dir / "b1_exhaustive_180_phase_diagram.csv")
    a2 = pd.read_csv(tbl_dir / "a2_scaling_vs_theta_error_table.csv")
    b2 = pd.read_csv(tbl_dir / "b2_continuous_tangencies_and_hp_check.csv")

    n_mis, n_chk = verify_fig2_v3_node_mapping(b1, p=0.05)
    assert n_mis == 0, f"Figure 2 V3 node mapping mismatch: {n_mis}/{n_chk}"

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))

    # Panel (a): Directly plotted exhaustive discrete nodes for p=0.05 (ALL 50 nodes, ZERO conflicting shading!)
    ax = axes[0]
    sub = b1[b1["p"] == 0.05].copy()
    th_min_005 = float(b2[(b2["check_type"] == "continuous_tangency") & (b2["p"] == 0.05)]["theta"].iloc[0])

    # Shade ONLY the mathematically proved ALL_NEGATIVE lower zone (theta <= theta_min(0.05) = 4.2415)
    ax.axhspan(0.0, th_min_005, color="#e8f1fa", alpha=0.60, zorder=1)
    ax.axhline(th_min_005, color="#1f77b4", lw=1.6, ls="--", zorder=2,
               label=f"连续切点精确下界 θ_min={th_min_005:.4f}（下方必全负）")

    # Overlay exact r=1 (K=N-1) sign-change curve ONLY as a curve (clearly labeled: does NOT dictate full-grid crossings!)
    r1 = a2[(a2["p"] == 0.05) & (a2["r"] == 1)].sort_values("N")
    ax.plot(r1["N"], r1["theta_crit_exact"], color="#b71c1c", lw=1.6, ls=":", zorder=3,
            label="末点 K=N-1 变号曲线 θ_crit(N, r=1)")

    # Plot EVERY SINGLE COMPUTED NODE colored strictly by its exhaustive discrete regime!
    observed_regimes = list(sub["regime"].unique())
    order_pref = ["ALL_NEGATIVE", "DOUBLE_NEG_POS_NEG", "SINGLE_NEG_TO_POS", "SINGLE_POS_TO_NEG", "ALL_POSITIVE"]
    ordered_regs = [r for r in order_pref if r in observed_regimes] + [r for r in observed_regimes if r not in order_pref]

    for reg in ordered_regs:
        s_reg = sub[sub["regime"] == reg]
        col, mkr, lbl = get_regime_style(reg)
        ax.scatter(
            s_reg["N"], s_reg["theta"],
            color=col, marker=mkr, s=82, edgecolor="white", lw=0.8, zorder=5,
            label=f"{lbl} [n={len(s_reg)}]"
        )

    ax.annotate("N=30, θ=5.66\n正→负(+-)", xy=(30, 5.657), xytext=(36, 7.6),
                arrowprops=dict(arrowstyle="->", color="#ff7f0e", lw=0.9), fontsize=7.5, color="#cc5500")
    ax.annotate("N=50, θ=13.86\n全正(+)", xy=(50, 13.856), xytext=(62, 16.5),
                arrowprops=dict(arrowstyle="->", color="#9467bd", lw=0.9), fontsize=7.5, color="#6a1b9a")

    ax.set_xscale("log")
    ax.set_xticks([30, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xlim(22, 650)
    ax.set_ylim(1.5, 38.5)
    ax.set_xlabel("总体资产数 N（对数刻度；全整数 K=2…N-1 穷举）")
    ax.set_ylabel("无量纲信噪比 θ = √T·m/σ")
    ax.set_title(f"(a) 有限 N 穷举离散相图（p=0.05，{len(sub)} 个实算节点 0 冲突）")
    ax.legend(loc="upper center", fontsize=6.5, frameon=True, framealpha=0.95, ncol=2)

    # Panel (b): Honest R3 Error Separation — Standardized Ratio Error vs Explicit Theta Approx Error!
    ax = axes[1]
    a2_p = a2[(a2["p"] == 0.05) & (a2["r"] == 1)].sort_values("N")
    a2_r2 = a2[(a2["p"] == 0.05) & (a2["r"] == 2)].sort_values("N")

    ax.plot(a2_p["N"], a2_p["std_boundary_ratio_err_pct"], color="#1f77b4", lw=2.2, marker="o", ms=5.5,
            label=r"标准化边界比值误差：$N\varepsilon_2^*/e^{\psi(2)} - 1$（r=1）")
    ax.plot(a2_r2["N"], a2_r2["std_boundary_ratio_err_pct"], color="#2ca02c", lw=1.8, ls="--", marker="s", ms=4.8,
            label=r"标准化边界比值误差：$N\varepsilon_2^*/e^{\psi(3)} - 1$（r=2）")
    ax.plot(a2_p["N"], a2_p["theta_explicit_approx_err_pct"], color="#d62728", lw=2.2, marker="^", ms=6.0,
            label=r"显式 $\theta_{\mathrm{crit}}$ 反演近似相对误差（r=1）")
    ax.plot(a2_r2["N"], a2_r2["theta_explicit_approx_err_pct"], color="#ff7f0e", lw=1.8, ls=":", marker="D", ms=4.8,
            label=r"显式 $\theta_{\mathrm{crit}}$ 反演近似相对误差（r=2）")
    ax.axhline(0.0, color="#222222", lw=1.0)

    r100 = a2_p[a2_p["N"] == 100].iloc[0]
    ax.annotate(
        f"N=100, r=1:\n显式 θ 误差 {r100['theta_explicit_approx_err_pct']:+.1f}%\n(17.115 vs 14.229)",
        xy=(100, r100["theta_explicit_approx_err_pct"]), xytext=(125, 11.0),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0), fontsize=7.6, color="#b71c1c"
    )
    ax.annotate(
        f"N=500, r=1:\n标准化比值误差 {a2_p[a2_p['N']==500]['std_boundary_ratio_err_pct'].iloc[0]:+.2f}%\n(猜想 5C 数值规律)",
        xy=(500, a2_p[a2_p["N"] == 500]["std_boundary_ratio_err_pct"].iloc[0]), xytext=(160, -7.2),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0), fontsize=7.5, color="#0d47a1"
    )

    ax.set_xscale("log")
    ax.set_xticks([30, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_ylim(-10.0, 28.0)
    ax.set_xlabel("总体资产数 N（对数刻度）")
    ax.set_ylabel("相对误差（%）")
    ax.set_title("(b) 猜想 5C 双口径误差严格分离（p=0.05）")
    ax.legend(loc="center left", fontsize=7.0, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_exhaustive_phase_diagram_v3.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: Universal Theorem 6A (All T, L) + Prop 6C-V3 Common-Date Reversal
# ---------------------------------------------------------------------------
def plot_fig3(tbl_dir: Path, fig_dir: Path) -> None:
    c1 = pd.read_csv(tbl_dir / "c1_universal_6a_and_6c_verification.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5))

    # Panel (a): Universal Theorem 6A across T in {2,3,6,12} and L in {1,3,6}
    ax = axes[0]
    sub6a = c1[c1["test_block"] == "Universal_Theorem_6A"].copy()
    y_pos = np.arange(len(sub6a))
    labels = [s.replace("_", " ") for s in sub6a["spec"]]
    ax.barh(y_pos, sub6a["value_bp"], xerr=1.96 * sub6a["se_bp"], color="#1f77b4", alpha=0.82, capsize=3.0)
    ax.axvline(0.0, color="#222222", lw=1.1)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("E[D_LO-m]（基点/期，±1.96 MC SE）")
    ax.set_title("(a) 通用多期定理 6A 数值验证（全 T≥2、全 L、高斯/拉普拉斯）")

    # Panel (b): Common-date (T=12, L=3, L_vol=3) Strict Non-Mirrored Rank Reversal (Prop 6C-V3)
    ax = axes[1]
    sub6c = c1[c1["test_block"] == "Prop_6C_V3_CommonDates_RankReversal"].copy()
    strats_lbl = ["IVOL\n(逆波动率)", "EW\n(基准=0)", "L-REV\n(线性反转)", "LO-REV\n(纯多头反转)"]

    def _get_val_se(metric: str) -> Tuple[float, float]:
        r = sub6c[sub6c["metric"] == metric]
        if len(r) == 0:
            return 0.0, 0.0
        return float(r["value_bp"].iloc[0]), float(r["se_bp"].iloc[0])

    ctrl_vals = [_get_val_se("E[G_IVOL_ctrl]_bp")[0], 0.0, _get_val_se("E[G_LREV_ctrl]_bp")[0], _get_val_se("E[G_LOREV_ctrl]_bp")[0]]
    ctrl_ses  = [_get_val_se("E[G_IVOL_ctrl]_bp")[1], 0.0, _get_val_se("E[G_LREV_ctrl]_bp")[1], _get_val_se("E[G_LOREV_ctrl]_bp")[1]]
    ep_vals   = [_get_val_se("E[G_IVOL_ep]_bp")[0],   0.0, _get_val_se("E[G_LREV_ep]_bp")[0],   _get_val_se("E[G_LOREV_ep]_bp")[0]]
    ep_ses    = [_get_val_se("E[G_IVOL_ep]_bp")[1],   0.0, _get_val_se("E[G_LREV_ep]_bp")[1],   _get_val_se("E[G_LOREV_ep]_bp")[1]]

    x = np.arange(len(strats_lbl))
    w = 0.35
    ax.bar(x - w / 2, ctrl_vals, width=w, yerr=1.96 * np.array(ctrl_ses), capsize=3, color="#2ca02c", alpha=0.85, label="事前随机对照池 E[G(U_ctrl)]")
    ax.bar(x + w / 2, ep_vals, width=w, yerr=1.96 * np.array(ep_ses), capsize=3, color="#d62728", alpha=0.85, label="事后 Top-K 池 E[G(U_EP)]")
    ax.axhline(0.0, color="#222222", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(strats_lbl, fontsize=8.3)
    ax.set_ylabel("主动收益 E[G]（基点/期，bp）")
    ax.set_title("(b) 同口径可交易日非镜像策略排名翻转（T=12, L=L_vol=3, γ=-0.04）")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_universal_6a_and_6c_verification.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: R5 Paired Bootstrap Noise Decomposition + R6 Cross-Window TC Diff
# ---------------------------------------------------------------------------
def plot_fig4(tbl_dir: Path, fig_dir: Path) -> None:
    d1b = pd.read_csv(tbl_dir / "d1b_kf49_inner_msub_convergence.csv")
    d3b = pd.read_csv(tbl_dir / "d3b_rolling_tc_before_after_diff.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): Inner M_sub convergence on KF49_VW compound K=15
    ax = axes[0]
    sw = d1b[d1b["selection_mode"] == "compound"].copy()
    strats = ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]
    m_order = ["10", "50", "200", "exact_analytical"]
    x = np.arange(len(strats))
    w = 0.24
    colors = {"10": "#d62728", "50": "#ff7f0e", "200": "#1f77b4", "exact_analytical": "#2ca02c"}
    labels_m = {"10": "M_sub=10（小规模抽池对照）", "50": "M_sub=50", "200": "M_sub=200", "exact_analytical": "精确解析（L-MOM零抽池噪声）"}

    present_m = [m for m in ["10", "50", "200"] if m in sw["M_sub"].values]
    offsets = np.linspace(-w, w, len(present_m))
    for off, mv in zip(offsets, present_m):
        vals = []
        for s in strats:
            r = sw[(sw["strategy"] == s) & (sw["M_sub"] == mv)]
            vals.append(float(r["resel_sd"].iloc[0]) if len(r) else np.nan)
        ax.bar(x + off, vals, width=w * 0.92, color=colors[mv], alpha=0.86, label=labels_m[mv])

    # Mark exact analytical L-MOM SD with a star if available
    r_ex = sw[(sw["strategy"] == "L-MOM") & (sw["M_sub"] == "exact_analytical")]
    if len(r_ex):
        ex_sd = float(r_ex["resel_sd"].iloc[0])
        ax.scatter([0], [ex_sd], color="#1b5e20", marker="*", s=160, zorder=8, edgecolor="white", lw=0.6, label=labels_m["exact_analytical"])

    ax.set_ylim(0.0, 0.98)
    ax.set_xticks(x)
    ax.set_xticklabels(strats, fontsize=8.8)
    ax.set_ylabel("重选池面板自举标准差（百分点/年）")
    ax.set_title("(a) 内层对照池规模 M_sub 收敛检验（KF49 VW 复利, K=15）")
    ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.95, ncol=2)

    # Panel (b): Rolling 60m unified-coordinate TC before vs after (30bp vs 0bp impact on D_ann_pct)
    ax = axes[1]
    roll = d3b[(d3b["selection_mode"] == "rolling_formation_pseudo_oos") & (d3b["panel"] == "KF49_VW")].copy()
    roll["cfg"] = roll.apply(lambda r: f"K{int(r['K'])}L{int(r['L'])}\n{r['strategy']}", axis=1)
    roll_sub = roll[roll["K"] == 15].reset_index(drop=True)
    x2 = np.arange(len(roll_sub))
    w2 = 0.36
    ax.bar(x2 - w2 / 2, roll_sub["delta_30_minus_0_pr3"], width=w2, color="#aaaaaa", edgecolor="#555555", label="窗口独立重置（遗漏跨窗换池）")
    ax.bar(x2 + w2 / 2, roll_sub["delta_30_minus_0_v3"], width=w2, color="#1f77b4", edgecolor="#0d47a1", label="统一49行业坐标跨窗持仓")
    ax.axhline(0.0, color="#222222", lw=0.9)
    ax.axhline(0.04, color="#d62728", lw=0.9, ls="--", label="±0.04 pp/年参考线")
    ax.axhline(-0.04, color="#d62728", lw=0.9, ls="--")
    ax.set_xticks(x2)
    ax.set_xticklabels(roll_sub["cfg"], fontsize=7.2)
    ax.set_ylabel("D(30 bp) − D(0 bp)（百分点/年）")
    ax.set_title("(b) 滚动换池跨窗交易成本口径对比（KF49 VW, K=15, L_vol=12）")
    ax.legend(loc="lower left", fontsize=7.1, frameon=True, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_paired_boot_decomp_and_rolling_tc.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate all V3 publication figures.")
    parser.add_argument("--tables-dir", type=str, default="results-v3/tables")
    parser.add_argument("--fig-dir", type=str, default="results-v3/figures")
    args = parser.parse_args()

    tbl_dir = Path(args.tables_dir)
    fig_dir = Path(args.fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)

    plot_fig1(tbl_dir, fig_dir)
    plot_fig2(tbl_dir, fig_dir)
    plot_fig3(tbl_dir, fig_dir)
    plot_fig4(tbl_dir, fig_dir)
    print(f"[Plots V3] Generated 4 figures in {fig_dir}")


if __name__ == "__main__":
    main()
