"""
Publication-grade figures for Work Packages B, C, and D.

Generates:
  1. fig1_theory_vs_mc_refutation.png : Theorem 2A & 3 (G_ctrl, G_ep, D_mom vs sigma_mu; exact refutation of P1-MFP & G_ep sign-flip band)
  2. fig2_heteroskedastic_impossibility.png : Theorem 2B (D_L-MOM < 0 across 3 volatility regimes + Prop 6B D_IVOL < 0)
  3. fig3_superstar_double_crossing.png : Theorem 5 (Non-log-concave superstar mixture double zero-crossing '- -> + -> - -> 0' across K/N)
  4. fig4_nonmirrored_rank_reversals.png : E4 Multi-period non-mirrored strategy D_s & strict rank reversal rates (LO-MOM/LO-REV vs IVOL)
  5. fig5_stress_tests_overview.png : S1-S5 Stress tests (Common factor, Student-t, LogNormal, Compound vs Sum, Costs, Correlated mu-sigma)
  6. fig6_empirical_kf49.png : Work Package D Kenneth French 49 Industry Portfolios (Ex-Post vs Random Draws vs Formation-Only OOS, separating pool vs TS uncertainty)

Usage:
    PYTHONPATH=. python3 -m src.plots --results-dir results
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Configure crisp Chinese + math font fallback
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 180


def plot_fig1_theory_refutation(tables_dir: Path, figs_dir: Path) -> None:
    df = pd.read_csv(tables_dir / "mc_e1_twoperiod_theory.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))

    # Panel A: K=6, N=30, L-MOM: G_ctrl, G_ep, and D_mom vs sigma_mu (showing P1-MFP refutation!)
    sub = df[(df["K"] == 6) & (df["strategy"] == "L-MOM")].sort_values("sigma_mu")
    x = sub["sigma_mu"].to_numpy()
    ax = axes[0]
    ax.axhline(0.0, color="#444444", lw=1.0, ls="--", alpha=0.8)
    ax.plot(x, sub["theory_G_ctrl"] * 1e4, "-", color="#1f77b4", lw=2.0, label="理论 E[G_ctrl] (无偏对照)")
    ax.errorbar(x, sub["G_ctrl_mean"] * 1e4, yerr=1.96 * sub["G_ctrl_se"] * 1e4, fmt="o", color="#1f77b4", ms=5, capsize=3)

    ax.plot(x, sub["theory_G_ep"] * 1e4, "-", color="#2ca02c", lw=2.0, label="理论 E[G_ep] (事后 Top-6)")
    ax.errorbar(x, sub["G_ep_mean"] * 1e4, yerr=1.96 * sub["G_ep_se"] * 1e4, fmt="s", color="#2ca02c", ms=5, capsize=3)

    ax.plot(x, sub["theory_D"] * 1e4, "-", color="#d62728", lw=2.2, label="理论 E[D_mom] = G_ep − G_ctrl (恒负!)")
    ax.errorbar(x, sub["D_mean"] * 1e4, yerr=1.96 * sub["D_se"] * 1e4, fmt="^", color="#d62728", ms=5, capsize=3)

    sig_star = float(sub["theory_sigma_mu_ep_star"].iloc[0])
    ax.axvline(sig_star, color="#2ca02c", ls=":", lw=1.4)
    ax.axvspan(0.0, sig_star, color="#ffcccc", alpha=0.22, label=f"G_ep 变号/翻转带 (σ_μ < {sig_star:.3f})")
    ax.set_title("(a) 线性动量 L-MOM (N=30, K=6, T=2): 证伪 P1-MFP", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("截面漂移离散度 σ_μ")
    ax.set_ylabel("单期主动收益 / 偏差 (bps × λ)")
    ax.legend(fontsize=8.2, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel B: Implementable Long-Only LO-MOM across K=2, 6, 15, 24, 30
    ax2 = axes[1]
    ax2.axhline(0.0, color="#444444", lw=1.0, ls="--", alpha=0.8)
    colors = {2: "#d62728", 6: "#ff7f0e", 15: "#1f77b4", 24: "#9467bd", 30: "#7f7f7f"}
    for K, grp in df[df["strategy"] == "LO-MOM"].groupby("K"):
        grp = grp.sort_values("sigma_mu")
        c = colors.get(int(K), "#333333")
        ax2.errorbar(
            grp["sigma_mu"], grp["D_mean"] * 1e4, yerr=1.96 * grp["D_se"] * 1e4,
            fmt="-o", color=c, ms=4.5, lw=1.8, capsize=2.5, label=f"K={int(K)} (q={int(K)/30:.2f})"
        )
        if int(K) == 2 and grp["theory_D"].notna().all():
            ax2.plot(grp["sigma_mu"], grp["theory_D"] * 1e4, "k--", lw=1.2, label="K=2 精确理论 h(x)")
    ax2.set_title("(b) 可实施多头排序动量 LO-MOM: E[D_LO-MOM] 随 σ_μ 变化", fontsize=10.5, fontweight="bold")
    ax2.set_xlabel("截面漂移离散度 σ_μ")
    ax2.set_ylabel("配对偏差 D_LO-MOM (bps)")
    ax2.legend(fontsize=8.2, loc="lower left")
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(figs_dir / "fig1_theory_vs_mc_refutation.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig2_heteroskedastic(tables_dir: Path, figs_dir: Path) -> None:
    df = pd.read_csv(tables_dir / "mc_e2_heteroskedastic.csv")
    sub = df[df["T"] == 12].copy()
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    regime_labels = {
        "discrete_2pt_extreme": "极端两点异方差 {0.02, 0.20}",
        "lognormal_vol": "对数正态异方差 (σ_log=0.8)",
        "pareto_heavy_vol": "帕累托重尾异方差 (α=3.0)",
    }
    colors = {"discrete_2pt_extreme": "#d62728", "lognormal_vol": "#1f77b4", "pareto_heavy_vol": "#2ca02c"}

    # Panel A: L-MOM D_mean vs q_ratio (Theorem 2B: always < 0!)
    ax = axes[0]
    ax.axhline(0.0, color="#444444", lw=1.0, ls="--")
    for reg, grp in sub[sub["strategy"] == "L-MOM"].groupby("vol_regime"):
        grp = grp.sort_values("q_ratio")
        ax.errorbar(
            grp["q_ratio"], grp["D_mean"] * 1e4, yerr=1.96 * grp["D_se"] * 1e4,
            fmt="-o", color=colors[reg], lw=2.0, ms=5, capsize=3, label=regime_labels[reg]
        )
    ax.set_title("(a) 定理 2B 检验: 任意异方差下 L-MOM 偏差恒负 (T=12)", fontsize=10.2, fontweight="bold")
    ax.set_xlabel("事后选池比例 q = K / N")
    ax.set_ylabel("配对偏差 D_L-MOM (bps × λ)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.25)

    # Panel B: Non-mirrored IVOL D_mean vs q_ratio (Proposition 6B: always < 0!)
    ax2 = axes[1]
    ax2.axhline(0.0, color="#444444", lw=1.0, ls="--")
    for reg, grp in sub[sub["strategy"] == "IVOL"].groupby("vol_regime"):
        grp = grp.sort_values("q_ratio")
        ax2.errorbar(
            grp["q_ratio"], grp["D_mean"] * 1e4, yerr=1.96 * grp["D_se"] * 1e4,
            fmt="-s", color=colors[reg], lw=2.0, ms=5, capsize=3, label=regime_labels[reg]
        )
    ax2.set_title("(b) 命题 6B 检验: 非镜像低波倒数加权 IVOL 偏差恒负 (T=12, L=3)", fontsize=10.2, fontweight="bold")
    ax2.set_xlabel("事后选池比例 q = K / N")
    ax2.set_ylabel("配对偏差 D_IVOL (bps)")
    ax2.legend(fontsize=8.5)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(figs_dir / "fig2_heteroskedastic_impossibility.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig3_superstar_phase(tables_dir: Path, figs_dir: Path) -> None:
    df = pd.read_csv(tables_dir / "mc_e3_superstar_phase.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.7))

    for ax, T_val, title_suffix in zip(axes, [2, 12], ["两期 T=2, L=1", "多期 T=12, L=3"]):
        sub = df[df["T"] == T_val]
        ax.axhline(0.0, color="#333333", lw=1.1, ls="--")
        ax.axvline(0.05, color="#888888", lw=1.0, ls=":", label="明星占比 p = 0.05")

        s_lm = sub[sub["strategy"] == "L-MOM"].sort_values("q_ratio")
        ax.errorbar(
            s_lm["q_ratio"], s_lm["D_mean"] * 1e4, yerr=1.96 * s_lm["D_se"] * 1e4,
            fmt="-o", color="#d62728", lw=2.0, ms=4.5, capsize=2.5, label="L-MOM (线性动量, bps×λ)"
        )
        ax.plot(s_lm["q_ratio"], s_lm["th_vardiff_D_lmom"] * 1e4, "k:", lw=1.4, label="定理 1 方差差公式")

        ax_r = ax.twinx()
        for strat, col, mkr, lbl in [
            ("LO-MOM", "#1f77b4", "s", "LO-MOM (多头前50%, 右轴 bps)"),
            ("LO-TOPQ", "#2ca02c", "^", "LO-TOPQ (多头前25%, 右轴 bps)"),
        ]:
            s_sub = sub[sub["strategy"] == strat].sort_values("q_ratio")
            ax_r.errorbar(
                s_sub["q_ratio"], s_sub["D_mean"] * 1e4, yerr=1.96 * s_sub["D_se"] * 1e4,
                fmt=f"-{mkr}", color=col, lw=1.6, ms=4, capsize=2, alpha=0.88, label=lbl
            )
        # Align zero lines on left and right y-axes
        l_min, l_max = ax.get_ylim()
        r_min, r_max = ax_r.get_ylim()
        l_neg_ratio = abs(l_min) / max(l_max, 1e-9)
        r_neg_ratio = abs(r_min) / max(r_max, 1e-9)
        ratio = max(l_neg_ratio, r_neg_ratio)
        ax.set_ylim(-ratio * l_max, l_max)
        ax_r.set_ylim(-ratio * r_max, r_max)
        ax.set_title(f"定理 5: 稀疏明星混合双穿零相变 ({title_suffix})", fontsize=10.2, fontweight="bold")
        ax.set_xlabel("事后选池比例 q = K / N  (N=100, p=0.05, m=0.20, σ=0.05)")
        ax.set_ylabel("L-MOM 偏差 (bps × λ)", color="#d62728")
        ax_r.set_ylabel("可实施多头动量偏差 (bps)", color="#1f77b4")
        ax.grid(alpha=0.22)

        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax_r.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=7.6, loc="upper right")

    fig.tight_layout()
    fig.savefig(figs_dir / "fig3_superstar_double_crossing.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig4_nonmirrored_reversals(tables_dir: Path, figs_dir: Path) -> None:
    df_s = pd.read_csv(tables_dir / "mc_e4_multiperiod_strategies.csv")
    df_r = pd.read_csv(tables_dir / "mc_e4_rank_reversals.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.9))

    # Panel A: Multi-period D_s (bps/period) for implementable strategies at T=36, L=3, K=10 (or closest)
    T_pick = 36 if 36 in df_s["T"].values else int(df_s["T"].max())
    L_pick = 3 if 3 in df_s["L"].values else int(df_s["L"].max())
    K_pick = 10 if 10 in df_s["K"].values else int(df_s["K"].min())
    sub = df_s[(df_s["T"] == T_pick) & (df_s["L"] == L_pick) & (df_s["K"] == K_pick)]
    strats_show = ["LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"]
    regimes = ["Regime_A_Gaussian_RE", "Regime_B_Heterosked", "Regime_C_LowVol_Anomaly"]
    reg_short = {"Regime_A_Gaussian_RE": "A: 高斯漂移异质", "Regime_B_Heterosked": "B: 纯波动率异方差", "Regime_C_LowVol_Anomaly": "C: 温和低波异象"}

    x = np.arange(len(strats_show))
    w = 0.25
    ax = axes[0]
    ax.axhline(0.0, color="#333333", lw=1.0, ls="--")
    cols = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    for idx, reg in enumerate(regimes):
        vals, errs = [], []
        for s in strats_show:
            row = sub[(sub["regime"] == reg) & (sub["strategy"] == s)]
            vals.append(float(row["D_mean"].iloc[0]) * 1e4 if len(row) else 0.0)
            errs.append(float(row["D_se"].iloc[0]) * 1.96 * 1e4 if len(row) else 0.0)
        ax.bar(x + (idx - 1) * w, vals, width=w, yerr=errs, capsize=3, color=cols[idx], label=reg_short[reg], alpha=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(strats_show, fontsize=9)
    ax.set_ylabel("单期配对主动收益偏差 D_s (bps)")
    ax.set_title(f"(a) 可实施策略多期偏差 (T={T_pick}, L={L_pick}, K={K_pick})", fontsize=10.2, fontweight="bold")
    ax.legend(fontsize=8.2)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Non-mirrored vs mechanical mirror strict rank reversal rates (sample path) + pop reversal markers
    sub_r = df_r[(df_r["T"] == T_pick) & (df_r["L"] == L_pick) & (df_r["K"] == K_pick)]
    pairs_show = ["LO-MOM vs IVOL", "LO-REV vs IVOL", "LO-TOPQ vs IVOL", "POS-MOM vs IVOL", "L-MOM vs L-REV"]
    x2 = np.arange(len(pairs_show))
    ax2 = axes[1]
    for idx, reg in enumerate(regimes):
        rates, lo_e, hi_e, pops = [], [], [], []
        for pr in pairs_show:
            row = sub_r[(sub_r["regime"] == reg) & (sub_r["pair"] == pr)]
            if len(row):
                r_val = float(row["sample_strict_rev_rate"].iloc[0]) * 100
                lo = max(0.0, r_val - float(row["sample_rev_ci95_lo"].iloc[0]) * 100)
                hi = max(0.0, float(row["sample_rev_ci95_hi"].iloc[0]) * 100 - r_val)
                pop = bool(row["pop_strict_reversal"].iloc[0])
            else:
                r_val, lo, hi, pop = 0.0, 0.0, 0.0, False
            rates.append(r_val)
            lo_e.append(lo)
            hi_e.append(hi)
            pops.append(pop)
        bars = ax2.bar(x2 + (idx - 1) * w, rates, width=w, yerr=[lo_e, hi_e], capsize=2.5, color=cols[idx], label=reg_short[reg], alpha=0.9)
        for bx, rv, he, pop in zip(bars, rates, hi_e, pops):
            if pop:
                ax2.text(bx.get_x() + bx.get_width() / 2, rv + he + 1.5, "★", ha="center", va="bottom", color="#d62728", fontsize=10)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(["LO-MOM\nvs IVOL", "LO-REV\nvs IVOL", "LO-TOPQ\nvs IVOL", "POS-MOM\nvs IVOL", "L-MOM vs\nL-REV(镜像)"], fontsize=8.2)
    ax2.set_ylabel("样本严格排序翻转频率 (%)")
    ax2.set_ylim(0, 100)
    ax2.set_title("(b) 非镜像 vs 镜像严格排序翻转 (★表示总体均值严格翻转)", fontsize=10.2, fontweight="bold")
    ax2.legend(fontsize=8.0, loc="upper left")
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(figs_dir / "fig4_nonmirrored_rank_reversals.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig5_stress(tables_dir: Path, figs_dir: Path) -> None:
    df = pd.read_csv(tables_dir / "mc_stress_all.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.8))

    # Panel A: Stress scenarios on LO-MOM and IVOL (D_mean in bps)
    scenarios = [
        "Gaussian_RE_sum_0bps",
        "Homogeneous_beta_1.0",
        "Heterogeneous_beta_sd0.4",
        "Student_t_df5_sum",
        "Student_t_df3_sum",
        "LogNormal_Bounded_sum",
        "LogNormal_Bounded_compound",
        "Gaussian_RE_tc_30bps",
    ]
    labels = [
        "基准高斯(加总,0bp)",
        "共同因子(同β=1)",
        "共同因子(异β=0.4)",
        "重尾 Student-t(df=5)",
        "重尾 Student-t(df=3)",
        "有界对数正态(加总)",
        "有界对数正态(复利)",
        "交易成本(30bps单边)",
    ]
    y = np.arange(len(scenarios))
    ax = axes[0]
    ax.axvline(0.0, color="#333333", lw=1.0, ls="--")
    for offset, strat, col in [(-0.18, "LO-MOM", "#1f77b4"), (0.18, "IVOL", "#ff7f0e")]:
        vals, errs = [], []
        for sc in scenarios:
            r = df[(df["scenario"] == sc) & (df["strategy"] == strat)]
            vals.append(float(r["D_mean"].iloc[0]) * 1e4 if len(r) else 0.0)
            errs.append(float(r["D_se"].iloc[0]) * 1.96 * 1e4 if len(r) else 0.0)
        ax.barh(y + offset, vals, height=0.34, xerr=errs, capsize=2.5, color=col, label=strat, alpha=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(min(ax.get_xlim()[0], -75), max(ax.get_xlim()[1], 24))
    ax.set_xlabel("单期配对偏差 D_s (bps)")
    ax.set_title("(a) S1–S4 现实摩擦与分布偏离压力测试 (N=40, K=8, T=24)", fontsize=10.0, fontweight="bold")
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(axis="x", alpha=0.25)

    # Panel B: S5 Correlated (mu_i, sigma_i) scanning gamma (Open Problem C2)
    s5 = df[df["stress_group"] == "S5_CorrelatedMuSigma"].copy()
    s5["gamma"] = s5["scenario"].str.replace("gamma_", "", regex=False).astype(float)
    ax2 = axes[1]
    ax2.axhline(0.0, color="#333333", lw=1.0, ls="--")
    for strat, col, mkr in [("LO-MOM", "#1f77b4", "o"), ("LO-REV", "#2ca02c", "^"), ("IVOL", "#d62728", "s")]:
        g = s5[s5["strategy"] == strat].sort_values("gamma")
        ax2.errorbar(
            g["gamma"], g["D_mean"] * 1e4, yerr=1.96 * g["D_se"] * 1e4,
            fmt=f"-{mkr}", color=col, lw=2.0, ms=5, capsize=3, label=strat
        )
    ax2.set_title("(b) S5 开放问题 C2: 漂移-波动相关性 γ 扫描", fontsize=10.0, fontweight="bold")
    ax2.set_xlabel("斜率参数 γ  (μ_i = μ_0 + γ(σ_i − E[σ]))")
    ax2.set_ylabel("单期配对偏差 D_s (bps)")
    ax2.legend(fontsize=8.5)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(figs_dir / "fig5_stress_tests_overview.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig6_empirical_kf49(tables_dir: Path, figs_dir: Path) -> None:
    p_main = tables_dir / "emp_kf49_main_and_sensitivity.csv"
    p_oos = tables_dir / "emp_kf49_formation_vs_expost_oos.csv"
    if not (p_main.exists() and p_oos.exists()):
        print("[plots] KF49 empirical tables not found; skipping fig6.")
        return
    df = pd.read_csv(p_main)
    df_oos = pd.read_csv(p_oos)

    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.8))

    # Panel A: KF49_VW Full Balanced (compound, L=3, tc=0) D_mean (annualized %) vs K, with Block Bootstrap 95% CI
    sub = df[
        (df["panel"] == "KF49_VW")
        & (df["period"] == "Full_Balanced")
        & (df["selection_mode"] == "compound")
        & (df["L"] == 3)
        & (df["tc_bps"] == 0.0)
    ]
    ax = axes[0]
    ax.axhline(0.0, color="#333333", lw=1.0, ls="--")
    for strat, col, mkr in [("LO-MOM", "#1f77b4", "o"), ("LO-REV", "#2ca02c", "^"), ("LO-TOPQ", "#9467bd", "d"), ("IVOL", "#d62728", "s")]:
        g = sub[sub["strategy"] == strat].sort_values("K")
        y_ann = g["D_mean_ann_pct"].to_numpy()
        lo = y_ann - g["ts_boot_ci95_lo"].to_numpy() * 1200.0
        hi = g["ts_boot_ci95_hi"].to_numpy() * 1200.0 - y_ann
        ax.errorbar(
            g["K"], y_ann, yerr=[np.maximum(lo, 0), np.maximum(hi, 0)],
            fmt=f"-{mkr}", color=col, lw=1.9, ms=5, capsize=3, label=strat
        )
    ax.set_title("(a) Kenneth French 49 行业 (VW, 1969–最新, L=3): 事后赢家 − 随机池", fontsize=9.8, fontweight="bold")
    ax.set_xlabel("入选行业数 K (总计 49 行业)")
    ax.set_ylabel("年化相对偏差 D_s (%/年, 误差线为月度块自助法 95% CI)")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.25)

    # Panel B: Same-calendar 1997–Latest comparison: Formation-Only OOS vs Ex-Post Top-K vs Random Control (K=10, L=3)
    oos_sub = df_oos[(df_oos["panel"] == "KF49_VW") & (df_oos["K"] == 10) & (df_oos["L"] == 3)]
    strats_show = ["LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"]
    x = np.arange(len(strats_show))
    w = 0.26
    ax2 = axes[1]
    ax2.axhline(0.0, color="#333333", lw=1.0, ls="--")
    g_ctrl = [float(oos_sub[oos_sub["strategy"] == s]["G_ctrl_mean"].iloc[0]) * 1200.0 for s in strats_show]
    g_form = [float(oos_sub[oos_sub["strategy"] == s]["G_form_oos"].iloc[0]) * 1200.0 for s in strats_show]
    g_ep = [float(oos_sub[oos_sub["strategy"] == s]["G_ep_in_eval"].iloc[0]) * 1200.0 for s in strats_show]

    ax2.bar(x - w, g_ctrl, width=w, color="#7f7f7f", label="随机对照池均值 (2000 抽池)")
    ax2.bar(x, g_form, width=w, color="#1f77b4", label="形成期选池样本外 (1969–1996 选)")
    ax2.bar(x + w, g_ep, width=w, color="#d62728", label="评价期事后赢家池 (1997–最新选)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(strats_show, fontsize=9)
    ylo, yhi = ax2.get_ylim()
    ax2.set_ylim(ylo, yhi * 1.12)
    ax2.set_ylabel("1997–最新评价期年化主动收益 G_s (%/年)")
    ax2.set_title("(b) 同日历对照 (1997–最新, K=10, L=3): 形成期样本外 vs 事后赢家", fontsize=9.8, fontweight="bold")
    ax2.legend(fontsize=8.0, loc="upper left")
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(figs_dir / "fig6_empirical_kf49.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=str, default="results")
    args = parser.parse_args()
    root = Path(args.results_dir)
    tables_dir = root / "tables"
    figs_dir = root / "figures"
    figs_dir.mkdir(parents=True, exist_ok=True)

    plot_fig1_theory_refutation(tables_dir, figs_dir)
    plot_fig2_heteroskedastic(tables_dir, figs_dir)
    plot_fig3_superstar_phase(tables_dir, figs_dir)
    plot_fig4_nonmirrored_reversals(tables_dir, figs_dir)
    plot_fig5_stress(tables_dir, figs_dir)
    plot_fig6_empirical_kf49(tables_dir, figs_dir)
    print(f"[plots] Generated figures in {figs_dir}")


if __name__ == "__main__":
    main()
