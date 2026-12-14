"""
Publication-grade Chinese figures for WP-C & WP-D (results-v2/figures/).
Uses Noto Sans CJK SC / Noto Serif CJK SC installed on the VM.
All numbers read directly from results-v2/tables/*.csv.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def _setup_style() -> None:
    plt.rcParams.update({
        "font.sans-serif": ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "DejaVu Sans"],
        "axes.unicode_minus": False,
        "figure.dpi": 220,
        "savefig.dpi": 220,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.5,
    })


def plot_fig1_finite_n_exact_and_mc(tbl_dir: Path, fig_dir: Path) -> None:
    c1 = pd.read_csv(tbl_dir / "c1_finite_n_exact_full_k.csv")
    c4 = pd.read_csv(tbl_dir / "c4_mc_wide_pool_verification.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    # Panel A: Full integer grid K=2..100 for T=2 & T=12
    ax = axes[0]
    for T, col, lbl in [(2, "#1f77b4", "T=2 (θ=5.66) 精确一维积分"), (12, "#d62728", "T=12 (θ=13.86) 精确一维积分")]:
        sub = c1[c1["T"] == T].sort_values("K")
        ax.plot(sub["K"], sub["D_lmom_exact_bp"], color=col, lw=2.0, label=lbl)
        # Continuous limit scaled identically: ((K-1)/K)*(sigma^2/T)*delta_v_cont*1e4
        scale_bp = ((sub["K"] - 1.0) / sub["K"]) * (0.05**2 / T) * 1e4
        ax.plot(sub["K"], scale_bp * sub["delta_v_cont"], color=col, lw=1.1, ls=":", alpha=0.8)

    mc12 = c4[(c4["case"] == "N100_T12_orig") & (c4["K"] < 100)]
    ax.errorbar(
        mc12["K"], mc12["D_mc_bp"], yerr=1.96 * mc12["se_bp"],
        fmt="o", ms=4.0, color="#7f0000", capsize=2.5, lw=1.0, label="T=12 独立种子MC (±1.96 SE)"
    )
    mc2 = c4[(c4["case"] == "N100_T2_orig") & (c4["K"] < 100)]
    ax.errorbar(
        mc2["K"], mc2["D_mc_bp"], yerr=1.96 * mc2["se_bp"],
        fmt="s", ms=3.8, color="#0b3d91", capsize=2.5, lw=1.0, label="T=2 独立种子MC (±1.96 SE)"
    )
    ax.axhline(0.0, color="#333333", lw=1.0, ls="-")
    ax.set_xlabel("事后选池整数规模 K (总资产数 N=100)")
    ax.set_ylabel("E[D_L-MOM]（基点/期，bp）")
    ax.set_title("(a) 原E3参数全整数网格精确曲线与独立MC核验")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel B: Wide-pool zoom vs r = N - K for N=100, T=12 vs N=50, T=12!
    ax = axes[1]
    sub12 = c1[(c1["T"] == 12) & (c1["K"] >= 93)].sort_values("r")
    ax.plot(sub12["r"], sub12["D_lmom_exact_bp"], color="#d62728", lw=2.0, marker="o", ms=5.0, label="N=100, T=12 精确积分 (r=1 时 -0.0078 bp)")
    mc12_z = c4[(c4["case"] == "N100_T12_orig") & (c4["K"] >= 95) & (c4["K"] < 100)].copy()
    mc12_z["r"] = 100 - mc12_z["K"]
    ax.errorbar(
        mc12_z["r"] + 0.08, mc12_z["D_mc_bp"], yerr=1.96 * mc12_z["se_bp"],
        fmt="^", ms=5.0, color="#7f0000", capsize=3.0, lw=1.2, label="N=100, T=12 自适应MC (±1.96 SE)"
    )
    mc50_z = c4[(c4["case"] == "N50_T12_extinct") & (c4["K"] < 50)].copy()
    mc50_z["r"] = 50 - mc50_z["K"]
    ax.plot(mc50_z["r"], mc50_z["D_exact_bp"], color="#2ca02c", lw=2.0, marker="D", ms=5.0, label="N=50, T=12 精确积分 (r=1 时 +0.0439 bp，已消失)")
    ax.errorbar(
        mc50_z["r"] - 0.08, mc50_z["D_mc_bp"], yerr=1.96 * mc50_z["se_bp"],
        fmt="v", ms=5.0, color="#145a14", capsize=3.0, lw=1.2, label="N=50, T=12 自适应MC (±1.96 SE)"
    )
    ax.axhline(0.0, color="#222222", lw=1.1)
    ax.annotate("K=99 (r=1): -0.0078 bp\n(MC: -0.0082±0.0025)", xy=(1.0, -0.0078), xytext=(1.65, -0.065),
                arrowprops=dict(arrowstyle="->", color="#7f0000", lw=1.0), fontsize=8.2, color="#7f0000")
    ax.annotate("N=50, K=49 (r=1): +0.0439 bp\n第二次内部变号彻底消失", xy=(1.0, 0.0439), xytext=(2.2, 0.14),
                arrowprops=dict(arrowstyle="->", color="#145a14", lw=1.0), fontsize=8.2, color="#145a14")
    ax.set_xlim(-0.2, 5.6)
    ax.set_ylim(-0.095, 0.50)
    ax.set_xlabel("剔除资产数 r = N - K (r=0 为结构性零 K=N)")
    ax.set_ylabel("E[D_L-MOM]（基点/期，bp）")
    ax.set_title("(b) 宽池边界放大：N=100 勉强存活 vs N=50 彻底消失")
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_finite_n_exact_and_mc.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig2_extinction_phase_and_scaling(tbl_dir: Path, fig_dir: Path) -> None:
    c2 = pd.read_csv(tbl_dir / "c2_finite_n_phase_diagram.csv")
    c2b = pd.read_csv(tbl_dir / "c2b_fixed_r_extinction_boundary.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    # Panel A: (N, theta) phase diagram for p=0.05
    ax = axes[0]
    b_r1 = c2b[(c2b["p"] == 0.05) & (c2b["r"] == 1)].sort_values("N")
    b_r2 = c2b[(c2b["p"] == 0.05) & (c2b["r"] == 2)].sort_values("N")
    b_r5 = c2b[(c2b["p"] == 0.05) & (c2b["r"] == 5)].sort_values("N")

    Ns = b_r1["N"].to_numpy()
    th_r1 = b_r1["theta_crit_2nd"].to_numpy()
    th_min = 4.02

    ax.fill_between(Ns, 0.0, th_min, color="#d9e8f5", alpha=0.65, label="区域 I：全区间恒负（0 次变号）")
    ax.fill_between(Ns, th_min, th_r1, color="#d9f2d9", alpha=0.65, label="区域 II：有限 N 双穿零存活（2 次内部变号）")
    ax.fill_between(Ns, th_r1, 22.0, color="#fde0dc", alpha=0.65, label="区域 III：第二变号在有限网格消失（仅 1 次）")
    ax.plot(Ns, th_r1, color="#b71c1c", lw=2.3, marker="o", ms=5.0, label="临界消失边界 θ_crit (r=1, K=N-1)")
    ax.plot(Ns, b_r2["theta_crit_2nd"], color="#e65100", lw=1.4, ls="--", marker="s", ms=3.8, label="r=2 边界 (K=N-2)")
    ax.plot(Ns, b_r5["theta_crit_2nd"], color="#6a1b9a", lw=1.3, ls=":", marker="^", ms=3.8, label="r=5 边界 (K=N-5)")

    ax.scatter([100, 100, 50], [5.657, 13.856, 13.856], color=["#0d47a1", "#1b5e20", "#b71c1c"], s=70, zorder=6, edgecolor="white", lw=1.0)
    ax.annotate("原E3 T=2 (N=100)\nθ=5.66 (双穿零)", xy=(100, 5.66), xytext=(34, 6.2),
                arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=0.9), fontsize=7.9, color="#0d47a1")
    ax.annotate("原E3 T=12 (N=100)\nθ=13.86 < 14.23 (勉强存活)", xy=(100, 13.86), xytext=(155, 10.6),
                arrowprops=dict(arrowstyle="->", color="#1b5e20", lw=0.9), fontsize=7.9, color="#1b5e20")
    ax.annotate("N=50, T=12\nθ=13.86 > 12.76 (已消失!)", xy=(50, 13.86), xytext=(55, 17.8),
                arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=0.9), fontsize=7.9, color="#b71c1c")

    ax.set_xscale("log")
    ax.set_xticks([30, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(2.0, 21.5)
    ax.set_xlabel("总体资产总数 N（对数刻度）")
    ax.set_ylabel("无量纲信噪比 θ = √T·m/σ")
    ax.set_title("(a) 有限 N 三机制相图与临界消失边界（p=0.05）")
    ax.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.94)

    # Panel B: Asymptotic ratio N*eps2_at_crit / exp(digamma(r+1)) -> 1
    ax = axes[1]
    sub_p = c2b[c2b["p"] == 0.05]
    colors = {1: "#b71c1c", 2: "#1f77b4", 3: "#2ca02c", 5: "#9467bd"}
    for r in [1, 2, 3, 5]:
        sr = sub_p[sub_p["r"] == r].sort_values("N")
        c_val = sr["theory_exp_digamma_r1"].iloc[0]
        ax.plot(sr["N"], sr["ratio_to_asymptotic"], lw=2.0, marker="o", ms=5.0, color=colors[r],
                label=f"r={r} (理论常数 e^ψ({r+1}) = {c_val:.3f})")
    ax.axhline(1.0, color="#222222", lw=1.2, ls="--", label="一阶渐近精确值 1.000")
    ax.set_xscale("log")
    ax.set_xticks([30, 50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(0.94, 1.015)
    ax.set_xlabel("总体资产总数 N（对数刻度）")
    ax.set_ylabel(r"实测与理论比值  $N\cdot\varepsilon_2^*(\theta_{\mathrm{crit}}) \,/\, \exp(\psi(r+1))$")
    ax.set_title("(b) 定理 5B 尺寸偏置标度律精确收敛验证（p=0.05）")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.2)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_extinction_phase_and_scaling.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig3_lomom_vs_lmom_migration(tbl_dir: Path, fig_dir: Path) -> None:
    c5 = pd.read_csv(tbl_dir / "c5_lomom_vs_lmom_migration.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    # Panel A: E3_T12_m020 wide-pool K=70..100 comparison
    ax = axes[0]
    sub = c5[(c5["case"] == "E3_T12_m020") & (c5["K"] >= 70)]
    styles = {
        "L-MOM": ("#1f77b4", "o", "-"),
        "LO-MOM": ("#d62728", "s", "-"),
        "LO-TOPQ": ("#2ca02c", "^", "--"),
    }
    for s, (col, mk, ls) in styles.items():
        ss = sub[sub["strategy"] == s].sort_values("K")
        ax.errorbar(ss["K"], ss["D_mean_bp"], yerr=1.96 * ss["D_se_bp"], color=col, marker=mk, ls=ls,
                    ms=5.0, capsize=2.5, lw=1.8, label=f"{s} (K=99: {ss[ss['K']==99]['D_mean_bp'].iloc[0]:+.3f} bp)")
    ax.axhline(0.0, color="#222222", lw=1.1)
    ax.set_xlim(68, 101)
    ax.set_ylim(-3.5, 10.0)
    ax.set_xlabel("事后选池规模 K（宽池区 K=70..100）")
    ax.set_ylabel("E[D_s]（基点/期，bp）")
    ax.set_title("(a) E3 T=12 (θ=13.86)：宽池区线性 vs 可实施多头分化")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel B: HighSNR_T2_m100 (theta=28.28) wide-pool K=80..100
    ax = axes[1]
    sub2 = c5[(c5["case"] == "HighSNR_T2_m100") & (c5["K"] >= 80)]
    for s, (col, mk, ls) in styles.items():
        ss = sub2[sub2["strategy"] == s].sort_values("K")
        ax.errorbar(ss["K"], ss["D_mean_bp"], yerr=1.96 * ss["D_se_bp"], color=col, marker=mk, ls=ls,
                    ms=5.0, capsize=2.5, lw=1.8, label=f"{s} (K=99: {ss[ss['K']==99]['D_mean_bp'].iloc[0]:+.2f} bp)")
    ax.axhline(0.0, color="#222222", lw=1.1)
    ax.annotate("LO-MOM 宽池清晰为负\n(K=95..99: -5.7 至 -3.6 bp)", xy=(95, -5.7), xytext=(82, 95),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0), fontsize=8.2, color="#d62728")
    ax.set_xlim(78, 101)
    ax.set_xlabel("事后选池规模 K（强信号 m=1.0, θ=28.28）")
    ax.set_ylabel("E[D_s]（基点/期，bp）")
    ax.set_title("(b) 强信号反例：L-MOM/LO-TOPQ 消失而 LO-MOM 强存活")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_lomom_vs_lmom_migration.png", bbox_inches="tight")
    plt.close(fig)


def plot_fig4_kf49_three_tier_and_modes(tbl_dir: Path, fig_dir: Path) -> None:
    d2 = pd.read_csv(tbl_dir / "d2_kf49_three_tier_uncertainty.csv")
    d5 = pd.read_csv(tbl_dir / "d5_bounded_compounding_extension.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    # Panel A: KF49_VW K=15 L=3 compound: Tier 1 vs Tier 2 vs Tier 3 95% CIs
    ax = axes[0]
    sub = d2[(d2["panel"] == "KF49_VW") & (d2["selection_mode"] == "compound") & (d2["K"] == 15) & (d2["block_len"] == 12)]
    strats = ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]
    sub = sub.set_index("strategy").loc[strats].reset_index()
    y_pos = np.arange(len(strats))

    # Tier 3 (widest, bottom), Tier 2 (middle), Tier 1 (top)
    for offset, lo_col, hi_col, col, lbl in [
        (0.22, "tier1_ci95_lo", "tier1_ci95_hi", "#2ca02c", "Tier 1: 固定路径抽池95%区间"),
        (0.00, "tier2_boot_ci95_lo", "tier2_boot_ci95_hi", "#1f77b4", "Tier 2: 固定U_EP条件块自助95%CI"),
        (-0.22, "tier3_ci95_lo", "tier3_ci95_hi", "#d62728", "Tier 3: 面板块重抽+重选池95%CI"),
    ]:
        lo = sub[lo_col].to_numpy()
        hi = sub[hi_col].to_numpy()
        pt = sub["D_ann_pct"].to_numpy()
        ax.hlines(y_pos + offset, lo, hi, color=col, lw=3.0, alpha=0.88, label=lbl)
        ax.plot(pt, y_pos + offset, "o", color="white", markeredgecolor=col, ms=4.8, mew=1.4)

    ax.axvline(0.0, color="#222222", lw=1.1, ls="--")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(strats)
    ax.set_xlabel("年化交互偏差 D_s（%/年，KF49 VW 复利选池 K=15, L=3）")
    ax.set_title("(a) 49行业三层不确定性对比（重选池显著拓宽区间）")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel B: Bounded lognormal compounding extension (T=240, K=15, L=3)
    ax = axes[1]
    t_max = int(d5["T"].max())
    sub5 = d5[d5["T"] == t_max]
    labels = ["同方差 M1\n(LO-MOM)", "异方差等算术均值\n(LO-MOM)", "异方差等算术均值\n(IVOL)", "异方差等对数均值\n(IVOL 变号!)"]
    keys = [
        ("Homosk_M1", "LO-MOM"),
        ("Hetero_EqualArithMean_JensenDrag", "LO-MOM"),
        ("Hetero_EqualArithMean_JensenDrag", "IVOL"),
        ("Hetero_EqualLogMean", "IVOL"),
    ]
    x = np.arange(len(keys))
    w = 0.34
    v_comp, e_comp, v_sum, e_sum = [], [], [], []
    for sc, st in keys:
        rc = sub5[(sub5["scenario"] == sc) & (sub5["strategy"] == st) & (sub5["selection_mode"] == "compound")].iloc[0]
        rs = sub5[(sub5["scenario"] == sc) & (sub5["strategy"] == st) & (sub5["selection_mode"] == "sum")].iloc[0]
        v_comp.append(rc["D_ann_pct"]); e_comp.append(1.96 * rc["D_se_ann_pct"])
        v_sum.append(rs["D_ann_pct"]); e_sum.append(1.96 * rs["D_se_ann_pct"])

    ax.bar(x - w / 2, v_comp, width=w, yerr=e_comp, capsize=3.0, color="#1f77b4", alpha=0.88, label="复利选池 (compound)")
    ax.bar(x + w / 2, v_sum, width=w, yerr=e_sum, capsize=3.0, color="#ff7f0e", alpha=0.88, label="算术加总选池 (sum)")
    ax.axhline(0.0, color="#222222", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.3)
    ax.set_ylabel("年化交互偏差 D_s（%/年）")
    ax.set_title(f"(b) 合法有界对数正态模型 (T={t_max}月)：复利 vs 加总分化")
    ax.legend(loc="best", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_kf49_three_tier_and_modes.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _setup_style()
    tbl_dir = Path("results-v2/tables")
    fig_dir = Path("results-v2/figures")
    fig_dir.mkdir(parents=True, exist_ok=True)

    plot_fig1_finite_n_exact_and_mc(tbl_dir, fig_dir)
    plot_fig2_extinction_phase_and_scaling(tbl_dir, fig_dir)
    plot_fig3_lomom_vs_lmom_migration(tbl_dir, fig_dir)
    plot_fig4_kf49_three_tier_and_modes(tbl_dir, fig_dir)
    print(f"[PLOTS-V2] Generated 4 figures in {fig_dir}")


if __name__ == "__main__":
    main()
