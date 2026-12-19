#!/usr/bin/env python3
"""Generate publication-quality vector PDF figures for the revised V6 manuscript.

All plotted numbers are read directly from saved reproduction outputs:
- out/pedagogical_and_scaling.json
- out/original_12rows_metrics.csv
- out/original_4cells_paired_risk.csv
- out/supplementary_n5k3_metrics.csv
- out/supplementary_n5k3_paired_risk.csv
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPRO_DIR = Path(__file__).resolve().parent
OUT_DIR = REPRO_DIR / "out"
FIG_DIR = REPRO_DIR.parent / "manuscript" / "figures"

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
        "mathtext.fontset": "cm",
        "font.size": 9.3,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def make_fig1_two_benchmarks() -> None:
    """Figure 1: Three-asset illustrative example distinguishing the two benchmarks."""
    ped = json.loads((OUT_DIR / "pedagogical_and_scaling.json").read_text())["pedagogical"]
    ex = ped["example_nondegenerate_negative_psi"]

    pool_labels = [r"$V=\{1,2\}$", r"$V=\{1,3\}$", r"$V=\{2,3\}$"]
    keys = ["1,2", "1,3", "2,3"]
    p_vals = [ex["p_V"][k] for k in keys]
    u_vals = [1.0 / 3.0] * 3
    g_vals = [ex["g_V_bp"][k] for k in keys]
    contrib = [(p - 1.0 / 3.0) * g for p, g in zip(p_vals, g_vals)]

    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.35), dpi=300)
    x = np.arange(3)
    w = 0.34

    # Left panel: Outer pool probability vs uniform control
    ax = axes[0]
    b1 = ax.bar(x - w / 2, p_vals, width=w, color="#1f4e79", label=r"Outer screen $p_V$")
    b2 = ax.bar(
        x + w / 2, u_vals, width=w, color="#c2d0de", edgecolor="#5b6d80", linewidth=0.75,
        label=r"Uniform control $\binom{3}{2}^{-1}=\frac{1}{3}$",
    )
    ax.set_xticks(x)
    ax.set_xticklabels(pool_labels)
    ax.set_ylabel("Pool selection probability")
    ax.set_ylim(0, 1.15)
    ax.set_title("(a) Outer screen vs. uniform-pool control", pad=8)
    ax.legend(frameon=False, loc="upper right")
    for rect in b1:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.025, f"{h:.3f}",
                ha="center", va="bottom", fontsize=8.0, color="#1f4e79")
    for rect in b2:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.025, "0.333",
                ha="center", va="bottom", fontsize=8.0, color="#4a5a6a")

    # Right panel: Inner active payoff g_V (all > 0) and weighted contrast (net < 0)
    ax = axes[1]
    b3 = ax.bar(x - w / 2, g_vals, width=w, color="#2e7d6b",
                label=r"Active payoff $g_V$")
    colors_c = ["#b03a2e" if c < 0 else "#d4882a" for c in contrib]
    ax.bar(x + w / 2, contrib, width=w, color=colors_c,
           label=r"Term $(p_V-\frac{1}{3})g_V$")
    ax.axhline(0, color="#333333", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(pool_labels)
    ax.set_ylabel("Basis points per period (bp)")
    ax.set_ylim(-22, 68)
    ax.set_title("(b) Inner active payoff and net contrast", pad=8)
    ax.legend(frameon=False, loc="upper left", fontsize=8.0)
    for rect in b3:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 1.4, f"+{h:.1f}",
                ha="center", va="bottom", fontsize=8.0, color="#1f5e50")
    for xi, c in zip(x, contrib):
        va = "bottom" if c >= 0 else "top"
        dy = 1.4 if c >= 0 else -1.8
        ax.text(xi + w / 2, c + dy, f"{c:+.1f}",
                ha="center", va=va, fontsize=8.0, color="#8c2d23" if c < 0 else "#9e6218")

    # Summary box cleanly placed in open upper-right space
    ax.text(
        0.98, 0.97,
        f"Screened avg: {ex['screened_avg_g_bp']:.2f} bp\n"
        f"Uniform avg: {ex['uniform_avg_g_bp']:.2f} bp\n"
        + r"$\Psi_{0.2} = " + f"{ex['psi_bp']:.2f}$ bp",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.7,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8f9fa", edgecolor="#cccccc", lw=0.7),
    )

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "fig1_two_benchmarks.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig2_information_boundary() -> None:
    """Figure 2: Information boundary q/T + L/T <= 1 in the (L/T, q/T) plane."""
    fig, ax = plt.subplots(figsize=(6.2, 4.45), dpi=300)

    x = np.linspace(0.0, 1.0, 400)
    y_bnd = 1.0 - x

    ax.fill_between(x, y_bnd, 1.0, color="#f6d6d3", alpha=0.62,
                    label=r"Infeasible: $q+L > T$ ($\lambda < \lambda_*$)")
    ax.fill_between(x, 0.0, y_bnd, color="#d6ebf2", alpha=0.68,
                    label=r"Interior split: $q+L < T$ ($\lambda > \lambda_*$)")
    ax.plot([0.002, 0.998], [1.0, 1.0], color="#8c1d18", linewidth=2.3, linestyle="--",
            label=r"Hard screen: $q/T = 1$ ($\lambda = 0$, infeasible)")
    ax.plot(x, y_bnd, color="#0d3b66", linewidth=2.6, solid_capstyle="butt",
            label=r"Attained equality: $q/T = 1 - L/T$ ($\lambda = \lambda_*$)")

    # Boundary operating points (carefully placed with zero overlap)
    pts_bnd = [
        (1 / 120, 119 / 120, "Cell 0 (T=120, L=1)", (0.075, -0.02)),
        (20 / 120, 100 / 120, "Example (T=120, L=20, " + r"$\lambda_*=0.2$)", (0.075, 0.025)),
        (2 / 7, 5 / 7, "Cells 1–2 (T=7, L=2)", (0.065, 0.025)),
        (3 / 8, 5 / 8, "Cell 3 & S1–S2 (T=8, L=3)", (0.065, 0.025)),
    ]
    for lx, qy, lbl, (dx, dy) in pts_bnd:
        ax.scatter([lx], [qy], s=42, color="#0d3b66", edgecolor="white", linewidth=0.9, zorder=5)
        ax.annotate(
            lbl, xy=(lx, qy), xytext=(lx + dx, qy + dy),
            fontsize=7.9, color="#0d3b66", va="center",
            arrowprops=dict(arrowstyle="-", color="#0d3b66", lw=0.7, shrinkA=2, shrinkB=4),
            zorder=6,
        )

    # Interior check points (lambda = 2 * lambda_*)
    pts_int = [
        (2 / 7, 1.0 / (1.0 + 2 * (2 / 5)), "Cells 1–2\ninterior", (-0.175, -0.02)),
        (3 / 8, 1.0 / (1.0 + 2 * (3 / 5)), "Cell 3 & S1–S2\ninterior", (-0.215, -0.065)),
    ]
    for lx, qy, lbl, (dx, dy) in pts_int:
        ax.scatter([lx], [qy], s=36, marker="D", color="#2e7d6b", edgecolor="white", linewidth=0.8, zorder=5)
        ax.annotate(
            lbl, xy=(lx, qy), xytext=(lx + dx, qy + dy),
            fontsize=7.7, color="#1f5e50", va="center",
            arrowprops=dict(arrowstyle="-", color="#1f5e50", lw=0.65, shrinkA=2, shrinkB=4),
            zorder=6,
        )

    # Region text annotations placed in completely open space
    ax.text(0.76, 0.78, "No unbiased estimator\n" + r"($q + L > T$)",
            ha="center", va="center", fontsize=9.3, fontweight="bold", color="#8c1d18")
    ax.text(0.32, 0.16, "Unbiased via three-way split\n" + r"($q + L < T$)",
            ha="center", va="center", fontsize=9.3, fontweight="bold", color="#1b4965")

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel(r"Inner lookback fraction $L/T$")
    ax.set_ylabel(r"Outer effective information fraction $q/T = (1+\lambda)^{-1}$")
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.grid(True, linestyle=":", alpha=0.35, color="#888888")
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, -0.145), ncol=2,
        frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=8.0,
    )

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_information_boundary.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig3_risk_tradeoff() -> None:
    """Figure 3: Same-target Bias, SD, and RMSE comparison at equality across 6 designs."""
    orig_rows = list(csv.DictReader((OUT_DIR / "original_12rows_metrics.csv").open()))
    supp_rows = list(csv.DictReader((OUT_DIR / "supplementary_n5k3_metrics.csv").open()))

    configs = [
        ("Cell 0\n(3,2,1)",
         next(r for r in orig_rows if r["cell"] == "0" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in orig_rows if r["cell"] == "0" and r["regime"] == "end" and r["method"] == "omit_facet")),
        ("Cell 1\n(4,3,1)",
         next(r for r in orig_rows if r["cell"] == "1" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in orig_rows if r["cell"] == "1" and r["regime"] == "end" and r["method"] == "omit_facet")),
        ("Cell 2\n(4,3,2)",
         next(r for r in orig_rows if r["cell"] == "2" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in orig_rows if r["cell"] == "2" and r["regime"] == "end" and r["method"] == "omit_facet")),
        ("Cell 3\n(5,4,2)",
         next(r for r in orig_rows if r["cell"] == "3" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in orig_rows if r["cell"] == "3" and r["regime"] == "end" and r["method"] == "omit_facet")),
        ("S1*\n(5,3,2)\n" + r"$\rho{=}{+}0.65$",
         next(r for r in supp_rows if r["case_id"] == "S1" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in supp_rows if r["case_id"] == "S1" and r["regime"] == "end" and r["method"] == "omit_facet")),
        ("S2*\n(5,3,2)\n" + r"$\rho{=}{-}0.35$",
         next(r for r in supp_rows if r["case_id"] == "S2" and r["regime"] == "end" and r["method"] == "corrected"),
         next(r for r in supp_rows if r["case_id"] == "S2" and r["regime"] == "end" and r["method"] == "omit_facet")),
    ]

    labels = [c[0] for c in configs]
    abs_bias_corr = [abs(float(c[1]["bias_vs_qmc_bp"])) for c in configs]
    abs_bias_omit = [abs(float(c[2]["bias_vs_qmc_bp"])) for c in configs]
    sd_omit = [float(c[2]["sd_bp"]) for c in configs]
    rmse_corr = [float(c[1]["rmse_vs_qmc_bp"]) for c in configs]
    rmse_omit = [float(c[2]["rmse_vs_qmc_bp"]) for c in configs]

    x = np.arange(len(configs))
    w = 0.35

    fig, axes = plt.subplots(1, 2, figsize=(8.1, 3.45), dpi=300)

    # Panel (a): |Bias| in bp
    ax = axes[0]
    ax.bar(x - w / 2, abs_bias_corr, width=w, color="#1f4e79", label="Corrected (angular)")
    ax.bar(x + w / 2, abs_bias_omit, width=w, color="#c0392b", alpha=0.86, label="Omitted-facet control")
    ax.axvline(3.5, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(1.5, 65.5, "Baseline four cells", ha="center", va="top", fontsize=7.9, color="#444444")
    ax.text(4.5, 65.5, "Exploratory*", ha="center", va="top", fontsize=7.9, color="#444444")
    for xi, bc, bo in zip(x, abs_bias_corr, abs_bias_omit):
        ax.text(xi - w / 2, bc + 1.0, f"{bc:.2f}", ha="center", va="bottom", fontsize=6.8, color="#1f4e79")
        ax.text(xi + w / 2, bo + 1.0, f"{bo:.1f}", ha="center", va="bottom", fontsize=7.3, color="#8c1d18")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.7)
    ax.set_ylabel("Absolute bias (bp)")
    ax.set_ylim(0, 68)
    ax.set_title("(a) Bias elimination at equality", pad=8)
    ax.legend(
        frameon=True, facecolor="white", edgecolor="#d0d5dd", framealpha=0.96,
        loc="upper right", bbox_to_anchor=(0.99, 0.85), fontsize=7.6,
    )

    # Panel (b): Single-panel RMSE (bars) & SD (markers) in bp
    ax = axes[1]
    ax.bar(x - w / 2, rmse_corr, width=w, color="#1f4e79", label="Corrected RMSE (= SD)")
    ax.bar(x + w / 2, rmse_omit, width=w, color="#d98880", edgecolor="#922b21", linewidth=0.75,
           label="Omitted-facet RMSE")
    ax.scatter(x + w / 2, sd_omit, s=22, color="#58181f", zorder=5, label="Omitted-facet SD")
    ax.axvline(3.5, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(1.5, 250, "Baseline four cells", ha="center", va="top", fontsize=7.9, color="#444444")
    ax.text(4.5, 250, "Exploratory*", ha="center", va="top", fontsize=7.9, color="#444444")
    for xi, rc, ro in zip(x, rmse_corr, rmse_omit):
        ax.text(xi - w / 2, rc + 3.5, f"{rc:.0f}", ha="center", va="bottom", fontsize=7.3, color="#1f4e79")
        ax.text(xi + w / 2, ro + 3.5, f"{ro:.0f}", ha="center", va="bottom", fontsize=7.3, color="#8c1d18")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.7)
    ax.set_ylabel("Single-panel SD / RMSE (bp)")
    ax.set_ylim(0, 260)
    ax.set_title("(b) Single-panel estimation risk (RMSE & SD)", pad=8)
    ax.legend(
        frameon=True, facecolor="white", edgecolor="#d0d5dd", framealpha=0.96,
        loc="upper right", bbox_to_anchor=(0.99, 0.85), fontsize=7.4,
    )

    fig.tight_layout(w_pad=1.8)
    fig.savefig(FIG_DIR / "fig3_risk_tradeoff.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1_two_benchmarks()
    make_fig2_information_boundary()
    make_fig3_risk_tradeoff()
    print("Regenerated all 3 vector PDF figures in", FIG_DIR)


if __name__ == "__main__":
    main()
