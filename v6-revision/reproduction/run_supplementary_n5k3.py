#!/usr/bin/env python3
"""Post-review exploratory supplementary check: dropping two assets (N=5, K=3, r=2, T=8, L=3).

This script is an exploratory post-review addition, NOT part of the original
frozen V6 protocol (v6/PROTOCOL.md). All settings, seeds, positive-definiteness
checks, independent reference paths (split-rank QMC and deterministic
Gauss-Legendre quadrature), nontrigonometric pathwise cross-checks, and paired
squared-error comparisons are recorded verbatim without outcome-based tuning.
"""
from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

REPO_ROOT = Path(__file__).resolve().parents[2]
V6_DIR = REPO_ROOT / "v6"
sys.path.insert(0, str(V6_DIR))
sys.path.insert(0, str(V6_DIR / "review"))
import check  # noqa: E402
import pathwise  # noqa: E402
import ranking_oracle  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent / "out"
BP = 1e4
BP2 = 1e8

SEED_SUPP = 20261218
DRAWS = 240000
QMC_SCRAMBLES = 12
QMC_POWER = 16
QUAD_ORDERS = (48, 96, 144)

SUPP_CASES = [
    {
        "case_id": "S1",
        "label": "Drop-2 positive corr (rho=0.65)",
        "N": 5,
        "K": 3,
        "r": 2,
        "T": 8,
        "L": 3,
        "mu": [0.045, 0.020, 0.008, 0.007, -0.020],
        "sigma": [0.030, 0.047, 0.028, 0.075, 0.038],
        "rho": 0.65,
    },
    {
        "case_id": "S2",
        "label": "Drop-2 alternating corr (rho=-0.35)",
        "N": 5,
        "K": 3,
        "r": 2,
        "T": 8,
        "L": 3,
        "mu": [0.045, 0.020, 0.008, 0.007, -0.020],
        "sigma": [0.030, 0.047, 0.028, 0.075, 0.038],
        "rho": -0.35,
    },
]


def build_cov(sigma: np.ndarray, rho: float) -> np.ndarray:
    pos = np.arange(len(sigma))
    return sigma[:, None] * (rho ** np.abs(pos[:, None] - pos)) * sigma[None, :]


def split_qmc_general(
    mu: np.ndarray,
    cov: np.ndarray,
    k: int,
    r: int,
    t: int,
    lag: int,
    lam: float,
    seed_prefix: list[int],
    nscrambles: int = QMC_SCRAMBLES,
    power: int = QMC_POWER,
) -> tuple[float, float]:
    """Independent split-rank randomized Sobol reference (two separate streams)."""
    n = len(mu)
    sub = check.subsets(n, k)
    chol = np.linalg.cholesky(cov)
    sa = np.empty((nscrambles, len(sub)))
    gv = np.empty_like(sa)
    for j in range(nscrambles):
        for stage, (co, store) in enumerate([((1.0 + lam) / t, sa), (1.0 / lag, gv)]):
            sampler = qmc.Sobol(
                d=n,
                scramble=True,
                seed=np.random.default_rng(seed_prefix + [j, stage]),
            )
            z = ndtri(sampler.random_base2(power)) @ chol.T
            v = mu + math.sqrt(co) * z
            if stage == 0:
                store[j] = check.weights(v, sub, k).mean(0)
            else:
                store[j] = check.payoff(v, np.broadcast_to(mu, v.shape), sub, r).mean(0)
    vals = (sa * gv).sum(1)
    return float(vals.mean()), float(vals.std(ddof=1) / math.sqrt(nscrambles))


def run_job(job: tuple[int, str]) -> dict:
    case_idx, regime = job
    cfg = SUPP_CASES[case_idx]
    mu = np.array(cfg["mu"], dtype=float)
    sigma = np.array(cfg["sigma"], dtype=float)
    cov = build_cov(sigma, cfg["rho"])
    k, r_pos, t, lag = cfg["K"], cfg["r"], cfg["T"], cfg["L"]
    n = cfg["N"]
    lam_star = lag / (t - lag)
    lam = lam_star * (1.0 if regime == "end" else 2.0)

    # PD diagnostics
    eigvals = np.linalg.eigvalsh(cov)
    assert eigvals[0] > 0, f"Covariance not PD: min eigval={eigvals[0]}"
    chol = np.linalg.cholesky(cov)

    t0 = time.perf_counter()
    # 1. Independent split-rank QMC reference
    qmc_role = 40 + int(regime != "end")
    theta_qmc, ref_se = split_qmc_general(
        mu, cov, k, r_pos, t, lag, lam, [SEED_SUPP, case_idx, qmc_role]
    )

    # 2. Independent deterministic Gauss-Legendre quadrature oracle
    quad_vals = {}
    quad_sum_outer = {}
    for order in QUAD_ORDERS:
        val, tot = ranking_oracle.estimate(mu, cov, k, r_pos, t, lag, lam, order)
        quad_vals[order] = float(val)
        quad_sum_outer[order] = float(tot)
    theta_quad = quad_vals[max(QUAD_ORDERS)]

    # 3. Pathwise nontrigonometric cross-check & invariance checks (at equality)
    pathwise_maxdiff = None
    shift_maxdiff = None
    perm_maxdiff = None
    if regime == "end":
        rng_chk = np.random.default_rng([SEED_SUPP, case_idx, 99])
        S_chk = mu + rng_chk.standard_normal((200, n)) @ chol.T / math.sqrt(t)
        C_chk = rng_chk.standard_normal((200, n)) @ chol.T
        D_chk = rng_chk.standard_normal((200, n)) @ chol.T
        trig_est, _ = check.model_estimate(S_chk, C_chk, D_chk, k, r_pos, t, lag, lam, True)
        nontrig_est = np.array(
            [pathwise.direct(s, c, d, k, r_pos, t, lag) for s, c, d in zip(S_chk, C_chk, D_chk)]
        )
        pathwise_maxdiff = float(np.max(np.abs(trig_est - nontrig_est)))
        assert pathwise_maxdiff < 1e-13, f"Pathwise mismatch: {pathwise_maxdiff}"

        sh = rng_chk.normal(size=(3, 200, 1))
        moved, _ = check.model_estimate(
            S_chk + sh[0], C_chk + sh[1], D_chk + sh[2], k, r_pos, t, lag, lam, True
        )
        shift_maxdiff = float(np.max(np.abs(moved - trig_est)))
        assert shift_maxdiff < 1e-13

        perm = rng_chk.permutation(n)
        permed, _ = check.model_estimate(
            S_chk[:, perm], C_chk[:, perm], D_chk[:, perm], k, r_pos, t, lag, lam, True
        )
        perm_maxdiff = float(np.max(np.abs(permed - trig_est)))
        assert perm_maxdiff < 1e-13

    # 4. Main Monte Carlo evaluation (240,000 independent Gaussian draws)
    rng = np.random.default_rng([SEED_SUPP, case_idx, int(regime != "end")])
    corr_chunks = []
    omit_chunks = []
    for start in range(0, DRAWS, 6000):
        bs = min(DRAWS - start, 6000)
        s_z, c, d = rng.standard_normal((3, bs, n)) @ chol.T
        est_c, est_o = check.model_estimate(
            mu + s_z / math.sqrt(t), c, d, k, r_pos, t, lag, lam, regime == "end"
        )
        corr_chunks.append(est_c)
        if est_o is not None:
            omit_chunks.append(est_o)

    z_corr = np.concatenate(corr_chunks)
    z_omit = np.concatenate(omit_chunks) if omit_chunks else None
    elapsed = time.perf_counter() - t0

    rows = []
    for label, vals in [("corrected", z_corr), ("omit_facet", z_omit)]:
        if vals is None:
            continue
        est_mean = float(vals.mean())
        sd = float(vals.std(ddof=1))
        mcse = sd / math.sqrt(DRAWS)
        err_qmc = est_mean - theta_qmc
        err_quad = est_mean - theta_quad
        mse_qmc = float(np.mean((vals - theta_qmc) ** 2))
        mse_quad = float(np.mean((vals - theta_quad) ** 2))
        rows.append(
            {
                "case_id": cfg["case_id"],
                "N": n,
                "K": k,
                "r": r_pos,
                "T": t,
                "L": lag,
                "rho": cfg["rho"],
                "regime": regime,
                "lambda_ratio": lam,
                "method": label,
                "M": DRAWS,
                "qmc_truth_bp": theta_qmc * BP,
                "ref_se_bp": ref_se * BP,
                "quad144_truth_bp": theta_quad * BP,
                "quad_drift_48_144_bp": abs(quad_vals[144] - quad_vals[48]) * BP,
                "qmc_minus_quad_bp": (theta_qmc - theta_quad) * BP,
                "estimate_bp": est_mean * BP,
                "bias_vs_qmc_bp": err_qmc * BP,
                "bias_vs_quad_bp": err_quad * BP,
                "mcse_bp": mcse * BP,
                "z_vs_qmc": err_qmc / math.hypot(mcse, ref_se),
                "sd_bp": sd * BP,
                "mse_vs_qmc_bp2": mse_qmc * BP2,
                "rmse_vs_qmc_bp": math.sqrt(mse_qmc) * BP,
                "mse_vs_quad_bp2": mse_quad * BP2,
                "rmse_vs_quad_bp": math.sqrt(mse_quad) * BP,
            }
        )

    paired = None
    if z_omit is not None:
        se_c = (z_corr - theta_qmc) ** 2
        se_o = (z_omit - theta_qmc) ** 2
        diff_se = se_c - se_o
        mse_c = float(se_c.mean())
        mse_o = float(se_o.mean())
        rmse_c = math.sqrt(mse_c)
        rmse_o = math.sqrt(mse_o)
        delta_mse = float(diff_se.mean())
        se_delta_mse = float(diff_se.std(ddof=1) / math.sqrt(DRAWS))
        lin_rmse = se_c / (2.0 * rmse_c) - se_o / (2.0 * rmse_o)
        se_delta_rmse = float(lin_rmse.std(ddof=1) / math.sqrt(DRAWS))
        facet_term = z_omit - z_corr
        paired = {
            "case_id": cfg["case_id"],
            "N": n,
            "K": k,
            "r": r_pos,
            "T": t,
            "L": lag,
            "rho": cfg["rho"],
            "lambda_ratio": lam,
            "M": DRAWS,
            "truth_qmc_bp": theta_qmc * BP,
            "truth_quad144_bp": theta_quad * BP,
            "mse_corr_bp2": mse_c * BP2,
            "mse_omit_bp2": mse_o * BP2,
            "delta_mse_bp2": delta_mse * BP2,
            "se_delta_mse_bp2": se_delta_mse * BP2,
            "z_delta_mse": delta_mse / se_delta_mse,
            "rmse_corr_bp": rmse_c * BP,
            "rmse_omit_bp": rmse_o * BP,
            "delta_rmse_bp": (rmse_c - rmse_o) * BP,
            "se_delta_rmse_bp": se_delta_rmse * BP,
            "rmse_ratio_corr_over_omit": rmse_c / rmse_o,
            "corr_z_corr_z_omit": float(np.corrcoef(z_corr, z_omit)[0, 1]),
            "facet_mean_bp": float(facet_term.mean()) * BP,
            "facet_sd_bp": float(facet_term.std(ddof=1)) * BP,
        }

    diag = {
        "case_id": cfg["case_id"],
        "rho": cfg["rho"],
        "regime": regime,
        "lambda_ratio": lam,
        "min_eigval": float(eigvals[0]),
        "max_eigval": float(eigvals[-1]),
        "cond_number": float(eigvals[-1] / eigvals[0]),
        "quad_vals": quad_vals,
        "quad_sum_outer": quad_sum_outer,
        "pathwise_maxdiff": pathwise_maxdiff,
        "shift_maxdiff": shift_maxdiff,
        "perm_maxdiff": perm_maxdiff,
        "elapsed_sec": elapsed,
    }
    return {"rows": rows, "paired": paired, "diag": diag}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(i, reg) for i in range(len(SUPP_CASES)) for reg in ("end", "interior")]
    with ProcessPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(run_job, jobs))

    all_rows = [r for res in results for r in res["rows"]]
    paired_rows = [res["paired"] for res in results if res["paired"] is not None]
    diags = [res["diag"] for res in results]

    rows_path = OUT_DIR / "supplementary_n5k3_metrics.csv"
    with rows_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows)

    paired_path = OUT_DIR / "supplementary_n5k3_paired_risk.csv"
    with paired_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(paired_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(paired_rows)

    git_head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    meta = {
        "status": "post-review exploratory supplementary check (not in original frozen v6/PROTOCOL.md)",
        "git_head": git_head,
        "seed": SEED_SUPP,
        "draws": DRAWS,
        "qmc_scrambles": QMC_SCRAMBLES,
        "qmc_power": QMC_POWER,
        "quad_orders": list(QUAD_ORDERS),
        "cases": SUPP_CASES,
        "diagnostics": diags,
    }
    (OUT_DIR / "supplementary_n5k3_meta.json").write_text(json.dumps(meta, indent=2) + "\n")

    print("=== Supplementary N=5, K=3, r=2, T=8, L=3 results (in bp / bp^2) ===")
    for r in all_rows:
        print(
            f"{r['case_id']} (rho={r['rho']:+.2f}) {r['regime']:8s} {r['method']:10s} | "
            f"QMC={r['qmc_truth_bp']:+7.2f} (se={r['ref_se_bp']:.3f}) "
            f"Quad144={r['quad144_truth_bp']:+7.2f} (diff={r['qmc_minus_quad_bp']:+.4f}) | "
            f"est={r['estimate_bp']:+7.2f} bias={r['bias_vs_qmc_bp']:+7.3f} "
            f"(MCSE={r['mcse_bp']:.3f}, z={r['z_vs_qmc']:+6.2f}) | "
            f"SD={r['sd_bp']:6.2f} RMSE={r['rmse_vs_qmc_bp']:6.2f}"
        )
    print("\n=== Supplementary paired risk at equality (corrected minus omit_facet) ===")
    for p in paired_rows:
        print(
            f"{p['case_id']} (rho={p['rho']:+.2f}) | "
            f"RMSE_corr={p['rmse_corr_bp']:6.2f} vs RMSE_omit={p['rmse_omit_bp']:6.2f} "
            f"dRMSE={p['delta_rmse_bp']:+6.2f} (SE={p['se_delta_rmse_bp']:.3f}) | "
            f"dMSE={p['delta_mse_bp2']:+9.1f} (SE={p['se_delta_mse_bp2']:6.1f}, z={p['z_delta_mse']:+6.1f}) | "
            f"ratio={p['rmse_ratio_corr_over_omit']:.3f} | corr={p['corr_z_corr_z_omit']:.3f}"
        )


if __name__ == "__main__":
    main()
