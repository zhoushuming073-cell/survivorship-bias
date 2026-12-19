#!/usr/bin/env python3
"""Recompute original V6 accuracy, bias, SD, MSE, RMSE, and paired risk comparisons.

This script performs two distinct audits without altering any archived V6 file:
1. Summary-table recomputation directly from v6/out/endpoint.csv and
   v6/review/rank_quadrature.csv (checking all 12 rows, unit conversions, and
   empirical MSE = ((M-1)/M)*s^2 + (bar_Z - theta)^2).
2. Exact seeded replay of the four endpoint cells (240,000 draws each, identical
   PCG64 seed [20261217, cell, 0] to v6/check.py) to verify byte-level numerical
   reproducibility and compute exact paired MSE/RMSE difference standard errors
   between the corrected angular estimator and the omitted-facet negative control.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
V6_DIR = REPO_ROOT / "v6"
sys.path.insert(0, str(V6_DIR))
import check  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent / "out"
BP = 1e4  # 1 decimal return unit = 10,000 basis points
BP2 = 1e8


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_quadrature_order144(path: Path) -> dict[tuple[int, str], dict[str, float]]:
    """Load order-48, 96, 144 deterministic quadrature references."""
    by_key: dict[tuple[int, str], dict[int, float]] = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            cell = int(row["cell"])
            setting = "end" if row["setting"] == "boundary" else "interior"
            order = int(row["order"])
            by_key.setdefault((cell, setting), {})[order] = float(row["target"])
    out: dict[tuple[int, str], dict[str, float]] = {}
    for key, orders in by_key.items():
        out[key] = {
            "quad_48": orders[48],
            "quad_96": orders[96],
            "quad_144": orders[144],
            "quad_drift_48_144": abs(orders[144] - orders[48]),
            "quad_drift_96_144": abs(orders[144] - orders[96]),
        }
    return out


def recompute_from_csv() -> tuple[list[dict], list[dict]]:
    csv_path = V6_DIR / "out" / "endpoint.csv"
    quad_path = V6_DIR / "review" / "rank_quadrature.csv"
    quad = load_quadrature_order144(quad_path)

    with csv_path.open(newline="") as f:
        raw_rows = list(csv.DictReader(f))
    assert len(raw_rows) == 12, f"Expected 12 rows, got {len(raw_rows)}"

    summary_rows = []
    for r in raw_rows:
        cell = int(r["cell"])
        regime = r["regime"]
        method = r["method"]
        m = int(r["n"])
        theta_qmc = float(r["fresh"])
        ref_se = float(r["ref_se"])
        est = float(r["estimate"])
        mcse = float(r["mcse"])
        err = float(r["err"])
        z = float(r["z"])
        sd = float(r["sd"])

        # Cross-check archived arithmetic
        assert math.isclose(est - theta_qmc, err, rel_tol=1e-12, abs_tol=1e-16)
        assert math.isclose(sd / math.sqrt(m), mcse, rel_tol=1e-12, abs_tol=1e-16)
        assert math.isclose(err / math.hypot(mcse, ref_se), z, rel_tol=1e-12, abs_tol=1e-12)

        qinfo = quad[(cell, regime)]
        theta_quad = qinfo["quad_144"]
        qmc_minus_quad = theta_qmc - theta_quad

        # Empirical MSE using sample SD (ddof=1) and QMC reference
        var_pop = ((m - 1) / m) * (sd ** 2)
        mse_qmc = var_pop + err ** 2
        rmse_qmc = math.sqrt(mse_qmc)

        # Also check empirical MSE against deterministic quadrature reference
        err_quad = est - theta_quad
        mse_quad = var_pop + err_quad ** 2
        rmse_quad = math.sqrt(mse_quad)

        summary_rows.append(
            {
                "cell": cell,
                "N": int(r["N"]),
                "K": int(r["K"]),
                "r": int(r["r"]),
                "T": int(r["T"]),
                "L": int(r["L"]),
                "regime": regime,
                "lambda_ratio": float(r["lambda_ratio"]),
                "method": method,
                "M": m,
                "qmc_truth_bp": theta_qmc * BP,
                "ref_se_bp": ref_se * BP,
                "quad144_truth_bp": theta_quad * BP,
                "qmc_minus_quad_bp": qmc_minus_quad * BP,
                "estimate_bp": est * BP,
                "bias_vs_qmc_bp": err * BP,
                "bias_vs_quad_bp": err_quad * BP,
                "mcse_bp": mcse * BP,
                "z_vs_qmc": z,
                "sd_bp": sd * BP,
                "mse_vs_qmc_bp2": mse_qmc * BP2,
                "rmse_vs_qmc_bp": rmse_qmc * BP,
                "mse_vs_quad_bp2": mse_quad * BP2,
                "rmse_vs_quad_bp": rmse_quad * BP,
            }
        )

    # Exact paired replay for the 4 endpoint cells
    paired_rows = []
    for idx in range(4):
        k, r_pos, t, lag, mu, cov = check.configuration(idx)
        n_assets = len(mu)
        lam = lag / (t - lag)
        draws = 240000
        chol = np.linalg.cholesky(cov)
        rng = np.random.default_rng([check.SEED, idx, 0])

        corr_chunks = []
        omit_chunks = []
        for start in range(0, draws, 6000):
            bs = min(draws - start, 6000)
            s_z, c, d = rng.standard_normal((3, bs, n_assets)) @ chol.T
            est_corr, est_omit = check.model_estimate(
                mu + s_z / math.sqrt(t), c, d, k, r_pos, t, lag, lam, True
            )
            corr_chunks.append(est_corr)
            omit_chunks.append(est_omit)

        z_corr = np.concatenate(corr_chunks)
        z_omit = np.concatenate(omit_chunks)
        facet_term = z_omit - z_corr  # subtracted correction = uncorrected - corrected

        # Verify exact numerical agreement with archived endpoint.csv
        row_c = next(
            x for x in raw_rows if int(x["cell"]) == idx and x["regime"] == "end" and x["method"] == "corrected"
        )
        row_o = next(
            x for x in raw_rows if int(x["cell"]) == idx and x["regime"] == "end" and x["method"] == "omit_facet"
        )
        assert math.isclose(z_corr.mean(), float(row_c["estimate"]), rel_tol=0, abs_tol=1e-15)
        assert math.isclose(z_corr.std(ddof=1), float(row_c["sd"]), rel_tol=0, abs_tol=1e-15)
        assert math.isclose(z_omit.mean(), float(row_o["estimate"]), rel_tol=0, abs_tol=1e-15)
        assert math.isclose(z_omit.std(ddof=1), float(row_o["sd"]), rel_tol=0, abs_tol=1e-15)

        theta_qmc = float(row_c["fresh"])
        theta_quad = quad[(idx, "end")]["quad_144"]

        for ref_name, theta in [("qmc", theta_qmc), ("quad144", theta_quad)]:
            se_corr = (z_corr - theta) ** 2
            se_omit = (z_omit - theta) ** 2
            mse_c = float(se_corr.mean())
            mse_o = float(se_omit.mean())
            diff_se = se_corr - se_omit  # positive => corrected has higher MSE
            delta_mse = float(diff_se.mean())
            se_delta_mse = float(diff_se.std(ddof=1) / math.sqrt(draws))

            rmse_c = math.sqrt(mse_c)
            rmse_o = math.sqrt(mse_o)
            delta_rmse = rmse_c - rmse_o
            # Paired delta-method SE for sqrt(MSE_c) - sqrt(MSE_o)
            # g(u, v) = sqrt(u) - sqrt(v) => grad = (1/(2*sqrt(u)), -1/(2*sqrt(v)))
            lin_rmse = se_corr / (2.0 * rmse_c) - se_omit / (2.0 * rmse_o)
            se_delta_rmse = float(lin_rmse.std(ddof=1) / math.sqrt(draws))

            corr_coef = float(np.corrcoef(z_corr, z_omit)[0, 1])

            if ref_name == "qmc":
                paired_rows.append(
                    {
                        "cell": idx,
                        "N": n_assets,
                        "K": k,
                        "r": r_pos,
                        "T": t,
                        "L": lag,
                        "lambda_ratio": lam,
                        "M": draws,
                        "truth_qmc_bp": theta_qmc * BP,
                        "truth_quad144_bp": theta_quad * BP,
                        "mse_corr_bp2": mse_c * BP2,
                        "mse_omit_bp2": mse_o * BP2,
                        "delta_mse_bp2": delta_mse * BP2,
                        "se_delta_mse_bp2": se_delta_mse * BP2,
                        "z_delta_mse": delta_mse / se_delta_mse,
                        "rmse_corr_bp": rmse_c * BP,
                        "rmse_omit_bp": rmse_o * BP,
                        "delta_rmse_bp": delta_rmse * BP,
                        "se_delta_rmse_bp": se_delta_rmse * BP,
                        "rmse_ratio_corr_over_omit": rmse_c / rmse_o,
                        "corr_z_corr_z_omit": corr_coef,
                        "facet_mean_bp": float(facet_term.mean()) * BP,
                        "facet_sd_bp": float(facet_term.std(ddof=1)) * BP,
                        "delta_mse_vs_quad_bp2": ((z_corr - theta_quad) ** 2 - (z_omit - theta_quad) ** 2).mean() * BP2,
                    }
                )

    return summary_rows, paired_rows


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_rows, paired_rows = recompute_from_csv()

    summary_path = OUT_DIR / "original_12rows_metrics.csv"
    with summary_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(summary_rows)

    paired_path = OUT_DIR / "original_4cells_paired_risk.csv"
    with paired_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(paired_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(paired_rows)

    git_head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    meta = {
        "git_head": git_head,
        "v6_endpoint_csv_sha256": sha256_file(V6_DIR / "out" / "endpoint.csv"),
        "v6_quadrature_csv_sha256": sha256_file(V6_DIR / "review" / "rank_quadrature.csv"),
        "python_version": sys.version,
        "numpy_version": np.__version__,
        "replay_exact_match": True,
        "n_cells_corr_higher_rmse": sum(1 for row in paired_rows if row["delta_rmse_bp"] > 0),
    }
    (OUT_DIR / "original_recompute_meta.json").write_text(json.dumps(meta, indent=2) + "\n")

    print("=== Original 12-row metrics (all in bp / bp^2) ===")
    for r in summary_rows:
        print(
            f"Cell {r['cell']} ({r['N']},{r['K']},{r['r']}; T={r['T']},L={r['L']}) "
            f"{r['regime']:8s} {r['method']:10s} | "
            f"truth={r['qmc_truth_bp']:7.2f} est={r['estimate_bp']:7.2f} "
            f"bias={r['bias_vs_qmc_bp']:+7.3f} (MCSE={r['mcse_bp']:.3f}) | "
            f"SD={r['sd_bp']:6.2f} RMSE={r['rmse_vs_qmc_bp']:6.2f} MSE={r['mse_vs_qmc_bp2']:9.1f}"
        )
    print("\n=== Paired MSE / RMSE difference at equality (corrected minus omit_facet) ===")
    for p in paired_rows:
        print(
            f"Cell {p['cell']} ({p['N']},{p['K']},{p['r']}; T={p['T']},L={p['L']}) | "
            f"RMSE_corr={p['rmse_corr_bp']:6.2f} vs RMSE_omit={p['rmse_omit_bp']:6.2f} "
            f"dRMSE={p['delta_rmse_bp']:+6.2f} (SE={p['se_delta_rmse_bp']:.3f}) | "
            f"dMSE={p['delta_mse_bp2']:+9.1f} (SE={p['se_delta_mse_bp2']:6.1f}, z={p['z_delta_mse']:+6.1f}) | "
            f"ratio={p['rmse_ratio_corr_over_omit']:.3f} | corr={p['corr_z_corr_z_omit']:.3f} | "
            f"facet_SD={p['facet_sd_bp']:.2f}"
        )


if __name__ == "__main__":
    main()
