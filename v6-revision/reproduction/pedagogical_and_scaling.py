#!/usr/bin/env python3
"""Compute exact numerical values for the Section 2 three-asset pedagogical example
and benchmark computational scaling of subset enumeration."""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import ndtr

REPO_ROOT = Path(__file__).resolve().parents[2]
V6_DIR = REPO_ROOT / "v6"
sys.path.insert(0, str(V6_DIR))
sys.path.insert(0, str(V6_DIR / "review"))
import check  # noqa: E402
import ranking_oracle  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent / "out"
BP = 1e4


def exact_pair_g(mu_i: float, mu_j: float, d_ij: float, lag: int) -> float:
    delta = mu_i - mu_j
    return float(delta * (ndtr(math.sqrt(lag) * delta / math.sqrt(d_ij)) - 0.5))


def exact_3asset_probs(mu: np.ndarray, cov_a: np.ndarray) -> dict[tuple[int, int], float]:
    """Exact selection probabilities for N=3, K=2 via 144-node Gauss-Legendre orthant."""
    return ranking_oracle.rank_probs(mu, cov_a, k=2, order=144)


def run_pedagogical_examples() -> dict:
    """Two transparent N=3, K=2, r=1, T=120, L=20 examples at equality (lambda*=0.2, q=100):
    (A) Positive Psi: one dominant asset plus two tied lower assets (mu = (0.04, 0, 0)),
        with heteroscedastic diagonal noise so top-pair selection favors high active spread.
    (B) Negative Psi: two near-tied top assets well above a weak third asset
        (mu = (0.04, 0.04, 0)), equicorrelated or diagonal noise, so outer screen strongly
        selects {1,2} where g_{1,2} = 0 while random pools include {1,3} and {2,3} with g > 0.
    """
    T, L = 120, 20
    lam = L / (T - L)  # 0.2 exactly
    q = T / (1.0 + lam)  # 100.0 exactly

    results = {}

    # Example A (Negative Psi, crystal clear!): mu = (0.04, 0.04, 0.00), Sigma = 0.05^2 I_3
    mu_neg = np.array([0.04, 0.04, 0.00])
    cov_neg = np.diag([0.05**2, 0.05**2, 0.05**2])
    probs_neg = exact_3asset_probs(mu_neg, cov_neg / q)
    g_neg = {}
    for pair in [(0, 1), (0, 2), (1, 2)]:
        i, j = pair
        d_ij = cov_neg[i, i] + cov_neg[j, j] - 2.0 * cov_neg[i, j]
        g_neg[f"{i+1},{j+1}"] = exact_pair_g(mu_neg[i], mu_neg[j], d_ij, L)
    psi_neg = sum((probs_neg[(i, j)] - 1.0 / 3.0) * g_neg[f"{i+1},{j+1}"] for i, j in [(0, 1), (0, 2), (1, 2)])
    psi_neg_oracle, _ = ranking_oracle.estimate(mu_neg, cov_neg, 2, 1, T, L, lam, 144)
    assert abs(psi_neg - psi_neg_oracle) < 1e-14

    results["example_negative_psi"] = {
        "N": 3, "K": 2, "r": 1, "T": T, "L": L, "lambda": lam, "q": q,
        "mu": mu_neg.tolist(),
        "sigma": [0.05, 0.05, 0.05],
        "rho": 0.0,
        "p_V": {f"{i+1},{j+1}": float(probs_neg[(i, j)]) for i, j in [(0, 1), (0, 2), (1, 2)]},
        "g_V_bp": {k: v * BP for k, v in g_neg.items()},
        "psi_bp": psi_neg * BP,
    }

    # Example B (Positive Psi, same T=120, L=20, lambda=0.2, q=100):
    # mu = (0.04, 0.00, 0.00), sigma = (0.03, 0.015, 0.09), diagonal (same as Cell 0 geometry but T=120, L=20!)
    # Actually also compute exact Cell 0 (T=120, L=1) and this T=120, L=20 version!
    mu_pos = np.array([0.04, 0.00, 0.00])
    cov_pos = np.diag([0.03**2, 0.015**2, 0.09**2])
    probs_pos = exact_3asset_probs(mu_pos, cov_pos / q)
    g_pos = {}
    for pair in [(0, 1), (0, 2), (1, 2)]:
        i, j = pair
        d_ij = cov_pos[i, i] + cov_pos[j, j] - 2.0 * cov_pos[i, j]
        g_pos[f"{i+1},{j+1}"] = exact_pair_g(mu_pos[i], mu_pos[j], d_ij, L)
    psi_pos = sum((probs_pos[(i, j)] - 1.0 / 3.0) * g_pos[f"{i+1},{j+1}"] for i, j in [(0, 1), (0, 2), (1, 2)])
    psi_pos_oracle, _ = ranking_oracle.estimate(mu_pos, cov_pos, 2, 1, T, L, lam, 144)
    assert abs(psi_pos - psi_pos_oracle) < 1e-14

    results["example_positive_psi"] = {
        "N": 3, "K": 2, "r": 1, "T": T, "L": L, "lambda": lam, "q": q,
        "mu": mu_pos.tolist(),
        "sigma": [0.03, 0.015, 0.09],
        "rho": 0.0,
        "p_V": {f"{i+1},{j+1}": float(probs_pos[(i, j)]) for i, j in [(0, 1), (0, 2), (1, 2)]},
        "g_V_bp": {k: v * BP for k, v in g_pos.items()},
        "psi_bp": psi_pos * BP,
    }

    # Also compute an example with NONZERO correlation (rho = 0.5) for Example A to show d_ij = sig_i^2 + sig_j^2 - 2 sig_ij
    cov_corr = np.array([
        [0.05**2, 0.5 * 0.05 * 0.05, 0.25 * 0.05 * 0.05],
        [0.5 * 0.05 * 0.05, 0.05**2, 0.5 * 0.05 * 0.05],
        [0.25 * 0.05 * 0.05, 0.5 * 0.05 * 0.05, 0.05**2],
    ])
    probs_c = exact_3asset_probs(mu_neg, cov_corr / q)
    g_c = {}
    for pair in [(0, 1), (0, 2), (1, 2)]:
        i, j = pair
        d_ij = cov_corr[i, i] + cov_corr[j, j] - 2.0 * cov_corr[i, j]
        g_c[f"{i+1},{j+1}"] = exact_pair_g(mu_neg[i], mu_neg[j], d_ij, L)
    psi_c = sum((probs_c[(i, j)] - 1.0 / 3.0) * g_c[f"{i+1},{j+1}"] for i, j in [(0, 1), (0, 2), (1, 2)])
    results["example_negative_psi_corr"] = {
        "N": 3, "K": 2, "r": 1, "T": T, "L": L, "lambda": lam, "q": q,
        "mu": mu_neg.tolist(),
        "sigma": [0.05, 0.05, 0.05],
        "rho": 0.5,
        "p_V": {f"{i+1},{j+1}": float(probs_c[(i, j)]) for i, j in [(0, 1), (0, 2), (1, 2)]},
        "g_V_bp": {k: v * BP for k, v in g_c.items()},
        "psi_bp": psi_c * BP,
    }

    # Example C (Clean non-degenerate negative Psi, strictly positive g_V for all 3 pairs):
    # mu = (0.014, 0.011, 0.000), Sigma = 0.05^2 I_3, T=120, L=20, lambda*=0.2, q=100
    mu_nd = np.array([0.014, 0.011, 0.000])
    cov_nd = np.diag([0.05**2, 0.05**2, 0.05**2])
    probs_nd = exact_3asset_probs(mu_nd, cov_nd / q)
    g_nd = {}
    for pair in [(0, 1), (0, 2), (1, 2)]:
        i, j = pair
        d_ij = cov_nd[i, i] + cov_nd[j, j] - 2.0 * cov_nd[i, j]
        g_nd[f"{i+1},{j+1}"] = exact_pair_g(mu_nd[i], mu_nd[j], d_ij, L)
    psi_nd = sum((probs_nd[(i, j)] - 1.0 / 3.0) * g_nd[f"{i+1},{j+1}"] for i, j in [(0, 1), (0, 2), (1, 2)])
    psi_nd_oracle, _ = ranking_oracle.estimate(mu_nd, cov_nd, 2, 1, T, L, lam, 144)
    assert abs(psi_nd - psi_nd_oracle) < 1e-14
    results["example_nondegenerate_negative_psi"] = {
        "N": 3, "K": 2, "r": 1, "T": T, "L": L, "lambda": lam, "q": q,
        "mu": mu_nd.tolist(),
        "sigma": [0.05, 0.05, 0.05],
        "rho": 0.0,
        "p_V": {f"{i+1},{j+1}": float(probs_nd[(i, j)]) for i, j in [(0, 1), (0, 2), (1, 2)]},
        "g_V_bp": {k: v * BP for k, v in g_nd.items()},
        "uniform_avg_g_bp": float(np.mean(list(g_nd.values()))) * BP,
        "screened_avg_g_bp": float(sum(probs_nd[(i, j)] * g_nd[f"{i+1},{j+1}"] for i, j in [(0, 1), (0, 2), (1, 2)])) * BP,
        "psi_bp": psi_nd * BP,
    }
    return results


def run_scaling_benchmark() -> list[dict]:
    """Measure exact subset-pair enumeration count and wall-clock time per 1,000 panels."""
    rng = np.random.default_rng(20261218)
    configs = [
        (3, 2, 1, 120, 1),
        (4, 3, 1, 7, 2),
        (5, 4, 2, 8, 3),
        (5, 3, 2, 8, 3),
        (8, 4, 2, 10, 3),
        (10, 5, 2, 10, 3),
        (12, 6, 3, 10, 3),
    ]
    rows = []
    batch = 1000
    for n, k, r, t, lag in configs:
        lam = lag / (t - lag)
        n_pools = math.comb(n, k)
        n_pairs = math.comb(n, 2)
        n_pair_pool_terms = n_pools * math.comb(k, 2)
        s = rng.standard_normal((batch, n)) / math.sqrt(t)
        c = rng.standard_normal((batch, n))
        d = rng.standard_normal((batch, n))
        t0 = time.perf_counter()
        est, _ = check.model_estimate(s, c, d, k, r, t, lag, lam, True)
        dt = time.perf_counter() - t0
        rows.append(
            {
                "N": n, "K": k, "r": r, "T": t, "L": lag,
                "n_pools": n_pools,
                "n_pairs": n_pairs,
                "n_facet_terms": n_pair_pool_terms,
                "batch": batch,
                "elapsed_sec": dt,
                "ms_per_panel": 1e3 * dt / batch,
            }
        )
    return rows


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ped = run_pedagogical_examples()
    scal = run_scaling_benchmark()
    out = {"pedagogical": ped, "scaling": scal}
    (OUT_DIR / "pedagogical_and_scaling.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
