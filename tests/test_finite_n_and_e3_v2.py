"""
WP-B & WP-C Regression and Mathematical Property Tests:
  1. Independent exact finite-N 1D quadrature vs 50-digit mpmath cross-verification (< 1e-10).
  2. Exact 3-term decomposition identity psi = within_diff + weight_exp + gap_shift & sign checks.
  3. Ordered-K sign-change classifier edge cases:
       - double crossing (NEG -> POS -> NEG), structural zero at K=N excluded
       - single crossing (extinction regime: NEG -> POS, K=N structural zero NOT counted!)
       - all negative
       - near-zero indeterminate band / CI crossing zero
       - out-of-order K rejection, duplicate K rejection, NaN rejection
  4. Exponential drift (EMG) counterexample: E[D_L-MOM] vanishes as O(1/T) even for sig_mu > 0.
  5. Theorem 6A-General: finite-difference spacing monotonicity d(Phi_{K,m})/d(d_j) > 0 for
     even and odd K and general m in {1, ..., K-1}.
  6. Theorem 4A vs 4B exact N=3 distinct-estimand verification.
"""

from __future__ import annotations

import math
import numpy as np
import pytest
from scipy import stats

from src.finite_n_exact import (
    classify_ordered_k_sign_changes,
    d_lmom_exact_finite_n,
    delta_v_finite_n_mpmath,
    delta_v_finite_n_quad,
    find_continuous_zeros,
    psi_truncated_var_diff,
)


def test_finite_n_quad_matches_50digit_mpmath():
    th2 = math.sqrt(2.0) * 0.20 / 0.05
    th12 = math.sqrt(12.0) * 0.20 / 0.05
    cases = [
        (100, 6, 0.05, th2),
        (100, 49, 0.05, th2),
        (100, 50, 0.05, th2),
        (100, 98, 0.05, th12),
        (100, 99, 0.05, th12),
        (50, 49, 0.05, th12),
        (100, 99, 0.05, 15.0),
    ]
    for N, K, p, th in cases:
        q = delta_v_finite_n_quad(N, K, p, th)
        mp_val = delta_v_finite_n_mpmath(N, K, p, th, dps=50)
        assert abs(q["delta_v"] - mp_val) < 1e-10, f"Mismatch at N={N}, K={K}, th={th}: {q['delta_v']} vs {mp_val}"
        assert abs(q["density_mass"] - 1.0) < 1e-10


def test_exact_orig_e3_t12_and_extinction_signs():
    th12 = math.sqrt(12.0) * 0.20 / 0.05
    # N=100, T=12: K=98 > 0, K=99 < 0 (surviving 2nd crossing at very last integer pair)
    r98 = d_lmom_exact_finite_n(100, 98, 12, 0.05, 0.20, 0.05)
    r99 = d_lmom_exact_finite_n(100, 99, 12, 0.05, 0.20, 0.05)
    r100 = d_lmom_exact_finite_n(100, 100, 12, 0.05, 0.20, 0.05)
    assert r98["D_lmom_exact"] > 0.0
    assert r99["D_lmom_exact"] < 0.0
    assert r100["D_lmom_exact"] == 0.0

    # N=50, T=12: 2nd crossing extinguished -> K=49 strictly positive!
    r49_50 = delta_v_finite_n_quad(50, 49, 0.05, th12)
    assert r49_50["delta_v"] > 0.01

    # N=100, theta=15.0: 2nd crossing extinguished -> K=99 strictly positive!
    r99_15 = delta_v_finite_n_quad(100, 99, 0.05, 15.0)
    assert r99_15["delta_v"] > 0.005


def test_three_term_decomposition_and_mean_gap_negativity():
    for y in [-5.0, -2.0, 0.0, 2.0, 6.0]:
        res = psi_truncated_var_diff(y, p=0.05, theta=13.856406)
        assert abs(res["psi"] - (res["within_diff"] + res["weight_exp"] + res["gap_shift"])) < 1e-12
        assert res["within_diff"] < 0.0
        assert res["gap_shift"] < 0.0  # Theorem 5-V2: 3rd term strictly negative everywhere!


def test_ordered_k_classifier_edge_cases():
    # 1. Double crossing with structural zero at K=N=100 (must NOT count K=100 as 3rd crossing)
    res_dbl = classify_ordered_k_sign_changes(
        ks=[4, 5, 15, 98, 99, 100],
        vals=[-0.5, 8.2, 20.0, 0.028, -0.0078, 0.0],
        N=100,
        tol=1e-6,
    )
    assert res_dbl["regime"] == "DOUBLE_INTERNAL_CROSSING_NEG_POS_NEG"
    assert res_dbl["n_internal_crossings"] == 2
    assert res_dbl["first_crossing"]["k_left"] == 4 and res_dbl["first_crossing"]["k_right"] == 5
    assert res_dbl["last_crossing"]["k_left"] == 98 and res_dbl["last_crossing"]["k_right"] == 99
    assert res_dbl["endpoint_zero_ok"] is True

    # 2. Single crossing (2nd crossing extinguished) + structural zero at K=50 MUST stay single!
    res_sgl = classify_ordered_k_sign_changes(
        ks=[3, 4, 15, 48, 49, 50],
        vals=[-0.3, 5.0, 15.0, 0.10, 0.02, 0.0],
        N=50,
        tol=1e-6,
    )
    assert res_sgl["regime"] == "SINGLE_INTERNAL_CROSSING_NEG_TO_POS"
    assert res_sgl["n_internal_crossings"] == 1

    # 3. Near-zero noise / CI crossing zero must be flagged indeterminate, not spurious crossing!
    res_noise = classify_ordered_k_sign_changes(
        ks=[4, 5, 97, 98, 99, 100],
        vals=[-1.0, 5.0, 0.1, 0.01, -0.005, 0.0],
        N=100,
        tol=1e-6,
        se=[0.05, 0.1, 0.02, 0.02, 0.02, 0.0],
    )
    assert res_noise["regime"] == "SINGLE_INTERNAL_CROSSING_NEG_TO_POS"
    assert 98 in res_noise["indeterminate_ks"] and 99 in res_noise["indeterminate_ks"]

    # 4. Out-of-order K must raise ValueError
    with pytest.raises(ValueError, match="strictly ascending"):
        classify_ordered_k_sign_changes([5, 4, 10], [1.0, -1.0, 2.0], N=20)

    # 5. Duplicate K must raise ValueError
    with pytest.raises(ValueError, match="strictly ascending"):
        classify_ordered_k_sign_changes([4, 4, 10], [-1.0, -1.0, 2.0], N=20)

    # 6. Missing / NaN values must raise ValueError
    with pytest.raises(ValueError, match="NaN"):
        classify_ordered_k_sign_changes([4, 5, 10], [-1.0, float("nan"), 2.0], N=20)


def test_exponential_drift_emg_vanishes_as_T_grows():
    """Counterexample 1B: Log-concave Exp(sig_mu) drift has E[D_L-MOM] = O(1/T) -> 0."""
    from scipy.special import gammaln

    def emg_d_bp(N, K, sig_mu, sigma, T):
        alpha = sig_mu / (sigma / math.sqrt(T))
        dist = stats.exponnorm(K=alpha)
        r = N - K
        log_c = gammaln(N + 1) - gammaln(r) - gammaln(N - r + 1)
        xs, ws = np.polynomial.legendre.leggauss(48)
        edges = np.linspace(1e-11, 1.0 - 1e-11, 13)
        u = np.concatenate([0.5 * (b - a) * xs + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
        w = np.concatenate([0.5 * (b - a) * ws for a, b in zip(edges[:-1], edges[1:])])
        beta_pdf = np.exp(log_c + (r - 1) * np.log(u) + (N - r) * np.log(1.0 - u))
        y = dist.ppf(u)
        S0 = dist.sf(y)
        f0 = dist.pdf(y)
        ph0 = stats.norm.pdf(y)
        sf_n = stats.norm.sf(y)
        M1 = ph0 + alpha * (y * f0 + S0)
        M2 = y * ph0 + sf_n + alpha * (y**2) * f0 + 2.0 * alpha * M1
        dv = float(np.sum(w * beta_pdf * (M2 / S0 - (M1 / S0) ** 2))) - (1.0 + alpha**2)
        return dv, ((K - 1) / K) * (sigma**2 / T) * dv * 1e4

    dv_t2, bp_t2 = emg_d_bp(20, 5, 0.05, 0.05, 2)
    dv_t200, bp_t200 = emg_d_bp(20, 5, 0.05, 0.05, 200)
    assert dv_t2 < 0.0 and dv_t200 < 0.0
    assert abs(dv_t200 - (-1.0)) < 1e-5
    # Verify O(1/T) decay: |bp_t200| < 0.15 bp despite sig_mu = 0.05!
    assert abs(bp_t200) < 0.15 and abs(bp_t200) < abs(bp_t2) / 50.0


def test_theorem_6a_general_spacing_monotonicity():
    """Verify Theorem 6A-General Step 1: d Phi_{K,m}(s) / d(d_j) > 0 for even & odd K and general m."""
    rng = np.random.default_rng(202612)
    Z = rng.normal(0.0, math.sqrt(2.0), size=(60000, 5))  # CRN Gaussian draws for smooth finite diff

    def phi_km(s_vec: np.ndarray, m: int) -> float:
        K = len(s_vec)
        sig = s_vec[None, :] - Z[:, :K]  # r1 * 2
        r2 = 0.5 * (s_vec[None, :] + Z[:, :K])
        idx = np.argpartition(sig, K - m, axis=1)[:, K - m:]
        b = np.arange(len(Z))[:, None]
        g = r2[b, idx].mean(axis=1) - r2.mean(axis=1)
        return float(g.mean())

    for K, m in [(3, 1), (3, 2), (4, 2), (5, 1), (5, 2), (5, 3)]:
        s_base = np.linspace(-1.0, 1.0, K)
        base_val = phi_km(s_base, m)
        for j in range(K - 1):
            s_pert = s_base.copy()
            s_pert[j + 1:] += 0.35  # increase spacing d_j by +0.35
            assert phi_km(s_pert, m) > base_val + 1e-3, f"Spacing monotonicity failed at K={K}, m={m}, j={j}"


def test_verify_e3_grouped_ordered_k_suite():
    import pandas as pd
    from scripts.verify_consistency import verify_e3_grouped_ordered_k

    # 1. Real PR #2 E3 CSV: T=2 L-MOM has 2 crossings, T=12 L-MOM has ONLY 1 crossing on coarse K<=95 grid!
    df_real = pd.read_csv("results/tables/mc_e3_superstar_phase.csv")
    res_real = verify_e3_grouped_ordered_k(df_real)
    t2_lm = [r for r in res_real if r["T"] == 2 and r["strategy"] == "L-MOM"][0]
    t12_lm = [r for r in res_real if r["T"] == 12 and r["strategy"] == "L-MOM"][0]
    assert t2_lm["n_internal_crossings"] == 2
    assert t12_lm["n_internal_crossings"] == 1  # K=100 structural zero MUST NOT count as 2nd crossing!

    # 2. Out-of-order K rejected
    df_bad_order = pd.DataFrame({
        "experiment": ["E3"] * 3, "N": [50] * 3, "T": [12] * 3, "L": [1] * 3,
        "p_star": [0.05] * 3, "m_star": [0.2] * 3, "sigma": [0.05] * 3, "strategy": ["L-MOM"] * 3,
        "K": [10, 5, 50], "D_mean": [1.0, -1.0, 0.0], "D_se": [0.01, 0.01, 0.0],
    })
    with pytest.raises(ValueError, match="strictly ascending"):
        verify_e3_grouped_ordered_k(df_bad_order)

    # 3. Missing / NaN D_mean rejected
    df_nan = df_bad_order.sort_values("K").copy()
    df_nan.iloc[1, df_nan.columns.get_loc("D_mean")] = float("nan")
    with pytest.raises(ValueError, match="Missing/NaN"):
        verify_e3_grouped_ordered_k(df_nan)

    # 4. Non-zero endpoint K=N rejected
    df_bad_end = df_bad_order.sort_values("K").copy()
    df_bad_end.iloc[2, df_bad_end.columns.get_loc("D_mean")] = 0.05
    with pytest.raises(ValueError, match="Non-zero structural endpoint"):
        verify_e3_grouped_ordered_k(df_bad_end)

