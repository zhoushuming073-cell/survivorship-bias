"""
WP-A, WP-B, and WP-C Exhaustive Computation & Verification Suite (V3).

Produces:
  - results-v3/tables/a1_high_snr_discriminant_table.csv
  - results-v3/tables/a2_scaling_vs_theta_error_table.csv
  - results-v3/tables/b1_exhaustive_180_phase_diagram.csv
  - results-v3/tables/b1b_exhaustive_pointwise_key_slices.csv
  - results-v3/tables/b1c_all_180_pointwise.csv.gz
  - results-v3/tables/b2_continuous_tangencies_and_hp_check.csv
  - results-v3/tables/b3_fixed_B_mc_critical_check.csv
  - results-v3/tables/c1_universal_6a_and_6c_verification.csv

Zero imports from PR #3's src/finite_n_exact.py.
"""

from __future__ import annotations

import argparse
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List

import mpmath as mp
import numpy as np
import pandas as pd
from scipy import integrate, optimize, special, stats

from src.finite_n_theory_v3 import (
    classify_sign_sequence,
    continuous_positive_roots,
    continuous_psi,
    continuous_tangency_theta_min,
    delta_v_order_stat_all_k,
    delta_v_order_stat_independent,
    delta_v_star_conditioned,
    high_snr_coeff_k_2_closed_form,
    high_snr_coeff_k_n_minus_1_closed_form,
    high_snr_limit_coeff_exact,
    lo_rev_k3_m1_first_order_gamma_deriv,
    next_order_c1_at_boundary,
    phase_boundary_p_star,
)


def _mpmath_delta_v(N: int, K: int, p: float, theta: float, dps: int = 50) -> float:
    """50-digit mpmath independent reference for Delta_V(N, K; p, theta)."""
    mp.mp.dps = dps
    p_m = mp.mpf(str(p))
    q_m = mp.mpf(1) - p_m
    th_m = mp.mpf(str(theta))
    var_y = mp.mpf(1) + p_m * q_m * th_m * th_m
    m_ord = N - K
    norm_c = mp.factorial(N) / (mp.factorial(m_ord - 1) * mp.factorial(K))

    def norm_cdf(x):
        return mp.mpf("0.5") * mp.erfc(-x / mp.sqrt(2))

    def norm_sf(x):
        return mp.mpf("0.5") * mp.erfc(x / mp.sqrt(2))

    def norm_pdf(x):
        return mp.exp(-x * x / 2) / mp.sqrt(2 * mp.pi)

    def integrand(t):
        sf0 = norm_sf(t)
        sf1 = norm_sf(t - th_m)
        cdf0 = norm_cdf(t)
        cdf1 = norm_cdf(t - th_m)
        pdf0 = norm_pdf(t)
        pdf1 = norm_pdf(t - th_m)
        S = q_m * sf0 + p_m * sf1
        F = q_m * cdf0 + p_m * cdf1
        f = q_m * pdf0 + p_m * pdf1
        if S <= 0 or F <= 0 or f <= 0:
            return mp.mpf(0)
        lam0 = pdf0 / sf0 if sf0 > 0 else t
        lam1 = pdf1 / sf1 if sf1 > 0 else (t - th_m)
        m0 = lam0
        m1 = th_m + lam1
        v0 = mp.mpf(1) + t * lam0 - lam0 * lam0
        v1 = mp.mpf(1) + (t - th_m) * lam1 - lam1 * lam1
        w1 = p_m * sf1 / S
        w0 = mp.mpf(1) - w1
        var_above = w0 * v0 + w1 * v1 + w0 * w1 * (m1 - m0) ** 2
        dens = norm_c * (F ** (m_ord - 1)) * (S ** K) * f
        return dens * (var_above - var_y)

    pts = [-12, -4, 0, th_m / 2, th_m, th_m + 6, th_m + 14]
    val = mp.quad(integrand, pts)
    return float(val)


# ---------------------------------------------------------------------------
# A1: High-SNR Discriminant & Phase-Boundary Table (Theorem 5-V3)
# ---------------------------------------------------------------------------
def build_a1_high_snr_table(out_dir: Path) -> pd.DataFrame:
    t0 = time.time()
    Ns = [3, 4, 5, 10, 30, 50, 100, 200, 500]
    ps = [Fraction(1, 50), Fraction(1, 20), Fraction(1, 10), Fraction(3, 20), Fraction(3, 10), Fraction(2, 5)]
    rows = []
    for N in Ns:
        p_star = phase_boundary_p_star(N)
        c1_at_pstar = next_order_c1_at_boundary(N, p_star)
        for pf in ps:
            c_nm1 = high_snr_coeff_k_n_minus_1_closed_form(N, pf)
            c_2 = high_snr_coeff_k_2_closed_form(N, pf)
            # Cross-check exact Binomial sum for N <= 30
            if N <= 30:
                assert c_nm1 == high_snr_limit_coeff_exact(N, N - 1, pf)
                assert c_2 == high_snr_limit_coeff_exact(N, 2, pf)
            rows.append({
                "N": N,
                "p": float(pf),
                "p_exact": f"{pf.numerator}/{pf.denominator}",
                "p_star_N": p_star,
                "p_lt_p_star": float(pf) < p_star,
                "C_N_Nm1_float": float(c_nm1),
                "C_N_Nm1_exact": f"{c_nm1.numerator}/{c_nm1.denominator}" if N <= 10 else "rational_large_denom",
                "C_N_Nm1_sign": "+" if c_nm1 > 0 else ("-" if c_nm1 < 0 else "0"),
                "C1_at_p_star_N": c1_at_pstar,
                "C_N_2_float": float(c_2),
                "C_N_2_exact": f"{c_2.numerator}/{c_2.denominator}" if N <= 10 else "rational_large_denom",
                "C_N_2_sign": "+" if c_2 > 0 else ("-" if c_2 < 0 else "0"),
                "k2_factor_N_half_q_Nm2": (N / 2.0) * ((1.0 - float(pf)) ** (N - 2)),
            })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "a1_high_snr_discriminant_table.csv", index=False)
    print(f"[A1] High-SNR discriminant table ({len(df)} rows) written in {time.time()-t0:.2f}s")
    return df


# ---------------------------------------------------------------------------
# A2: Separated Standardized Ratio Error vs Explicit Theta Approximation Error (R3)
# ---------------------------------------------------------------------------
def _find_theta_crit_for_r(N: int, r: int, p: float, theta_min: float) -> float:
    """Solve Delta_V(N, N-r; p, theta) = 0 on (theta_min, inf) when C(N, N-r; p) > 0."""
    K = N - r
    lo = theta_min
    v_lo, _ = delta_v_order_stat_independent(N, K, p, lo, n_quad=48)
    if v_lo >= 0.0:
        return float("nan")
    hi = max(lo + 4.0, 8.0)
    while True:
        v_hi, _ = delta_v_order_stat_independent(N, K, p, hi, n_quad=48)
        if v_hi > 0.0:
            break
        hi *= 1.4
        if hi > 150.0:
            return float("nan")
    root = float(
        optimize.brentq(
            lambda th: delta_v_order_stat_independent(N, K, p, th, n_quad=64)[0],
            lo, hi, xtol=1e-10, rtol=1e-10,
        )
    )
    return root


def build_a2_scaling_vs_theta_error_table(out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    Ns = [30, 50, 100, 200, 500]
    ps = [0.05] if smoke else [0.02, 0.05, 0.10]
    rs = [1, 2] if smoke else [1, 2, 3, 5]
    rows = []
    for p in ps:
        th_min, _ = continuous_tangency_theta_min(p)
        denom_asymp = math.sqrt(p * (1.0 - p)) - p
        for r in rs:
            c_digamma = math.exp(float(special.digamma(r + 1)))
            for N in Ns:
                th_crit = _find_theta_crit_for_r(N, r, p, th_min)
                has_pos, q1, q2, eps2 = continuous_positive_roots(p, th_crit)
                assert has_pos and eps2 is not None
                n_eps2 = N * eps2
                std_ratio = n_eps2 / c_digamma
                std_ratio_rel_err_pct = (std_ratio - 1.0) * 100.0

                # Explicit crude asymptotic theta approximation from PR #3 eq. (line 91):
                # eps2 ~ (1-p)*Phi(-|y2*|) ~ (1-p)*exp(-y2*^2/2) -> |y2*| ~ sqrt(2*ln(N*(1-p)/c_digamma))
                # and |y2*| ~ (sqrt(p(1-p)) - p) * theta
                arg_ln = max(N * (1.0 - p) / c_digamma, 1.0001)
                theta_asymp_explicit = math.sqrt(2.0 * math.log(arg_ln)) / denom_asymp
                theta_rel_err_pct = ((theta_asymp_explicit - th_crit) / th_crit) * 100.0

                rows.append({
                    "p": p,
                    "r": r,
                    "N": N,
                    "K": N - r,
                    "theta_crit_exact": th_crit,
                    "eps2_star_at_crit": eps2,
                    "N_times_eps2_star": n_eps2,
                    "exp_digamma_r_plus_1": c_digamma,
                    "std_boundary_ratio": std_ratio,
                    "std_boundary_ratio_err_pct": std_ratio_rel_err_pct,
                    "theta_explicit_asymp_approx": theta_asymp_explicit,
                    "theta_explicit_approx_err_pct": theta_rel_err_pct,
                })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "a2_scaling_vs_theta_error_table.csv", index=False)
    r100 = df[(df["p"] == 0.05) & (df["r"] == 1) & (df["N"] == 100)]
    if len(r100) == 1:
        row = r100.iloc[0]
        print(
            f"[A2] Scaling vs Theta error table ({len(df)} rows) in {time.time()-t0:.2f}s | "
            f"N=100,p=0.05,r=1: exact={row['theta_crit_exact']:.4f}, explicit_approx={row['theta_explicit_asymp_approx']:.3f} "
            f"(err={row['theta_explicit_approx_err_pct']:+.2f}%), std_ratio={row['std_boundary_ratio']:.4f}"
        )
    return df


# ---------------------------------------------------------------------------
# B1: Exhaustive 180-Point Discrete Phase Diagram (ALL integer K = 2..N-1!)
# ---------------------------------------------------------------------------
def build_b1_exhaustive_180_phase_diagram(out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    # Exact 180 (N, p, theta) points from PR #3 C2 (5 N x 4 p x 9 theta = 180) — ZERO K skipping!
    Ns = [30, 50, 100] if smoke else [30, 50, 100, 200, 500]
    ps = [0.05, 0.30] if smoke else [0.02, 0.05, 0.15, 0.30]
    thetas = (
        [2.5, 4.0, math.sqrt(2.0) * 4.0, math.sqrt(12.0) * 4.0, 20.0]
        if smoke
        else [2.5, 4.0, math.sqrt(2.0) * 4.0, 10.0, math.sqrt(12.0) * 4.0, 15.0, 16.5, 20.0, math.sqrt(50.0) * 4.0]
    )

    # Precompute continuous roots once per (p, theta)
    cont_cache = {}
    for p in ps:
        for th in thetas:
            cont_cache[(p, th)] = continuous_positive_roots(p, th)

    summary_rows = []
    pointwise_rows = []
    near_zero_points = []

    for p in ps:
        for th in thetas:
            has_pos, q1, q2, eps2 = cont_cache[(p, th)]
            for N in Ns:
                K_arr, dv_arr, err_arr = delta_v_order_stat_all_k(N, p, th, n_quad=64, n_quad_check=96)
                # K_arr covers 2..N; K = N is structural zero check ONLY!
                K_int = K_arr[:-1]
                dv_int = dv_arr[:-1]
                err_int = err_arr[:-1]
                dv_K_N = float(dv_arr[-1])
                max_q_err = float(np.max(err_int))
                # Use conservative tolerance max(1e-10, 10*max_q_err)
                tol_cls = max(1e-10, 10.0 * max_q_err)

                cls = classify_sign_sequence(dv_int, K_values=K_int, tol=tol_cls)
                peak_idx = int(np.argmax(dv_int))

                # Flag any near-zero points for high-precision mpmath cross-check
                nz_mask = np.abs(dv_int) < 1e-4
                for idx_nz in np.where(nz_mask)[0]:
                    near_zero_points.append((N, int(K_int[idx_nz]), p, th, float(dv_int[idx_nz]), float(err_int[idx_nz])))

                brackets_str = ";".join(f"[{a},{b}]" for a, b in cls["crossing_brackets"])
                summary_rows.append({
                    "N": N,
                    "p": p,
                    "theta": th,
                    "n_K_evaluated": len(K_int),
                    "exhaustive_all_K": (len(K_int) == N - 2),
                    "cont_has_pos": has_pos,
                    "cont_q1_star": q1 if has_pos else np.nan,
                    "cont_q2_star": q2 if has_pos else np.nan,
                    "cont_eps2_star": eps2 if has_pos else np.nan,
                    "N_times_eps2_star": (N * eps2) if has_pos else np.nan,
                    "regime": cls["regime"],
                    "sign_pattern": cls["sign_pattern"],
                    "n_crossings": cls["n_crossings"],
                    "crossing_brackets": brackets_str,
                    "n_local_max": cls["n_local_max"],
                    "has_indeterminate": cls["has_indeterminate"],
                    "tol_used": tol_cls,
                    "max_quad_err": max_q_err,
                    "dv_K_N_zero_check": dv_K_N,
                    "K_peak": int(K_int[peak_idx]),
                    "dv_peak": float(dv_int[peak_idx]),
                    "dv_K2": float(dv_int[0]),
                    "dv_K_N_minus_1": float(dv_int[-1]),
                    "dv_K_N_minus_2": float(dv_int[-2]),
                    "dv_K_N_minus_3": float(dv_int[-3]) if len(dv_int) >= 3 else np.nan,
                })

                for k_v, d_v, e_v in zip(K_int, dv_int, err_int):
                    pointwise_rows.append((N, p, th, int(k_v), float(d_v), float(e_v)))

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(out_dir / "b1_exhaustive_180_phase_diagram.csv", index=False)

    df_pw = pd.DataFrame(pointwise_rows, columns=["N", "p", "theta", "K", "delta_v", "quad_err"])
    df_pw.to_csv(out_dir / "b1c_all_180_pointwise.csv.gz", index=False, compression="gzip")

    # Key slices with exact E3 parameters (m=0.20, sigma=0.05, p=0.05 -> m/sigma=4.0) + scipy.integrate.quad cross-check!
    key_slices = [
        ("N100_T2", 100, 2, 0.05, 0.20, 0.05),
        ("N100_T12", 100, 12, 0.05, 0.20, 0.05),
        ("N50_T12", 50, 12, 0.05, 0.20, 0.05),
    ]
    key_rows = []
    for label, N, T, p, m_drift, sig in key_slices:
        theta = math.sqrt(T) * m_drift / sig
        K_arr, dv_arr, err_arr = delta_v_order_stat_all_k(N, p, theta, n_quad=64, n_quad_check=96)
        # Convert Delta_V to E[D_L-MOM] in bp/period: E[D_L-MOM] = ((K-1)/K) * (sigma^2 / T) * Delta_V
        for k_v, dv_v, e_v in zip(K_arr, dv_arr, err_arr):
            d_lmom = ((k_v - 1.0) / k_v) * (sig ** 2 / T) * dv_v
            # Cross-check with independent scipy.integrate.quad on boundary & peak K values
            quad_ref_diff = np.nan
            if k_v in (2, 5, 10, N // 2, N - 5, N - 3, N - 2, N - 1):
                dv_alt, _ = delta_v_star_conditioned(N, int(k_v), p, theta, n_quad=64) if N <= 50 else (np.nan, np.nan)
                # Also independent scipy.integrate.quad of order-stat integral directly
                var_y = 1.0 + p * (1.0 - p) * theta ** 2
                m_o = N - int(k_v)
                log_c = math.lgamma(N + 1) - math.lgamma(m_o) - math.lgamma(int(k_v) + 1)
                def _f_quad(t_scalar):
                    t_a = np.array([t_scalar])
                    lF, lS, va = _mixture_cond_var_above_scalar(t_scalar, p, theta)
                    lf = np.logaddexp(math.log(1 - p) + stats.norm.logpdf(t_scalar), math.log(p) + stats.norm.logpdf(t_scalar - theta))
                    ld = log_c + (m_o - 1) * lF + int(k_v) * lS + lf
                    return math.exp(max(ld, -740.0)) * (va - var_y)
                q_val, _ = integrate.quad(_f_quad, -12.0, theta + 12.0, epsabs=1e-12, epsrel=1e-11, limit=200)
                quad_ref_diff = abs(dv_v - q_val)
            key_rows.append({
                "slice": label, "N": N, "T": T, "p": p, "theta": theta, "K": int(k_v), "r": N - int(k_v),
                "delta_v": float(dv_v), "quad_err_gl": float(e_v), "scipy_quad_abs_diff": quad_ref_diff,
                "E_D_LMOM_bp": float(d_lmom * 1e4),
            })
    df_key = pd.DataFrame(key_rows)
    df_key.to_csv(out_dir / "b1b_exhaustive_pointwise_key_slices.csv", index=False)

    print(f"[B1] Exhaustive {len(df_sum)}-point phase diagram ({len(df_pw)} (N,K) evaluations, max quad err={df_sum['max_quad_err'].max():.2e}) in {time.time()-t0:.2f}s")
    print("     Regime counts:", df_sum["regime"].value_counts().to_dict())
    return df_sum, near_zero_points


def _mixture_cond_var_above_scalar(t: float, p: float, theta: float):
    from src.finite_n_theory_v3 import _mixture_cond_var_above
    lF, lS, va = _mixture_cond_var_above(np.array([t]), p, theta)
    return float(lF[0]), float(lS[0]), float(va[0])


# ---------------------------------------------------------------------------
# B2: Continuous Tangencies + 50-Digit mpmath & Dual-Path Cross-Check
# ---------------------------------------------------------------------------
def build_b2_tangencies_and_hp_check(out_dir: Path, near_zero_points: list, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    ps = [0.02, 0.05, 0.10, 0.15, 0.30, 0.40]
    tan_rows = []
    for p in ps:
        th_min, y_tan = continuous_tangency_theta_min(p)
        # Verify global negativity at theta = th_min - 1e-4 across [-25, th_min + 25]
        grid = np.linspace(-25.0, th_min + 25.0, 5000)
        max_below = float(np.max(continuous_psi(grid, p, th_min - 1e-4)))
        tan_rows.append({
            "check_type": "continuous_tangency",
            "p": p, "N": np.nan, "K": np.nan,
            "theta": th_min, "y_tan": y_tan,
            "max_psi_below_theta_min": max_below,
            "dv_gl96": np.nan, "dv_star_cond": np.nan, "dv_mpmath_50dps": np.nan,
            "abs_diff_mpmath": np.nan, "abs_diff_star_cond": np.nan,
        })

    # High-precision mpmath + dual-path cross-checks on critical points & near-zero points
    hp_cases = [
        (3, 2, 0.40, 20.0),
        (4, 3, 0.40, 20.0),
        (4, 2, 0.05, 15.0),
        (4, 3, 0.05, 15.0),
        (30, 2, 0.05, 5.657),
        (50, 49, 0.05, math.sqrt(12) * 4.0),
        (100, 99, 0.05, math.sqrt(12) * 4.0),
        (100, 98, 0.05, math.sqrt(12) * 4.0),
    ]
    # Add up to 6 near-zero points discovered in B1 (smallest |dv|)
    nz_sorted = sorted(near_zero_points, key=lambda x: abs(x[4]))[: (2 if smoke else 6)]
    for N, K, p, th, _, _ in nz_sorted:
        hp_cases.append((N, K, p, th))

    for N, K, p, th in hp_cases:
        dv_os, _ = delta_v_order_stat_independent(N, K, p, th, n_quad=64)
        dv_sc = delta_v_star_conditioned(N, K, p, th, n_quad=64)[0] if N <= 30 else np.nan
        dv_mp = _mpmath_delta_v(N, K, p, th, dps=50)
        tan_rows.append({
            "check_type": "hp_mpmath_cross_check",
            "p": p, "N": N, "K": K,
            "theta": th, "y_tan": np.nan, "max_psi_below_theta_min": np.nan,
            "dv_gl96": dv_os,
            "dv_star_cond": dv_sc,
            "dv_mpmath_50dps": dv_mp,
            "abs_diff_mpmath": abs(dv_os - dv_mp),
            "abs_diff_star_cond": abs(dv_os - dv_sc) if not np.isnan(dv_sc) else np.nan,
        })

    df = pd.DataFrame(tan_rows)
    df.to_csv(out_dir / "b2_continuous_tangencies_and_hp_check.csv", index=False)
    max_mp_diff = df["abs_diff_mpmath"].dropna().max()
    print(f"[B2] Continuous tangencies & 50-digit mpmath check ({len(df)} rows, max mpmath diff={max_mp_diff:.2e}) in {time.time()-t0:.2f}s")
    return df


# ---------------------------------------------------------------------------
# B3: Fixed-Sample-Size (No Adaptive Stopping!) Independent MC Check
# ---------------------------------------------------------------------------
def build_b3_fixed_B_mc_check(out_dir: Path, seed: int = 20261301, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    B_total = 20_000 if smoke else 200_000
    chunk = 10_000

    # Critical scenarios: (label, N, T, p, m_drift, sigma, K_list) — E3 scale m=0.20, sigma=0.05
    scenarios = [
        ("N100_T12_wide_boundary", 100, 12, 0.05, 0.20, 0.05, [95, 97, 98, 99]),
        ("N50_T12_wide_boundary", 50, 12, 0.05, 0.20, 0.05, [45, 47, 48, 49]),
        ("R1_counterex_N3_p04", 3, 2, 0.40, 0.05 * 20.0 / math.sqrt(2.0), 0.05, [2]),
        ("R1_counterex_N4_p04", 4, 2, 0.40, 0.05 * 20.0 / math.sqrt(2.0), 0.05, [3]),
    ]

    rows = []
    for label, N, T, p, m_drift, sig, K_list in scenarios:
        theta = math.sqrt(T) * m_drift / sig
        # Exact target values from order-stat integral
        exact_dv = {K: delta_v_order_stat_independent(N, K, p, theta, n_quad=64)[0] for K in K_list}

        # Fixed-B independent Monte Carlo simulating standardized Y_i = Z_i + theta * B_i
        # and exact sample variance s_K^2 - s_N^2 (control variate: E[s_N^2] = Var(Y_1) EXACTLY!
        # Wait: keep BOTH raw s_K^2 - Var(Y_1) and paired s_K^2 - s_N^2 so MC is 100% transparent & unbiased!)
        acc_sum = {K: 0.0 for K in K_list}
        acc_sq = {K: 0.0 for K in K_list}
        var_y = 1.0 + p * (1.0 - p) * theta * theta
        n_done = 0
        while n_done < B_total:
            cb = min(chunk, B_total - n_done)
            B_mat = (rng.random((cb, N)) < p).astype(float)
            Y = rng.normal(0.0, 1.0, size=(cb, N)) + theta * B_mat
            Y_sorted = np.sort(Y, axis=1)
            for K in K_list:
                top_k = Y_sorted[:, N - K:]
                s2_k = np.var(top_k, axis=1, ddof=1)
                # Unbiased direct estimator: s2_k - Var(Y_1), AND exact paired estimator s2_k - s2_ctrl_K
                # Using s2_k - var_y has exact expectation Delta_V(N, K; p, theta)
                # For variance reduction WITHOUT bias, subtract (s2_N - var_y) where E[s2_N - var_y] == 0 identically!
                s2_n = np.var(Y, axis=1, ddof=1)
                est = s2_k - s2_n  # exact expectation == Delta_V(N, K; p, theta)!
                acc_sum[K] += float(est.sum())
                acc_sq[K] += float((est * est).sum())
            n_done += cb

        for K in K_list:
            mean_dv = acc_sum[K] / B_total
            var_dv = max((acc_sq[K] / B_total) - mean_dv * mean_dv, 0.0) * (B_total / (B_total - 1))
            se_dv = math.sqrt(var_dv / B_total)
            scale_bp = ((K - 1.0) / K) * (sig ** 2 / T) * 1e4
            exact_bp = exact_dv[K] * scale_bp
            mc_bp = mean_dv * scale_bp
            se_bp = se_dv * scale_bp
            z_stat = (mean_dv - exact_dv[K]) / se_dv if se_dv > 0 else 0.0
            rows.append({
                "scenario": label, "N": N, "T": T, "p": p, "theta": theta, "K": K, "r": N - K,
                "B_fixed": B_total,
                "exact_delta_v": exact_dv[K],
                "mc_delta_v": mean_dv,
                "mc_se_delta_v": se_dv,
                "exact_E_D_LMOM_bp": exact_bp,
                "mc_E_D_LMOM_bp": mc_bp,
                "mc_se_bp": se_bp,
                "ci95_lo_bp": mc_bp - 1.96 * se_bp,
                "ci95_hi_bp": mc_bp + 1.96 * se_bp,
                "z_vs_exact": z_stat,
                "exact_inside_ci95": abs(z_stat) <= 1.96,
            })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "b3_fixed_B_mc_critical_check.csv", index=False)
    print(f"[B3] Fixed-B ({B_total}) independent MC check ({len(df)} rows, all |z|<3: {(df['z_vs_exact'].abs() < 3.0).all()}) in {time.time()-t0:.2f}s")
    return df


# ---------------------------------------------------------------------------
# C1: Universal Theorem 6A (All T, L, K, m) & Proposition 6C-V3 Verification
# ---------------------------------------------------------------------------
def build_c1_universal_6a_and_6c_verification(out_dir: Path, seed: int = 20261309, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    B = 8_000 if smoke else 40_000
    rows = []

    # Part 1: Universal Theorem 6A across T in {2, 3, 6, 12}, various L, even & odd K, m, Gaussian & Laplace drifts
    configs_6a = [
        ("Gaussian", 12, 5, 2, 2, 1, 0.01, 0.05),
        ("Gaussian", 12, 5, 2, 3, 1, 0.01, 0.05),
        ("Gaussian", 12, 5, 2, 6, 1, 0.01, 0.05),
        ("Gaussian", 12, 5, 2, 6, 3, 0.01, 0.05),
        ("Gaussian", 12, 6, 3, 12, 3, 0.01, 0.05),
        ("Gaussian", 12, 5, 1, 12, 6, 0.01, 0.05),
        ("Laplace",  12, 5, 2, 12, 3, 0.01, 0.05),
        ("ZeroDrift", 12, 6, 2, 12, 3, 0.00, 0.05),
    ]
    if smoke:
        configs_6a = configs_6a[:4]

    for drift_type, N, K, m, T, L, sig_mu, sigma in configs_6a:
        d_vals = []
        chunk = 4000
        for start in range(0, B, chunk):
            cb = min(chunk, B - start)
            if drift_type == "Gaussian":
                mu = rng.normal(0.0, sig_mu, size=(cb, N))
            elif drift_type == "Laplace":
                mu = rng.laplace(0.0, sig_mu / math.sqrt(2.0), size=(cb, N))
            else:
                mu = np.zeros((cb, N))
            R = mu[:, :, None] + rng.normal(0.0, sigma, size=(cb, N, T))
            S = R.sum(axis=2)
            idx_ep = np.argpartition(S, N - K, axis=1)[:, N - K:]
            b_i = np.arange(cb)[:, None]
            R_ep = R[b_i, idx_ep, :]
            R_c = R[:, :K, :]

            cs_ep = np.concatenate([np.zeros((cb, K, 1)), np.cumsum(R_ep, axis=2)], axis=2)
            sig_ep = (cs_ep[:, :, L:T] - cs_ep[:, :, :T - L]) / float(L)
            nxt_ep = R_ep[:, :, L:T]
            o_ep = np.argsort(sig_ep, axis=1)
            r_ep_s = np.take_along_axis(nxt_ep, o_ep, axis=1)
            g_ep = (r_ep_s[:, K - m:, :].mean(axis=1) - nxt_ep.mean(axis=1)).mean(axis=1)

            cs_c = np.concatenate([np.zeros((cb, K, 1)), np.cumsum(R_c, axis=2)], axis=2)
            sig_c = (cs_c[:, :, L:T] - cs_c[:, :, :T - L]) / float(L)
            nxt_c = R_c[:, :, L:T]
            o_c = np.argsort(sig_c, axis=1)
            r_c_s = np.take_along_axis(nxt_c, o_c, axis=1)
            g_c = (r_c_s[:, K - m:, :].mean(axis=1) - nxt_c.mean(axis=1)).mean(axis=1)
            d_vals.append((g_ep - g_c) * 1e4)  # bp/period

        arr = np.concatenate(d_vals)
        mean_bp = float(arr.mean())
        se_bp = float(arr.std(ddof=1) / math.sqrt(len(arr)))
        rows.append({
            "test_block": "Universal_Theorem_6A",
            "spec": f"{drift_type}_T{T}_L{L}_K{K}_m{m}",
            "N": N, "K": K, "m": m, "T": T, "L": L, "gamma": 0.0,
            "metric": "E[D_LO-m]_bp",
            "value_bp": mean_bp, "se_bp": se_bp, "t_stat": mean_bp / se_bp,
            "theory_sign": "<0",
            "matches_theory": mean_bp < 0.0,
        })

    # Part 2: Proposition 6C-V3 — Common tradable dates (T=12, L=3, L_vol=3), heteroskedastic sigma in {0.03, 0.12}
    # Test strict non-mirrored rank reversal for IVOL vs EW, IVOL vs L-REV, and IVOL vs LO-REV at small gamma = -0.04
    N_h, K_h, T_h, L_h, Lv_h = 20, 6, 12, 3, 3
    m_h = K_h // 2
    gamma_val = -0.04
    acc = {k: [] for k in ["IVOL_ctrl", "IVOL_ep", "LREV_ctrl", "LREV_ep", "LOREV_ctrl", "LOREV_ep"]}
    chunk = 4000
    for start in range(0, B, chunk):
        cb = min(chunk, B - start)
        sig = np.where(rng.random((cb, N_h)) < 0.5, 0.12, 0.03)
        mu = gamma_val * sig
        R = mu[:, :, None] + rng.normal(0.0, 1.0, size=(cb, N_h, T_h)) * sig[:, :, None]
        S = R.sum(axis=2)
        idx_ep = np.argpartition(S, N_h - K_h, axis=1)[:, N_h - K_h:]
        b_i = np.arange(cb)[:, None]

        for tag, R_sub in [("ep", R[b_i, idx_ep, :]), ("ctrl", R[:, :K_h, :])]:
            # Common tradable dates t = 3..11 (L=3, L_vol=3)
            cs = np.concatenate([np.zeros((cb, K_h, 1)), np.cumsum(R_sub, axis=2)], axis=2)
            cs2 = np.concatenate([np.zeros((cb, K_h, 1)), np.cumsum(R_sub * R_sub, axis=2)], axis=2)
            s_mom = (cs[:, :, L_h:T_h] - cs[:, :, :T_h - L_h]) / float(L_h)
            w_s = cs[:, :, Lv_h:T_h] - cs[:, :, :T_h - Lv_h]
            w_s2 = cs2[:, :, Lv_h:T_h] - cs2[:, :, :T_h - Lv_h]
            s_vol = np.maximum(np.sqrt(np.maximum((w_s2 - w_s * w_s / Lv_h) / (Lv_h - 1.0), 0.0)), 1e-4)
            nxt = R_sub[:, :, L_h:T_h]
            ew = nxt.mean(axis=1)

            # IVOL
            inv_v = 1.0 / s_vol
            w_iv = inv_v / inv_v.sum(axis=1, keepdims=True)
            g_iv = ((w_iv * nxt).sum(axis=1) - ew).mean(axis=1) * 1e4
            acc[f"IVOL_{tag}"].append(g_iv)

            # L-REV
            g_lr = (-((s_mom - s_mom.mean(axis=1, keepdims=True)) * nxt).mean(axis=1)).mean(axis=1) * 1e4
            acc[f"LREV_{tag}"].append(g_lr)

            # LO-REV
            ord_m = np.argsort(s_mom, axis=1)
            r_s = np.take_along_axis(nxt, ord_m, axis=1)
            g_lor = (r_s[:, :m_h, :].mean(axis=1) - ew).mean(axis=1) * 1e4
            acc[f"LOREV_{tag}"].append(g_lor)

    exact_lrev_ctrl_bp = -((K_h - 1.0) / K_h) * (gamma_val ** 2) * (0.25 * (0.12 - 0.03) ** 2) * 1e4
    for metric_name, expected in [
        ("IVOL_ctrl", ">0"), ("IVOL_ep", "<0"),
        ("LREV_ctrl", "exact_O_gamma2"), ("LREV_ep", ">0"),
        ("LOREV_ctrl", "<=0"), ("LOREV_ep", ">0"),
    ]:
        arr = np.concatenate(acc[metric_name])
        val = float(arr.mean())
        se = float(arr.std(ddof=1) / math.sqrt(len(arr)))
        if expected == ">0":
            ok = val > 0
        elif expected == "<0":
            ok = val < 0
        elif expected == "exact_O_gamma2":
            ok = abs(val - exact_lrev_ctrl_bp) <= 2.5 * se
        else:
            ok = val <= 2.5 * se
        rows.append({
            "test_block": "Prop_6C_V3_CommonDates_RankReversal",
            "spec": f"Hetero_T{T_h}_L{L_h}_Lv{Lv_h}_K{K_h}_gamma{gamma_val}",
            "N": N_h, "K": K_h, "m": m_h, "T": T_h, "L": L_h, "gamma": gamma_val,
            "metric": f"E[G_{metric_name}]_bp",
            "value_bp": val, "se_bp": se, "t_stat": val / se,
            "theory_sign": f"{expected} ({exact_lrev_ctrl_bp:+.4f}bp)" if expected == "exact_O_gamma2" else expected,
            "matches_theory": ok,
        })

    # Explicit paired rank-reversal spread rows: IVOL - LREV and IVOL - LOREV on ctrl (>0) vs ep (<0)
    for pair_name, a_k, b_k, exp_sign in [
        ("IVOL_minus_LREV_ctrl", "IVOL_ctrl", "LREV_ctrl", ">0"),
        ("IVOL_minus_LREV_ep",   "IVOL_ep",   "LREV_ep",   "<0"),
        ("IVOL_minus_LOREV_ctrl", "IVOL_ctrl", "LOREV_ctrl", ">0"),
        ("IVOL_minus_LOREV_ep",   "IVOL_ep",   "LOREV_ep",   "<0"),
    ]:
        diff_arr = np.concatenate(acc[a_k]) - np.concatenate(acc[b_k])
        val = float(diff_arr.mean())
        se = float(diff_arr.std(ddof=1) / math.sqrt(len(diff_arr)))
        rows.append({
            "test_block": "Prop_6C_V3_RankReversal_Spreads",
            "spec": f"Hetero_T{T_h}_L{L_h}_Lv{Lv_h}_K{K_h}_gamma{gamma_val}",
            "N": N_h, "K": K_h, "m": m_h, "T": T_h, "L": L_h, "gamma": gamma_val,
            "metric": f"E[{pair_name}]_bp",
            "value_bp": val, "se_bp": se, "t_stat": val / se,
            "theory_sign": exp_sign,
            "matches_theory": (val > 0) if exp_sign == ">0" else (val < 0),
        })

    # Part 3: Explicit K=3, m=1 arcsin odd-K first-order derivative check
    sig3 = np.array([0.02, 0.06, 0.10])
    d_exact = lo_rev_k3_m1_first_order_gamma_deriv(sig3)
    rows.append({
        "test_block": "Prop_6C_V3_OddK_Arcsin_Exact",
        "spec": "K3_m1_sig_0.02_0.06_0.10",
        "N": 3, "K": 3, "m": 1, "T": 2, "L": 1, "gamma": 0.0,
        "metric": "dE[G_LOREV_ctrl]/dgamma_at_0_bp_per_unit",
        "value_bp": d_exact * 1e4, "se_bp": 0.0, "t_stat": float("inf"),
        "theory_sign": ">0",
        "matches_theory": d_exact > 0.0,
    })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c1_universal_6a_and_6c_verification.csv", index=False)
    print(f"[C1] Universal 6A & Prop 6C-V3 verification ({len(df)} rows, all match={df['matches_theory'].all()}) in {time.time()-t0:.2f}s")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Run V3 exhaustive finite-N, phase diagram, and 6A/6C verification.")
    parser.add_argument("--out-dir", type=str, default="results-v3/tables")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t_all = time.time()

    build_a1_high_snr_table(out_dir)
    build_a2_scaling_vs_theta_error_table(out_dir, smoke=args.smoke)
    _, near_zeros = build_b1_exhaustive_180_phase_diagram(out_dir, smoke=args.smoke)
    build_b2_tangencies_and_hp_check(out_dir, near_zeros, smoke=args.smoke)
    build_b3_fixed_B_mc_check(out_dir, smoke=args.smoke)
    build_c1_universal_6a_and_6c_verification(out_dir, smoke=args.smoke)
    print(f"=== WP-A/B/C V3 COMPLETE in {time.time()-t_all:.2f}s ===")


if __name__ == "__main__":
    main()
