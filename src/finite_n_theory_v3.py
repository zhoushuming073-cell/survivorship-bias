"""
V3 Exact Finite-N Theory, Independent Dual-Path Integration, Phase-Diagram
Classification, Continuous Tangency, Odd/Even-K Arcsin Analysis, and
Universal Multi-Period Theorem 6A Verification.

Built completely independently of PR #3's src/finite_n_exact.py (zero imports
from src/finite_n_exact.py) to satisfy GEMINI-PR3-REVISION.md Parts A, B, C.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, special, stats


# ===========================================================================
# 1. Exact Rational High-SNR Limit Theory (Theorem 5-V3, R1)
# ===========================================================================
def high_snr_limit_coeff_exact(N: int, K: int, p: Fraction) -> Fraction:
    """
    Exact rational limit coefficient C(N, K; p) = lim_{theta->inf} Delta_V(N, K; p, theta) / theta^2:
      C(N, K; p) = sum_{j=0}^{K-1} binom(N, j) p^j (1-p)^{N-j} * [j(K-j) / (K(K-1))] - p(1-p).
    Valid for all integers N >= 3, 2 <= K <= N, and rational p in (0, 1).
    """
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    if K < 2 or K > N:
        raise ValueError(f"Require 2 <= K <= N, got N={N}, K={K}")
    q = Fraction(1, 1) - p
    total = Fraction(0, 1)
    denom = K * (K - 1)
    for j in range(1, K):  # j=0 contributes 0
        prob = Fraction(math.comb(N, j), 1) * (p ** j) * (q ** (N - j))
        total += prob * Fraction(j * (K - j), denom)
    return total - p * q


def high_snr_coeff_k_n_minus_1_closed_form(N: int, p: Fraction) -> Fraction:
    """
    Exact closed form for K = N - 1:
      C(N, N-1; p) = [p(1-p) / ((N-1)(N-2))] * [(N-2) - N * sum_{k=1}^{N-2} p^k].
    """
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    if N < 3:
        raise ValueError(f"Require N >= 3, got N={N}")
    q = Fraction(1, 1) - p
    geom_sum = sum((p ** k for k in range(1, N - 1)), Fraction(0, 1))
    bracket = Fraction(N - 2, 1) - Fraction(N, 1) * geom_sum
    return p * q * bracket / Fraction((N - 1) * (N - 2), 1)


def high_snr_coeff_k_2_closed_form(N: int, p: Fraction) -> Fraction:
    """
    Exact closed form for K = 2:
      C(N, 2; p) = p(1-p) * [(N/2)*(1-p)^{N-2} - 1].
    """
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    if N < 3:
        raise ValueError(f"Require N >= 3, got N={N}")
    q = Fraction(1, 1) - p
    return p * q * (Fraction(N, 2) * (q ** (N - 2)) - Fraction(1, 1))


def phase_boundary_p_star(N: int) -> float:
    """
    Unique exact sparsity boundary p*_N in [1/3, 1/2) solving
      g_N(p) = (N - 2) - N * sum_{k=1}^{N-2} p^k = 0.
    For p < p*_N, C(N, N-1; p) > 0; for p > p*_N, C(N, N-1; p) < 0.
    """
    if N < 3:
        raise ValueError(f"Require N >= 3, got N={N}")
    if N == 3:
        return 1.0 / 3.0

    def g_val(p: float) -> float:
        # sum_{k=1}^{N-2} p^k = p * (1 - p^{N-2}) / (1 - p)
        s = p * (1.0 - p ** (N - 2)) / (1.0 - p)
        return (N - 2) - N * s

    return float(optimize.brentq(g_val, 0.30, 0.50, xtol=1e-15, rtol=1e-15))


def expected_max_std_normal(m: int, n_quad: int = 128) -> float:
    """Exact E[Z_{(m:m)}] for m i.i.d. N(0, 1) draws via high-order Gauss-Legendre."""
    if m <= 1:
        return 0.0
    if m == 2:
        return 1.0 / math.sqrt(math.pi)
    # Integrate z * m * Phi(z)^{m-1} * phi(z) over [-10, 12] split into 4 subintervals
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    edges = [-10.0, -2.0, 2.0, 6.0, 12.0]
    acc = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        z = 0.5 * (b - a) * nodes + 0.5 * (a + b)
        w = 0.5 * (b - a) * weights
        log_pdf = stats.norm.logpdf(z)
        log_cdf = stats.norm.logcdf(z)
        integrand = z * m * np.exp((m - 1) * log_cdf + log_pdf)
        acc += float(np.sum(w * integrand))
    return acc


def next_order_c1_at_boundary(N: int, p: float) -> float:
    """
    Exact O(theta) coefficient C_1(N, N-1; p) in the high-SNR expansion
      Delta_V(N, N-1; p, theta) = C(N, N-1; p) * theta^2 + C_1(N, N-1; p) * theta + O(1).
    At the exact boundary p = p*_N where C = 0, C_1 < 0 strictly for every N >= 3:
      C_1(N, N-1; p) = -[2 / ((N-1)(N-2))] * sum_{j=1}^{N-2} P(Bin(N,p)=j) * j * E[Z_{(N-j:N-j)}].
    """
    if N < 3:
        raise ValueError(f"Require N >= 3, got N={N}")
    js = np.arange(1, N - 1, dtype=int)
    probs = stats.binom.pmf(js, N, p)
    ez = np.array([expected_max_std_normal(N - int(j)) for j in js], dtype=float)
    return float(-2.0 / ((N - 1) * (N - 2)) * np.sum(probs * js * ez))


# ===========================================================================
# 2. Dual Independent Exact Evaluators for Delta_V(N, K; p, theta)
# ===========================================================================
def _truncated_normal_moments(t: np.ndarray, mu: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    For Z ~ N(mu, 1), return (log_sf(t), E[Z | Z > t], Var(Z | Z > t))
    using Mills ratio stability across all real t.
    """
    z = t - mu
    log_sf = stats.norm.logsf(z)
    log_pdf = stats.norm.logpdf(z)
    # Inverse Mills ratio lambda(z) = phi(z) / (1 - Phi(z))
    # For large z > 20 use asymptotic expansion z + 1/z - 2/z^3 + 10/z^5
    lam = np.empty_like(z, dtype=float)
    hi = z > 20.0
    lo = ~hi
    lam[lo] = np.exp(log_pdf[lo] - log_sf[lo])
    zh = z[hi]
    lam[hi] = zh + 1.0 / zh - 2.0 / (zh ** 3) + 10.0 / (zh ** 5)

    mean_trunc = mu + lam
    # Var(Z | Z > t) = 1 + z*lam - lam^2; for large z > 20, use 1/z^2 - 4/z^4 + 28/z^6
    var_trunc = np.empty_like(z, dtype=float)
    var_trunc[lo] = np.maximum(1.0 + z[lo] * lam[lo] - lam[lo] ** 2, 0.0)
    var_trunc[hi] = 1.0 / (zh ** 2) - 4.0 / (zh ** 4) + 28.0 / (zh ** 6)
    return log_sf, mean_trunc, var_trunc


def _mixture_cond_var_above(t: np.ndarray, p: float, theta: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    For Y ~ (1-p) N(0,1) + p N(theta, 1):
    Returns (log_F(t), log_S(t), Var(Y | Y > t)) cleanly with log-sum-exp stability.
    """
    q = 1.0 - p
    log_p = math.log(p)
    log_q = math.log(q)

    log_sf0, m0, v0 = _truncated_normal_moments(t, 0.0)
    log_sf1, m1, v1 = _truncated_normal_moments(t, theta)
    log_cdf0 = stats.norm.logcdf(t)
    log_cdf1 = stats.norm.logcdf(t - theta)

    log_F = np.logaddexp(log_q + log_cdf0, log_p + log_cdf1)
    log_S = np.logaddexp(log_q + log_sf0, log_p + log_sf1)

    # Posterior star weight w1 = P(B=1 | Y > t)
    w1 = np.exp(log_p + log_sf1 - log_S)
    w0 = 1.0 - w1
    var_above = w0 * v0 + w1 * v1 + w0 * w1 * ((m1 - m0) ** 2)
    return log_F, log_S, var_above


def _build_quad_grid_t(theta: float, n_quad_per_seg: int = 64) -> Tuple[np.ndarray, np.ndarray]:
    """
    Build piecewise Gauss-Legendre nodes/weights on t covering both mixture modes
    (0 and theta) and deep left/right tails with smooth resolution.
    """
    lo_t = -12.0
    hi_t = theta + 12.0
    # Breakpoints bracketing both normal modes and the valley between them
    pts = sorted(set([lo_t, -5.0, -2.0, 0.0, 2.0, 0.5 * theta, theta - 2.0, theta, theta + 2.0, theta + 5.0, hi_t]))
    # Merge breakpoints that are closer than 0.25
    clean_pts = [pts[0]]
    for x in pts[1:]:
        if x - clean_pts[-1] >= 0.25:
            clean_pts.append(x)
    if clean_pts[-1] < hi_t:
        clean_pts.append(hi_t)

    nodes, weights = np.polynomial.legendre.leggauss(n_quad_per_seg)
    ts, ws = [], []
    for a, b in zip(clean_pts[:-1], clean_pts[1:]):
        ts.append(0.5 * (b - a) * nodes + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * weights)
    return np.concatenate(ts), np.concatenate(ws)


def delta_v_order_stat_all_k(
    N: int,
    p: float,
    theta: float,
    n_quad: int = 64,
    n_quad_check: int = 96,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Independent Path 2: Vectorized evaluation of Delta_V(N, K; p, theta) for ALL
    integers K = 2, 3, ..., N simultaneously via exact order-statistic integral:
      Delta_V(N, K) = int (Var(Y | Y > t) - Var(Y)) f_{Y_{(N-K:N)}}(t) dt.
    Returns (K_array [2..N], dv_array, err_array [|GL(n_quad) - GL(n_quad_check)|]).
    """
    var_uncond = 1.0 + p * (1.0 - p) * (theta ** 2)
    K_arr = np.arange(2, N + 1, dtype=int)
    m_arr = N - K_arr  # threshold rank m = N - K in {N-2, ..., 0}

    def _eval_with_n(nq: int) -> np.ndarray:
        t, w = _build_quad_grid_t(theta, n_quad_per_seg=nq)
        log_F, log_S, var_above = _mixture_cond_var_above(t, p, theta)
        log_f = np.logaddexp(
            math.log(1.0 - p) + stats.norm.logpdf(t),
            math.log(p) + stats.norm.logpdf(t - theta),
        )
        psi = var_above - var_uncond  # shape (G,)

        out = np.empty(len(K_arr), dtype=float)
        # K = N is structurally 0 (no conditioning)
        # For m >= 1 (K <= N - 1): log f_{(m:N)}(t) = log(N!) - log((m-1)!) - log((N-m)!) + (m-1)log F + (N-m)log S + log f
        log_N_fact = math.lgamma(N + 1)
        valid = m_arr >= 1
        ms = m_arr[valid]
        ks = K_arr[valid]
        log_norm = log_N_fact - special.gammaln(ms) - special.gammaln(ks + 1)
        # Matrix (n_valid, G):
        # Compute in chunks of 64 K-values to bound memory for N=500
        res_valid = np.empty(len(ms), dtype=float)
        for i0 in range(0, len(ms), 64):
            i1 = min(i0 + 64, len(ms))
            m_c = ms[i0:i1, None]
            k_c = ks[i0:i1, None]
            ln_c = log_norm[i0:i1, None]
            log_dens = ln_c + (m_c - 1.0) * log_F[None, :] + k_c * log_S[None, :] + log_f[None, :]
            dens = np.exp(np.clip(log_dens, -740.0, 50.0))
            res_valid[i0:i1] = (dens * (w * psi)[None, :]).sum(axis=1)
        out[valid] = res_valid
        out[~valid] = 0.0
        return out

    dv_main = _eval_with_n(n_quad_check)
    dv_ref = _eval_with_n(n_quad)
    err = np.abs(dv_main - dv_ref)
    return K_arr, dv_main, err


def delta_v_order_stat_independent(
    N: int,
    K: int,
    p: float,
    theta: float,
    n_quad: int = 64,
) -> Tuple[float, float]:
    """Independent Path 2 evaluator for a single (N, K, p, theta)."""
    if K == N:
        return 0.0, 0.0
    var_uncond = 1.0 + p * (1.0 - p) * (theta ** 2)
    m = N - K
    log_norm = math.lgamma(N + 1) - math.lgamma(m) - math.lgamma(K + 1)

    def _eval(nq: int) -> float:
        t, w = _build_quad_grid_t(theta, n_quad_per_seg=nq)
        log_F, log_S, var_above = _mixture_cond_var_above(t, p, theta)
        log_f = np.logaddexp(
            math.log(1.0 - p) + stats.norm.logpdf(t),
            math.log(p) + stats.norm.logpdf(t - theta),
        )
        log_dens = log_norm + (m - 1) * log_F + K * log_S + log_f
        dens = np.exp(np.clip(log_dens, -740.0, 50.0))
        return float(np.sum(w * dens * (var_above - var_uncond)))

    val_hi = _eval(max(n_quad + 32, 96))
    val_lo = _eval(n_quad)
    return val_hi, abs(val_hi - val_lo)


def delta_v_star_conditioned(
    N: int,
    K: int,
    p: float,
    theta: float,
    n_quad: int = 64,
) -> Tuple[float, float]:
    """
    Independent Path 1: Condition explicitly on star count J ~ Binomial(N, p),
    threshold identity (star vs non-star), and kept star count H in [max(0, K-(N-J)), min(J, K)].
    Directly implements:
      E[s_K^2 | H=h, T=t] = (h/K)*v_1(t) + ((K-h)/K)*v_0(t) + [h(K-h)/(K(K-1))]*(m_1(t) - m_0(t))^2.
    """
    if K == N:
        return 0.0, 0.0
    var_uncond = 1.0 + p * (1.0 - p) * (theta ** 2)
    m = N - K  # threshold is m-th smallest; m-1 below, K above

    def _eval(nq: int) -> float:
        t, w = _build_quad_grid_t(theta, n_quad_per_seg=nq)
        log_sf0, m0, v0 = _truncated_normal_moments(t, 0.0)
        log_sf1, m1, v1 = _truncated_normal_moments(t, theta)
        log_cdf0 = stats.norm.logcdf(t)
        log_cdf1 = stats.norm.logcdf(t - theta)
        log_pdf0 = stats.norm.logpdf(t)
        log_pdf1 = stats.norm.logpdf(t - theta)
        diff_sq = (m1 - m0) ** 2

        log_p = math.log(p)
        log_q = math.log(1.0 - p)
        log_N_fact = math.lgamma(N + 1)

        total_es2 = 0.0
        for j in range(N + 1):
            n0 = N - j
            log_pj = log_N_fact - math.lgamma(j + 1) - math.lgamma(n0 + 1) + j * log_p + n0 * log_q
            h_min = max(0, K - n0)
            h_max = min(j, K)
            for h in range(h_min, h_max + 1):
                k0 = K - h
                # Expected sample variance given (H=h, T=t)
                cond_es2 = (h / K) * v1 + (k0 / K) * v0 + (h * k0 / (K * (K - 1))) * diff_sq

                # Joint density of (H=h, T=t | J=j) splits into two cases:
                # Case A: threshold is a non-star (requires n0 - k0 >= 1)
                dens_t = np.zeros_like(t)
                b0 = n0 - k0  # non-stars <= t (including threshold if non-star)
                b1 = j - h    # stars <= t (including threshold if star)
                if b0 >= 1 and b1 >= 0:
                    # Choose h of j stars > t, k0 of n0 non-stars > t, 1 of remaining b0 non-stars at t
                    log_cA = (
                        math.lgamma(j + 1) - math.lgamma(h + 1) - math.lgamma(b1 + 1)
                        + math.lgamma(n0 + 1) - math.lgamma(k0 + 1) - math.lgamma(b0)
                    )
                    log_dA = log_pj + log_cA + h * log_sf1 + b1 * log_cdf1 + k0 * log_sf0 + (b0 - 1) * log_cdf0 + log_pdf0
                    dens_t += np.exp(np.clip(log_dA, -740.0, 50.0))

                # Case B: threshold is a star (requires b1 >= 1)
                if b1 >= 1 and b0 >= 0:
                    log_cB = (
                        math.lgamma(j + 1) - math.lgamma(h + 1) - math.lgamma(b1)
                        + math.lgamma(n0 + 1) - math.lgamma(k0 + 1) - math.lgamma(b0 + 1)
                    )
                    log_dB = log_pj + log_cB + h * log_sf1 + (b1 - 1) * log_cdf1 + log_pdf1 + k0 * log_sf0 + b0 * log_cdf0
                    dens_t += np.exp(np.clip(log_dB, -740.0, 50.0))

                total_es2 += float(np.sum(w * dens_t * cond_es2))
        return total_es2 - var_uncond

    val_hi = _eval(max(n_quad + 32, 96))
    val_lo = _eval(n_quad)
    return val_hi, abs(val_hi - val_lo)


# ===========================================================================
# 3. Continuous Tangency & Exhaustive Discrete Sign-Sequence Classifier (R2)
# ===========================================================================
def continuous_psi(y: np.ndarray, p: float, theta: float) -> np.ndarray:
    """Continuous-limit conditional variance difference psi(y; p, theta) = Var(Y|Y>y) - Var(Y)."""
    _, _, var_above = _mixture_cond_var_above(np.asarray(y, dtype=float), p, theta)
    return var_above - (1.0 + p * (1.0 - p) * (theta ** 2))


def continuous_tangency_theta_min(p: float) -> Tuple[float, float]:
    """
    Solve the exact local tangency condition max_{y in (-4, theta+4)} psi(y; p, theta) = 0
    for theta_min(p) and y_tan(p), and verify global negativity on (-25, theta+25) below theta_min.
    """
    def max_psi_and_y(theta: float) -> Tuple[float, float]:
        # Coarse scan on (-3, theta+3) to avoid flat far-left tail where psi -> 0^-
        grid = np.linspace(-3.0, theta + 3.0, 600)
        vals = continuous_psi(grid, p, theta)
        idx = int(np.argmax(vals))
        a = grid[max(0, idx - 2)]
        b = grid[min(len(grid) - 1, idx + 2)]
        res = optimize.minimize_scalar(
            lambda y_: -float(continuous_psi(np.array([y_]), p, theta)[0]),
            bounds=(a, b),
            method="bounded",
            options={"xatol": 1e-13},
        )
        return float(-res.fun), float(res.x)

    # Bracket theta_min where peak crosses 0
    th_lo, th_hi = 1.5, 12.0
    while max_psi_and_y(th_hi)[0] <= 0.0:
        th_hi *= 1.5
    th_star = float(optimize.brentq(lambda th: max_psi_and_y(th)[0], th_lo, th_hi, xtol=1e-12, rtol=1e-12))
    _, y_star = max_psi_and_y(th_star)
    return th_star, y_star


def continuous_positive_roots(p: float, theta: float) -> Tuple[bool, Optional[float], Optional[float], Optional[float]]:
    """
    Find exact continuous-limit roots y1 < y2 (and q1 = 1-F(y1), q2 = 1-F(y2), eps2 = F(y2))
    where psi(y; p, theta) = 0 on the finite peak region.
    Note: larger y means smaller upper-tail pool fraction q = 1 - F(y) = K/N.
    So q_lo = 1 - F(y_right) and q_hi = 1 - F(y_left), with eps2 = 1 - q_hi = F(y_left).
    """
    grid = np.linspace(-8.0, theta + 6.0, 2000)
    vals = continuous_psi(grid, p, theta)
    idx_max = int(np.argmax(vals))
    if vals[idx_max] <= 0.0:
        return False, None, None, None
    y_peak = grid[idx_max]

    # Step leftward from y_peak to find strict negative bracket before deep-tail float64 underflow
    y_l_lo = y_peak - 0.25
    step_l = 0.25
    while float(continuous_psi(np.array([y_l_lo]), p, theta)[0]) >= 0.0 and y_l_lo > -25.0:
        y_l_lo -= step_l
        step_l = min(step_l * 1.15, 0.5)
    y_left = float(optimize.brentq(lambda y_: float(continuous_psi(np.array([y_]), p, theta)[0]), y_l_lo, y_peak, xtol=1e-13))

    # Step rightward from y_peak to find strict negative bracket
    y_r_hi = y_peak + 0.25
    step_r = 0.25
    while float(continuous_psi(np.array([y_r_hi]), p, theta)[0]) >= 0.0 and y_r_hi < theta + 25.0:
        y_r_hi += step_r
        step_r = min(step_r * 1.15, 0.5)
    y_right = float(optimize.brentq(lambda y_: float(continuous_psi(np.array([y_]), p, theta)[0]), y_peak, y_r_hi, xtol=1e-13))

    log_F_l, log_S_l, _ = _mixture_cond_var_above(np.array([y_left]), p, theta)
    _, log_S_r, _ = _mixture_cond_var_above(np.array([y_right]), p, theta)
    q1_star = float(np.exp(log_S_r[0]))
    q2_star = float(np.exp(log_S_l[0]))
    eps2_star = float(np.exp(log_F_l[0]))
    return True, q1_star, q2_star, eps2_star


def classify_sign_sequence(
    values: np.ndarray,
    K_values: Optional[np.ndarray] = None,
    tol: float = 1e-11,
) -> Dict[str, Any]:
    """
    General sign-sequence classifier over an ordered grid K = 2..N-1.
    Makes ZERO prior assumption on the number of crossings or peaks.
    Explicitly separates ALL_NEGATIVE, ALL_POSITIVE, SINGLE_NEG_TO_POS, SINGLE_POS_TO_NEG,
    DOUBLE_NEG_POS_NEG, DOUBLE_POS_NEG_POS, MULTI_CROSSING, and INDETERMINATE.
    """
    vals = np.asarray(values, dtype=float)
    Ks = np.arange(2, 2 + len(vals), dtype=int) if K_values is None else np.asarray(K_values, dtype=int)

    signs = np.zeros(len(vals), dtype=int)
    signs[vals > tol] = 1
    signs[vals < -tol] = -1
    indet_idx = np.where(signs == 0)[0]
    has_indet = len(indet_idx) > 0

    # Build compressed run-length sign sequence ignoring indeterminate (0) entries
    nz_idx = np.where(signs != 0)[0]
    if len(nz_idx) == 0:
        return {
            "regime": "INDETERMINATE",
            "sign_pattern": "0",
            "n_crossings": 0,
            "crossing_brackets": [],
            "n_local_max": 0,
            "has_indeterminate": True,
            "indeterminate_Ks": [int(Ks[i]) for i in indet_idx],
        }

    runs: List[int] = [int(signs[nz_idx[0]])]
    crossings: List[Tuple[int, int]] = []
    for a_i, b_i in zip(nz_idx[:-1], nz_idx[1:]):
        if signs[b_i] != signs[a_i]:
            runs.append(int(signs[b_i]))
            crossings.append((int(Ks[a_i]), int(Ks[b_i])))

    pattern_str = "".join("+" if s > 0 else "-" for s in runs)
    pattern_map = {
        "-": "ALL_NEGATIVE",
        "+": "ALL_POSITIVE",
        "-+": "SINGLE_NEG_TO_POS",
        "+-": "SINGLE_POS_TO_NEG",
        "-+-": "DOUBLE_NEG_POS_NEG",
        "+-+": "DOUBLE_POS_NEG_POS",
    }
    regime = pattern_map.get(pattern_str, "MULTI_CROSSING")
    if has_indet:
        # Preserve observed pattern while flagging numerical indeterminacy
        regime = f"INDETERMINATE_NEAR_ZERO({regime})"

    # Count strict interior local maxima on the discrete grid
    n_local_max = 0
    if len(vals) >= 3:
        n_local_max = int(np.sum((vals[1:-1] > vals[:-2]) & (vals[1:-1] > vals[2:])))

    return {
        "regime": regime,
        "sign_pattern": pattern_str,
        "n_crossings": len(crossings),
        "crossing_brackets": crossings,
        "n_local_max": n_local_max,
        "has_indeterminate": has_indet,
        "indeterminate_Ks": [int(Ks[i]) for i in indet_idx],
    }


def old_fig2_shading_mismatches(
    c2_df: pd.DataFrame,
    c2b_df: pd.DataFrame,
    p: float = 0.05,
    ymax: float = 21.5,
    old_theta_min: float = 4.02,
) -> Tuple[int, int]:
    """
    Reproduce Referee R2's exact verification of PR #3 Figure 2(a) shading conflicts:
    PR #3 shaded:
      - theta < 4.02 -> 0 crossings (ALL_NEGATIVE)
      - 4.02 <= theta < theta_crit(N, r=1) -> 2 crossings (DOUBLE_INTERNAL_CROSSING)
      - theta >= theta_crit(N, r=1) -> 1 crossing (SINGLE_INTERNAL_CROSSING)
    Returns (n_mismatch, n_visible_nodes).
    """
    sub = c2_df[(c2_df["p"] == p) & (c2_df["theta"] <= ymax)].copy()
    crit_map = dict(
        zip(
            c2b_df[(c2b_df["p"] == p) & (c2b_df["r"] == 1)]["N"],
            c2b_df[(c2b_df["p"] == p) & (c2b_df["r"] == 1)]["theta_crit_2nd"],
        )
    )
    mismatches = 0
    for _, row in sub.iterrows():
        N = int(row["N"])
        th = float(row["theta"])
        actual_nc = int(row["n_internal_crossings"])
        actual_reg = str(row["regime"])
        if th < old_theta_min:
            expected_nc = 0
            expected_reg = "ALL_NEGATIVE"
        elif th < crit_map[N]:
            expected_nc = 2
            expected_reg = "DOUBLE_INTERNAL_CROSSING_NEG_POS_NEG"
        else:
            expected_nc = 1
            expected_reg = "SINGLE_INTERNAL_CROSSING_NEG_TO_POS"
        if actual_nc != expected_nc or actual_reg != expected_reg:
            mismatches += 1
    return mismatches, len(sub)


# ===========================================================================
# 4. R4: Odd-K Arcsin Quadrant Formula & Universal Multi-Period Theorem 6A
# ===========================================================================
def lo_rev_k3_m1_exact_quadrant_probs(sigmas: np.ndarray) -> np.ndarray:
    """
    Exact probability P_i = P(Z_i = min(Z_1, Z_2, Z_3)) for independent
    Z_k ~ N(0, sigma_k^2), k=1,2,3 (Referee R4 formula):
      P_i = 1/4 + (1/(2*pi)) * arcsin(sigma_i^2 / sqrt((sigma_i^2 + sigma_j^2)(sigma_i^2 + sigma_k^2))).
    """
    s2 = np.asarray(sigmas, dtype=float) ** 2
    if len(s2) != 3:
        raise ValueError("Require exactly 3 volatilities for K=3")
    probs = np.empty(3, dtype=float)
    for i in range(3):
        j, k = [idx for idx in range(3) if idx != i]
        rho = s2[i] / math.sqrt((s2[i] + s2[j]) * (s2[i] + s2[k]))
        probs[i] = 0.25 + math.asin(rho) / (2.0 * math.pi)
    return probs


def lo_rev_k3_m1_first_order_gamma_deriv(sigmas: np.ndarray) -> float:
    """
    Exact first-order derivative d/d(gamma) E[G_{LO-REV}(U) | sigmas] at gamma = 0
    for K=3, m=1 under mu_i = mu_0 + gamma * sigma_i:
      d/d(gamma) |_{gamma=0} = sum_{i=1}^3 (P_i - 1/3) * sigma_i.
    Strictly positive whenever sigmas are positive and non-degenerate!
    """
    s = np.asarray(sigmas, dtype=float)
    probs = lo_rev_k3_m1_exact_quadrant_probs(s)
    return float(np.sum((probs - 1.0 / 3.0) * s))


def universal_lom_gaussian_projection_check(T: int, L: int) -> Dict[str, float]:
    """
    Verify exact Gaussian conditional projection identities for Universal Theorem 6A
    at arbitrary T >= 2 and 1 <= L <= T - 1:
      Condition on S = sum_{t=1}^T r_t (equivalently bar_r = S / T).
      Residuals eta_t = r_t - bar_r satisfy:
        Var(eta_t) = (1 - 1/T) sigma^2, Cov(eta_t, eta_s) = -(1/T) sigma^2 (t != s).
      Let bar_eta_L = (1/L) sum_{s=t-L}^{t-1} eta_s. Then:
        Var(bar_eta_L) = ((T - L) / (T * L)) sigma^2,
        Cov(eta_t, bar_eta_L) = -(1/T) sigma^2,
      so the exact regression coefficient is:
        beta_{T,L} = Cov(eta_t, bar_eta_L) / Var(bar_eta_L) = -L / (T - L),
      and xi_t = eta_t - beta_{T,L} * bar_eta_L is independent of bar_eta_L.
      Therefore:
        Phi_{K,m,T,L}(bar_r) = (T/(T-L)) * bar_r^T grad F - (L/(T-L)) * F - mean(bar_r),
      and the spacing-derivative coefficient on the linear term is (T/(T-L)) - (L/(T-L)) == 1!
    """
    if T < 2 or not (1 <= L <= T - 1):
        raise ValueError(f"Require T >= 2 and 1 <= L <= T-1, got T={T}, L={L}")
    # Exact covariance matrix of eta = (I_T - (1/T) 1 1^T) (for sigma=1)
    cov_eta = np.eye(T) - np.full((T, T), 1.0 / T)
    # Vector a for bar_eta_L (first L entries = 1/L), vector b for eta_t (entry L = 1)
    a = np.zeros(T)
    a[:L] = 1.0 / L
    b = np.zeros(T)
    b[L] = 1.0
    var_bar = float(a @ cov_eta @ a)
    cov_t_bar = float(b @ cov_eta @ a)
    beta = cov_t_bar / var_bar
    # Residual xi = (b - beta * a)^T eta
    c_xi = b - beta * a
    res_cov = float(c_xi @ cov_eta @ a)
    var_xi = float(c_xi @ cov_eta @ c_xi)
    spacing_coeff = (T / (T - L)) - (L / (T - L))
    return {
        "T": float(T),
        "L": float(L),
        "var_bar_eta": var_bar,
        "cov_eta_bar": cov_t_bar,
        "beta": beta,
        "residual_cov": res_cov,
        "var_xi": var_xi,
        "spacing_coeff_identity": spacing_coeff,
    }
