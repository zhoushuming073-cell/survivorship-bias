"""
V4 Exact Theory Module (Part A & Part B):
  1. Exact poolwise complementary identity D_bottom_m = -((K-m)/m) * D_top_{K-m}
     and independent Gauss-Legendre + MC verification of the N=4, K=3, T=2, L=m=1 mirror counterexample.
  2. General-(K, m) Proposition 6C(c) zero-slope first-order derivative under i.i.d. random positive scales.
  3. Universal General-K Finite-N High-SNR Theorem (Theorem 5-V4):
     - Exact Binomial identity C(N,K;p)/(p(1-p)) = [N(N-1)/(K(K-1))] * E[(K-1-X)_+ / (N-1-X)] - 1
     - Unique sparsity phase boundary p*_{N,K} in (0, 1) for ALL 2 <= K <= N-1
     - Exact strictly negative O(theta) tie-breaker C_1(N, K; p) < 0 for ALL 2 <= K <= N-1
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any, Dict, Tuple

import numpy as np
from scipy import optimize, special, stats


# ===========================================================================
# Part A1: Exact Complementary Identity & N=4, K=3, T=2, L=m=1 Counterexample
# ===========================================================================
def exact_complementary_ratio(K: int, m: int) -> Fraction:
    """
    For any zero-cost poolwise equal-weighted active return with strict complementary rankings:
      g_{bottom, m}(U) = -((K - m) / m) * g_{top, K - m}(U)
    identically on every pool U and every date t, hence
      D_{bottom, m} = -((K - m) / m) * D_{top, K - m}.
    Returns exact rational coefficient -(K - m) / m.
    """
    if not (1 <= m <= K - 1):
        raise ValueError(f"Require 1 <= m <= K-1, got K={K}, m={m}")
    return Fraction(-(K - m), m)


def verify_poolwise_complementary_identity(K: int, m: int, n_trials: int = 500, seed: int = 20261401) -> float:
    """Verify g_{bottom, m}(U) == -((K-m)/m) * g_{top, K-m}(U) across random continuous pools."""
    rng = np.random.default_rng(seed)
    S = rng.normal(size=(n_trials, K))
    R = rng.normal(size=(n_trials, K))
    ord_idx = np.argsort(S, axis=1)
    R_ord = np.take_along_axis(R, ord_idx, axis=1)
    ew = R.mean(axis=1)
    g_bot_m = R_ord[:, :m].mean(axis=1) - ew
    g_top_km = R_ord[:, m:].mean(axis=1) - ew  # top (K - m) assets!
    ratio = -float(K - m) / float(m)
    return float(np.max(np.abs(g_bot_m - ratio * g_top_km)))


def _bvn_a_exact_gl(x_grid: np.ndarray, c_val: float, n_inner: int = 48) -> np.ndarray:
    """
    Compute A(x, c) = int_{-inf}^{x} phi(u) * Phi(u - c) du for all x in x_grid
    using piecewise Gauss-Legendre (completely independent of trapezoidal rule!).
    Note: phi(u) * Phi(u - c) is negligible for u < -11.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n_inner)
    # Build piecewise cumulative integral on sorted x_grid starting from a0 = -12.0
    xs = np.asarray(x_grid, dtype=float)
    edges = np.concatenate([[-12.0], xs])
    # Subinterval integrals on [edges[k], edges[k+1]]
    a = edges[:-1, None]
    b = edges[1:, None]
    u = 0.5 * (b - a) * nodes[None, :] + 0.5 * (a + b)
    w = 0.5 * (b - a) * weights[None, :]
    vals = stats.norm.pdf(u) * stats.norm.cdf(u - c_val)
    seg_int = (w * vals).sum(axis=1)
    return np.cumsum(seg_int)


def mirror_counterexample_n4_k3_gl(n_quad: int = 64, n_quad_check: int = 96) -> Dict[str, float]:
    """
    Independent piecewise Gauss-Legendre verification of the N=4, K=3, T=2, L=m=1,
    i.i.d. N(0, 1) counterexample to equal-magnitude mirroring (D_top_1 + D_bottom_1 != 0).

    Uses 4-segment piecewise Gauss-Legendre on [-11, 11] for both c and x (zero trapezoidal rule!),
    and evaluates n_quad vs n_quad_check to report quadrature error bound.
    """
    def _eval(nq: int) -> Tuple[float, float, float]:
        nodes, weights = np.polynomial.legendre.leggauss(nq)
        seg_edges = [-11.0, -3.5, 0.0, 3.5, 11.0]
        xs, ws = [], []
        for lo, hi in zip(seg_edges[:-1], seg_edges[1:]):
            xs.append(0.5 * (hi - lo) * nodes + 0.5 * (lo + hi))
            ws.append(0.5 * (hi - lo) * weights)
        x = np.concatenate(xs)
        wx = np.concatenate(ws)
        c_grid, wc_grid = x, wx

        phi_x = stats.norm.pdf(x)
        inv_s2 = 1.0 / math.sqrt(2.0)

        top1 = 0.0
        bot1 = 0.0
        top2 = 0.0
        for c, wc in zip(c_grid, wc_grid):
            f_c = stats.norm.pdf(c * inv_s2) * inv_s2
            if f_c < 1e-30:
                continue
            q = float(stats.norm.sf(c * inv_s2))
            A = _bvn_a_exact_gl(x, float(c), n_inner=16)
            kernel = wx * phi_x * stats.norm.pdf(c - x)
            pref = 4.0 * f_c * wc
            top1 += pref * float(np.dot(3.0 * (A ** 2) - q * q, kernel))
            bot1 += pref * float(np.dot(3.0 * ((q - A) ** 2) - q * q, kernel))
            # Top-2 weight is 1/2 if NOT bottom-1 -> 1/2*(1 - ((q-A)/q)^2) - 1/3 = -1/2 * [((q-A)/q)^2 - 1/3]
            top2 += pref * float(np.dot(-0.5 * (3.0 * ((q - A) ** 2) - q * q), kernel))
        return top1, bot1, top2

    t1_hi, b1_hi, t2_hi = _eval(n_quad_check)
    t1_lo, b1_lo, t2_lo = _eval(n_quad)
    return {
        "E_D_top_1": t1_hi,
        "E_D_bottom_1": b1_hi,
        "E_D_top_2": t2_hi,
        "sum_top_plus_bottom": t1_hi + b1_hi,
        "quad_err": max(abs(t1_hi - t1_lo), abs(b1_hi - b1_lo), abs(t2_hi - t2_lo)),
    }


# ===========================================================================
# Part A2: General-(K, m) Zero-Slope First-Order Derivative (i.i.d. Random Scales)
# ===========================================================================
def lo_rev_general_km_first_order_deriv_iid_scales(
    K: int,
    m: int,
    scales: np.ndarray,
    scale_probs: np.ndarray,
    L: int = 1,
    n_quad: int = 96,
) -> float:
    """
    Exact zero-slope first-order gamma derivative of E[G_{LO-REV, m}(U_ctrl)]
    under i.i.d. random positive scales sigma_i ~ sum_r p_r delta_{s_r}:

      d/d(gamma) E[G_{LO-REV, m}(U_ctrl)] |_{gamma=0}
        = (K / m) * Cov(P_m(sigma_1), sigma_1),

    where P_m(s) = E_{Z ~ N(0,1)}[H(F(s*Z / sqrt(L)))],
          F(x) = sum_r p_r Phi(x * sqrt(L) / s_r),
          H(u) = P(Bin(K-1, u) <= m - 1).

    Theorem 6C-V4(a) proves this derivative has exact sign sgn(K - 2m):
      > 0 for 1 <= m < K/2,  = 0 for m = K/2,  < 0 for K/2 < m <= K-1.
    """
    scales = np.asarray(scales, dtype=float)
    probs = np.asarray(scale_probs, dtype=float)
    probs = probs / probs.sum()

    # Integrate over Z in [-10, 10] via piecewise Gauss-Legendre
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    edges = [-10.0, -3.0, 0.0, 3.0, 10.0]
    zs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        zs.append(0.5 * (b - a) * nodes + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * weights)
    z = np.concatenate(zs)
    wz = np.concatenate(ws) * stats.norm.pdf(z)

    sqrt_L = math.sqrt(L)
    # Compute P_m(s) for each support point s in scales
    p_m_vals = np.empty(len(scales), dtype=float)
    for idx, s in enumerate(scales):
        x = s * z / sqrt_L  # shape (G,)
        # Common mixture CDF F(x) = sum_r p_r Phi(x * sqrt(L) / s_r)
        F_x = np.sum(probs[:, None] * stats.norm.cdf((x[None, :] * sqrt_L) / scales[:, None]), axis=0)
        # H(u) = P(Bin(K-1, u) <= m - 1) = I_{1-u}(K - m, m) = betainc(K - m, m, 1 - u)
        H_vals = special.betainc(K - m, m, np.clip(1.0 - F_x, 0.0, 1.0))
        p_m_vals[idx] = float(np.sum(wz * H_vals))

    mean_p = float(np.sum(probs * p_m_vals))
    mean_s = float(np.sum(probs * scales))
    cov_ps = float(np.sum(probs * (p_m_vals - mean_p) * (scales - mean_s)))
    return (K / float(m)) * cov_ps


# ===========================================================================
# Part B1: Universal General-K Finite-N High-SNR Theory (Theorem 5-V4)
# ===========================================================================
def general_k_high_snr_binomial_identity_exact(N: int, K: int, p: Fraction) -> Fraction:
    """
    Exact rational evaluation via the universal Binomial(N-2, p) identity (Theorem 5-V4(a)):
      C(N, K; p) = p(1-p) * [ (N(N-1) / (K(K-1))) * E[(K-1-X)_+ / (N-1-X)] - 1 ],
    where X ~ Binomial(N - 2, p).
    """
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    if not (2 <= K <= N - 1):
        raise ValueError(f"Require 2 <= K <= N-1, got N={N}, K={K}")
    q = Fraction(1, 1) - p
    exp_h = Fraction(0, 1)
    for x in range(0, K - 1):
        prob_x = Fraction(math.comb(N - 2, x), 1) * (p ** x) * (q ** (N - 2 - x))
        exp_h += prob_x * Fraction(K - 1 - x, N - 1 - x)
    pref = Fraction(N * (N - 1), K * (K - 1))
    return p * q * (pref * exp_h - Fraction(1, 1))


def general_k_phi_float(N: int, K: int, p: float) -> float:
    """Evaluate phi_{N,K}(p) = C(N,K;p)/(p(1-p)) = [N(N-1)/(K(K-1))] * E[(K-1-X)_+/(N-1-X)] - 1."""
    xs = np.arange(0, K - 1, dtype=int)
    pmf = stats.binom.pmf(xs, N - 2, p)
    h = (K - 1 - xs) / (N - 1 - xs)
    return float((N * (N - 1)) / (K * (K - 1)) * np.sum(pmf * h) - 1.0)


def general_k_phase_boundary_p_star(N: int, K: int) -> float:
    """
    Unique exact high-SNR sparsity phase boundary p*_{N,K} in (0, 1) solving phi_{N,K}(p) = 0
    for ANY N >= 3 and ANY 2 <= K <= N - 1 (Theorem 5-V4(b)).
    """
    if not (2 <= K <= N - 1):
        raise ValueError(f"Require 2 <= K <= N-1, got N={N}, K={K}")
    if K == 2:
        # Exact closed form: (N/2)*(1-p)^{N-2} = 1 -> p* = 1 - (2/N)^{1/(N-2)}
        return float(1.0 - (2.0 / N) ** (1.0 / (N - 2.0)))
    return float(optimize.brentq(lambda p: general_k_phi_float(N, K, p), 1e-14, 1.0 - 1e-14, xtol=1e-15, rtol=1e-15))


def expected_sum_top_r_std_normal(m_total: int, r_top: int, n_quad: int = 128) -> float:
    """
    Exact expectation E[sum_{k = m_total - r_top + 1}^{m_total} Z_{(k : m_total)}]
    for m_total i.i.d. N(0, 1) draws. Strictly positive for all 1 <= r_top < m_total!
    Uses exact identity:
      sum_{k=m-r+1}^m E[Z_{(k:m)}] = m * int_{-inf}^{inf} z * phi(z) * P(Bin(m-1, 1-Phi(z)) <= r-1) dz.
    """
    if r_top <= 0 or r_top >= m_total:
        return 0.0
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    edges = [-10.0, -3.0, 0.0, 3.0, 10.0]
    acc = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        z = 0.5 * (b - a) * nodes + 0.5 * (a + b)
        w = 0.5 * (b - a) * weights
        # P(Bin(m-1, sf(z)) <= r-1) = P(Bin(m-1, cdf(z)) >= m-r) = betainc(m - r, r, cdf(z))
        cdf_z = stats.norm.cdf(z)
        prob_in_top = special.betainc(m_total - r_top, r_top, np.clip(cdf_z, 0.0, 1.0))
        acc += float(np.sum(w * z * stats.norm.pdf(z) * prob_in_top))
    return m_total * acc


def general_k_c1_tie_breaker(N: int, K: int, p: float) -> float:
    """
    Exact O(theta) coefficient C_1(N, K; p) in the high-SNR expansion
      Delta_V(N, K; p, theta) = C(N, K; p) * theta^2 + C_1(N, K; p) * theta + O(1)
    for ANY N >= 3 and ANY 2 <= K <= N - 1 (Theorem 5-V4(c)):
      C_1(N, K; p) = -[2 / (K(K-1))] * sum_{j=1}^{K-1} P(Bin(N,p)=j) * j * E[sum of top (K-j) of (N-j) i.i.d. N(0,1)].
    Strictly negative for ALL 2 <= K <= N-1 and ALL p in (0, 1)!
    """
    if not (2 <= K <= N - 1):
        raise ValueError(f"Require 2 <= K <= N-1, got N={N}, K={K}")
    acc = 0.0
    for j in range(1, K):
        pj = float(stats.binom.pmf(j, N, p))
        if pj < 1e-30:
            continue
        eb = expected_sum_top_r_std_normal(N - j, K - j)
        acc += pj * j * eb
    return float(-2.0 / (K * (K - 1)) * acc)
