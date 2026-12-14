"""Exact analytical and numerical quadrature formulas for Work Package B theorems."""

from __future__ import annotations

from math import lgamma, sqrt, pi
from typing import Dict, Sequence
import numpy as np
from scipy import integrate, stats


def mills_ratio(a: float | np.ndarray) -> float | np.ndarray:
    """Inverse Mills ratio lambda_M(a) = phi(a) / (1 - Phi(a)) in log-space for stability."""
    log_lam = stats.norm.logpdf(a) - stats.norm.logsf(a)
    return np.exp(log_lam)


def delta_mills(a: float | np.ndarray) -> float | np.ndarray:
    """Truncated standard normal variance reduction factor delta(a) = lam(a) * (lam(a) - a) in (0, 1)."""
    lam = mills_ratio(a)
    return lam * (lam - a)


def kappa_exact(N: int, K: int) -> float:
    """
    Exact expected sample variance of Top-K order statistics of N i.i.d. N(0, 1) draws:
        kappa(N, K) = 1 - E[delta(Z_(N-K))].
    Returns 1.0 when K == N. Requires 2 <= K <= N.
    """
    if K < 2 or K > N:
        raise ValueError(f"Require 2 <= K <= N, got N={N}, K={K}")
    if K == N:
        return 1.0
    log_c = lgamma(N + 1) - lgamma(N - K) - lgamma(K + 1)

    def integrand(z: float) -> float:
        log_f = (
            log_c
            + (N - K - 1) * stats.norm.logcdf(z)
            + K * stats.norm.logsf(z)
            + stats.norm.logpdf(z)
        )
        return float((1.0 - delta_mills(z)) * np.exp(log_f))

    val, _ = integrate.quad(integrand, -12.0, 12.0, epsabs=1e-12, epsrel=1e-12)
    return float(val)


def theory_gaussian_linear_mom(
    N: int,
    K: int,
    T: int,
    sigma_mu: float,
    sigma: float,
    lam: float = 1.0,
) -> Dict[str, float]:
    """
    Exact analytical expectations for Model M1 (homoskedastic Gaussian random effects)
    under Top-K sum selection for any T >= 2 and any lookback L in {1, ..., T-1}:
        E[G_ctrl] = lam * ((K-1)/K) * sigma_mu^2
        E[D_mom]  = -lam * ((K-1)/K) * (1 - kappa(N, K)) * (sigma_mu^2 + sigma^2 / T)
        E[G_ep]   = E[G_ctrl] + E[D_mom]
        sigma_mu_ep_star = sigma * sqrt((1 - kappa) / (T * kappa))
    """
    kap = kappa_exact(N, K)
    scale = lam * (K - 1) / K
    g_ctrl = scale * (sigma_mu ** 2)
    d_mom = -scale * (1.0 - kap) * (sigma_mu ** 2 + (sigma ** 2) / T)
    g_ep = g_ctrl + d_mom
    if K == N:
        sig_star = 0.0
    else:
        sig_star = sigma * sqrt((1.0 - kap) / (T * kap))
    return {
        "kappa": kap,
        "G_ctrl": g_ctrl,
        "G_ep": g_ep,
        "D_mom": d_mom,
        "D_rev": -d_mom,
        "sigma_mu_ep_star": sig_star,
    }


def theory_fixed_threshold_gaussian(
    N: int,
    T: int,
    c: float,
    mu0: float,
    sigma_mu: float,
    sigma: float,
    lam: float = 1.0,
) -> Dict[str, float]:
    """
    Exact analytical formulas for Fixed Threshold selection U_c = {i : S_i > c}
    under Model M1, with explicit accounting for degenerate pool events {K_c = 0, 1}.
    """
    tau = sqrt((T ** 2) * (sigma_mu ** 2) + T * (sigma ** 2))
    a = (c - T * mu0) / tau
    p_c = float(stats.norm.sf(a))
    p_empty = float((1.0 - p_c) ** N)
    p_single = float(N * p_c * ((1.0 - p_c) ** (N - 1)))
    p_valid = max(0.0, 1.0 - p_empty - p_single)

    # E[(K_c - 1)/K_c | K_c >= 2]
    ks = np.arange(2, N + 1)
    pmf = stats.binom.pmf(ks, N, p_c)
    pmf_cond = pmf / p_valid if p_valid > 1e-15 else np.zeros_like(pmf)
    alpha_N = float(np.sum(pmf_cond * (ks - 1.0) / ks))

    d_a = float(delta_mills(a))
    g_ctrl_cond_indep = lam * alpha_N * (sigma_mu ** 2)
    d_mom_cond_indep = -lam * alpha_N * d_a * (sigma_mu ** 2 + (sigma ** 2) / T)
    g_ep_cond = g_ctrl_cond_indep + d_mom_cond_indep

    # Theorem 4B: exact same-panel control pool expectation conditioned on K_c >= 2
    lam_plus = float(mills_ratio(a))
    m_plus = tau * lam_plus
    v_plus = (tau ** 2) * (1.0 - d_a)
    lam_minus = float(np.exp(stats.norm.logpdf(a) - stats.norm.logcdf(a)))
    m_minus = -tau * lam_minus
    v_minus = (tau ** 2) * (1.0 - lam_minus * (lam_minus + a))
    var_panel_k = (
        (ks / N) * v_plus
        + ((N - ks) / N) * v_minus
        + (ks * (N - ks) / (N * (N - 1.0))) * ((m_plus - m_minus) ** 2)
    )
    g_ctrl_same_k = lam * ((ks - 1.0) / ks) * (var_panel_k / (T ** 2) - (sigma ** 2) / T)
    g_ctrl_cond_same = float(np.sum(pmf_cond * g_ctrl_same_k))
    d_mom_cond_same = g_ep_cond - g_ctrl_cond_same

    return {
        "a_std": a,
        "p_c": p_c,
        "p_empty": p_empty,
        "p_single": p_single,
        "p_valid": p_valid,
        "alpha_N": alpha_N,
        "delta_a": d_a,
        "G_ctrl_cond_valid": g_ctrl_cond_indep,
        "G_ctrl_cond_same_panel": g_ctrl_cond_same,
        "G_ep_cond_valid": g_ep_cond,
        "D_mom_cond_valid": d_mom_cond_indep,
        "D_mom_cond_same_panel": d_mom_cond_same,
        "D_mom_uncond_zero_fill": p_valid * d_mom_cond_indep,
    }


def theory_heteroskedastic_stein_threshold(
    T: int,
    c: float,
    mu0: float,
    sigmas: Sequence[float],
    probs: Sequence[float],
) -> Dict[str, float]:
    """
    Exact Theorem 2B Stein identity evaluation for Model M3 (constant drift mu0,
    discrete mixture of volatilities sigmas with weights probs) under fixed threshold S > c.
    Returns Var(S | S > c) - T * E[sigma^2 | S > c] and verifies exact equality to
    -E[S_tilde | S_tilde > c_tilde] * (E[S_tilde | S_tilde > c_tilde] - c_tilde).
    """
    c_tilde = c - T * mu0
    sigmas_arr = np.asarray(sigmas, dtype=float)
    probs_arr = np.asarray(probs, dtype=float)
    probs_arr = probs_arr / probs_arr.sum()

    sd_S = np.sqrt(T) * sigmas_arr
    a = c_tilde / sd_S
    p_surv = stats.norm.sf(a)
    joint_p = probs_arr * p_surv
    total_p = float(joint_p.sum())
    w = joint_p / total_p

    lam_a = mills_ratio(a)
    m1_cond = sd_S * lam_a
    m2_cond = (sd_S ** 2) * (1.0 + a * lam_a)

    e_s = float(np.sum(w * m1_cond))
    e_s2 = float(np.sum(w * m2_cond))
    var_s = e_s2 - e_s ** 2
    e_t_sig2 = float(np.sum(w * (sd_S ** 2)))

    direct_diff = var_s - e_t_sig2
    stein_rhs = -e_s * (e_s - c_tilde)
    return {
        "p_surv": total_p,
        "E_S_tilde_cond": e_s,
        "Var_S_cond": var_s,
        "E_T_sigma2_cond": e_t_sig2,
        "var_minus_noise_direct": direct_diff,
        "stein_rhs": stein_rhs,
        "identity_gap": abs(direct_diff - stein_rhs),
    }


def h_lo_mom_k2(x: float | np.ndarray) -> float | np.ndarray:
    """Closed-form kernel h(x) = x*(2*Phi(x) - 1) - 2*phi(x) for K=2, T=2 LO-MOM."""
    return x * (2.0 * stats.norm.cdf(x) - 1.0) - 2.0 * stats.norm.pdf(x)


def theory_lo_mom_k2_gaussian(
    N: int,
    sigma_mu: float,
    sigma: float,
) -> Dict[str, float]:
    """
    Exact Proposition 6A numerical integral for implementable long-only top-1-of-2 momentum
    (T=2, K=2) under Model M1.
    Uses exact joint density of (Z_(N-1) = y, Z_(N) = y + w):
        f(y, w) = N*(N-1) * Phi(y)^(N-2) * phi(y) * phi(y + w),  w > 0.
    """
    tau = sqrt(4.0 * (sigma_mu ** 2) + 2.0 * (sigma ** 2))
    g_ctrl = (
        (1.0 / sqrt(pi)) * (sigma_mu ** 2) / sqrt(sigma_mu ** 2 + sigma ** 2)
        if sigma_mu > 0
        else 0.0
    )

    if N == 2:
        g_ep = g_ctrl
    else:
        log_c = lgamma(N + 1) - lgamma(N - 1)  # log(N*(N-1))

        def inner_over_w(y: float) -> float:
            # Given Z_(N-1) = y, Z_(N) | Z_(N) > y has density phi(y+w) / sf(y)
            # We integrate directly over (y, z2) with z2 > y:
            # Wait: let's compute E[h(tau*(Z - y)/(2*sigma)) | Z > y] via 1D quad,
            # weighted by density of Z_(N-1) = N*(N-1)*Phi(y)^(N-2)*sf(y)*phi(y).
            log_fy = (
                log_c
                + (N - 2) * stats.norm.logcdf(y)
                + stats.norm.logsf(y)
                + stats.norm.logpdf(y)
            )
            fy = np.exp(log_fy)
            if fy < 1e-16:
                return 0.0
            # Transform u in (0, 1) -> z2 = Phi^{-1}(Phi(y) + u * sf(y))
            # Or simply integrate w from 0 to 10
            sf_y = stats.norm.sf(y)
            if sf_y < 1e-15:
                return 0.0
            val_w, _ = integrate.quad(
                lambda w: float(h_lo_mom_k2(tau * w / (2.0 * sigma)) * stats.norm.pdf(y + w) / sf_y),
                0.0,
                10.0,
                epsabs=1e-10,
                epsrel=1e-10,
            )
            return float(fy * val_w)

        eh, _ = integrate.quad(inner_over_w, -6.0, 7.0, epsabs=1e-8, epsrel=1e-8)
        g_ep = 0.5 * sigma * eh

    return {
        "G_ctrl": g_ctrl,
        "G_ep": g_ep,
        "D_lo_mom": g_ep - g_ctrl,
    }
