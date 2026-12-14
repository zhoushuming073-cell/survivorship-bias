"""Data Generating Processes (DGPs) for Models M0–M5."""

from __future__ import annotations

from typing import Dict, Any, Tuple
import numpy as np


def generate_panel(
    rng: np.random.Generator,
    n_rep: int,
    N: int,
    T: int,
    dgp_type: str,
    params: Dict[str, Any],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Generate paired Monte Carlo return panels R of shape (n_rep, N, T).
    Returns (R, mu, sigma) where mu and sigma have shape (n_rep, N).
    """
    mu0 = float(params.get("mu0", 0.005))
    sigma_base = float(params.get("sigma", 0.05))
    sigma_mu = float(params.get("sigma_mu", 0.0))

    if dgp_type == "gaussian_re":
        # M0 (sigma_mu == 0) & M1 (sigma_mu > 0)
        if sigma_mu > 0:
            mu = rng.normal(mu0, sigma_mu, size=(n_rep, N))
        else:
            mu = np.full((n_rep, N), mu0, dtype=float)
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        eps = rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        R = mu[:, :, None] + eps
        return R, mu, sigma

    elif dgp_type == "laplace_re":
        # M2a: another strictly log-concave drift distribution with variance sigma_mu^2
        scale = sigma_mu / np.sqrt(2.0) if sigma_mu > 0 else 0.0
        mu = rng.laplace(mu0, scale, size=(n_rep, N)) if scale > 0 else np.full((n_rep, N), mu0)
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        R = mu[:, :, None] + rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "uniform_re":
        # M2a: uniform (log-concave) drift with variance sigma_mu^2 -> half-width sqrt(3)*sigma_mu
        hw = np.sqrt(3.0) * sigma_mu
        mu = rng.uniform(mu0 - hw, mu0 + hw, size=(n_rep, N)) if hw > 0 else np.full((n_rep, N), mu0)
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        R = mu[:, :, None] + rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "superstar_mixture":
        # M2b: non-log-concave two-point right-skewed superstar mixture
        p_star = float(params.get("p_star", 0.05))
        m_star = float(params.get("m_star", 0.20))
        is_star = rng.random((n_rep, N)) < p_star
        mu = mu0 + is_star.astype(float) * m_star
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        R = mu[:, :, None] + rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "heteroskedastic_discrete":
        # M3: constant drift + discrete two-point volatility mixture
        sig_vals = np.asarray(params.get("sigmas", [0.02, 0.20]), dtype=float)
        probs = np.asarray(params.get("probs", [0.80, 0.20]), dtype=float)
        probs = probs / probs.sum()
        mu = np.full((n_rep, N), mu0, dtype=float)
        sigma = rng.choice(sig_vals, size=(n_rep, N), p=probs)
        R = mu[:, :, None] + sigma[:, :, None] * rng.standard_normal((n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "heteroskedastic_lognormal":
        # M3: constant drift + LogNormal volatility
        log_mean = float(params.get("vol_log_mean", np.log(0.05)))
        log_sd = float(params.get("vol_log_sd", 0.70))
        mu = np.full((n_rep, N), mu0, dtype=float)
        sigma = rng.lognormal(mean=log_mean, sigma=log_sd, size=(n_rep, N))
        R = mu[:, :, None] + sigma[:, :, None] * rng.standard_normal((n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "heteroskedastic_pareto":
        # M3: constant drift + heavy-tailed Pareto volatility (alpha > 2 -> finite variance)
        alpha = float(params.get("pareto_alpha", 3.0))
        scale = float(params.get("pareto_scale", 0.025))
        mu = np.full((n_rep, N), mu0, dtype=float)
        sigma = scale * (1.0 + rng.pareto(alpha, size=(n_rep, N)))
        R = mu[:, :, None] + sigma[:, :, None] * rng.standard_normal((n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "correlated_mu_sigma":
        # M4: correlated (mu_i, sigma_i): mu_i = mu0 + gamma * (sigma_i - E[sigma]) + indep noise
        sig_vals = np.asarray(params.get("sigmas", [0.03, 0.12]), dtype=float)
        probs = np.asarray(params.get("probs", [0.50, 0.50]), dtype=float)
        probs = probs / probs.sum()
        gamma = float(params.get("gamma", 0.0))
        extra_sigma_mu = float(params.get("extra_sigma_mu", 0.0))
        e_sig = float(np.sum(sig_vals * probs))
        sigma = rng.choice(sig_vals, size=(n_rep, N), p=probs)
        mu = mu0 + gamma * (sigma - e_sig)
        if extra_sigma_mu > 0:
            mu = mu + rng.normal(0.0, extra_sigma_mu, size=(n_rep, N))
        R = mu[:, :, None] + sigma[:, :, None] * rng.standard_normal((n_rep, N, T))
        return R, mu, sigma

    elif dgp_type == "common_factor":
        # M5a: R_it = mu_i + beta_i * F_t + eps_it
        sigma_f = float(params.get("sigma_f", 0.045))
        mu_f = float(params.get("mu_f", 0.005))
        beta_mean = float(params.get("beta_mean", 1.0))
        beta_sd = float(params.get("beta_sd", 0.0))
        mu = rng.normal(mu0, sigma_mu, size=(n_rep, N)) if sigma_mu > 0 else np.full((n_rep, N), mu0)
        beta = rng.normal(beta_mean, beta_sd, size=(n_rep, N)) if beta_sd > 0 else np.full((n_rep, N), beta_mean)
        F = rng.normal(mu_f, sigma_f, size=(n_rep, 1, T))
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        eps = rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        R = mu[:, :, None] + beta[:, :, None] * F + eps
        return R, mu, sigma

    elif dgp_type == "student_t":
        # M5b: heavy-tailed Student-t shocks scaled to variance sigma^2
        df = float(params.get("df", 4.0))
        if df <= 2.0:
            raise ValueError("Student-t df must be > 2 for finite variance")
        mu = rng.normal(mu0, sigma_mu, size=(n_rep, N)) if sigma_mu > 0 else np.full((n_rep, N), mu0)
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        raw_t = rng.standard_t(df, size=(n_rep, N, T))
        scaled_t = raw_t * (sigma_base / np.sqrt(df / (df - 2.0)))
        R = mu[:, :, None] + scaled_t
        return R, mu, sigma

    elif dgp_type == "lognormal_bounded":
        # M5b: bounded simple returns R_it = exp(r_it) - 1 > -1
        # r_it = tilde_mu_i + sigma_log * Z_it, with tilde_mu_i ~ N(mu0 - 0.5*sigma^2, sigma_mu^2)
        mu_log = (
            rng.normal(mu0 - 0.5 * sigma_base ** 2, sigma_mu, size=(n_rep, N))
            if sigma_mu > 0
            else np.full((n_rep, N), mu0 - 0.5 * sigma_base ** 2)
        )
        sigma = np.full((n_rep, N), sigma_base, dtype=float)
        log_r = mu_log[:, :, None] + rng.normal(0.0, sigma_base, size=(n_rep, N, T))
        R = np.expm1(log_r)
        # Expected simple return per asset
        mu_simple = np.expm1(mu_log + 0.5 * sigma_base ** 2)
        return R, mu_simple, sigma

    else:
        raise ValueError(f"Unknown dgp_type: {dgp_type}")
