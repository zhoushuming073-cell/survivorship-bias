"""Four-cell metrics, paired inference, strict rank reversal, Holm-Bonferroni, and HAC SEs."""

from __future__ import annotations

from typing import Dict, List, Tuple
import numpy as np
from scipy import stats


def summarize_four_cell(
    res_ep: Dict[str, np.ndarray],
    res_ctrl: Dict[str, np.ndarray],
    valid_mask: np.ndarray | None = None,
    tie_tol: float = 1e-12,
) -> Dict[str, float]:
    """
    Compute complete four-cell statistics and paired inference for a single strategy:
      A = mean_ret(EP), B = mean_ew(EP), G_ep = A - B
      C = mean_ret(CTRL), D = mean_ew(CTRL), G_ctrl = C - D
      D_s = G_ep - G_ctrl
    """
    if valid_mask is None:
        valid_mask = np.isfinite(res_ep["G"]) & np.isfinite(res_ctrl["G"])

    A = res_ep["mean_ret"][valid_mask]
    B = res_ep["mean_ew"][valid_mask]
    G_ep = res_ep["G"][valid_mask]
    C = res_ctrl["mean_ret"][valid_mask]
    D_ew = res_ctrl["mean_ew"][valid_mask]
    G_ctrl = res_ctrl["G"][valid_mask]
    D_s = G_ep - G_ctrl

    n = int(len(D_s))
    if n < 2:
        raise ValueError(f"Insufficient valid replications: n={n}")

    d_mean = float(D_s.mean())
    d_se = float(D_s.std(ddof=1) / np.sqrt(n))
    t_stat = d_mean / d_se if d_se > 0 else (0.0 if abs(d_mean) < 1e-15 else np.sign(d_mean) * np.inf)
    p_val = float(2.0 * stats.norm.sf(abs(t_stat))) if np.isfinite(t_stat) else 0.0

    g_ep_mean = float(G_ep.mean())
    g_ep_se = float(G_ep.std(ddof=1) / np.sqrt(n))
    g_ctrl_mean = float(G_ctrl.mean())
    g_ctrl_se = float(G_ctrl.std(ddof=1) / np.sqrt(n))

    prod_g = G_ep * G_ctrl
    g_tie = (np.abs(G_ep) <= tie_tol) | (np.abs(G_ctrl) <= tie_tol)
    g_strict_flip = (prod_g < 0.0) & (~g_tie)
    pop_g_flip = bool((g_ep_mean * g_ctrl_mean < 0.0) and (abs(g_ep_mean) > tie_tol) and (abs(g_ctrl_mean) > tie_tol))

    out = {
        "n_valid": n,
        "A_strat_ep": float(A.mean()),
        "B_ew_ep": float(B.mean()),
        "G_ep_mean": g_ep_mean,
        "G_ep_se": g_ep_se,
        "C_strat_ctrl": float(C.mean()),
        "D_ew_ctrl": float(D_ew.mean()),
        "G_ctrl_mean": g_ctrl_mean,
        "G_ctrl_se": g_ctrl_se,
        "D_mean": d_mean,
        "D_se": d_se,
        "D_ci95_lo": d_mean - 1.95996398454 * d_se,
        "D_ci95_hi": d_mean + 1.95996398454 * d_se,
        "D_tstat": float(t_stat),
        "D_pval": p_val,
        "pop_G_sign_flip": pop_g_flip,
        "sample_G_flip_rate": float(g_strict_flip.mean()),
        "sample_G_tie_rate": float(g_tie.mean()),
    }
    if "mean_turnover" in res_ep:
        out["TO_ep"] = float(res_ep["mean_turnover"][valid_mask].mean())
        out["TO_ctrl"] = float(res_ctrl["mean_turnover"][valid_mask].mean())
        out["Lev_ep"] = float(res_ep["mean_gross_lev"][valid_mask].mean())
        out["Lev_ctrl"] = float(res_ctrl["mean_gross_lev"][valid_mask].mean())
    return out


def summarize_rank_reversal(
    s1: str,
    s2: str,
    ep_dict: Dict[str, Dict[str, np.ndarray]],
    ctrl_dict: Dict[str, Dict[str, np.ndarray]],
    valid_mask: np.ndarray | None = None,
    tie_tol: float = 1e-12,
) -> Dict[str, float | str | bool]:
    """
    Strict rank reversal check between strategies s1 and s2:
      Delta_12(U) = G_{s1}(U) - G_{s2}(U) = R_{s1}(U) - R_{s2}(U).
    Strict reversal requires Delta_12(EP) * Delta_12(CTRL) < 0 (excluding ties |Delta| <= tie_tol).
    Reports population mean reversal AND sample reversal frequency + Wilson/Wald 95% CI + tie rate.
    """
    d_ep = ep_dict[s1]["G"] - ep_dict[s2]["G"]
    d_ctrl = ctrl_dict[s1]["G"] - ctrl_dict[s2]["G"]
    if valid_mask is None:
        valid_mask = np.isfinite(d_ep) & np.isfinite(d_ctrl)
    d_ep = d_ep[valid_mask]
    d_ctrl = d_ctrl[valid_mask]
    n = int(len(d_ep))

    tie = (np.abs(d_ep) <= tie_tol) | (np.abs(d_ctrl) <= tie_tol)
    strict_rev = ((d_ep * d_ctrl) < 0.0) & (~tie)
    p_rev = float(strict_rev.mean())
    p_tie = float(tie.mean())
    # Wilson score 95% CI for proportion
    z = 1.95996398454
    denom = 1.0 + z * z / n
    center = (p_rev + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p_rev * (1.0 - p_rev) + z * z / (4.0 * n)) / n)) / denom

    m_ep = float(d_ep.mean())
    m_ctrl = float(d_ctrl.mean())
    pop_tie = (abs(m_ep) <= tie_tol) or (abs(m_ctrl) <= tie_tol)
    pop_rev = bool((m_ep * m_ctrl < 0.0) and (not pop_tie))
    is_mirror = (set([s1, s2]) == {"L-MOM", "L-REV"})

    return {
        "pair": f"{s1} vs {s2}",
        "is_mechanical_mirror": is_mirror,
        "n_valid": n,
        "diff_ctrl_mean": m_ctrl,
        "diff_ep_mean": m_ep,
        "diff_shift_ep_minus_ctrl": m_ep - m_ctrl,
        "pop_strict_reversal": pop_rev,
        "pop_tie": pop_tie,
        "sample_strict_rev_rate": p_rev,
        "sample_rev_ci95_lo": max(0.0, float(center - half)),
        "sample_rev_ci95_hi": min(1.0, float(center + half)),
        "sample_tie_rate": p_tie,
    }


def holm_bonferroni(pvals: List[float] | np.ndarray) -> np.ndarray:
    """Step-down Holm-Bonferroni adjusted p-values for a family of M tests."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * p[idx]
        running_max = max(running_max, val)
        adj[idx] = min(1.0, running_max)
    return adj


def newey_west_se(x: np.ndarray, max_lag: int = 6) -> Tuple[float, float, float]:
    """
    Newey-West HAC standard error for the mean of a 1D time series x.
    Returns (mean, se_hac, t_stat).
    """
    arr = np.asarray(x, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    mean = float(arr.mean())
    u = arr - mean
    gamma0 = float(np.dot(u, u) / n)
    var_lr = gamma0
    lag_cap = min(max_lag, n - 1)
    for lag in range(1, lag_cap + 1):
        w = 1.0 - lag / (lag_cap + 1.0)
        cov = float(np.dot(u[lag:], u[:-lag]) / n)
        var_lr += 2.0 * w * cov
    se = float(np.sqrt(max(var_lr, 0.0) / n))
    t_stat = mean / se if se > 0 else 0.0
    return mean, se, t_stat


def circular_block_bootstrap_ci(
    x: np.ndarray,
    block_len: int = 12,
    n_boot: int = 2000,
    seed: int = 20261213,
) -> Tuple[float, float]:
    """Circular block bootstrap 95% percentile CI for the mean of a time series."""
    arr = np.asarray(x, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    rng = np.random.default_rng(seed)
    n_blocks = int(np.ceil(n / block_len))
    starts = rng.integers(0, n, size=(n_boot, n_blocks))
    offsets = np.arange(block_len)[None, None, :]
    idx = (starts[:, :, None] + offsets) % n
    idx = idx.reshape(n_boot, -1)[:, :n]
    boot_means = arr[idx].mean(axis=1)
    lo, hi = np.percentile(boot_means, [2.5, 97.5])
    return float(lo), float(hi)
