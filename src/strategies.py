"""
Strictly non-look-ahead dynamic portfolio strategies evaluated on a given asset pool.

All strategies compute period-t weights using EXCLUSIVELY returns R_pool[:, :, :t].
Uses O(1)-per-period cumulative sums for rolling means and rolling standard deviations,
and vectorized time-axis evaluation with memory-bounded chunking along n_rep.

Includes:
  - EW       : Same-pool periodically rebalanced equal-weight benchmark (1/K)
  - L-MOM    : Linear momentum active overlay +lam*(X_{i,t-1} - X_bar)/K (allows short/leverage)
  - L-REV    : Linear reversal active overlay -lam*(X_{i,t-1} - X_bar)/K (mechanical mirror of L-MOM)
  - LO-MOM   : Implementable long-only top-half (floor(0.5*K)) rank-sorted momentum
  - LO-REV   : Implementable long-only bottom-half (floor(0.5*K)) rank-sorted reversal
  - LO-TOPQ  : Implementable non-mirrored concentrated long-only top-quartile momentum
  - POS-MOM  : Implementable non-mirrored absolute positive-return long-only momentum
  - IVOL     : Implementable non-mirrored inverse historical volatility (risk parity, requires L >= 2)
"""

from __future__ import annotations

from typing import Dict, List, Optional
import numpy as np


ALL_STRATEGIES = ["EW", "L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"]


def _compute_weights_single_period(
    strategy: str,
    hist_window: np.ndarray,
    lam: float = 1.0,
    vol_floor: float = 1e-6,
) -> np.ndarray:
    """
    Compute weights w_t of shape (n_rep, K) using ONLY hist_window of shape (n_rep, K, L).
    Strictly sums to 1 along axis=1.
    """
    n_rep, K, L = hist_window.shape
    ew = np.full((n_rep, K), 1.0 / K, dtype=float)

    if strategy == "EW":
        return ew

    sig = hist_window.mean(axis=2)  # (n_rep, K)

    if strategy == "L-MOM":
        centered = sig - sig.mean(axis=1, keepdims=True)
        return ew + (lam / K) * centered

    if strategy == "L-REV":
        centered = sig - sig.mean(axis=1, keepdims=True)
        return ew - (lam / K) * centered

    if strategy in ("LO-MOM", "LO-REV", "LO-TOPQ"):
        if strategy == "LO-TOPQ":
            m = max(1, int(np.floor(0.25 * K)))
        else:
            m = max(1, int(np.floor(0.50 * K)))
        m = min(m, K - 1) if K >= 2 else 1
        order = np.argsort(sig, axis=1, kind="mergesort")
        w = np.zeros((n_rep, K), dtype=float)
        chosen = order[:, :m] if strategy == "LO-REV" else order[:, K - m :]
        rows = np.arange(n_rep)[:, None]
        w[rows, chosen] = 1.0 / m
        return w

    if strategy == "POS-MOM":
        pos = sig > 0.0
        cnt = pos.sum(axis=1, keepdims=True)
        return np.where(cnt > 0, pos.astype(float) / np.maximum(cnt, 1), 1.0 / K)

    if strategy == "IVOL":
        if L < 2:
            raise ValueError("IVOL requires lookback L >= 2 to compute historical volatility")
        vol = hist_window.std(axis=2, ddof=1)
        inv_vol = 1.0 / np.maximum(vol, vol_floor)
        return inv_vol / inv_vol.sum(axis=1, keepdims=True)

    raise ValueError(f"Unknown strategy: {strategy}")


def compute_rolling_signals(
    R_pool: np.ndarray,
    L: int,
    skip: int = 0,
    need_vol: bool = False,
) -> tuple[np.ndarray, Optional[np.ndarray]]:
    """
    O(1)-per-period cumulative-sum rolling mean and rolling sample std (ddof=1)
    aligned with evaluation periods t = L + skip .. T - 1 (n_eval = T - L - skip).
    Returns (sig, vol) each of shape (..., n_eval).
    """
    T = R_pool.shape[-1]
    n_eval = T - L - skip
    cs1 = np.empty(R_pool.shape[:-1] + (T + 1,), dtype=float)
    cs1[..., 0] = 0.0
    np.cumsum(R_pool, axis=-1, out=cs1[..., 1:])
    sum1 = cs1[..., L : L + n_eval] - cs1[..., :n_eval]
    sig = sum1 / L

    vol = None
    if need_vol:
        if L < 2:
            raise ValueError("Rolling std requires L >= 2")
        cs2 = np.empty(R_pool.shape[:-1] + (T + 1,), dtype=float)
        cs2[..., 0] = 0.0
        np.cumsum(R_pool * R_pool, axis=-1, out=cs2[..., 1:])
        sum2 = cs2[..., L : L + n_eval] - cs2[..., :n_eval]
        var = np.maximum((sum2 - (sum1 * sum1) / L) / (L - 1.0), 0.0)
        vol = np.sqrt(var)
    return sig, vol


def _eval_weights_vectorized(
    w: np.ndarray,
    r_eval: np.ndarray,
    tc_rate: float,
    compute_turnover: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, Optional[np.ndarray]]:
    """
    Given weights w and realized returns r_eval of shape (B, K, n_eval), compute:
      - net_rets   : (B, n_eval)
      - mean_to    : (B,) mean one-way turnover
      - mean_lev   : (B,) mean gross leverage
      - dw_l1      : (B, n_eval) L1 rebalance trade volume (or None if skipped)
    """
    B, K, n_eval = w.shape
    port_gross = np.einsum("bkt,bkt->bt", w, r_eval)

    if (not compute_turnover) and tc_rate == 0.0:
        mean_to = np.full(B, np.nan, dtype=float)
        mean_lev = np.abs(w).sum(axis=1).mean(axis=1)
        return port_gross, mean_to, mean_lev, None

    mean_lev = np.abs(w).sum(axis=1).mean(axis=1)
    dw_l1 = np.empty((B, n_eval), dtype=float)
    dw_l1[:, 0] = np.abs(w[:, :, 0] - (1.0 / K)).sum(axis=1)
    if n_eval > 1:
        denom = 1.0 + port_gross[:, :-1]
        ok = np.abs(denom) > 0.05
        safe_denom = np.where(ok, denom, 1.0)
        w_prev = w[:, :, :-1]
        w_drifted = np.where(
            ok[:, None, :],
            w_prev * (1.0 + r_eval[:, :, :-1]) / safe_denom[:, None, :],
            w_prev,
        )
        dw_l1[:, 1:] = np.abs(w[:, :, 1:] - w_drifted).sum(axis=1)

    mean_to = 0.5 * dw_l1.mean(axis=1)
    net_rets = port_gross - tc_rate * dw_l1 if tc_rate != 0.0 else port_gross
    return net_rets, mean_to, mean_lev, dw_l1


def evaluate_strategies_on_pool(
    R_pool: np.ndarray,
    strategies: List[str],
    L: int = 1,
    skip: int = 0,
    lam: float = 1.0,
    tc_bps: float = 0.0,
    return_weights: bool = False,
    vol_floor: float = 1e-6,
    compute_turnover: bool = True,
    precomputed_sig: Optional[np.ndarray] = None,
    precomputed_vol: Optional[np.ndarray] = None,
    return_gross_and_dw: bool = False,
) -> Dict[str, Dict[str, np.ndarray]]:
    """
    Evaluate strategies on fixed-size pool panel R_pool of shape (n_rep, K, T).
    Active evaluation periods are t = L + skip, ..., T - 1 (0-indexed).
    - Period t uses hist_window = R_pool[:, :, t - skip - L : t - skip].
    - Same-pool EW benchmark is evaluated over the exact same periods with identical tc_bps.
    - Fully vectorized across time with O(1) cumsum rolling statistics and memory-bounded batching.
    """
    n_rep, K, T = R_pool.shape
    t_start = L + skip
    if t_start >= T:
        raise ValueError(f"Need L + skip < T, got L={L}, skip={skip}, T={T}")
    n_eval = T - t_start
    tc_rate = tc_bps / 1e4
    need_to = compute_turnover or (tc_rate != 0.0) or return_gross_and_dw

    all_needed = ["EW"] + [s for s in strategies if s != "EW"]
    valid_needed = [s for s in all_needed if not (s == "IVOL" and L < 2)]
    for s in valid_needed:
        if s not in ALL_STRATEGIES:
            raise ValueError(f"Unknown strategy: {s}")

    need_sig = any(s in valid_needed for s in ("L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"))
    need_order = any(s in valid_needed for s in ("LO-MOM", "LO-REV", "LO-TOPQ"))
    need_ivol = "IVOL" in valid_needed

    raw_results: Dict[str, Dict[str, np.ndarray]] = {}
    for s in valid_needed:
        raw_results[s] = {
            "period_ret": np.empty((n_rep, n_eval), dtype=float),
            "mean_turnover": np.empty(n_rep, dtype=float),
            "mean_gross_lev": np.empty(n_rep, dtype=float),
        }
        if return_weights:
            raw_results[s]["weights"] = np.empty((n_rep, n_eval, K), dtype=float)
        if return_gross_and_dw:
            raw_results[s]["period_gross"] = np.empty((n_rep, n_eval), dtype=float)
            raw_results[s]["period_dw_l1"] = np.empty((n_rep, n_eval), dtype=float)

    chunk_size = max(1, min(n_rep, int(3_000_000 // max(1, K * n_eval))))

    for start in range(0, n_rep, chunk_size):
        end = min(n_rep, start + chunk_size)
        B = end - start
        R_blk = R_pool[start:end]  # (B, K, T)
        r_eval = R_blk[:, :, t_start:T]  # (B, K, n_eval)

        if precomputed_sig is not None and (not need_ivol or precomputed_vol is not None):
            sig = precomputed_sig[start:end] if need_sig else None
            vol = precomputed_vol[start:end] if need_ivol else None
        else:
            sig_c, vol_c = compute_rolling_signals(R_blk, L=L, skip=skip, need_vol=need_ivol)
            sig = sig_c if need_sig else None
            vol = vol_c if need_ivol else None

        centered = (
            sig - sig.mean(axis=1, keepdims=True)
            if (sig is not None and ("L-MOM" in valid_needed or "L-REV" in valid_needed))
            else None
        )
        order = np.argsort(sig, axis=1, kind="mergesort") if need_order else None
        if need_order:
            b_idx = np.arange(B)[:, None, None]
            t_idx = np.arange(n_eval)[None, None, :]

        ew_w = None
        if return_weights or need_to:
            ew_w = np.full((B, K, n_eval), 1.0 / K, dtype=float)

        for strat in valid_needed:
            # Fast zero-allocation paths when turnover/weights are not required
            if (not need_to) and (not return_weights):
                if strat == "EW":
                    raw_results[strat]["period_ret"][start:end] = r_eval.mean(axis=1)
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = 1.0
                    continue
                elif strat == "L-MOM":
                    ew_r = raw_results["EW"]["period_ret"][start:end]
                    raw_results[strat]["period_ret"][start:end] = ew_r + (lam / K) * np.einsum("bkt,bkt->bt", centered, r_eval)
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = np.abs((1.0 / K) + (lam / K) * centered).sum(axis=1).mean(axis=1)
                    continue
                elif strat == "L-REV":
                    ew_r = raw_results["EW"]["period_ret"][start:end]
                    raw_results[strat]["period_ret"][start:end] = ew_r - (lam / K) * np.einsum("bkt,bkt->bt", centered, r_eval)
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = np.abs((1.0 / K) - (lam / K) * centered).sum(axis=1).mean(axis=1)
                    continue
                elif strat in ("LO-MOM", "LO-REV", "LO-TOPQ"):
                    m = max(1, int(np.floor(0.25 * K))) if strat == "LO-TOPQ" else max(1, int(np.floor(0.50 * K)))
                    m = min(m, K - 1) if K >= 2 else 1
                    chosen = order[:, :m, :] if strat == "LO-REV" else order[:, K - m :, :]
                    raw_results[strat]["period_ret"][start:end] = np.take_along_axis(r_eval, chosen, axis=1).mean(axis=1)
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = 1.0
                    continue
                elif strat == "POS-MOM":
                    pos = sig > 0.0
                    cnt = pos.sum(axis=1)
                    ew_r = raw_results["EW"]["period_ret"][start:end]
                    raw_results[strat]["period_ret"][start:end] = np.where(
                        cnt > 0, (r_eval * pos).sum(axis=1) / np.maximum(cnt, 1), ew_r
                    )
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = 1.0
                    continue
                elif strat == "IVOL":
                    inv_vol = 1.0 / np.maximum(vol, vol_floor)
                    raw_results[strat]["period_ret"][start:end] = np.einsum("bkt,bkt->bt", inv_vol, r_eval) / inv_vol.sum(axis=1)
                    raw_results[strat]["mean_turnover"][start:end] = np.nan
                    raw_results[strat]["mean_gross_lev"][start:end] = 1.0
                    continue

            if strat == "EW":
                w = ew_w
            elif strat == "L-MOM":
                w = (1.0 / K) + (lam / K) * centered
            elif strat == "L-REV":
                w = (1.0 / K) - (lam / K) * centered
            elif strat in ("LO-MOM", "LO-REV", "LO-TOPQ"):
                m = max(1, int(np.floor(0.25 * K))) if strat == "LO-TOPQ" else max(1, int(np.floor(0.50 * K)))
                m = min(m, K - 1) if K >= 2 else 1
                chosen = order[:, :m, :] if strat == "LO-REV" else order[:, K - m :, :]
                w = np.zeros((B, K, n_eval), dtype=float)
                w[b_idx, chosen, t_idx] = 1.0 / m
            elif strat == "POS-MOM":
                pos = sig > 0.0
                cnt = pos.sum(axis=1, keepdims=True)
                w = np.where(cnt > 0, pos.astype(float) / np.maximum(cnt, 1), 1.0 / K)
            elif strat == "IVOL":
                inv_vol = 1.0 / np.maximum(vol, vol_floor)
                w = inv_vol / inv_vol.sum(axis=1, keepdims=True)
            else:
                raise ValueError(f"Unknown strategy: {strat}")

            net_rets, mean_to, mean_lev, dw_l1 = _eval_weights_vectorized(
                w, r_eval, tc_rate, compute_turnover=need_to
            )
            raw_results[strat]["period_ret"][start:end] = net_rets
            raw_results[strat]["mean_turnover"][start:end] = mean_to
            raw_results[strat]["mean_gross_lev"][start:end] = mean_lev
            if return_weights:
                raw_results[strat]["weights"][start:end] = w.transpose(0, 2, 1)
            if return_gross_and_dw:
                raw_results[strat]["period_gross"][start:end] = net_rets + tc_rate * dw_l1 if tc_rate != 0.0 else net_rets
                raw_results[strat]["period_dw_l1"][start:end] = dw_l1

    for s in valid_needed:
        raw_results[s]["mean_ret"] = raw_results[s]["period_ret"].mean(axis=1)

    ew_period = raw_results["EW"]["period_ret"]
    ew_mean = raw_results["EW"]["mean_ret"]

    out: Dict[str, Dict[str, np.ndarray]] = {}
    for strat in strategies:
        if strat not in raw_results:
            continue
        res = raw_results[strat]
        active_period = res["period_ret"] - ew_period
        entry = {
            "mean_ret": res["mean_ret"],
            "mean_ew": ew_mean,
            "G": active_period.mean(axis=1),
            "period_active": active_period,
            "mean_turnover": res["mean_turnover"],
            "mean_gross_lev": res["mean_gross_lev"],
        }
        if return_weights and "weights" in res:
            entry["weights"] = res["weights"]
        if return_gross_and_dw:
            entry["period_gross"] = res["period_gross"]
            entry["period_dw_l1"] = res["period_dw_l1"]
        out[strat] = entry
    return out


def evaluate_masked_variable_pool(
    R: np.ndarray,
    mask: np.ndarray,
    strategies: List[str],
    L: int = 1,
    skip: int = 0,
    lam: float = 1.0,
) -> Dict[str, Dict[str, np.ndarray]]:
    """
    Evaluate strategies on variable-size pools specified by boolean mask (n_rep, N),
    used for Fixed Threshold selection U_c = {i : S_i > c}.
    For replications with K_c < 2, G is set to np.nan (caller separates valid_mask vs zero-fill).
    """
    n_rep, N, T = R.shape
    K_c = mask.sum(axis=1)

    out: Dict[str, Dict[str, np.ndarray]] = {}
    for strat in strategies:
        if strat == "IVOL" and L < 2:
            continue
        out[strat] = {
            "mean_ret": np.full(n_rep, np.nan),
            "mean_ew": np.full(n_rep, np.nan),
            "G": np.full(n_rep, np.nan),
        }

    unique_ks = np.unique(K_c)
    for k in unique_ks:
        if k < 2:
            continue
        rep_ids = np.where(K_c == k)[0]
        sub_mask = mask[rep_ids]
        idx_k = np.vstack([np.flatnonzero(m) for m in sub_mask])
        R_sub = np.take_along_axis(R[rep_ids], idx_k[:, :, None], axis=1)
        res_k = evaluate_strategies_on_pool(R_sub, strategies, L=L, skip=skip, lam=lam, tc_bps=0.0)
        for strat, d in res_k.items():
            out[strat]["mean_ret"][rep_ids] = d["mean_ret"]
            out[strat]["mean_ew"][rep_ids] = d["mean_ew"]
            out[strat]["G"][rep_ids] = d["G"]
    return out
