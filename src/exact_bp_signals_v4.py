"""
V4 Exact Basis-Point Signal Engine, Strict KF49 Manifest Loader,
Exact Hypergeometric Analytical Control for LO-MOM / LO-REV (Zero Inner Noise),
and Clean Boundary-Toggle Unified-Coordinate Rolling TC Engine.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


UNIFIED_VOL_FLOOR = 1e-4


# ===========================================================================
# 1. Strict Manifest-Verified KF49 Loader (Fails Hard on Hash/Schema Mismatch!)
# ===========================================================================
def load_verified_kf49_panels(
    data_dir: Path,
    manifest_path: Path,
) -> Tuple[Dict[str, np.ndarray], Dict[str, pd.DataFrame], Dict[str, Any]]:
    """
    Load KF49 VW and EW monthly return panels with strict assertions against
    protocol-v4/data-manifest-v4.json:
      - SHA-256 of raw zip, VW CSV, and EW CSV
      - Exact balanced shape (688, 49)
      - Exact date span 1969-07 .. 2026-10
      - Exact ordered 49 industry column names
      - Exact 1 bp integer representation (10000 * decimal == integer within 1e-12)
    """
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    files_spec = manifest["files"]

    # Check raw zip + both CSV SHA-256 hashes strictly
    checks = [
        ("raw_zip", Path(data_dir) / "raw" / "49_Industry_Portfolios_CSV.zip"),
        ("vw_csv", Path(data_dir) / "processed" / "kf49_vw_monthly.csv"),
        ("ew_csv", Path(data_dir) / "processed" / "kf49_ew_monthly.csv"),
    ]
    for key, fpath in checks:
        if not fpath.is_file():
            raise FileNotFoundError(f"Required data file missing: {fpath}")
        actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
        expected_sha = files_spec[key]["sha256"]
        if actual_sha != expected_sha:
            raise ValueError(
                f"SHA-256 mismatch for {key} ({fpath}): expected {expected_sha}, got {actual_sha}"
            )

    bp_scale = int(manifest["bp_scale_multiplier"])
    exp_shape = tuple(manifest["balanced_shape"])
    exp_cols = list(manifest["columns_ordered"])
    exp_start = str(manifest["balanced_start_date"])
    exp_end = str(manifest["balanced_end_date"])

    panels_bp: Dict[str, np.ndarray] = {}
    panels_dec: Dict[str, pd.DataFrame] = {}

    for pname, csv_name in [("KF49_VW", "kf49_vw_monthly.csv"), ("KF49_EW", "kf49_ew_monthly.csv")]:
        df = pd.read_csv(Path(data_dir) / "processed" / csv_name, index_col=0).dropna(how="any")
        df.index = df.index.astype(str).str.slice(0, 7)
        if df.shape != exp_shape:
            raise ValueError(f"{pname} shape mismatch: expected {exp_shape}, got {df.shape}")
        if list(df.columns) != exp_cols:
            raise ValueError(f"{pname} column order mismatch vs manifest")
        if df.index[0] != exp_start or df.index[-1] != exp_end:
            raise ValueError(f"{pname} date range mismatch: expected {exp_start}..{exp_end}, got {df.index[0]}..{df.index[-1]}")

        arr = df.to_numpy(dtype=float)
        bp = np.rint(arr * bp_scale).astype(np.int64)
        if not np.allclose(bp / float(bp_scale), arr, rtol=0.0, atol=1e-12):
            raise ValueError(f"{pname} returns do not lie on exact 1/{bp_scale} grid!")
        # Canonicalize decimal panel directly from exact integer bp so float parsing is 100% cross-env identical!
        df_canon = pd.DataFrame(bp / float(bp_scale), index=df.index, columns=df.columns)
        panels_bp[pname] = bp
        panels_dec[pname] = df_canon

    return panels_bp, panels_dec, manifest


# ===========================================================================
# 2. Exact Integer Basis-Point Momentum Signals & Deterministic Tie Rules
# ===========================================================================
def compute_exact_bp_momentum_signals(R_bp: np.ndarray, L: int, eval_start: int) -> np.ndarray:
    """
    Compute exact integer L-month return sums in basis points:
      S_bp[t_ev, i] = sum_{s = eval_start + t_ev - L}^{eval_start + t_ev - 1} R_bp[s, i].
    100% invariant to cross-environment CSV floating-point rounding!
    """
    R_bp = np.asarray(R_bp, dtype=np.int64)
    T, N = R_bp.shape
    csum = np.vstack([np.zeros((1, N), dtype=np.int64), np.cumsum(R_bp, axis=0, dtype=np.int64)])
    return csum[eval_start:T] - csum[eval_start - L:T - L]


def rank_weights_with_tie_rule(
    sig_1d: np.ndarray,
    m: int,
    side: str = "top",
    tie_rule: str = "tie_average",
) -> np.ndarray:
    """
    Compute long-only m-of-K portfolio weights (summing to 1.0) on a single 1D signal vector:
      - side="top":    selects highest m signals
      - side="bottom": selects lowest m signals
      - tie_rule="tie_average":         strictly better assets get 1/m; assets tied at cutoff
                                        equally split the remaining slots/m (exact symmetry!)
      - tie_rule="index_lexicographic": breaks exact ties deterministically by ascending index
                                        (stable mergesort on priority key).
    """
    K = len(sig_1d)
    if not (1 <= m <= K - 1):
        raise ValueError(f"Require 1 <= m <= K-1, got K={K}, m={m}")
    # Key where SMALLER key = HIGHER priority
    key = -sig_1d if side == "top" else sig_1d
    w = np.zeros(K, dtype=float)

    if tie_rule == "index_lexicographic":
        order = np.argsort(key, kind="mergesort")
        w[order[:m]] = 1.0 / float(m)
        return w

    if tie_rule == "tie_average":
        # Partition into strictly ahead (< cutoff), tied (== cutoff), strictly behind (> cutoff)
        sorted_key = np.sort(key)
        cutoff = sorted_key[m - 1]
        strict_mask = key < cutoff
        tie_mask = key == cutoff
        n_strict = int(strict_mask.sum())
        n_tie = int(tie_mask.sum())
        rem_slots = m - n_strict
        if n_strict > 0:
            w[strict_mask] = 1.0 / float(m)
        if rem_slots > 0 and n_tie > 0:
            w[tie_mask] = float(rem_slots) / float(m * n_tie)
        return w

    raise ValueError(f"Unknown tie_rule: {tie_rule}")


def has_cutoff_tie(sig_1d: np.ndarray, m: int, side: str = "top") -> bool:
    """Return True iff there is an exact tie straddling the m-th cutoff (indices m-1 and m in sorted priority)."""
    key = -sig_1d if side == "top" else sig_1d
    sk = np.sort(key)
    return bool(sk[m - 1] == sk[m])


# ===========================================================================
# 3. Exact Hypergeometric Analytical Control for LO-MOM / LO-REV (Zero MC Noise!)
# ===========================================================================
def hypergeom_rank_weights(N: int, K: int, m: int) -> np.ndarray:
    """
    Exact expected portfolio weight w_r for the r-th prioritized asset (r = 0..N-1,
    r=0 highest priority) under uniform sampling of a K-subset U from N assets
    with zero costs and strict ranking:
      w_r = (K / (N * m)) * P(Hypergeom(N - 1, r, K - 1) <= m - 1).
    """
    r = np.arange(N, dtype=int)
    w = (float(K) / float(N * m)) * hypergeom.cdf(m - 1, N - 1, r, K - 1)
    return w


def analytical_hypergeom_long_only_mean(
    S_ev: np.ndarray,
    R_ev: np.ndarray,
    K: int,
    m: int,
    side: str = "top",
) -> Tuple[np.ndarray, float]:
    """
    Exact uniform expectation over ALL binom(N, K) equal-probability K-subsets of
    zero-cost long-only active return g_t(U) under `tie_average`:
      E_U[g_t(U)] = sum_{i=1}^N (w_{t, i} - 1/N) * R_ev[t, i],
    where w_{t, i} averages hypergeom_rank_weights(N, K, m) across exact signal tie groups.

    Works for both exact integer BP signals (KF49) and continuous float signals (synthetic panels).
    """
    T_ev, N = R_ev.shape
    w_rank = hypergeom_rank_weights(N, K, m)
    w_rank_csum = np.concatenate([[0.0], np.cumsum(w_rank)])

    keys = -S_ev if side == "top" else S_ev
    ser = np.empty(T_ev, dtype=float)
    ew_full = R_ev.mean(axis=1)

    for t in range(T_ev):
        row = keys[t]
        order = np.argsort(row, kind="mergesort")
        s_sorted = row[order]
        # Fast path when all N signals are strictly distinct (common in continuous sims!)
        if np.all(s_sorted[1:] != s_sorted[:-1]):
            ser[t] = float(np.dot(w_rank, R_ev[t, order])) - ew_full[t]
        else:
            # Exact tie-group averaging of rank weights w_rank!
            r_sorted = R_ev[t, order]
            # Find group boundaries where value changes
            change = np.concatenate([[True], s_sorted[1:] != s_sorted[:-1], [True]])
            idx_bounds = np.flatnonzero(change)
            starts = idx_bounds[:-1]
            ends = idx_bounds[1:]
            counts = ends - starts
            # Average rank weight for each tie group = (csum[end] - csum[start]) / count
            group_w = (w_rank_csum[ends] - w_rank_csum[starts]) / counts
            w_eff = np.repeat(group_w, counts)
            ser[t] = float(np.dot(w_eff, r_sorted)) - ew_full[t]

    return ser, float(ser.mean())


def analytical_lmom_mean_from_signals(S_ev_dec: np.ndarray, R_ev: np.ndarray, K: int) -> Tuple[np.ndarray, float]:
    """Exact O(N) uniform random-subset expectation of L-MOM active return over all binom(N, K) subsets."""
    N = R_ev.shape[1]
    g_full = ((S_ev_dec - S_ev_dec.mean(axis=1, keepdims=True)) * R_ev).mean(axis=1)
    factor = ((K - 1.0) / float(K)) * (float(N) / float(N - 1))
    ser = factor * g_full
    return ser, float(ser.mean())


# ===========================================================================
# 4. Unified-Coordinate Cross-Window Rolling TC V4 (Clean Boundary Toggle!)
# ===========================================================================
def compute_unified_rolling_tc_v4(
    R_bp: np.ndarray,
    pool_schedule: List[Tuple[int, int, np.ndarray]],
    L: int,
    vol_window: int,
    eval_start: int,
    strategies: List[str],
    tc_bps: float,
    tie_rule: str = "tie_average",
    boundary_tc_enabled: bool = True,
    vol_floor: float = UNIFIED_VOL_FLOOR,
    initial_month_entry_tc: bool = False,
    bp_scale: int = 10000,
) -> Dict[str, Dict[str, Any]]:
    """
    Exact BP-signal, unified-coordinate rolling portfolio & TC engine with:
      - Exact integer BP rolling signals S_bp (zero 1e-17 cross-env drift!)
      - Explicit deterministic tie_rule ('tie_average' or 'index_lexicographic')
      - Unified vol_floor = 1e-4 across all evaluators
      - Clean toggle `boundary_tc_enabled`: when False, resets turnover to 0 at window
        boundary months ONLY (keeping identical panels, pools, signals, tie rule, and
        interior drift!) for 100% pure boundary-cost attribution!
    """
    R_bp = np.asarray(R_bp, dtype=np.int64)
    T, N = R_bp.shape
    T_eval = T - eval_start
    R_dec = R_bp / float(bp_scale)
    R_eval = R_dec[eval_start:T, :]
    S_bp = compute_exact_bp_momentum_signals(R_bp, L=L, eval_start=eval_start)
    S_dec = S_bp / float(bp_scale * L)

    # Rolling volatility on canonical decimal returns with unified vol_floor
    cs1 = np.vstack([np.zeros((1, N)), np.cumsum(R_dec, axis=0)])
    cs2 = np.vstack([np.zeros((1, N)), np.cumsum(R_dec * R_dec, axis=0)])
    ws = cs1[eval_start:T] - cs1[eval_start - vol_window:T - vol_window]
    ws2 = cs2[eval_start:T] - cs2[eval_start - vol_window:T - vol_window]
    var_w = np.maximum((ws2 - (ws * ws) / float(vol_window)) / max(vol_window - 1, 1), 0.0)
    sig_vol = np.maximum(np.sqrt(var_w), vol_floor)

    pool_by_t: List[np.ndarray] = [np.array([], dtype=int)] * T_eval
    boundary_indices: List[int] = []
    for wi, (t0, t1, pool_idx) in enumerate(pool_schedule):
        p_arr = np.sort(np.asarray(pool_idx, dtype=int))
        if wi > 0 and t0 < T_eval:
            boundary_indices.append(int(t0))
        for t in range(t0, min(t1, T_eval)):
            pool_by_t[t] = p_arr
    boundary_set = set(boundary_indices)

    tc_rate = tc_bps / 10000.0

    def _sim_leg(W_full: np.ndarray) -> Dict[str, Any]:
        r_gross = (W_full * R_eval).sum(axis=1)
        dw_l1 = np.zeros(T_eval, dtype=float)
        exit_l1 = np.zeros(T_eval, dtype=float)
        entry_l1 = np.zeros(T_eval, dtype=float)
        retain_l1 = np.zeros(T_eval, dtype=float)

        if initial_month_entry_tc and T_eval > 0:
            dw_l1[0] = float(np.abs(W_full[0]).sum())
            entry_l1[0] = dw_l1[0]

        for t in range(1, T_eval):
            if (not boundary_tc_enabled) and (t in boundary_set):
                # Cleanly switch off cross-window boundary turnover ONLY
                continue
            denom = max(1.0 + float(r_gross[t - 1]), 1e-6)
            w_drift = W_full[t - 1] * (1.0 + R_eval[t - 1]) / denom
            diff = np.abs(W_full[t] - w_drift)
            dw_l1[t] = float(diff.sum())

            prev_set = set(int(x) for x in pool_by_t[t - 1])
            curr_set = set(int(x) for x in pool_by_t[t])
            exits = list(prev_set - curr_set)
            entries = list(curr_set - prev_set)
            retains = list(prev_set & curr_set)
            if exits:
                exit_l1[t] = float(diff[exits].sum())
            if entries:
                entry_l1[t] = float(diff[entries].sum())
            if retains:
                retain_l1[t] = float(diff[retains].sum())

        r_net = r_gross - tc_rate * dw_l1
        to_m = 0.5 * dw_l1
        # Consistent monthly turnover denominator across T_eval-1 rebalanced months (matches V3)
        mean_to = float(to_m.mean()) if initial_month_entry_tc else (float(to_m[1:].mean()) if T_eval > 1 else 0.0)
        return {
            "r_gross": r_gross,
            "r_net": r_net,
            "dw_l1": dw_l1,
            "to_monthly": to_m,
            "mean_to": mean_to,
            "boundary_to_list": [float(to_m[b]) for b in boundary_indices],
            "boundary_exit_l1": [float(exit_l1[b]) for b in boundary_indices],
            "boundary_entry_l1": [float(entry_l1[b]) for b in boundary_indices],
            "boundary_retain_l1": [float(retain_l1[b]) for b in boundary_indices],
            "total_boundary_tc_drag": float(tc_rate * sum(dw_l1[b] for b in boundary_indices)),
        }

    W_ew = np.zeros((T_eval, N), dtype=float)
    for t in range(T_eval):
        pool = pool_by_t[t]
        W_ew[t, pool] = 1.0 / float(len(pool))
    ew_leg = _sim_leg(W_ew)

    out: Dict[str, Dict[str, Any]] = {}
    for s in strategies:
        W_s = np.zeros((T_eval, N), dtype=float)
        cutoff_tie_months = 0
        for t in range(T_eval):
            pool = pool_by_t[t]
            K = len(pool)
            if s == "L-MOM":
                sp = S_dec[t, pool]
                W_s[t, pool] = (1.0 / K) + (sp - sp.mean()) / float(K)
            elif s == "L-REV":
                sp = S_dec[t, pool]
                W_s[t, pool] = (1.0 / K) - (sp - sp.mean()) / float(K)
            elif s in ("LO-MOM", "LO-REV"):
                m_half = max(1, K // 2)
                side = "top" if s == "LO-MOM" else "bottom"
                sp_bp = S_bp[t, pool]
                if has_cutoff_tie(sp_bp, m=m_half, side=side):
                    cutoff_tie_months += 1
                W_s[t, pool] = rank_weights_with_tie_rule(sp_bp, m=m_half, side=side, tie_rule=tie_rule)
            elif s == "IVOL":
                inv_v = 1.0 / sig_vol[t, pool]
                W_s[t, pool] = inv_v / inv_v.sum()
            else:
                raise ValueError(f"Unknown strategy: {s}")

        s_leg = _sim_leg(W_s)
        out[s] = {
            "act_gross": s_leg["r_gross"] - ew_leg["r_gross"],
            "act_net": s_leg["r_net"] - ew_leg["r_net"],
            "r_strat_gross": s_leg["r_gross"],
            "r_strat_net": s_leg["r_net"],
            "r_ew_gross": ew_leg["r_gross"],
            "r_ew_net": ew_leg["r_net"],
            "to_strat_monthly": s_leg["mean_to"],
            "to_ew_monthly": ew_leg["mean_to"],
            "strat_boundary_tc_drag_ann_pct": (s_leg["total_boundary_tc_drag"] / T_eval) * 1200.0,
            "ew_boundary_tc_drag_ann_pct": (ew_leg["total_boundary_tc_drag"] / T_eval) * 1200.0,
            "net_boundary_tc_impact_ann_pct": ((ew_leg["total_boundary_tc_drag"] - s_leg["total_boundary_tc_drag"]) / T_eval) * 1200.0,
            "strat_boundary_exit_l1_mean": float(np.mean(s_leg["boundary_exit_l1"])) if boundary_indices else 0.0,
            "strat_boundary_entry_l1_mean": float(np.mean(s_leg["boundary_entry_l1"])) if boundary_indices else 0.0,
            "strat_boundary_retain_l1_mean": float(np.mean(s_leg["boundary_retain_l1"])) if boundary_indices else 0.0,
            "n_boundaries": len(boundary_indices),
            "cutoff_tie_months": cutoff_tie_months,
        }
    return out
