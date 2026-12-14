"""
V4 Empirical KF49 & Coverage Calibration Runner (Part C & Part D).

Strictly implements protocol-v4/protocol-v4.0.json with ZERO parameter deviations:
  - Strict manifest-verified KF49 loader (SHA-256, shape, dates, column order, 1bp grid)
  - Exact 64-bit integer basis-point signals (100% invariant to cross-env float parsing)
  - Explicit deterministic tie rules: `tie_average` (primary) and `index_lexicographic` (sensitivity)
  - Unified vol_floor = 1e-4 across all evaluators
  - D1: Exact analytical controls for L-MOM (O(N)), LO-MOM & LO-REV (hypergeometric, zero inner noise),
        shared inner M_sub=100 for IVOL, plus D1b multi-seed IVOL quantile-width convergence sweep
  - D2: Order-independent SeedSequence([20261421, scenario_id, role_id]) coverage calibration across
        all 6 pre-registered scenarios (M0, M1, M1c, M2, M3, plus exploratory M4 Factor+AR(1)),
        with truth-uncertainty sensitivity bounds
  - D3: Exact BP unified-coordinate rolling TC across 192 configs / 576 rows under both tie rules,
        clean boundary-toggle attribution (`boundary_tc_enabled=True vs False` on frozen inputs),
        and equal-frequency 60-month rolling random-pool control sensitivity
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from src.exact_bp_signals_v4 import (
    UNIFIED_VOL_FLOOR,
    analytical_hypergeom_long_only_mean,
    analytical_lmom_mean_from_signals,
    compute_exact_bp_momentum_signals,
    compute_unified_rolling_tc_v4,
    has_cutoff_tie,
    hypergeom_rank_weights,
    load_verified_kf49_panels,
    rank_weights_with_tie_rule,
)
from src.metrics import newey_west_se
from src.run_empirical_kf49_v2 import _circular_block_indices, _panel_scores


def _clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def _load_protocol(protocol_path: Path) -> Dict[str, Any]:
    return json.loads(Path(protocol_path).read_text(encoding="utf-8"))


def _precompute_exact_bp_and_vol(
    R_bp: np.ndarray,
    L: int,
    vol_window: int,
    eval_start: int,
    vol_floor: float = UNIFIED_VOL_FLOOR,
    bp_scale: int = 10000,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (R_ev, S_bp, S_dec, IV_ev) on exact integer bp signals and unified vol_floor."""
    R_bp = np.asarray(R_bp, dtype=np.int64)
    T, N = R_bp.shape
    R_dec = R_bp / float(bp_scale)
    S_bp = compute_exact_bp_momentum_signals(R_bp, L=L, eval_start=eval_start)
    S_dec = S_bp / float(bp_scale * L)

    cs = np.vstack([np.zeros((1, N)), np.cumsum(R_dec, axis=0)])
    cs2 = np.vstack([np.zeros((1, N)), np.cumsum(R_dec * R_dec, axis=0)])
    ws = cs[eval_start:T] - cs[eval_start - vol_window:T - vol_window]
    ws2 = cs2[eval_start:T] - cs2[eval_start - vol_window:T - vol_window]
    var_w = np.maximum((ws2 - (ws * ws) / float(vol_window)) / max(vol_window - 1, 1), 0.0)
    IV_ev = 1.0 / np.maximum(np.sqrt(var_w), vol_floor)
    return R_dec[eval_start:T, :], S_bp, S_dec, IV_ev


def _vectorized_lo_weights(
    S_sub: np.ndarray,
    m: int,
    side: str,
    tie_rule: str,
) -> np.ndarray:
    """
    Vectorized exact long-only m-of-K weights on signal array S_sub of shape (..., K).
    Matches rank_weights_with_tie_rule to machine precision (<1e-15).
    """
    key = -S_sub if side == "top" else S_sub
    K = key.shape[-1]
    if tie_rule == "tie_average":
        sk = np.sort(key, axis=-1)
        cutoff = sk[..., m - 1:m]
        strict_mask = key < cutoff
        tie_mask = key == cutoff
        n_strict = strict_mask.sum(axis=-1, keepdims=True)
        n_tie = tie_mask.sum(axis=-1, keepdims=True)
        w = np.where(
            strict_mask,
            1.0 / float(m),
            np.where(tie_mask, (float(m) - n_strict) / (float(m) * n_tie), 0.0),
        )
        return w
    if tie_rule == "index_lexicographic":
        order = np.argsort(key, axis=-1, kind="mergesort")
        w = np.zeros_like(key, dtype=float)
        top_idx = order[..., :m]
        np.put_along_axis(w, top_idx, 1.0 / float(m), axis=-1)
        return w
    raise ValueError(f"Unknown tie_rule: {tie_rule}")


def _eval_zero_tc_subsets_exact(
    R_ev: np.ndarray,
    S_bp: np.ndarray,
    S_dec: np.ndarray,
    IV_ev: np.ndarray,
    subsets: np.ndarray,
    strategies: List[str],
    tie_rule: str = "tie_average",
    return_series: bool = False,
) -> Dict[str, np.ndarray]:
    """
    Evaluate zero-TC active returns for M subsets of size K (subsets shape (M, K)).
    If return_series=False, returns mean active return per subset of shape (M,).
    If return_series=True, returns monthly active return series of shape (M, T_ev).
    """
    M, K = subsets.shape
    m_half = max(1, K // 2)
    T_ev = R_ev.shape[0]
    chunk = 250

    out: Dict[str, np.ndarray] = {}
    for s in strategies:
        out[s] = np.empty((M, T_ev) if return_series else M, dtype=float)

    for st in range(0, M, chunk):
        ed = min(st + chunk, M)
        sub_c = subsets[st:ed]
        R_sub = R_ev[:, sub_c]  # (T_ev, c, K)
        ew = R_sub.mean(axis=2)  # (T_ev, c)

        if "L-MOM" in strategies:
            Sd_sub = S_dec[:, sub_c]
            g_lm = ((Sd_sub - Sd_sub.mean(axis=2, keepdims=True)) * R_sub).mean(axis=2)  # (T_ev, c)
            out["L-MOM"][st:ed] = g_lm.T if return_series else g_lm.mean(axis=0)

        if "LO-MOM" in strategies or "LO-REV" in strategies:
            Sbp_sub = S_bp[:, sub_c]
            if "LO-MOM" in strategies:
                w_top = _vectorized_lo_weights(Sbp_sub, m=m_half, side="top", tie_rule=tie_rule)
                g_top = (w_top * R_sub).sum(axis=2) - ew
                out["LO-MOM"][st:ed] = g_top.T if return_series else g_top.mean(axis=0)
            if "LO-REV" in strategies:
                w_bot = _vectorized_lo_weights(Sbp_sub, m=m_half, side="bottom", tie_rule=tie_rule)
                g_bot = (w_bot * R_sub).sum(axis=2) - ew
                out["LO-REV"][st:ed] = g_bot.T if return_series else g_bot.mean(axis=0)

        if "IVOL" in strategies:
            IV_sub = IV_ev[:, sub_c]
            w_iv = IV_sub / IV_sub.sum(axis=2, keepdims=True)
            g_iv = (w_iv * R_sub).sum(axis=2) - ew
            out["IVOL"][st:ed] = g_iv.T if return_series else g_iv.mean(axis=0)

    return out


def _analytical_hypergeom_from_pre_sorted(
    S_bp: np.ndarray,
    R_ev: np.ndarray,
    K_list: List[int],
) -> Dict[Tuple[int, str], float]:
    """
    Fast exact hypergeometric uniform-subset mean for ALL K in K_list and both sides
    ("top" for LO-MOM, "bottom" for LO-REV), sorting each month of S_bp ONCE!
    Exact match to analytical_hypergeom_long_only_mean (<1e-15).
    """
    T_ev, N = R_ev.shape
    ew_mean = float(R_ev.mean())

    w_csums: Dict[int, np.ndarray] = {}
    for K in K_list:
        m_half = max(1, K // 2)
        w = hypergeom_rank_weights(N, K, m_half)
        w_csums[K] = np.concatenate([[0.0], np.cumsum(w)])

    acc_top = {K: 0.0 for K in K_list}
    acc_bot = {K: 0.0 for K in K_list}

    for t in range(T_ev):
        row = S_bp[t]
        r_t = R_ev[t]
        # Ascending sort (smallest signal first -> bottom priority order; reverse -> top priority order)
        ord_asc = np.argsort(row, kind="mergesort")
        s_asc = row[ord_asc]
        r_asc = r_t[ord_asc]
        r_desc = r_asc[::-1]

        has_ties = not bool(np.all(s_asc[1:] != s_asc[:-1]))
        if not has_ties:
            for K in K_list:
                w = np.diff(w_csums[K])
                acc_bot[K] += float(np.dot(w, r_asc))
                acc_top[K] += float(np.dot(w, r_desc))
        else:
            # Group boundaries in ascending order
            change_asc = np.concatenate([[True], s_asc[1:] != s_asc[:-1], [True]])
            idx_asc = np.flatnonzero(change_asc)
            st_a, ed_a = idx_asc[:-1], idx_asc[1:]
            cnt_a = ed_a - st_a
            # Group sums of returns in ascending order!
            r_group_sum_a = np.add.reduceat(r_asc, st_a)
            # In descending order, groups reverse cleanly:
            st_d = N - ed_a[::-1]
            ed_d = N - st_a[::-1]
            cnt_d = cnt_a[::-1]
            r_group_sum_d = r_group_sum_a[::-1]

            for K in K_list:
                wc = w_csums[K]
                gw_a = (wc[ed_a] - wc[st_a]) / cnt_a
                gw_d = (wc[ed_d] - wc[st_d]) / cnt_d
                acc_bot[K] += float(np.dot(gw_a, r_group_sum_a))
                acc_top[K] += float(np.dot(gw_d, r_group_sum_d))

    res: Dict[Tuple[int, str], float] = {}
    for K in K_list:
        res[(K, "top")] = acc_top[K] / float(T_ev) - ew_mean
        res[(K, "bottom")] = acc_bot[K] / float(T_ev) - ew_mean
    return res


def _ep_pool_from_scores(scores: np.ndarray, K: int) -> np.ndarray:
    """Deterministic top-K asset indices (sorted ascending)."""
    N = len(scores)
    # Stable descending sort on scores (tie-breaks deterministically by asset index)
    order = np.argsort(-scores, kind="mergesort")
    return np.sort(order[:K])


# ===========================================================================
# D1: Exact Analytical Control Paired CRN Bootstrap + D1b IVOL Multi-Seed Sweep
# ===========================================================================
def run_d1_exact_paired_bootstrap_v4(
    panels_bp: Dict[str, np.ndarray],
    panels_dec: Dict[str, pd.DataFrame],
    out_dir: Path,
    proto: Dict[str, Any],
    smoke: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    t0 = time.time()
    cfg = proto["part_d_bootstrap_and_calibration"]["d1_paired_bootstrap"]
    uc = proto["unified_conventions"]

    seed_base = int(cfg["seed_base"])
    L = int(uc["d1_d2_lookback_L"])
    vol_window = int(uc["d1_d2_vol_window"])
    vol_floor = float(uc["unified_vol_floor"])
    sel_modes = list(cfg["selection_modes"])
    strats = list(cfg["strategies"])

    if smoke:
        K_list = [15, 25]
        B_boot_main = 60
        B_boot_bl_sens = 40
        M_pool_pt = 400
        M_sub_ivol = 25
        bl_specs = [(12, B_boot_main, K_list)]
        M_sweep_list = [10, 40]
        n_sweep_seeds = 2
        B_sweep = 40
    else:
        K_list = list(cfg["K_list"])
        B_boot_main = int(cfg["B_boot_main"])
        B_boot_bl_sens = int(cfg["B_boot_bl_sens"])
        M_pool_pt = 2000
        M_sub_ivol = 100
        bl_specs = [
            (12, B_boot_main, K_list),
            (6, B_boot_bl_sens, [15]),
            (24, B_boot_bl_sens, [15]),
        ]
        M_sweep_list = list(cfg["ivol_convergence_M_list"])
        n_sweep_seeds = int(cfg["ivol_convergence_n_seeds"])
        B_sweep = 250

    rows: List[Dict[str, Any]] = []
    panel_order = ["KF49_VW", "KF49_EW"]

    for p_idx, panel_name in enumerate(panel_order):
        R_bp = panels_bp[panel_name]
        R_dec = panels_dec[panel_name].to_numpy(dtype=float)
        T, N = R_bp.shape
        R_ev, S_bp, S_dec, IV_ev = _precompute_exact_bp_and_vol(
            R_bp, L=L, vol_window=vol_window, eval_start=L, vol_floor=vol_floor
        )

        # Original EP pools
        ep_orig_map: Dict[Tuple[str, int], np.ndarray] = {}
        for sm in sel_modes:
            sc_orig = _panel_scores(R_dec, sm)
            for K in K_list:
                ep_orig_map[(sm, K)] = _ep_pool_from_scores(sc_orig, K)[None, :]

        # Deterministic per-panel RNG for point-estimate cross-pool distribution & IVOL control
        rng_pt = np.random.default_rng(np.random.SeedSequence([seed_base, p_idx, 1]))
        ctrl_pools_pt: Dict[int, np.ndarray] = {}
        for K in K_list:
            u = rng_pt.random((M_pool_pt, N))
            ctrl_pools_pt[K] = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)

        # Precompute point estimates under BOTH primary (tie_average) and sensitivity (index_lexicographic)
        pt_cache: Dict[Tuple[str, int], Dict[str, Any]] = {}
        for K in K_list:
            m_half = max(1, K // 2)
            ex_lm_ser, ex_lm_m = analytical_lmom_mean_from_signals(S_dec, R_ev, K=K)
            ex_top_ser, ex_top_m = analytical_hypergeom_long_only_mean(S_bp, R_ev, K=K, m=m_half, side="top")
            ex_bot_ser, ex_bot_m = analytical_hypergeom_long_only_mean(S_bp, R_ev, K=K, m=m_half, side="bottom")
            ctrl_mc_avg = _eval_zero_tc_subsets_exact(
                R_ev, S_bp, S_dec, IV_ev, ctrl_pools_pt[K], strats, tie_rule="tie_average", return_series=True
            )
            ctrl_mc_lex = _eval_zero_tc_subsets_exact(
                R_ev, S_bp, S_dec, IV_ev, ctrl_pools_pt[K], ["LO-MOM", "LO-REV"], tie_rule="index_lexicographic", return_series=False
            )
            for sm in sel_modes:
                ep_sub = ep_orig_map[(sm, K)]
                ep_avg = _eval_zero_tc_subsets_exact(
                    R_ev, S_bp, S_dec, IV_ev, ep_sub, strats, tie_rule="tie_average", return_series=True
                )
                ep_lex = _eval_zero_tc_subsets_exact(
                    R_ev, S_bp, S_dec, IV_ev, ep_sub, ["LO-MOM", "LO-REV"], tie_rule="index_lexicographic", return_series=False
                )
                # Count cutoff tie months on EP pool
                S_ep = S_bp[:, ep_sub[0]]
                n_tie_top = sum(has_cutoff_tie(S_ep[t], m=m_half, side="top") for t in range(len(S_ep)))
                n_tie_bot = sum(has_cutoff_tie(S_ep[t], m=m_half, side="bottom") for t in range(len(S_ep)))
                pt_cache[(sm, K)] = {
                    "ep_avg": ep_avg,
                    "ep_lex": ep_lex,
                    "ctrl_mc_avg": ctrl_mc_avg,
                    "ctrl_mc_lex": ctrl_mc_lex,
                    "exact": {
                        "L-MOM": (ex_lm_ser, ex_lm_m),
                        "LO-MOM": (ex_top_ser, ex_top_m),
                        "LO-REV": (ex_bot_ser, ex_bot_m),
                    },
                    "n_tie_top": n_tie_top,
                    "n_tie_bot": n_tie_bot,
                }

        # Paired CRN bootstrap per block length with isolated SeedSequence
        for bl_idx, (bl, n_b, k_sub_list) in enumerate(bl_specs):
            rng_b = np.random.default_rng(np.random.SeedSequence([seed_base, p_idx, 10 + bl_idx, bl]))
            b_list = [_circular_block_indices(rng_b, T, bl) for _ in range(n_b)]
            inner_ivol_by_K: Dict[int, np.ndarray] = {}
            for K in k_sub_list:
                u_in = rng_b.random((n_b, M_sub_ivol, N))
                inner_ivol_by_K[K] = np.sort(np.argpartition(u_in, K, axis=2)[:, :, :K], axis=2)

            d_fix = {(sm, K, s): np.empty(n_b, dtype=float) for sm in sel_modes for K in k_sub_list for s in strats}
            d_res = {(sm, K, s): np.empty(n_b, dtype=float) for sm in sel_modes for K in k_sub_list for s in strats}

            for bi, bidx in enumerate(b_list):
                R_bp_s = R_bp[bidx, :]
                R_dec_s = R_dec[bidx, :]
                R_ev_s, S_bp_s, S_dec_s, IV_ev_s = _precompute_exact_bp_and_vol(
                    R_bp_s, L=L, vol_window=vol_window, eval_start=L, vol_floor=vol_floor
                )
                sc_by_sm = {sm: _panel_scores(R_dec_s, sm) for sm in sel_modes}

                # 1. Exact analytical controls for L-MOM, LO-MOM, LO-REV (ZERO MC noise!)
                g_full_lm = float(((S_dec_s - S_dec_s.mean(axis=1, keepdims=True)) * R_ev_s).mean())
                hg_exact = _analytical_hypergeom_from_pre_sorted(S_bp_s, R_ev_s, k_sub_list)

                for K in k_sub_list:
                    g_ctrl_exact = {
                        "L-MOM": ((K - 1.0) / float(K)) * (float(N) / float(N - 1)) * g_full_lm,
                        "LO-MOM": hg_exact[(K, "top")],
                        "LO-REV": hg_exact[(K, "bottom")],
                    }
                    ep_o_c = ep_orig_map[("compound", K)]
                    ep_s_c = _ep_pool_from_scores(sc_by_sm["compound"], K)[None, :]
                    ep_o_s = ep_orig_map[("sum", K)]
                    ep_s_s = _ep_pool_from_scores(sc_by_sm["sum"], K)[None, :]
                    ep_4 = np.vstack([ep_o_c, ep_s_c, ep_o_s, ep_s_s])

                    # Evaluate the 4 EP pools for all 4 strategies
                    ev_ep = _eval_zero_tc_subsets_exact(
                        R_ev_s, S_bp_s, S_dec_s, IV_ev_s, ep_4, strats, tie_rule="tie_average", return_series=False
                    )
                    # Only IVOL needs inner MC subsets!
                    ev_iv_ctrl = _eval_zero_tc_subsets_exact(
                        R_ev_s, S_bp_s, S_dec_s, IV_ev_s, inner_ivol_by_K[K][bi], ["IVOL"], tie_rule="tie_average", return_series=False
                    )["IVOL"]
                    g_ctrl_exact["IVOL"] = float(ev_iv_ctrl.mean())

                    for s in strats:
                        v = ev_ep[s]
                        gc = g_ctrl_exact[s]
                        d_fix[("compound", K, s)][bi] = (float(v[0]) - gc) * 1200.0
                        d_res[("compound", K, s)][bi] = (float(v[1]) - gc) * 1200.0
                        d_fix[("sum", K, s)][bi] = (float(v[2]) - gc) * 1200.0
                        d_res[("sum", K, s)][bi] = (float(v[3]) - gc) * 1200.0

            for sm in sel_modes:
                for K in k_sub_list:
                    pc = pt_cache[(sm, K)]
                    for s in strats:
                        act_ep = pc["ep_avg"][s][0]
                        g_ep_m = float(act_ep.mean())
                        act_ctrl_mc = pc["ctrl_mc_avg"][s]
                        g_ctrl_draws = act_ctrl_mc.mean(axis=1)
                        pool_disp_sd = float(g_ctrl_draws.std(ddof=1) * 1200.0)
                        pool_pct_rank = float(np.mean(g_ctrl_draws <= g_ep_m))

                        if s in ("L-MOM", "LO-MOM", "LO-REV"):
                            ex_ser, ex_m = pc["exact"][s]
                            g_ctrl_m = ex_m
                            d_ser = act_ep - ex_ser
                            ctrl_method = cfg["control_methods"][s]
                        else:
                            g_ctrl_m = float(g_ctrl_draws.mean())
                            d_ser = act_ep - act_ctrl_mc.mean(axis=0)
                            ctrl_method = f"mc_M{M_pool_pt}_inner_M{M_sub_ivol}"

                        d_ann = (g_ep_m - g_ctrl_m) * 1200.0
                        _, nw_se_m, _ = newey_west_se(d_ser, max_lag=6)

                        # Tie-rule sensitivity (index_lexicographic vs tie_average)
                        if s in ("LO-MOM", "LO-REV"):
                            d_lex_ann = (float(pc["ep_lex"][s][0]) - float(pc["ctrl_mc_lex"][s].mean())) * 1200.0
                            n_cutoff_ties = pc["n_tie_top"] if s == "LO-MOM" else pc["n_tie_bot"]
                        else:
                            d_lex_ann = d_ann
                            n_cutoff_ties = 0

                        dfx = d_fix[(sm, K, s)]
                        drs = d_res[(sm, K, s)]
                        fix_sd, res_sd = float(dfx.std(ddof=1)), float(drs.std(ddof=1))
                        fix_lo, fix_hi = float(np.quantile(dfx, 0.025)), float(np.quantile(dfx, 0.975))
                        res_lo, res_hi = float(np.quantile(drs, 0.025)), float(np.quantile(drs, 0.975))
                        rows.append({
                            "panel": panel_name,
                            "selection_mode": sm,
                            "L": L,
                            "vol_window": vol_window,
                            "vol_floor": vol_floor,
                            "tie_rule": "tie_average",
                            "K": K,
                            "strategy": s,
                            "block_len": bl,
                            "B_boot": n_b,
                            "control_method": ctrl_method,
                            "n_ep_cutoff_tie_months": n_cutoff_ties,
                            "G_ep_ann_pct": g_ep_m * 1200.0,
                            "G_ctrl_ann_pct": g_ctrl_m * 1200.0,
                            "D_ann_pct": d_ann,
                            "D_ann_pct_lex_sens": d_lex_ann,
                            "D_diff_tie_avg_minus_lex": d_ann - d_lex_ann,
                            "cross_pool_disp_sd_ann_pct": pool_disp_sd,
                            "cross_pool_ep_pct_rank": pool_pct_rank,
                            "nw_se_ann_pct": nw_se_m * 1200.0,
                            "paired_fixed_boot_mean": float(dfx.mean()),
                            "paired_fixed_boot_sd": fix_sd,
                            "paired_fixed_pct95_lo": fix_lo,
                            "paired_fixed_pct95_hi": fix_hi,
                            "paired_resel_boot_mean": float(drs.mean()),
                            "paired_resel_boot_sd": res_sd,
                            "paired_resel_pct95_lo": res_lo,
                            "paired_resel_pct95_hi": res_hi,
                            "true_resel_vs_fixed_sd_ratio": res_sd / max(fix_sd, 1e-12),
                            "true_resel_vs_fixed_width_ratio": (res_hi - res_lo) / max(fix_hi - fix_lo, 1e-12),
                            "paired_diff_sd_ann_pct": float((drs - dfx).std(ddof=1)),
                        })

        print(f"     [D1-V4] {panel_name} done ({time.time() - t0:.1f}s)", flush=True)

    df_d1 = pd.DataFrame(rows)
    df_d1.to_csv(out_dir / "d1_kf49_exact_paired_boot_v4.csv", index=False)

    df_d1b = run_d1b_ivol_multiseed_convergence_v4(panels_bp, panels_dec, out_dir, proto, smoke=smoke)

    b12 = df_d1[df_d1["block_len"] == 12]
    print(
        f"[D1-V4] Exact analytical paired CRN bootstrap ({len(df_d1)} rows) & D1b IVOL 5-seed conv ({len(df_d1b)} rows) "
        f"in {time.time() - t0:.1f}s | median resel/fixed width ratio={b12['true_resel_vs_fixed_width_ratio'].median():.3f}x",
        flush=True,
    )
    return df_d1, df_d1b


def run_d1b_ivol_multiseed_convergence_v4(
    panels_bp: Dict[str, np.ndarray],
    panels_dec: Dict[str, pd.DataFrame],
    out_dir: Path,
    proto: Dict[str, Any],
    smoke: bool = False,
) -> pd.DataFrame:
    """Dedicated 5-seed IVOL empirical quantile-width convergence sweep (SeedSequence([seed_base, 99, seed_idx]))."""
    t0 = time.time()
    cfg = proto["part_d_bootstrap_and_calibration"]["d1_paired_bootstrap"]
    uc = proto["unified_conventions"]
    seed_base = int(cfg["seed_base"])
    L = int(uc["d1_d2_lookback_L"])
    vol_window = int(uc["d1_d2_vol_window"])
    vol_floor = float(uc["unified_vol_floor"])

    if smoke:
        M_sweep_list = [10, 40]
        n_sweep_seeds = 2
        B_sweep = 40
    else:
        M_sweep_list = list(cfg["ivol_convergence_M_list"])
        n_sweep_seeds = int(cfg["ivol_convergence_n_seeds"])
        B_sweep = 250

    R_bp_vw = panels_bp["KF49_VW"]
    R_dec_vw = panels_dec["KF49_VW"].to_numpy(dtype=float)
    T_v, N_v = R_bp_vw.shape
    K_sw = 15
    ep_o_comp = _ep_pool_from_scores(_panel_scores(R_dec_vw, "compound"), K_sw)[None, :]
    ep_o_sum = _ep_pool_from_scores(_panel_scores(R_dec_vw, "sum"), K_sw)[None, :]
    max_M = max(M_sweep_list)

    per_seed_records: List[Dict[str, Any]] = []
    for seed_idx in range(n_sweep_seeds):
        rng_s = np.random.default_rng(np.random.SeedSequence([seed_base, 99, seed_idx]))
        b_list_sw = [_circular_block_indices(rng_s, T_v, 12) for _ in range(B_sweep)]
        u_sw = rng_s.random((B_sweep, max_M, N_v))
        ctrl_sw = np.sort(np.argpartition(u_sw, K_sw, axis=2)[:, :, :K_sw], axis=2)

        iv_store = {
            (sm, tag, mv): np.empty(B_sweep, dtype=float)
            for sm in ["compound", "sum"]
            for tag in ["fixed", "reselected"]
            for mv in M_sweep_list
        }
        for bi, bidx in enumerate(b_list_sw):
            R_bp_s = R_bp_vw[bidx, :]
            R_dec_s = R_dec_vw[bidx, :]
            R_ev_s, S_bp_s, S_dec_s, IV_ev_s = _precompute_exact_bp_and_vol(
                R_bp_s, L=L, vol_window=vol_window, eval_start=L, vol_floor=vol_floor
            )
            ep_s_comp = _ep_pool_from_scores(_panel_scores(R_dec_s, "compound"), K_sw)[None, :]
            ep_s_sum = _ep_pool_from_scores(_panel_scores(R_dec_s, "sum"), K_sw)[None, :]
            all_sub = np.vstack([ep_o_comp, ep_s_comp, ep_o_sum, ep_s_sum, ctrl_sw[bi]])
            v = _eval_zero_tc_subsets_exact(
                R_ev_s, S_bp_s, S_dec_s, IV_ev_s, all_sub, ["IVOL"], tie_rule="tie_average", return_series=False
            )["IVOL"]
            gc_arr = v[4:]
            for mv in M_sweep_list:
                gc_m = float(gc_arr[:mv].mean())
                iv_store[("compound", "fixed", mv)][bi] = (float(v[0]) - gc_m) * 1200.0
                iv_store[("compound", "reselected", mv)][bi] = (float(v[1]) - gc_m) * 1200.0
                iv_store[("sum", "fixed", mv)][bi] = (float(v[2]) - gc_m) * 1200.0
                iv_store[("sum", "reselected", mv)][bi] = (float(v[3]) - gc_m) * 1200.0

        for sm in ["compound", "sum"]:
            for mv in M_sweep_list:
                af = iv_store[(sm, "fixed", mv)]
                ar = iv_store[(sm, "reselected", mv)]
                wf = float(np.quantile(af, 0.975) - np.quantile(af, 0.025))
                wr = float(np.quantile(ar, 0.975) - np.quantile(ar, 0.025))
                per_seed_records.append({
                    "selection_mode": sm,
                    "M_sub": mv,
                    "seed_idx": seed_idx,
                    "fixed_sd": float(af.std(ddof=1)),
                    "resel_sd": float(ar.std(ddof=1)),
                    "fixed_width95": wf,
                    "resel_width95": wr,
                    "width_ratio": wr / max(wf, 1e-12),
                })

    df_ps = pd.DataFrame(per_seed_records)
    sw_rows: List[Dict[str, Any]] = []
    for sm in ["compound", "sum"]:
        ref_sub = df_ps[(df_ps["selection_mode"] == sm) & (df_ps["M_sub"] == max_M)].set_index("seed_idx")
        for mv in M_sweep_list:
            cur = df_ps[(df_ps["selection_mode"] == sm) & (df_ps["M_sub"] == mv)].set_index("seed_idx")
            dw_res = (cur["resel_width95"] - ref_sub["resel_width95"]).abs()
            dw_rat = (cur["width_ratio"] - ref_sub["width_ratio"]).abs()
            sw_rows.append({
                "panel": "KF49_VW",
                "selection_mode": sm,
                "K": K_sw,
                "L": L,
                "vol_window": vol_window,
                "strategy": "IVOL",
                "M_sub": mv,
                "B_boot": B_sweep,
                "n_seeds": n_sweep_seeds,
                "mean_fixed_sd": float(cur["fixed_sd"].mean()),
                "sd_seeds_fixed_sd": float(cur["fixed_sd"].std(ddof=1)),
                "mean_resel_sd": float(cur["resel_sd"].mean()),
                "sd_seeds_resel_sd": float(cur["resel_sd"].std(ddof=1)),
                "mean_fixed_width95": float(cur["fixed_width95"].mean()),
                "sd_seeds_fixed_width95": float(cur["fixed_width95"].std(ddof=1)),
                "mean_resel_width95": float(cur["resel_width95"].mean()),
                "sd_seeds_resel_width95": float(cur["resel_width95"].std(ddof=1)),
                "mean_width_ratio": float(cur["width_ratio"].mean()),
                "sd_seeds_width_ratio": float(cur["width_ratio"].std(ddof=1)),
                "mean_abs_resel_width_diff_vs_maxM": float(dw_res.mean()),
                "max_abs_width_ratio_diff_vs_maxM": float(dw_rat.max()),
            })

    df_d1b = pd.DataFrame(sw_rows)
    df_d1b.to_csv(out_dir / "d1b_ivol_multiseed_quantile_conv_v4.csv", index=False)
    print(f"[D1b-V4] IVOL 5-seed quantile-width conv ({len(df_d1b)} rows) done in {time.time() - t0:.1f}s", flush=True)
    return df_d1b


# ===========================================================================
# D2: Order-Independent SeedSequence Coverage Calibration (6 Scenarios!)
# ===========================================================================
def _sim_d2_panels(
    rng: np.random.Generator,
    cb: int,
    N: int,
    T: int,
    scenario_name: str,
) -> np.ndarray:
    """
    Simulate (cb, N, T) continuous float64 return panels for each of the 6 pre-registered D2 scenarios.
    """
    if scenario_name == "M0_Homo_Sum":
        return rng.normal(0.0, 0.055, size=(cb, N, T))

    if scenario_name == "M1_Homo_Sum":
        mu = rng.normal(0.0, 0.004, size=(cb, N))
        return mu[:, :, None] + rng.normal(0.0, 0.055, size=(cb, N, T))

    if scenario_name == "M1c_Homo_Compound":
        # Homoskedastic arithmetic vol (0.055) with heterogeneous mean mu_i ~ N(0.009, 0.004^2),
        # lognormal support R > -1 so compound log(1+R) is strictly well-defined everywhere!
        mu = rng.normal(0.009, 0.004, size=(cb, N))
        sig = np.full((cb, N), 0.055, dtype=float)
        s2_log = np.log1p((sig / np.maximum(1.0 + mu, 0.5)) ** 2)
        nu = np.log(np.maximum(1.0 + mu, 0.5)) - 0.5 * s2_log
        return np.exp(nu[:, :, None] + rng.normal(0.0, 1.0, size=(cb, N, T)) * np.sqrt(s2_log)[:, :, None]) - 1.0

    if scenario_name == "M2_Hetero_Sum":
        sig = rng.uniform(0.03, 0.09, size=(cb, N))
        mu = 0.009 - 0.03 * sig
        return mu[:, :, None] + rng.normal(0.0, 1.0, size=(cb, N, T)) * sig[:, :, None]

    if scenario_name == "M3_Hetero_Compound":
        sig = rng.uniform(0.03, 0.09, size=(cb, N))
        mu = 0.009 - 0.03 * sig
        s2_log = np.log1p((sig / (1.0 + mu)) ** 2)
        nu = np.log1p(mu) - 0.5 * s2_log
        return np.exp(nu[:, :, None] + rng.normal(0.0, 1.0, size=(cb, N, T)) * np.sqrt(s2_log)[:, :, None]) - 1.0

    if scenario_name == "M4_Exploratory_FactorAR1_Compound":
        # Exploratory non-i.i.d. realistic stress test: common market factor + idiosyncratic AR(1) (rho=0.25)
        rho = 0.25
        sig_mkt = 0.040
        beta = rng.uniform(0.6, 1.4, size=(cb, N))
        sig_id = rng.uniform(0.025, 0.075, size=(cb, N))
        tot_var = (beta * sig_mkt) ** 2 + sig_id ** 2
        mu_log = 0.007 - 0.5 * tot_var  # equal expected gross factor-adjusted drift approx
        f_mkt = rng.normal(0.0, sig_mkt, size=(cb, 1, T))
        eps = rng.normal(0.0, 1.0, size=(cb, N, T)) * sig_id[:, :, None]
        # Exact stationary AR(1) idiosyncratic component
        e_ar = np.empty_like(eps)
        e_ar[:, :, 0] = eps[:, :, 0]
        innov_scale = math.sqrt(1.0 - rho * rho)
        for t in range(1, T):
            e_ar[:, :, t] = rho * e_ar[:, :, t - 1] + innov_scale * eps[:, :, t]
        log_r = mu_log[:, :, None] + beta[:, :, None] * f_mkt + e_ar
        return np.exp(log_r) - 1.0

    raise ValueError(f"Unknown D2 scenario: {scenario_name}")


def run_d2_coverage_calibration_v4(
    out_dir: Path,
    scenario_names: List[str] | None = None,
    smoke: bool = False,
    out_filename: str = "d2_coverage_calibration_v4.csv",
    protocol_path: Path | None = None,
) -> pd.DataFrame:
    """
    Order-independent SeedSequence([20261421, scenario_id, role_id]) coverage calibration.
    Running any subset or ordering of scenarios yields BIT-FOR-BIT identical rows!
    """
    t0 = time.time()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if protocol_path is None:
        protocol_path = Path(__file__).resolve().parents[1] / "protocol-v4" / "protocol-v4.0.json"
    proto = _load_protocol(protocol_path)
    cfg = proto["part_d_bootstrap_and_calibration"]["d2_coverage_calibration"]
    vol_floor = float(proto["unified_conventions"]["unified_vol_floor"])

    seed_base = int(cfg["seed_base"])
    N = int(cfg["N"])
    T = int(cfg["T"])
    K = int(cfg["K"])
    L = int(cfg["L"])
    Lv = int(cfg["vol_window"])
    m_half = K // 2

    if smoke:
        R_cal = 12
        B_truth = 400
        B_boot = 25
        M_ctrl_ivol_pt = 25
        M_ctrl_ivol_boot = 8
    else:
        R_cal = int(cfg["R_cal"])
        B_truth = int(cfg["B_truth"])
        B_boot = int(cfg["B_boot"])
        M_ctrl_ivol_pt = int(cfg["M_ctrl_ivol_pt"])
        M_ctrl_ivol_boot = int(cfg["M_ctrl_ivol_boot"])

    all_scenarios = list(cfg["scenarios"])
    if scenario_names is not None:
        sc_map = {s["name"]: s for s in all_scenarios}
        scenarios = [sc_map[name] for name in scenario_names]
    elif smoke:
        scenarios = [all_scenarios[0], all_scenarios[3]]
    else:
        scenarios = all_scenarios

    # Precompute exact hypergeometric rank weights for continuous float signals (zero ties!)
    w_hg = hypergeom_rank_weights(N, K, m_half)
    w_hg_rev = w_hg[::-1].copy()
    lm_factor = ((K - 1.0) / float(K)) * (float(N) / float(N - 1))

    def _scores_batch(R_bnt: np.ndarray, sel_mode: str) -> np.ndarray:
        return R_bnt.sum(axis=2) if sel_mode == "sum" else np.log(np.maximum(1.0 + R_bnt, 1e-6)).sum(axis=2)

    def _precomp_btn(R_bnt: np.ndarray, need_vol: bool) -> Tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        R_btn = np.ascontiguousarray(np.transpose(R_bnt, (0, 2, 1)))  # (cb, T, N)
        cb_n, T_n, N_n = R_btn.shape
        cs = np.concatenate([np.zeros((cb_n, 1, N_n)), np.cumsum(R_btn, axis=1)], axis=1)
        S_m = (cs[:, L:T_n, :] - cs[:, :T_n - L, :]) / float(L)
        IV = None
        if need_vol:
            cs2 = np.concatenate([np.zeros((cb_n, 1, N_n)), np.cumsum(R_btn * R_btn, axis=1)], axis=1)
            ws = cs[:, Lv:T_n, :] - cs[:, :T_n - Lv, :]
            ws2 = cs2[:, Lv:T_n, :] - cs2[:, :T_n - Lv, :]
            sv = np.maximum(np.sqrt(np.maximum((ws2 - ws * ws / float(Lv)) / float(Lv - 1), 0.0)), vol_floor)
            IV = 1.0 / sv
        return R_btn[:, L:T_n, :], S_m, IV

    def _eval_batch_ep_and_exact_ctrl(
        R_nxt: np.ndarray,
        S_m: np.ndarray,
        IV: np.ndarray | None,
        idx_ep: np.ndarray,
        strats: List[str],
        return_series: bool = False,
    ) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]:
        """
        Evaluate EP subset (idx_ep shape (cb, K)) AND exact analytical uniform-subset controls
        for L-MOM, LO-MOM, LO-REV (ZERO MC noise!) on continuous float panels.
        Returns (ep_dict, ctrl_exact_dict) where values have shape (cb,) or (cb, T_ev).
        """
        ep_out: Dict[str, np.ndarray] = {}
        ctrl_out: Dict[str, np.ndarray] = {}

        idx3 = idx_ep[:, None, :]
        R_sub = np.take_along_axis(R_nxt, idx3, axis=2)  # (cb, T_ev, K)
        ew_sub = R_sub.mean(axis=2)  # (cb, T_ev)
        ew_full = R_nxt.mean(axis=2)  # (cb, T_ev)

        if "L-MOM" in strats:
            S_sub = np.take_along_axis(S_m, idx3, axis=2)
            g_ep = ((S_sub - S_sub.mean(axis=2, keepdims=True)) * R_sub).mean(axis=2)
            g_full = ((S_m - S_m.mean(axis=2, keepdims=True)) * R_nxt).mean(axis=2)
            g_c = lm_factor * g_full
            ep_out["L-MOM"] = g_ep if return_series else g_ep.mean(axis=1)
            ctrl_out["L-MOM"] = g_c if return_series else g_c.mean(axis=1)

        if "LO-MOM" in strats or "LO-REV" in strats:
            S_sub = np.take_along_axis(S_m, idx3, axis=2)
            ord_sub = np.argsort(S_sub, axis=2)
            R_sub_ord = np.take_along_axis(R_sub, ord_sub, axis=2)

            # Exact analytical hypergeometric control across ALL N assets!
            ord_full = np.argsort(S_m, axis=2)
            R_full_ord = np.take_along_axis(R_nxt, ord_full, axis=2)

            if "LO-MOM" in strats:
                g_ep = R_sub_ord[:, :, K - m_half:].mean(axis=2) - ew_sub
                g_c = np.tensordot(R_full_ord, w_hg_rev, axes=([2], [0])) - ew_full
                ep_out["LO-MOM"] = g_ep if return_series else g_ep.mean(axis=1)
                ctrl_out["LO-MOM"] = g_c if return_series else g_c.mean(axis=1)

            if "LO-REV" in strats:
                g_ep = R_sub_ord[:, :, :m_half].mean(axis=2) - ew_sub
                g_c = np.tensordot(R_full_ord, w_hg, axes=([2], [0])) - ew_full
                ep_out["LO-REV"] = g_ep if return_series else g_ep.mean(axis=1)
                ctrl_out["LO-REV"] = g_c if return_series else g_c.mean(axis=1)

        if "IVOL" in strats:
            assert IV is not None
            IV_sub = np.take_along_axis(IV, idx3, axis=2)
            w_iv = IV_sub / IV_sub.sum(axis=2, keepdims=True)
            g_ep = (w_iv * R_sub).sum(axis=2) - ew_sub
            ep_out["IVOL"] = g_ep if return_series else g_ep.mean(axis=1)

        return ep_out, ctrl_out

    def _eval_ivol_subsets_1panel(
        R_ev: np.ndarray,
        IV_ev: np.ndarray,
        subsets: np.ndarray,
        return_series: bool = False,
    ) -> np.ndarray:
        R_sub = R_ev[:, subsets]  # (T_ev, M, K)
        IV_sub = IV_ev[:, subsets]
        w_iv = IV_sub / IV_sub.sum(axis=2, keepdims=True)
        g_iv = (w_iv * R_sub).sum(axis=2) - R_sub.mean(axis=2)  # (T_ev, M)
        return g_iv.T if return_series else g_iv.mean(axis=0)

    rows: List[Dict[str, Any]] = []
    for sc in scenarios:
        sid = int(sc["id"])
        sc_name = str(sc["name"])
        sel_mode = str(sc["sel_mode"])
        is_exploratory = bool(sc["exploratory"])
        strats = list(sc["strategies"])
        need_vol = "IVOL" in strats
        ts = time.time()

        # STRICTLY ISOLATED per-scenario, per-role SeedSequences!
        rng_truth = np.random.default_rng(np.random.SeedSequence([seed_base, sid, 1]))
        rng_cal = np.random.default_rng(np.random.SeedSequence([seed_base, sid, 2]))
        rng_boot_idx = np.random.default_rng(np.random.SeedSequence([seed_base, sid, 3]))
        rng_ivol_pt = np.random.default_rng(np.random.SeedSequence([seed_base, sid, 4]))
        rng_ivol_boot = np.random.default_rng(np.random.SeedSequence([seed_base, sid, 5]))

        # 1. Ground-truth D(N,K,T) over B_truth = 10,000 independent panels (exact analytical control for L-MOM/LO-MOM/LO-REV;
        #    unbiased 1-random-subset paired control for IVOL over 10,000 panels -> tiny MC SE!)
        d_truth_acc = {s: [] for s in strats}
        chunk_t = 200
        for st in range(0, B_truth, chunk_t):
            cb = min(chunk_t, B_truth - st)
            R_bnt = _sim_d2_panels(rng_truth, cb, N, T, sc_name)
            sc_arr = _scores_batch(R_bnt, sel_mode)
            idx_ep = np.sort(np.argpartition(sc_arr, N - K, axis=1)[:, N - K:], axis=1)
            R_nxt, S_m, IV = _precomp_btn(R_bnt, need_vol=need_vol)
            ep_out, ctrl_ex = _eval_batch_ep_and_exact_ctrl(R_nxt, S_m, IV, idx_ep, strats, return_series=False)
            for s in strats:
                if s != "IVOL":
                    d_truth_acc[s].append((ep_out[s] - ctrl_ex[s]) * 1200.0)
            if need_vol:
                # By asset exchangeability of the DGP, first K assets is an exact uniform random K-subset!
                idx_c = np.broadcast_to(np.arange(K, dtype=int)[None, :], (cb, K))
                c_iv, _ = _eval_batch_ep_and_exact_ctrl(R_nxt, S_m, IV, idx_c, ["IVOL"], return_series=False)
                d_truth_acc["IVOL"].append((ep_out["IVOL"] - c_iv["IVOL"]) * 1200.0)

        true_D = {}
        true_D_se = {}
        for s in strats:
            arr_t = np.concatenate(d_truth_acc[s])
            true_D[s] = float(arr_t.mean())
            true_D_se[s] = float(arr_t.std(ddof=1) / math.sqrt(len(arr_t)))

        # 2. Calibration replications R_cal = 100
        cov_nw = {s: 0 for s in strats}
        cov_fix = {s: 0 for s in strats}
        cov_res = {s: 0 for s in strats}
        cov_res_tlo = {s: 0 for s in strats}
        cov_res_thi = {s: 0 for s in strats}
        w_nw = {s: [] for s in strats}
        w_fix = {s: [] for s in strats}
        w_res = {s: [] for s in strats}
        w_diff = {s: [] for s in strats}

        for _ in range(R_cal):
            R_one_bnt = _sim_d2_panels(rng_cal, 1, N, T, sc_name)
            sc_one = _scores_batch(R_one_bnt, sel_mode)[0]
            ep_orig = np.sort(np.argpartition(sc_one, N - K)[N - K:])
            R_nxt1, S_m1, IV1 = _precomp_btn(R_one_bnt, need_vol=need_vol)
            ep_ser1, ctrl_ser1 = _eval_batch_ep_and_exact_ctrl(
                R_nxt1, S_m1, IV1, ep_orig[None, :], strats, return_series=True
            )

            # NW 95% CI on exact point-estimate series (for IVOL, average over M_ctrl_ivol_pt random pools)
            if need_vol:
                u_pt = rng_ivol_pt.random((M_ctrl_ivol_pt, N))
                c_pt_idx = np.sort(np.argpartition(u_pt, K, axis=1)[:, :K], axis=1)
                iv_ctrl_ser = _eval_ivol_subsets_1panel(R_nxt1[0], IV1[0], c_pt_idx, return_series=True).mean(axis=0)
                ctrl_ser1["IVOL"] = iv_ctrl_ser[None, :]

            for s in strats:
                d_ser = (ep_ser1[s][0] - ctrl_ser1[s][0]) * 1200.0
                d_hat = float(d_ser.mean())
                _, se_nw, _ = newey_west_se(d_ser, max_lag=6)
                lo_n, hi_n = d_hat - 1.96 * se_nw, d_hat + 1.96 * se_nw
                if lo_n <= true_D[s] <= hi_n:
                    cov_nw[s] += 1
                w_nw[s].append(hi_n - lo_n)

            # Paired CRN bootstrap across all B_boot panels in ONE vectorized batch!
            b_idx_mat = np.stack([_circular_block_indices(rng_boot_idx, T, 12) for _ in range(B_boot)], axis=0)
            R_one = R_one_bnt[0]  # (N, T)
            R_star_bnt = np.transpose(R_one[:, b_idx_mat], (1, 0, 2))  # (B_boot, N, T)
            sc_star = _scores_batch(R_star_bnt, sel_mode)
            ep_star = np.sort(np.argpartition(sc_star, N - K, axis=1)[:, N - K:], axis=1)  # (B_boot, K)
            ep_orig_b = np.broadcast_to(ep_orig[None, :], (B_boot, K))

            R_nxt_b, S_m_b, IV_b = _precomp_btn(R_star_bnt, need_vol=need_vol)
            ep_fix_b, ctrl_ex_b = _eval_batch_ep_and_exact_ctrl(R_nxt_b, S_m_b, IV_b, ep_orig_b, strats, return_series=False)
            ep_res_b, _ = _eval_batch_ep_and_exact_ctrl(R_nxt_b, S_m_b, IV_b, ep_star, strats, return_series=False)

            if need_vol:
                u_ib = rng_ivol_boot.random((B_boot, M_ctrl_ivol_boot, N))
                c_ib = np.sort(np.argpartition(u_ib, K, axis=2)[:, :, :K], axis=2)
                gc_iv_b = np.empty(B_boot, dtype=float)
                for bi in range(B_boot):
                    gc_iv_b[bi] = float(_eval_ivol_subsets_1panel(R_nxt_b[bi], IV_b[bi], c_ib[bi], return_series=False).mean())
                ctrl_ex_b["IVOL"] = gc_iv_b

            for s in strats:
                dfx = (ep_fix_b[s] - ctrl_ex_b[s]) * 1200.0
                drs = (ep_res_b[s] - ctrl_ex_b[s]) * 1200.0
                f_lo, f_hi = float(np.quantile(dfx, 0.025)), float(np.quantile(dfx, 0.975))
                r_lo, r_hi = float(np.quantile(drs, 0.025)), float(np.quantile(drs, 0.975))
                td = true_D[s]
                td_lo = td - 1.96 * true_D_se[s]
                td_hi = td + 1.96 * true_D_se[s]
                if f_lo <= td <= f_hi:
                    cov_fix[s] += 1
                if r_lo <= td <= r_hi:
                    cov_res[s] += 1
                if r_lo <= td_lo <= r_hi:
                    cov_res_tlo[s] += 1
                if r_lo <= td_hi <= r_hi:
                    cov_res_thi[s] += 1
                wf_i = f_hi - f_lo
                wr_i = r_hi - r_lo
                w_fix[s].append(wf_i)
                w_res[s].append(wr_i)
                w_diff[s].append(wr_i - wf_i)

        for s in strats:
            nw_lo, nw_hi = _clopper_pearson_ci(cov_nw[s], R_cal)
            fx_lo, fx_hi = _clopper_pearson_ci(cov_fix[s], R_cal)
            rs_lo, rs_hi = _clopper_pearson_ci(cov_res[s], R_cal)
            wd_arr = np.array(w_diff[s], dtype=float)
            rows.append({
                "scenario_id": sid,
                "dgp": sc_name,
                "selection_mode": sel_mode,
                "exploratory": is_exploratory,
                "strategy": s,
                "control_method": "exact_analytical" if s != "IVOL" else f"mc_pt{M_ctrl_ivol_pt}_boot{M_ctrl_ivol_boot}",
                "N": N,
                "K": K,
                "T": T,
                "L": L,
                "vol_window": Lv,
                "R_cal": R_cal,
                "B_truth": B_truth,
                "B_boot": B_boot,
                "true_D_ann_pct": true_D[s],
                "true_D_mc_se": true_D_se[s],
                "cov_nw": cov_nw[s] / float(R_cal),
                "cov_nw_cp95_lo": nw_lo,
                "cov_nw_cp95_hi": nw_hi,
                "cov_fixed_boot": cov_fix[s] / float(R_cal),
                "cov_fixed_cp95_lo": fx_lo,
                "cov_fixed_cp95_hi": fx_hi,
                "cov_resel_boot": cov_res[s] / float(R_cal),
                "cov_resel_cp95_lo": rs_lo,
                "cov_resel_cp95_hi": rs_hi,
                "cov_resel_at_truth_lo95": cov_res_tlo[s] / float(R_cal),
                "cov_resel_at_truth_hi95": cov_res_thi[s] / float(R_cal),
                "mean_width_nw": float(np.mean(w_nw[s])),
                "mean_width_fixed": float(np.mean(w_fix[s])),
                "mean_width_resel": float(np.mean(w_res[s])),
                "resel_minus_fixed_width_mean": float(wd_arr.mean()),
                "resel_minus_fixed_width_se": float(wd_arr.std(ddof=1) / math.sqrt(len(wd_arr))),
                "width_ratio_resel_vs_fixed": float(np.mean(w_res[s]) / max(np.mean(w_fix[s]), 1e-12)),
            })
        print(f"     [D2-V4] {sc_name} (id={sid}) done in {time.time() - ts:.1f}s", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / out_filename, index=False)
    print(f"[D2-V4] Coverage calibration ({len(df)} rows) written to {out_filename} in {time.time() - t0:.1f}s", flush=True)
    return df


# ===========================================================================
# D3: Exact BP Unified-Coordinate Rolling TC + Clean Boundary Toggle + Rolling Control
# ===========================================================================
def _eval_ctrl_tc_exact_bp(
    R_bp: np.ndarray,
    pool_sequences: np.ndarray,
    window_bounds: List[Tuple[int, int]],
    L: int,
    vol_window: int,
    eval_start: int,
    strategies: List[str],
    tc_list: List[float],
    tie_rule: str,
    vol_floor: float = UNIFIED_VOL_FLOOR,
    bp_scale: int = 10000,
) -> Dict[Tuple[float, str], Tuple[np.ndarray, float]]:
    """
    Fast vectorized exact-BP control evaluator supporting BOTH static pools
    (`len(window_bounds) == 1`, `pool_sequences` shape `(M, 1, K)`) AND
    equal-frequency 60-month rolling random-pool sequences
    (`len(window_bounds) == W`, `pool_sequences` shape `(M, W, K)`),
    evaluating ALL `tc_bps in tc_list` in a SINGLE pass (3x faster, exact!).

    Returns dict[(tc_bps, s)] = (mean_act_net_series_over_M shape (T_eval,), mean_monthly_to float).
    """
    R_bp = np.asarray(R_bp, dtype=np.int64)
    T, N = R_bp.shape
    T_eval = T - eval_start
    R_ev, S_bp, S_dec, IV_ev = _precompute_exact_bp_and_vol(
        R_bp, L=L, vol_window=vol_window, eval_start=eval_start, vol_floor=vol_floor, bp_scale=bp_scale
    )
    M, W, K = pool_sequences.shape
    m_half = max(1, K // 2)
    is_static = (W == 1)

    act_sum = {(tc, s): np.zeros(T_eval, dtype=float) for tc in tc_list for s in strategies}
    to_sum = {s: 0.0 for s in strategies}

    chunk = 100
    for st in range(0, M, chunk):
        ed = min(st + chunk, M)
        c = ed - st

        if is_static:
            subs = pool_sequences[st:ed, 0, :]  # (c, K)
            R_sub = R_ev[:, subs]  # (T_eval, c, K)
            ew_gross = R_sub.mean(axis=2)
            w_ew_sub = np.full((T_eval, c, K), 1.0 / float(K), dtype=float)
            gross_ew_prev = w_ew_sub[:-1] * (1.0 + R_sub[:-1])
            w_ew_drift = gross_ew_prev / np.maximum(1.0 + ew_gross[:-1, :, None], 1e-6)
            dw_ew = np.zeros((T_eval, c), dtype=float)
            dw_ew[1:] = np.abs(w_ew_sub[1:] - w_ew_drift).sum(axis=2)

            for s in strategies:
                if s == "L-MOM":
                    Sd_sub = S_dec[:, subs]
                    w_sub = (1.0 / float(K)) + (Sd_sub - Sd_sub.mean(axis=2, keepdims=True)) / float(K)
                elif s == "LO-MOM":
                    w_sub = _vectorized_lo_weights(S_bp[:, subs], m=m_half, side="top", tie_rule=tie_rule)
                elif s == "LO-REV":
                    w_sub = _vectorized_lo_weights(S_bp[:, subs], m=m_half, side="bottom", tie_rule=tie_rule)
                elif s == "IVOL":
                    IV_sub = IV_ev[:, subs]
                    w_sub = IV_sub / IV_sub.sum(axis=2, keepdims=True)
                else:
                    raise ValueError(s)
                s_gross = (w_sub * R_sub).sum(axis=2)
                g_prev = w_sub[:-1] * (1.0 + R_sub[:-1])
                w_drift = g_prev / np.maximum(1.0 + s_gross[:-1, :, None], 1e-6)
                dw_s = np.zeros((T_eval, c), dtype=float)
                dw_s[1:] = np.abs(w_sub[1:] - w_drift).sum(axis=2)

                gross_diff = (s_gross - ew_gross).sum(axis=1)
                dw_diff = (dw_s - dw_ew).sum(axis=1)
                for tc in tc_list:
                    tc_rate = tc / 10000.0
                    act_sum[(tc, s)] += gross_diff - tc_rate * dw_diff
                to_sum[s] += float((0.5 * dw_s[1:]).mean(axis=0).sum()) if T_eval > 1 else 0.0
        else:
            W_ew = np.zeros((T_eval, c, N), dtype=float)
            W_strats = {s: np.zeros((T_eval, c, N), dtype=float) for s in strategies}
            c_idx = np.arange(c)[:, None]

            for wi, (ws, we) in enumerate(window_bounds):
                subs = pool_sequences[st:ed, wi, :]  # (c, K)
                tw = we - ws
                for t_rel in range(tw):
                    W_ew[ws + t_rel, c_idx, subs] = 1.0 / float(K)

                if "L-MOM" in strategies:
                    Sd_sub = S_dec[ws:we][:, subs]
                    w_lm = (1.0 / float(K)) + (Sd_sub - Sd_sub.mean(axis=2, keepdims=True)) / float(K)
                    for t_rel in range(tw):
                        W_strats["L-MOM"][ws + t_rel, c_idx, subs] = w_lm[t_rel]

                if "LO-MOM" in strategies or "LO-REV" in strategies:
                    Sbp_sub = S_bp[ws:we][:, subs]
                    if "LO-MOM" in strategies:
                        w_top = _vectorized_lo_weights(Sbp_sub, m=m_half, side="top", tie_rule=tie_rule)
                        for t_rel in range(tw):
                            W_strats["LO-MOM"][ws + t_rel, c_idx, subs] = w_top[t_rel]
                    if "LO-REV" in strategies:
                        w_bot = _vectorized_lo_weights(Sbp_sub, m=m_half, side="bottom", tie_rule=tie_rule)
                        for t_rel in range(tw):
                            W_strats["LO-REV"][ws + t_rel, c_idx, subs] = w_bot[t_rel]

                if "IVOL" in strategies:
                    IV_sub = IV_ev[ws:we][:, subs]
                    w_iv = IV_sub / IV_sub.sum(axis=2, keepdims=True)
                    for t_rel in range(tw):
                        W_strats["IVOL"][ws + t_rel, c_idx, subs] = w_iv[t_rel]

            R_ev_3 = R_ev[:, None, :]
            ew_gross = (W_ew * R_ev_3).sum(axis=2)
            ew_g_prev = W_ew[:-1] * (1.0 + R_ev_3[:-1])
            W_ew_drift = ew_g_prev / np.maximum(1.0 + ew_gross[:-1, :, None], 1e-6)
            dw_ew = np.zeros((T_eval, c), dtype=float)
            dw_ew[1:] = np.abs(W_ew[1:] - W_ew_drift).sum(axis=2)

            for s in strategies:
                Ws = W_strats[s]
                s_gross = (Ws * R_ev_3).sum(axis=2)
                s_g_prev = Ws[:-1] * (1.0 + R_ev_3[:-1])
                W_s_drift = s_g_prev / np.maximum(1.0 + s_gross[:-1, :, None], 1e-6)
                dw_s = np.zeros((T_eval, c), dtype=float)
                dw_s[1:] = np.abs(Ws[1:] - W_s_drift).sum(axis=2)

                gross_diff = (s_gross - ew_gross).sum(axis=1)
                dw_diff = (dw_s - dw_ew).sum(axis=1)
                for tc in tc_list:
                    tc_rate = tc / 10000.0
                    act_sum[(tc, s)] += gross_diff - tc_rate * dw_diff
                to_sum[s] += float((0.5 * dw_s[1:]).mean(axis=0).sum()) if T_eval > 1 else 0.0

    return {(tc, s): (act_sum[(tc, s)] / float(M), to_sum[s] / float(M)) for tc in tc_list for s in strategies}


def run_d3_exact_rolling_tc_v4(
    panels_bp: Dict[str, np.ndarray],
    panels_dec: Dict[str, pd.DataFrame],
    out_dir: Path,
    proto: Dict[str, Any],
    v3_d3_path: Path | None = None,
    smoke: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    t0 = time.time()
    cfg = proto["part_c_rolling_tc"]
    uc = proto["unified_conventions"]

    seed_ctrl = int(cfg["seed_ctrl"])
    vol_window = int(uc["d3_vol_window"])
    vol_floor = float(uc["unified_vol_floor"])
    warmup = int(uc["d3_warmup_months"])
    eval_start_date = str(uc["d3_eval_start_date"])
    strats = list(cfg["strategies"])
    tie_rules = list(cfg["tie_rules_to_run"])

    if smoke:
        M_ctrl_static = 200
        M_ctrl_rolling = 200
        K_list = [15]
        L_list = [3]
        tc_list = [0.0, 30.0]
    else:
        M_ctrl_static = int(cfg["M_ctrl_static"])
        M_ctrl_rolling = int(cfg["M_ctrl_rolling_sens"])
        K_list = list(cfg["K_list"])
        L_list = list(cfg["L_list"])
        tc_list = list(cfg["tc_bps_list"])

    main_rows: List[Dict[str, Any]] = []
    boundary_rows: List[Dict[str, Any]] = []
    sens_rows: List[Dict[str, Any]] = []

    for p_idx, panel_name in enumerate(["KF49_VW", "KF49_EW"]):
        df_dec = panels_dec[panel_name]
        dates = df_dec.index.to_numpy()
        R_full_dec = df_dec.to_numpy(dtype=float)
        R_full_bp = panels_bp[panel_name]
        T_all, N = R_full_bp.shape

        idx_eval0 = int(np.searchsorted(dates, eval_start_date))
        R_eval_bp = R_full_bp[idx_eval0 - warmup:, :]
        T_eval = T_all - idx_eval0

        sc_full_sum = _panel_scores(R_full_dec, "sum")
        sc_full_comp = _panel_scores(R_full_dec, "compound")
        sc_fixed_form = _panel_scores(R_full_dec[:idx_eval0, :], "compound")

        roll_windows_raw: List[Tuple[int, int, np.ndarray]] = []
        w_start = 0
        while w_start < T_eval:
            w_end = min(w_start + 60, T_eval)
            g_start = idx_eval0 + w_start
            sc_roll = _panel_scores(R_full_dec[g_start - 120:g_start, :], "compound")
            roll_windows_raw.append((w_start, w_end, sc_roll))
            w_start = w_end
        window_bounds = [(ws, we) for ws, we, _ in roll_windows_raw]
        W = len(window_bounds)

        for K in K_list:
            rng_st = np.random.default_rng(np.random.SeedSequence([seed_ctrl, p_idx, K, 1]))
            u_st = rng_st.random((M_ctrl_static, 1, N))
            ctrl_static_seq = np.sort(np.argpartition(u_st, K, axis=2)[:, :, :K], axis=2)

            rng_rl = np.random.default_rng(np.random.SeedSequence([seed_ctrl, p_idx, K, 2]))
            u_rl = rng_rl.random((M_ctrl_rolling, W, N))
            ctrl_roll_seq = np.sort(np.argpartition(u_rl, K, axis=2)[:, :, :K], axis=2)

            static_pools = {
                "full_sum": _ep_pool_from_scores(sc_full_sum, K),
                "full_compound": _ep_pool_from_scores(sc_full_comp, K),
                "fixed_formation_pseudo_oos": _ep_pool_from_scores(sc_fixed_form, K),
            }
            roll_schedule = [
                (ws, we, _ep_pool_from_scores(sc_r, K))
                for ws, we, sc_r in roll_windows_raw
            ]

            for L in L_list:
                store_tr: Dict[Tuple[str, float], Dict[str, Any]] = {}
                for tie_rule in tie_rules:
                    ctrl_st_all_tc = _eval_ctrl_tc_exact_bp(
                        R_eval_bp, ctrl_static_seq, [(0, T_eval)],
                        L=L, vol_window=vol_window, eval_start=warmup,
                        strategies=strats, tc_list=tc_list, tie_rule=tie_rule, vol_floor=vol_floor,
                    )
                    ctrl_rl_all_tc = None
                    if tie_rule == "tie_average":
                        ctrl_rl_all_tc = _eval_ctrl_tc_exact_bp(
                            R_eval_bp, ctrl_roll_seq, window_bounds,
                            L=L, vol_window=vol_window, eval_start=warmup,
                            strategies=strats, tc_list=tc_list, tie_rule=tie_rule, vol_floor=vol_floor,
                        )

                    for tc_bps in tc_list:
                        ctrl_st_res = {s: ctrl_st_all_tc[(tc_bps, s)] for s in strats}
                        ctrl_rl_res = ({s: ctrl_rl_all_tc[(tc_bps, s)] for s in strats} if ctrl_rl_all_tc is not None else None)

                        # Static selection modes
                        static_ep_out = {}
                        for mode_name, pool_arr in static_pools.items():
                            ep_u = compute_unified_rolling_tc_v4(
                                R_eval_bp, [(0, T_eval, pool_arr)],
                                L=L, vol_window=vol_window, eval_start=warmup,
                                strategies=strats, tc_bps=tc_bps, tie_rule=tie_rule,
                                boundary_tc_enabled=True, vol_floor=vol_floor, initial_month_entry_tc=False,
                            )
                            static_ep_out[mode_name] = ep_u

                        # Rolling mode: BOTH boundary_tc_enabled=True AND boundary_tc_enabled=False on FROZEN inputs!
                        ep_roll_on = compute_unified_rolling_tc_v4(
                            R_eval_bp, roll_schedule,
                            L=L, vol_window=vol_window, eval_start=warmup,
                            strategies=strats, tc_bps=tc_bps, tie_rule=tie_rule,
                            boundary_tc_enabled=True, vol_floor=vol_floor, initial_month_entry_tc=False,
                        )
                        ep_roll_off = None
                        if tie_rule == "tie_average":
                            ep_roll_off = compute_unified_rolling_tc_v4(
                                R_eval_bp, roll_schedule,
                                L=L, vol_window=vol_window, eval_start=warmup,
                                strategies=strats, tc_bps=tc_bps, tie_rule=tie_rule,
                                boundary_tc_enabled=False, vol_floor=vol_floor, initial_month_entry_tc=False,
                            )

                        store_tr[(tie_rule, tc_bps)] = {
                            "ctrl_st": ctrl_st_res,
                            "ctrl_rl": ctrl_rl_res,
                            "static_ep": static_ep_out,
                            "roll_on": ep_roll_on,
                            "roll_off": ep_roll_off,
                        }

                        # Emit main 576-row table for primary tie_rule == "tie_average"
                        if tie_rule == "tie_average":
                            for mode_name, ep_u in static_ep_out.items():
                                for s in strats:
                                    u_s = ep_u[s]
                                    act_ep = u_s["act_net"]
                                    act_c, to_c = ctrl_st_res[s]
                                    d_ser = act_ep - act_c
                                    d_m = float(d_ser.mean())
                                    _, nw_se_m, _ = newey_west_se(d_ser, max_lag=6)
                                    main_rows.append({
                                        "panel": panel_name,
                                        "eval_start": str(dates[idx_eval0]),
                                        "eval_end": str(dates[-1]),
                                        "n_eval_months": T_eval,
                                        "warmup_months": warmup,
                                        "vol_window": vol_window,
                                        "vol_floor": vol_floor,
                                        "tie_rule": tie_rule,
                                        "initial_month_convention": "steady_state_month0_zero",
                                        "selection_mode": mode_name,
                                        "evidence_label": "EX_POST_FULL" if mode_name.startswith("full_") else "HISTORICAL_SPLIT_PSEUDO_OOS",
                                        "K": K,
                                        "L": L,
                                        "tc_bps": tc_bps,
                                        "strategy": s,
                                        "n_ep_cutoff_tie_months": u_s["cutoff_tie_months"],
                                        "G_ep_ann_pct": float(act_ep.mean()) * 1200.0,
                                        "G_ctrl_ann_pct": float(act_c.mean()) * 1200.0,
                                        "D_ann_pct": d_m * 1200.0,
                                        "nw_se_ann_pct": nw_se_m * 1200.0,
                                        "nw_t": d_m / nw_se_m if nw_se_m > 0 else 0.0,
                                        "TO_ep_monthly": u_s["to_strat_monthly"],
                                        "TO_ew_monthly": u_s["to_ew_monthly"],
                                        "TO_ctrl_monthly": to_c,
                                        "n_boundaries": 0,
                                        "strat_boundary_tc_drag_ann_pct": 0.0,
                                        "ew_boundary_tc_drag_ann_pct": 0.0,
                                        "net_boundary_tc_impact_ann_pct": 0.0,
                                    })

                            for s in strats:
                                u_s = ep_roll_on[s]
                                act_ep = u_s["act_net"]
                                act_c, to_c = ctrl_st_res[s]
                                d_ser = act_ep - act_c
                                d_m = float(d_ser.mean())
                                _, nw_se_m, _ = newey_west_se(d_ser, max_lag=6)
                                main_rows.append({
                                    "panel": panel_name,
                                    "eval_start": str(dates[idx_eval0]),
                                    "eval_end": str(dates[-1]),
                                    "n_eval_months": T_eval,
                                    "warmup_months": warmup,
                                    "vol_window": vol_window,
                                    "vol_floor": vol_floor,
                                    "tie_rule": tie_rule,
                                    "initial_month_convention": "steady_state_month0_zero",
                                    "selection_mode": "rolling_formation_pseudo_oos",
                                    "evidence_label": "HISTORICAL_ROLLING_PSEUDO_OOS",
                                    "K": K,
                                    "L": L,
                                    "tc_bps": tc_bps,
                                    "strategy": s,
                                    "n_ep_cutoff_tie_months": u_s["cutoff_tie_months"],
                                    "G_ep_ann_pct": float(act_ep.mean()) * 1200.0,
                                    "G_ctrl_ann_pct": float(act_c.mean()) * 1200.0,
                                    "D_ann_pct": d_m * 1200.0,
                                    "nw_se_ann_pct": nw_se_m * 1200.0,
                                    "nw_t": d_m / nw_se_m if nw_se_m > 0 else 0.0,
                                    "TO_ep_monthly": u_s["to_strat_monthly"],
                                    "TO_ew_monthly": u_s["to_ew_monthly"],
                                    "TO_ctrl_monthly": to_c,
                                    "n_boundaries": u_s["n_boundaries"],
                                    "strat_boundary_tc_drag_ann_pct": u_s["strat_boundary_tc_drag_ann_pct"],
                                    "ew_boundary_tc_drag_ann_pct": u_s["ew_boundary_tc_drag_ann_pct"],
                                    "net_boundary_tc_impact_ann_pct": u_s["net_boundary_tc_impact_ann_pct"],
                                })

                # Build D3b (Clean Boundary Toggle Attribution at 30 bps on FROZEN inputs)
                if 30.0 in tc_list and 0.0 in tc_list:
                    r0 = store_tr[("tie_average", 0.0)]
                    r30 = store_tr[("tie_average", 30.0)]
                    r0_lex = store_tr[("index_lexicographic", 0.0)]
                    r30_lex = store_tr[("index_lexicographic", 30.0)]

                    for s in strats:
                        # Clean rolling boundary toggle (ONLY boundary_tc_enabled flips!)
                        ep_on = r30["roll_on"][s]
                        ep_off = r30["roll_off"][s]
                        act_c_st30 = r30["ctrl_st"][s][0]
                        act_c_st0 = r0["ctrl_st"][s][0]
                        act_c_rl30 = r30["ctrl_rl"][s][0]
                        act_c_rl0 = r0["ctrl_rl"][s][0]

                        g_ep_on = float(ep_on["act_net"].mean()) * 1200.0
                        g_ep_off = float(ep_off["act_net"].mean()) * 1200.0
                        pure_boundary_delta = g_ep_on - g_ep_off

                        d_on_st30 = (float(ep_on["act_net"].mean()) - float(act_c_st30.mean())) * 1200.0
                        d_off_st30 = (float(ep_off["act_net"].mean()) - float(act_c_st30.mean())) * 1200.0
                        d_st0 = (float(r0["roll_on"][s]["act_net"].mean()) - float(act_c_st0.mean())) * 1200.0

                        d_on_rl30 = (float(ep_on["act_net"].mean()) - float(act_c_rl30.mean())) * 1200.0
                        d_rl0 = (float(r0["roll_on"][s]["act_net"].mean()) - float(act_c_rl0.mean())) * 1200.0

                        boundary_rows.append({
                            "panel": panel_name,
                            "K": K,
                            "L": L,
                            "strategy": s,
                            "tc_bps": 30.0,
                            "n_boundaries": ep_on["n_boundaries"],
                            "G_ep_boundary_ON_30bp": g_ep_on,
                            "G_ep_boundary_OFF_30bp": g_ep_off,
                            "pure_boundary_delta_G_ep_ann_pct": pure_boundary_delta,
                            "net_boundary_tc_impact_formula_ann_pct": ep_on["net_boundary_tc_impact_ann_pct"],
                            "boundary_identity_err": abs(pure_boundary_delta - ep_on["net_boundary_tc_impact_ann_pct"]),
                            "D_0bp_static_ctrl": d_st0,
                            "D_30bp_ON_static_ctrl": d_on_st30,
                            "D_30bp_OFF_static_ctrl": d_off_st30,
                            "delta_30_0_ON_static_ctrl": d_on_st30 - d_st0,
                            "delta_30_0_OFF_static_ctrl": d_off_st30 - d_st0,
                            "D_0bp_rolling_ctrl": d_rl0,
                            "D_30bp_ON_rolling_ctrl": d_on_rl30,
                            "delta_30_0_ON_rolling_ctrl": d_on_rl30 - d_rl0,
                            "rolling_minus_static_ctrl_D30_diff": d_on_rl30 - d_on_st30,
                            "TO_ep_ON_monthly": ep_on["to_strat_monthly"],
                            "TO_ep_OFF_monthly": ep_off["to_strat_monthly"],
                            "TO_ctrl_static_monthly": r30["ctrl_st"][s][1],
                            "TO_ctrl_rolling_monthly": r30["ctrl_rl"][s][1],
                        })

                    # Build D3c (All 192 configs: tie_average vs index_lexicographic + sign flip + >0.04 tracking)
                    for mode_name in ["full_sum", "full_compound", "fixed_formation_pseudo_oos", "rolling_formation_pseudo_oos"]:
                        for s in strats:
                            if mode_name == "rolling_formation_pseudo_oos":
                                ep0_a = r0["roll_on"][s]["act_net"]
                                ep30_a = r30["roll_on"][s]["act_net"]
                                ep0_l = r0_lex["roll_on"][s]["act_net"]
                                ep30_l = r30_lex["roll_on"][s]["act_net"]
                                n_ties = r0["roll_on"][s]["cutoff_tie_months"]
                            else:
                                ep0_a = r0["static_ep"][mode_name][s]["act_net"]
                                ep30_a = r30["static_ep"][mode_name][s]["act_net"]
                                ep0_l = r0_lex["static_ep"][mode_name][s]["act_net"]
                                ep30_l = r30_lex["static_ep"][mode_name][s]["act_net"]
                                n_ties = r0["static_ep"][mode_name][s]["cutoff_tie_months"]

                            d0_a = (float(ep0_a.mean()) - float(r0["ctrl_st"][s][0].mean())) * 1200.0
                            d30_a = (float(ep30_a.mean()) - float(r30["ctrl_st"][s][0].mean())) * 1200.0
                            d0_l = (float(ep0_l.mean()) - float(r0_lex["ctrl_st"][s][0].mean())) * 1200.0
                            d30_l = (float(ep30_l.mean()) - float(r30_lex["ctrl_st"][s][0].mean())) * 1200.0

                            del_a = d30_a - d0_a
                            del_l = d30_l - d0_l
                            sens_rows.append({
                                "panel": panel_name,
                                "selection_mode": mode_name,
                                "K": K,
                                "L": L,
                                "strategy": s,
                                "n_ep_cutoff_tie_months": n_ties,
                                "D_0bp_tie_avg": d0_a,
                                "D_30bp_tie_avg": d30_a,
                                "delta_30_0_tie_avg": del_a,
                                "abs_delta_30_0_tie_avg": abs(del_a),
                                "exceeds_0p04_tie_avg": abs(del_a) > 0.04,
                                "sign_flip_0_to_30_tie_avg": (d0_a * d30_a) < 0.0,
                                "D_0bp_lex": d0_l,
                                "D_30bp_lex": d30_l,
                                "delta_30_0_lex": del_l,
                                "abs_delta_30_0_lex": abs(del_l),
                                "exceeds_0p04_lex": abs(del_l) > 0.04,
                                "sign_flip_0_to_30_lex": (d0_l * d30_l) < 0.0,
                                "D_30bp_tie_avg_minus_lex": d30_a - d30_l,
                                "delta_tie_avg_minus_lex": del_a - del_l,
                            })
            print(f"     [D3-V4] {panel_name} K={K} done ({time.time() - t0:.1f}s)", flush=True)

    df_d3 = pd.DataFrame(main_rows)
    df_d3b = pd.DataFrame(boundary_rows)
    df_d3c = pd.DataFrame(sens_rows)

    # Merge V3 comparison columns into df_d3c if available
    if v3_d3_path is not None and Path(v3_d3_path).is_file() and len(df_d3c) > 0:
        df_v3 = pd.read_csv(v3_d3_path)
        v3_0 = df_v3[df_v3["tc_bps"] == 0.0].set_index(["panel", "selection_mode", "K", "L", "strategy"])["D_ann_pct"]
        v3_30 = df_v3[df_v3["tc_bps"] == 30.0].set_index(["panel", "selection_mode", "K", "L", "strategy"])["D_ann_pct"]
        v3_cmp = pd.DataFrame({
            "D_0bp_v3": v3_0,
            "D_30bp_v3": v3_30,
            "delta_30_0_v3": v3_30 - v3_0,
        }).reset_index()
        df_d3c = df_d3c.merge(v3_cmp, on=["panel", "selection_mode", "K", "L", "strategy"], how="left")
        df_d3c["delta_tie_avg_minus_v3"] = df_d3c["delta_30_0_tie_avg"] - df_d3c["delta_30_0_v3"]

    df_d3.to_csv(out_dir / "d3_kf49_rolling_tc_v4.csv", index=False)
    df_d3b.to_csv(out_dir / "d3b_clean_boundary_attribution_v4.csv", index=False)
    df_d3c.to_csv(out_dir / "d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv", index=False)

    if len(df_d3c) > 0:
        n_avg = int(df_d3c["exceeds_0p04_tie_avg"].sum())
        n_lex = int(df_d3c["exceeds_0p04_lex"].sum())
        n_flips_avg = int(df_d3c["sign_flip_0_to_30_tie_avg"].sum())
        max_b_err = float(df_d3b["boundary_identity_err"].max()) if len(df_d3b) else 0.0
        print(
            f"[D3-V4] Exact BP rolling TC ({len(df_d3)} rows) in {time.time() - t0:.1f}s | "
            f"|D30-D0|>0.04: tie_avg={n_avg}/{len(df_d3c)}, lex={n_lex}/{len(df_d3c)} | "
            f"sign_flips(tie_avg)={n_flips_avg} | max boundary identity err={max_b_err:.2e}",
            flush=True,
        )
    return df_d3, df_d3b, df_d3c


def main() -> None:
    parser = argparse.ArgumentParser(description="Run V4 Part C & Part D empirical & calibration suite.")
    parser.add_argument("--data-dir", type=str, default="data")
    parser.add_argument("--manifest", type=str, default="protocol-v4/data-manifest-v4.json")
    parser.add_argument("--protocol", type=str, default="protocol-v4/protocol-v4.0.json")
    parser.add_argument("--out-dir", type=str, default="results-v4/tables")
    parser.add_argument("--v3-d3", type=str, default="results-v3/tables/d3_kf49_rolling_tc_unified_coords.csv")
    parser.add_argument("--stages", type=str, default="d1,d2,d3", help="Comma-separated subset of d1,d2,d3")
    parser.add_argument("--d2-scenarios", type=str, default="", help="Optional comma-separated D2 scenario names")
    parser.add_argument("--d2-out", type=str, default="d2_coverage_calibration_v4.csv")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    proto = _load_protocol(Path(args.protocol))
    stages = {s.strip().lower() for s in args.stages.split(",") if s.strip()}
    t_all = time.time()

    if "d1" in stages or "d1b" in stages or "d3" in stages:
        panels_bp, panels_dec, manifest = load_verified_kf49_panels(Path(args.data_dir), Path(args.manifest))
        print(
            f"[Data-V4] Manifest SHA-256 & 1bp grid verified: "
            f"VW={manifest['files']['vw_csv']['sha256'][:12]}... EW={manifest['files']['ew_csv']['sha256'][:12]}...",
            flush=True,
        )
        if "d1" in stages:
            run_d1_exact_paired_bootstrap_v4(panels_bp, panels_dec, out_dir, proto, smoke=args.smoke)
        elif "d1b" in stages:
            run_d1b_ivol_multiseed_convergence_v4(panels_bp, panels_dec, out_dir, proto, smoke=args.smoke)
        if "d3" in stages:
            run_d3_exact_rolling_tc_v4(
                panels_bp, panels_dec, out_dir, proto, v3_d3_path=Path(args.v3_d3), smoke=args.smoke
            )

    if "d2" in stages:
        sc_filter = [s.strip() for s in args.d2_scenarios.split(",") if s.strip()] or None
        run_d2_coverage_calibration_v4(
            out_dir, scenario_names=sc_filter, smoke=args.smoke,
            out_filename=args.d2_out, protocol_path=Path(args.protocol),
        )

    print(f"=== V4 EMPIRICAL SUITE ({','.join(sorted(stages))}) COMPLETE in {time.time() - t_all:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
