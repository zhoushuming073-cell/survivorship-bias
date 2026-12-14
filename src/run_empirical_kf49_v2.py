"""
Work Package D Runner: Re-Evaluation of Kenneth French 49 Industry Portfolios,
Holm Multiplicity Audit, 3-Tier Uncertainty Framework (incl. Unconditional Joint
Panel Block Bootstrap with Top-K Re-Selection), Known-Truth Coverage Calibration,
Strictly Paired 4-Mode Selection Comparison (sum / compound / fixed / rolling),
and Bounded Lognormal Compounding Extension (Proposition 7).

Outputs (under results-v2/tables/ and results-v2/logs/):
  - d1_kf49_holm_audit.csv
  - d1b_kf49_holm_sig_rows.csv
  - d1c_kf49_claim_slice_audit.csv
  - d2_kf49_three_tier_uncertainty.csv
  - d3_bootstrap_coverage_calibration.csv
  - d4_kf49_paired_selection_modes.csv
  - d5_bounded_compounding_extension.csv
"""

from __future__ import annotations

import argparse
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from src.fetch_kf49 import fetch_and_prepare_kf49
from src.metrics import circular_block_bootstrap_ci, holm_bonferroni, newey_west_se


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (q-values)."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for i in range(m - 1, -1, -1):
        val = ranked[i] * m / (i + 1)
        running_min = min(running_min, val)
        adj[i] = min(1.0, running_min)
    out = np.empty(m, dtype=float)
    out[order] = adj
    return out


# ---------------------------------------------------------------------------
# D.1: Complete PR #2 Holm Family Audit
# ---------------------------------------------------------------------------
def run_d1_holm_audit(out_dir: Path) -> Dict[str, int]:
    t0 = time.time()
    df = pd.read_csv("results/tables/emp_kf49_main_and_sensitivity.csv")
    non49 = df[df["K"] != 49].copy()
    non49["global_holm_900"] = holm_bonferroni(non49["ts_nw_pval"].to_numpy())
    non49["global_bh_900"] = _bh_fdr(non49["ts_nw_pval"].to_numpy())

    # Merge global pvals back
    df = df.merge(
        non49[["panel", "period", "selection_mode", "L", "K", "tc_bps", "strategy", "global_holm_900", "global_bh_900"]],
        on=["panel", "period", "selection_mode", "L", "K", "tc_bps", "strategy"],
        how="left",
    )

    # Save all PR#2 Holm-significant rows
    sig_rows = df[df["ts_nw_pval_holm"] < 0.05].sort_values(["ts_nw_pval", "panel", "period"])
    sig_rows[[
        "panel", "period", "selection_mode", "L", "K", "tc_bps", "strategy",
        "D_mean_ann_pct", "pool_ep_pct_rank", "ts_nw_tstat", "ts_nw_pval",
        "ts_nw_pval_holm", "global_holm_900", "global_bh_900",
    ]].to_csv(out_dir / "d1b_kf49_holm_sig_rows.csv", index=False)

    # Group-level audit matching PR #2 grouping (panel, period, strategy)
    audit_rows = []
    for (panel, period, strategy), grp in df.groupby(["panel", "period", "strategy"]):
        n_tot = len(grp)
        n_k49 = int((grp["K"] == 49).sum())
        n_eff = int((grp["K"] != 49).sum())
        n_na = int(grp["ts_nw_pval"].isna().sum())
        sub_eff = grp[grp["K"] != 49]
        p_no49 = holm_bonferroni(sub_eff["ts_nw_pval"].to_numpy())
        sub_tc0 = sub_eff[sub_eff["tc_bps"] == 0]
        p_tc0 = holm_bonferroni(sub_tc0["ts_nw_pval"].to_numpy()) if len(sub_tc0) > 0 else np.array([])
        audit_rows.append({
            "panel": panel, "period": period, "strategy": strategy,
            "n_total_pr2": n_tot,
            "n_k49_structural_zero": n_k49,
            "n_effective_non_k49": n_eff,
            "n_missing_pval": n_na,
            "n_raw_p_lt_05": int((sub_eff["ts_nw_pval"] < 0.05).sum()),
            "n_pr2_holm_lt_05": int((grp["ts_nw_pval_holm"] < 0.05).sum()),
            "n_no_k49_holm_lt_05": int((p_no49 < 0.05).sum()),
            "n_tc0_only_tests": len(sub_tc0),
            "n_tc0_only_holm_lt_05": int((p_tc0 < 0.05).sum()) if len(p_tc0) else 0,
            "n_global_holm_900_lt_05": int((sub_eff["global_holm_900"] < 0.05).sum()),
            "n_global_bh_900_lt_05": int((sub_eff["global_bh_900"] < 0.05).sum()),
            "min_raw_pval": float(sub_eff["ts_nw_pval"].min()),
        })
    df_audit = pd.DataFrame(audit_rows)
    df_audit.to_csv(out_dir / "d1_kf49_holm_audit.csv", index=False)

    # Audit specific PR#2 "100%" / "全部" / "显著" claim slices
    slice_rows = []
    for sel_mode in ["compound", "sum"]:
        for L in [3, 12]:
            sub = df[(df["period"] == "Full_Balanced") & (df["selection_mode"] == sel_mode) & (df["L"] == L) & (df["tc_bps"] == 0) & (df["K"].isin([5, 10, 15, 25, 35]))]
            mom_neg = sub[sub["strategy"].isin(["L-MOM", "LO-MOM", "IVOL"])]
            rev_pos = sub[sub["strategy"].isin(["L-REV", "LO-REV"])]
            n_match = int((mom_neg["D_mean_ann_pct"] < 0).sum() + (rev_pos["D_mean_ann_pct"] > 0).sum())
            n_check = len(mom_neg) + len(rev_pos)
            slice_rows.append({
                "slice": f"Full_Balanced_{sel_mode}_L{L}_tc0_VW+EW",
                "n_pairs_checked": n_check,
                "n_direction_match": n_match,
                "pct_direction_match": 100.0 * n_match / n_check if n_check else 0.0,
                "n_raw_p_lt_05": int((sub["ts_nw_pval"] < 0.05).sum()),
                "n_pr2_holm_lt_05": int((sub["ts_nw_pval_holm"] < 0.05).sum()),
                "mean_D_LMOM_ann_pct": float(sub[sub["strategy"] == "L-MOM"]["D_mean_ann_pct"].mean()),
                "mean_D_LOMOM_ann_pct": float(sub[sub["strategy"] == "LO-MOM"]["D_mean_ann_pct"].mean()),
                "mean_D_IVOL_ann_pct": float(sub[sub["strategy"] == "IVOL"]["D_mean_ann_pct"].mean()),
            })
    pd.DataFrame(slice_rows).to_csv(out_dir / "d1c_kf49_claim_slice_audit.csv", index=False)

    stats_out = {
        "n_total": len(df),
        "n_non_k49": len(non49),
        "n_pr2_holm_sig": int((df["ts_nw_pval_holm"] < 0.05).sum()),
        "n_no_k49_holm_sig": int(df_audit["n_no_k49_holm_lt_05"].sum()),
        "n_global_holm_900_sig": int((non49["global_holm_900"] < 0.05).sum()),
        "n_global_bh_900_sig": int((non49["global_bh_900"] < 0.05).sum()),
    }
    print(f"[D1] Holm audit done in {time.time()-t0:.2f}s: {stats_out}")
    return stats_out


# ---------------------------------------------------------------------------
# Fast Vectorized Strategy Evaluator on (T, N) panel for selected index subsets
# ---------------------------------------------------------------------------
def _panel_scores(R_TN: np.ndarray, sel_mode: str) -> np.ndarray:
    """Compute full-period score per asset for R_TN of shape (T, N)."""
    if sel_mode == "sum":
        return R_TN.sum(axis=0)
    elif sel_mode == "compound":
        return np.expm1(np.log1p(np.clip(R_TN, -0.999999, None)).sum(axis=0))
    else:
        raise ValueError(sel_mode)


def _eval_strategies_on_subsets(
    R_TN: np.ndarray,
    subsets: np.ndarray,
    L: int,
    eval_start: int,
    strategies: List[str],
    vol_window: int = 12,
    vol_floor: float = 1e-6,
    tc_bps: float = 0.0,
    compute_turnover: bool = True,
) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """
    Fast vectorized evaluation of strategies across M subsets of size K on a single (T, N) panel.
    subsets: int array of shape (M, K).
    eval_start: first evaluated period index t (must satisfy eval_start >= max(L, vol_window if IVOL)).
    Returns dict[strategy] -> (period_active shape (M, T_eval), mean_turnover shape (M,)).
    """
    T, N = R_TN.shape
    M, K = subsets.shape
    T_eval = T - eval_start
    tc_rate = tc_bps / 1e4
    need_to = compute_turnover or (tc_bps > 0.0)

    csum = np.vstack([np.zeros((1, N)), np.cumsum(R_TN, axis=0)])
    sig_mom_TN = (csum[eval_start:T] - csum[eval_start - L:T - L]) / float(L)

    need_vol = "IVOL" in strategies
    if need_vol:
        csum2 = np.vstack([np.zeros((1, N)), np.cumsum(R_TN * R_TN, axis=0)])
        w_sum = csum[eval_start:T] - csum[eval_start - vol_window:T - vol_window]
        w_sum2 = csum2[eval_start:T] - csum2[eval_start - vol_window:T - vol_window]
        var_w = np.maximum((w_sum2 - (w_sum * w_sum) / vol_window) / max(vol_window - 1, 1), 0.0)
        sig_vol_TN = np.maximum(np.sqrt(var_w), vol_floor)

    R_eval = R_TN[eval_start:T, :]
    R_sub = np.transpose(R_eval[:, subsets], (1, 0, 2))
    S_sub = np.transpose(sig_mom_TN[:, subsets], (1, 0, 2))

    r_ew_gross = R_sub.mean(axis=2)
    if tc_bps > 0.0:
        w_ew = np.full((M, T_eval, K), 1.0 / K, dtype=float)
        denom_ew = np.maximum(1.0 + r_ew_gross[:, :-1], 1e-6)
        w_ew_drift = (1.0 / K) * (1.0 + R_sub[:, :-1, :]) / denom_ew[:, :, None]
        dw_ew = np.zeros((M, T_eval), dtype=float)
        dw_ew[:, 1:] = np.abs(w_ew[:, 1:, :] - w_ew_drift).sum(axis=2)
        r_ew_net = r_ew_gross - tc_rate * dw_ew
    else:
        r_ew_net = r_ew_gross

    zeros_to = np.zeros(M, dtype=float)
    out: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

    def _finish_weights(w_arr: np.ndarray, is_active_overlay: bool = False) -> Tuple[np.ndarray, np.ndarray]:
        w_tot = ((1.0 / K) + w_arr) if is_active_overlay else w_arr
        r_gross = (w_tot * R_sub).sum(axis=2)
        if not need_to:
            return r_gross - r_ew_net, zeros_to
        denom = np.maximum(1.0 + r_gross[:, :-1], 1e-6)
        w_drift = w_tot[:, :-1, :] * (1.0 + R_sub[:, :-1, :]) / denom[:, :, None]
        dw = np.zeros((M, T_eval), dtype=float)
        dw[:, 1:] = np.abs(w_tot[:, 1:, :] - w_drift).sum(axis=2)
        r_net = (r_gross - tc_rate * dw) if tc_bps > 0.0 else r_gross
        mean_to = 0.5 * dw[:, 1:].mean(axis=1) if T_eval > 1 else zeros_to
        return r_net - r_ew_net, mean_to

    if "L-MOM" in strategies or "L-REV" in strategies:
        w_act = (S_sub - S_sub.mean(axis=2, keepdims=True)) / float(K)
        if not need_to:
            act_lmom = (w_act * R_sub).sum(axis=2)
            if "L-MOM" in strategies:
                out["L-MOM"] = (act_lmom, zeros_to)
            if "L-REV" in strategies:
                out["L-REV"] = (-act_lmom, zeros_to)
        else:
            if "L-MOM" in strategies:
                out["L-MOM"] = _finish_weights(w_act, is_active_overlay=True)
            if "L-REV" in strategies:
                out["L-REV"] = _finish_weights(-w_act, is_active_overlay=True)

    if "LO-MOM" in strategies or "LO-REV" in strategies or "LO-TOPQ" in strategies:
        order = np.argsort(S_sub, axis=2)
        m_half = K // 2
        if not need_to:
            R_sorted = np.take_along_axis(R_sub, order, axis=2)
            if "LO-MOM" in strategies:
                out["LO-MOM"] = (R_sorted[:, :, K - m_half:].mean(axis=2) - r_ew_net, zeros_to)
            if "LO-REV" in strategies:
                out["LO-REV"] = (R_sorted[:, :, :m_half].mean(axis=2) - r_ew_net, zeros_to)
            if "LO-TOPQ" in strategies:
                m_q = max(1, K // 4)
                out["LO-TOPQ"] = (R_sorted[:, :, K - m_q:].mean(axis=2) - r_ew_net, zeros_to)
        else:
            ranks = np.empty_like(order)
            m_grid = np.arange(M)[:, None, None]
            t_grid = np.arange(T_eval)[None, :, None]
            ranks[m_grid, t_grid, order] = np.arange(K)[None, None, :]
            if "LO-MOM" in strategies:
                w = np.where(ranks >= K - m_half, 1.0 / m_half, 0.0)
                out["LO-MOM"] = _finish_weights(w)
            if "LO-REV" in strategies:
                w = np.where(ranks < m_half, 1.0 / m_half, 0.0)
                out["LO-REV"] = _finish_weights(w)
            if "LO-TOPQ" in strategies:
                m_q = max(1, K // 4)
                w = np.where(ranks >= K - m_q, 1.0 / m_q, 0.0)
                out["LO-TOPQ"] = _finish_weights(w)

    if "IVOL" in strategies:
        V_sub = np.transpose(sig_vol_TN[:, subsets], (1, 0, 2))
        inv_v = 1.0 / V_sub
        w = inv_v / inv_v.sum(axis=2, keepdims=True)
        out["IVOL"] = _finish_weights(w)

    return out


def _circular_block_indices(rng: np.random.Generator, T: int, block_len: int) -> np.ndarray:
    n_blocks = (T + block_len - 1) // block_len
    starts = rng.integers(0, T, size=n_blocks)
    idx = (starts[:, None] + np.arange(block_len)[None, :]) % T
    return idx.ravel()[:T]


# ---------------------------------------------------------------------------
# D.2: Three-Tier Uncertainty Comparison on KF49
# ---------------------------------------------------------------------------
def run_d2_three_tier_uncertainty(
    panels: Dict[str, pd.DataFrame],
    out_dir: Path,
    seed: int = 20261273,
    smoke: bool = False,
) -> pd.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)

    M_pool = 400 if smoke else 2000
    B_t2 = 400 if smoke else 2000
    B_t3 = 100 if smoke else 400
    M_sub_t3 = 8 if smoke else 10
    K_list = [15, 25] if smoke else [5, 10, 15, 25, 35]
    sel_modes = ["compound", "sum"]
    strats = ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]
    L = 3
    vol_window = 3  # Match PR #2 main L=3 specification for direct comparability!

    rows = []
    for panel_name, df_ret in panels.items():
        R_TN = df_ret.to_numpy(dtype=float)  # (T, 49)
        T, N = R_TN.shape
        eval_start = L

        # Pre-generate panel bootstrap indices once per panel for paired comparison across K & sel_mode
        boot_idx_by_b: Dict[int, List[np.ndarray]] = {
            12: [_circular_block_indices(rng, T, 12) for _ in range(B_t3)],
        }
        if not smoke:
            boot_idx_by_b[6] = [_circular_block_indices(rng, T, 6) for _ in range(250)]
            boot_idx_by_b[24] = [_circular_block_indices(rng, T, 24) for _ in range(250)]

        # Pre-generate M_pool random subsets per K
        ctrl_pools = {}
        for K in K_list:
            u = rng.random((M_pool, N))
            ctrl_pools[K] = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)

        for sel_mode in sel_modes:
            scores = _panel_scores(R_TN, sel_mode)
            for K in K_list:
                ep_idx = np.sort(np.argsort(scores)[N - K:])[None, :]  # (1, K)
                ep_res = _eval_strategies_on_subsets(R_TN, ep_idx, L=L, eval_start=eval_start, strategies=strats, vol_window=vol_window, compute_turnover=False)
                ctrl_res = _eval_strategies_on_subsets(R_TN, ctrl_pools[K], L=L, eval_start=eval_start, strategies=strats, vol_window=vol_window, compute_turnover=False)

                # Tier 3 panel bootstrap with Top-K re-selection!
                block_lens_to_run = [12] if (smoke or K != 15) else [6, 12, 24]
                t3_store: Dict[int, Dict[str, np.ndarray]] = {}
                for bl in block_lens_to_run:
                    b_list = boot_idx_by_b[bl]
                    n_b = len(b_list)
                    d_boot = {s: np.empty(n_b, dtype=float) for s in strats}
                    for bi, bidx in enumerate(b_list):
                        R_star = R_TN[bidx, :]
                        sc_star = _panel_scores(R_star, sel_mode)
                        ep_star = np.sort(np.argsort(sc_star)[N - K:])[None, :]
                        u_s = rng.random((M_sub_t3, N))
                        ctrl_star = np.sort(np.argpartition(u_s, K, axis=1)[:, :K], axis=1)
                        all_sub = np.vstack([ep_star, ctrl_star])
                        res_s = _eval_strategies_on_subsets(R_star, all_sub, L=L, eval_start=eval_start, strategies=strats, vol_window=vol_window, compute_turnover=False)
                        for s in strats:
                            act = res_s[s][0]
                            g_ep_s = float(act[0].mean())
                            g_ctrl_s = float(act[1:].mean())
                            d_boot[s][bi] = (g_ep_s - g_ctrl_s) * 12.0 * 100.0
                    t3_store[bl] = d_boot

                for s in strats:
                    act_ep = ep_res[s][0][0]
                    act_ctrl_all = ctrl_res[s][0]
                    g_ep_m = float(act_ep.mean())
                    g_ctrl_draws = act_ctrl_all.mean(axis=1)
                    g_ctrl_m = float(g_ctrl_draws.mean())
                    d_m = g_ep_m - g_ctrl_m
                    d_ann = d_m * 12.0 * 100.0

                    t1_sd_ann = float(g_ctrl_draws.std(ddof=1) * 12.0 * 100.0)
                    t1_pct_rank = float(np.mean(g_ctrl_draws <= g_ep_m))
                    t1_d_draws = (g_ep_m - g_ctrl_draws) * 12.0 * 100.0
                    t1_lo, t1_hi = float(np.quantile(t1_d_draws, 0.025)), float(np.quantile(t1_d_draws, 0.975))

                    d_series = act_ep - act_ctrl_all.mean(axis=0)
                    _, nw_se_m, _ = newey_west_se(d_series, max_lag=6)
                    nw_se_ann = nw_se_m * 12.0 * 100.0
                    nw_t = d_m / nw_se_m if nw_se_m > 0 else 0.0
                    nw_p = float(2.0 * stats.norm.sf(abs(nw_t)))
                    t2_lo_m, t2_hi_m = circular_block_bootstrap_ci(
                        d_series, block_len=12, n_boot=B_t2, seed=int(rng.integers(1, 2**31 - 1))
                    )
                    t2_lo, t2_hi = float(t2_lo_m * 12.0 * 100.0), float(t2_hi_m * 12.0 * 100.0)
                    t2_width = t2_hi - t2_lo

                    for bl in block_lens_to_run:
                        db = t3_store[bl][s]
                        t3_mean = float(db.mean())
                        t3_se = float(db.std(ddof=1))
                        t3_lo, t3_hi = float(np.quantile(db, 0.025)), float(np.quantile(db, 0.975))
                        t3_width = t3_hi - t3_lo
                        p_pos = float(np.mean(db >= 0.0))
                        p_neg = float(np.mean(db <= 0.0))
                        t3_p = min(1.0, 2.0 * min(p_pos, p_neg))
                        rows.append({
                            "panel": panel_name, "selection_mode": sel_mode, "L": L, "K": K,
                            "strategy": s, "block_len": bl, "B_panel_boot": len(db),
                            "G_ep_ann_pct": g_ep_m * 12.0 * 100.0,
                            "G_ctrl_ann_pct": g_ctrl_m * 12.0 * 100.0,
                            "D_ann_pct": d_ann,
                            "tier1_pool_sd_ann_pct": t1_sd_ann,
                            "tier1_ep_pct_rank": t1_pct_rank,
                            "tier1_ci95_lo": t1_lo, "tier1_ci95_hi": t1_hi,
                            "tier2_nw_se_ann_pct": nw_se_ann,
                            "tier2_nw_t": nw_t, "tier2_nw_p": nw_p,
                            "tier2_boot_ci95_lo": t2_lo, "tier2_boot_ci95_hi": t2_hi,
                            "tier3_panel_boot_mean": t3_mean,
                            "tier3_panel_boot_se": t3_se,
                            "tier3_ci95_lo": t3_lo, "tier3_ci95_hi": t3_hi,
                            "tier3_p_two_sided": t3_p,
                            "tier3_vs_tier2_width_ratio": t3_width / max(t2_width, 1e-12),
                            "tier2_excludes_zero": (t2_lo > 0.0) or (t2_hi < 0.0),
                            "tier3_excludes_zero": (t3_lo > 0.0) or (t3_hi < 0.0),
                        })
            print(f"     [D2] {panel_name}/{sel_mode} done ({time.time()-t0:.1f}s)")

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "d2_kf49_three_tier_uncertainty.csv", index=False)
    b12 = df[df["block_len"] == 12]
    print(f"[D2] Three-tier uncertainty written ({len(df)} rows) in {time.time()-t0:.2f}s | median Tier3/Tier2 width ratio={b12['tier3_vs_tier2_width_ratio'].median():.2f}x")
    return df


# ---------------------------------------------------------------------------
# D.3: Known-Truth Bootstrap Coverage Calibration on Synthetic N=49, T=688 Panels
# ---------------------------------------------------------------------------
def run_d3_coverage_calibration(out_dir: Path, seed: int = 20261279, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    N, T, L = 49, 688, 3
    sigma = 0.055
    R_cal = 30 if smoke else 100
    B_t2 = 150 if smoke else 250
    B_t3 = 60 if smoke else 120
    M_ctrl = 40 if smoke else 60
    M_ctrl_t3 = 3 if smoke else 4

    configs = [
        ("M0_zero_drift", 0.0, 15),
        ("M1_kf49_drift", 0.004, 15),
        ("M1_kf49_drift", 0.004, 25),
    ]
    if smoke:
        configs = configs[:2]

    rows = []
    for label, sig_mu, K in configs:
        # 1. Anchor ground-truth unconditional E[D_s] using high-B independent panels
        B_truth = 4000 if smoke else 12000
        d_truth = {"L-MOM": [], "LO-MOM": []}
        chunk = 1000
        for start in range(0, B_truth, chunk):
            cb = min(chunk, B_truth - start)
            mu = rng.normal(0.0, sig_mu, size=(cb, N)) if sig_mu > 0 else np.zeros((cb, N))
            R = mu[:, :, None] + rng.normal(0.0, sigma, size=(cb, N, T))
            S = R.sum(axis=2)
            idx_ep = np.argpartition(S, N - K, axis=1)[:, N - K:]
            b_idx = np.arange(cb)[:, None]
            R_ep = R[b_idx, idx_ep, :]
            R_c = R[:, :K, :]
            cs_ep = np.concatenate([np.zeros((cb, K, 1)), np.cumsum(R_ep, axis=2)], axis=2)
            sig_ep = (cs_ep[:, :, L:T] - cs_ep[:, :, :T - L]) / L
            nxt_ep = R_ep[:, :, L:T]
            cs_c = np.concatenate([np.zeros((cb, K, 1)), np.cumsum(R_c, axis=2)], axis=2)
            sig_c = (cs_c[:, :, L:T] - cs_c[:, :, :T - L]) / L
            nxt_c = R_c[:, :, L:T]

            g_ep_lm = ((sig_ep - sig_ep.mean(axis=1, keepdims=True)) * nxt_ep).mean(axis=(1, 2))
            g_c_lm = ((sig_c - sig_c.mean(axis=1, keepdims=True)) * nxt_c).mean(axis=(1, 2))
            d_truth["L-MOM"].append((g_ep_lm - g_c_lm) * 1200.0)

            m_half = K // 2
            o_ep = np.argsort(sig_ep, axis=1)
            r_ep_s = np.take_along_axis(nxt_ep, o_ep, axis=1)
            g_ep_lo = (r_ep_s[:, K - m_half:, :].mean(axis=1) - nxt_ep.mean(axis=1)).mean(axis=1)
            o_c = np.argsort(sig_c, axis=1)
            r_c_s = np.take_along_axis(nxt_c, o_c, axis=1)
            g_c_lo = (r_c_s[:, K - m_half:, :].mean(axis=1) - nxt_c.mean(axis=1)).mean(axis=1)
            d_truth["LO-MOM"].append((g_ep_lo - g_c_lo) * 1200.0)

        truth_ann = {s: float(np.concatenate(d_truth[s]).mean()) for s in ["L-MOM", "LO-MOM"]}
        truth_se = {s: float(np.concatenate(d_truth[s]).std(ddof=1) / math.sqrt(B_truth)) for s in ["L-MOM", "LO-MOM"]}

        # 2. Simulate R_cal paths and evaluate coverage of NW, Tier-2 block boot, and Tier-3 panel re-selection boot
        stats_acc = {
            s: {"cov_nw": 0, "cov_t2": 0, "cov_t3": 0, "w_nw": [], "w_t2": [], "w_t3": [], "pt": [], "t3_mean": []}
            for s in ["L-MOM", "LO-MOM"]
        }
        m_half = K // 2
        b_range = np.arange(B_t3)[:, None]
        n_blocks_t3 = (T + 11) // 12
        offsets_12 = np.arange(12)[None, None, :]

        for _ in range(R_cal):
            mu = rng.normal(0.0, sig_mu, size=(1, N)) if sig_mu > 0 else np.zeros((1, N))
            R_TN = mu + rng.normal(0.0, sigma, size=(T, N))
            sc = R_TN.sum(axis=0)
            ep_idx = np.sort(np.argsort(sc)[N - K:])[None, :]
            u = rng.random((M_ctrl, N))
            c_idx = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)
            res = _eval_strategies_on_subsets(R_TN, np.vstack([ep_idx, c_idx]), L=L, eval_start=L, strategies=["L-MOM", "LO-MOM"], compute_turnover=False)

            # Vectorized Tier 3 panel re-selection bootstrap across all B_t3 resampled panels at once!
            starts = rng.integers(0, T, size=(B_t3, n_blocks_t3))
            bidx = ((starts[:, :, None] + offsets_12) % T).reshape(B_t3, -1)[:, :T]  # (B_t3, T)
            R_boot = R_TN[bidx, :]  # (B_t3, T, N)
            sc_boot = R_boot.sum(axis=1)  # (B_t3, N)
            ep_boot_idx = np.argpartition(sc_boot, N - K, axis=1)[:, N - K:]  # (B_t3, K)
            # Gather R_ep_boot: (B_t3, T, K)
            R_ep_b = np.take_along_axis(R_boot, ep_boot_idx[:, None, :], axis=2)

            # Compute rolling L=3 on R_ep_b: (B_t3, T-L, K)
            cs_ep = np.concatenate([np.zeros((B_t3, 1, K)), np.cumsum(R_ep_b, axis=1)], axis=1)
            sig_ep_b = (cs_ep[:, L:T, :] - cs_ep[:, :T - L, :]) / float(L)
            nxt_ep_b = R_ep_b[:, L:T, :]
            g_ep_lm_b = ((sig_ep_b - sig_ep_b.mean(axis=2, keepdims=True)) * nxt_ep_b).mean(axis=(1, 2))
            ord_ep_b = np.argsort(sig_ep_b, axis=2)
            r_ep_s_b = np.take_along_axis(nxt_ep_b, ord_ep_b, axis=2)
            g_ep_lo_b = (r_ep_s_b[:, :, K - m_half:].mean(axis=2) - nxt_ep_b.mean(axis=2)).mean(axis=1)

            # Control across M_ctrl_t3 random K-subsets per bootstrap replicate
            g_c_lm_acc = np.zeros(B_t3, dtype=float)
            g_c_lo_acc = np.zeros(B_t3, dtype=float)
            for _mc in range(M_ctrl_t3):
                u_c = rng.random((B_t3, N))
                c_b_idx = np.argpartition(u_c, K, axis=1)[:, :K]
                R_c_b = np.take_along_axis(R_boot, c_b_idx[:, None, :], axis=2)
                cs_c = np.concatenate([np.zeros((B_t3, 1, K)), np.cumsum(R_c_b, axis=1)], axis=1)
                sig_c_b = (cs_c[:, L:T, :] - cs_c[:, :T - L, :]) / float(L)
                nxt_c_b = R_c_b[:, L:T, :]
                g_c_lm_acc += ((sig_c_b - sig_c_b.mean(axis=2, keepdims=True)) * nxt_c_b).mean(axis=(1, 2))
                ord_c_b = np.argsort(sig_c_b, axis=2)
                r_c_s_b = np.take_along_axis(nxt_c_b, ord_c_b, axis=2)
                g_c_lo_acc += (r_c_s_b[:, :, K - m_half:].mean(axis=2) - nxt_c_b.mean(axis=2)).mean(axis=1)
            t3_draws = {
                "L-MOM": (g_ep_lm_b - g_c_lm_acc / M_ctrl_t3) * 1200.0,
                "LO-MOM": (g_ep_lo_b - g_c_lo_acc / M_ctrl_t3) * 1200.0,
            }

            for s in ["L-MOM", "LO-MOM"]:
                act = res[s][0]
                d_ser = act[0] - act[1:].mean(axis=0)
                d_hat = float(d_ser.mean()) * 1200.0
                _, nw_se_raw, _ = newey_west_se(d_ser, max_lag=6)
                nw_se = nw_se_raw * 1200.0
                nw_lo, nw_hi = d_hat - 1.96 * nw_se, d_hat + 1.96 * nw_se
                t2_lo_m, t2_hi_m = circular_block_bootstrap_ci(
                    d_ser, block_len=12, n_boot=B_t2, seed=int(rng.integers(1, 2**31 - 1))
                )
                t2_lo, t2_hi = t2_lo_m * 1200.0, t2_hi_m * 1200.0
                t3_lo, t3_hi = float(np.quantile(t3_draws[s], 0.025)), float(np.quantile(t3_draws[s], 0.975))

                tr = truth_ann[s]
                st = stats_acc[s]
                st["cov_nw"] += int(nw_lo <= tr <= nw_hi)
                st["cov_t2"] += int(t2_lo <= tr <= t2_hi)
                st["cov_t3"] += int(t3_lo <= tr <= t3_hi)
                st["w_nw"].append(nw_hi - nw_lo)
                st["w_t2"].append(t2_hi - t2_lo)
                st["w_t3"].append(t3_hi - t3_lo)
                st["pt"].append(d_hat)
                st["t3_mean"].append(float(t3_draws[s].mean()))
        print(f"     [D3] {label} K={K} done ({time.time()-t0:.1f}s)")

        for s in ["L-MOM", "LO-MOM"]:
            st = stats_acc[s]
            rows.append({
                "dgp": label, "N": N, "T": T, "L": L, "K": K, "sig_mu": sig_mu, "sigma": sigma,
                "strategy": s, "R_cal": R_cal,
                "true_D_ann_pct": truth_ann[s], "true_D_mc_se": truth_se[s],
                "mean_point_est": float(np.mean(st["pt"])),
                "mean_tier3_boot_center": float(np.mean(st["t3_mean"])),
                "tier3_center_bias": float(np.mean(st["t3_mean"]) - truth_ann[s]),
                "cov95_tier2_nw": st["cov_nw"] / R_cal,
                "cov95_tier2_block_boot": st["cov_t2"] / R_cal,
                "cov95_tier3_panel_reselect": st["cov_t3"] / R_cal,
                "mean_width_nw": float(np.mean(st["w_nw"])),
                "mean_width_tier2_boot": float(np.mean(st["w_t2"])),
                "mean_width_tier3_panel": float(np.mean(st["w_t3"])),
                "width_ratio_t3_over_t2": float(np.mean(st["w_t3"]) / max(np.mean(st["w_t2"]), 1e-12)),
            })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "d3_bootstrap_coverage_calibration.csv", index=False)
    print(f"[D3] Coverage calibration done ({len(df)} rows) in {time.time()-t0:.2f}s")
    print(df[["dgp", "K", "strategy", "true_D_ann_pct", "cov95_tier2_nw", "cov95_tier2_block_boot", "cov95_tier3_panel_reselect", "width_ratio_t3_over_t2"]].to_string(index=False))
    return df


# ---------------------------------------------------------------------------
# D.4: Strictly Paired 4-Mode Comparison on Common Calendar (1997-01..2026-10)
# ---------------------------------------------------------------------------
def run_d4_paired_selection_modes(
    panels: Dict[str, pd.DataFrame],
    out_dir: Path,
    seed: int = 20261283,
    smoke: bool = False,
) -> pd.DataFrame:
    """
    Identical evaluation window (1997-01..2026-10, 358 months), identical 12-month pre-eval warm-up
    (1996-01..1996-12) so L=3, L=12, and 12-month IVOL align identically, and identical turnover & TC (0, 10, 30 bps):
      1. full_sum (Ex-Post full 1969-2026 sum)
      2. full_compound (Ex-Post full 1969-2026 compounding)
      3. fixed_formation_pseudo_oos (Historical Split: 1969-07..1996-12 compound -> 1997-01..2026-10 eval)
      4. rolling_formation_pseudo_oos (Historical Rolling: prior 120m compound -> next 60m eval, updated every 60m)
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    M_pool = 400 if smoke else 2000
    K_list = [15, 25] if smoke else [10, 15, 25]
    L_list = [3] if smoke else [3, 12]
    tc_list = [0.0, 10.0] if smoke else [0.0, 10.0, 30.0]
    strats = ["L-MOM", "LO-MOM", "LO-REV", "IVOL"]

    rows = []
    for panel_name, df_ret in panels.items():
        dates = df_ret.index
        # Common evaluation start: 1997-01 (index eval_idx_full); warm-up starts 12m earlier (1996-01)
        idx_eval0 = int(np.where(dates >= "1997-01")[0][0])
        idx_warm0 = idx_eval0 - 12
        R_full = df_ret.to_numpy(dtype=float)  # (T_full, 49)
        R_eval_block = R_full[idx_warm0:, :]   # first 12 rows = warm-up, remaining T_eval = 1997-01..2026-10
        T_eval = R_eval_block.shape[0] - 12
        N = R_full.shape[1]

        # Precompute fixed pools
        sc_full_sum = _panel_scores(R_full, "sum")
        sc_full_comp = _panel_scores(R_full, "compound")
        sc_fixed_form = _panel_scores(R_full[:idx_eval0, :], "compound")  # strictly <= 1996-12!

        # Rolling 10y (120m) formation -> 5y (60m) eval windows covering [0, T_eval)
        roll_windows = []
        pos = 0
        while pos < T_eval:
            end_pos = min(T_eval, pos + 60)
            abs_start = idx_eval0 + pos
            sc_roll = _panel_scores(R_full[abs_start - 120:abs_start, :], "compound")
            roll_windows.append((pos, end_pos, sc_roll))
            pos = end_pos

        for K in K_list:
            u = rng.random((M_pool, N))
            ctrl_idx = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)

            ep_pools = {
                "full_sum": np.sort(np.argsort(sc_full_sum)[N - K:])[None, :],
                "full_compound": np.sort(np.argsort(sc_full_comp)[N - K:])[None, :],
                "fixed_formation_pseudo_oos": np.sort(np.argsort(sc_fixed_form)[N - K:])[None, :],
            }

            for L in L_list:
                for tc_bps in tc_list:
                    # Evaluate control once per (K, L, tc)
                    ctrl_res = _eval_strategies_on_subsets(
                        R_eval_block, ctrl_idx, L=L, eval_start=12, strategies=strats, vol_window=12, tc_bps=tc_bps
                    )

                    # 1-3: static pool modes
                    for mode_name, ep_i in ep_pools.items():
                        ep_res = _eval_strategies_on_subsets(
                            R_eval_block, ep_i, L=L, eval_start=12, strategies=strats, vol_window=12, tc_bps=tc_bps
                        )
                        for s in strats:
                            act_ep, to_ep = ep_res[s][0][0], float(ep_res[s][1][0])
                            act_c_all, to_c = ctrl_res[s][0], float(ctrl_res[s][1].mean())
                            d_ser = act_ep - act_c_all.mean(axis=0)
                            d_m = float(d_ser.mean())
                            _, nw_se_m, _ = newey_west_se(d_ser, max_lag=6)
                            nw_t = d_m / nw_se_m if nw_se_m > 0 else 0.0
                            nw_p = float(2.0 * stats.norm.sf(abs(nw_t)))
                            rows.append({
                                "panel": panel_name, "eval_start": str(dates[idx_eval0]), "eval_end": str(dates[-1]),
                                "n_eval_months": T_eval, "warmup_months": 12,
                                "selection_mode": mode_name,
                                "evidence_label": "EX_POST_FULL" if mode_name.startswith("full_") else "HISTORICAL_SPLIT_PSEUDO_OOS",
                                "K": K, "L": L, "tc_bps": tc_bps, "strategy": s,
                                "G_ep_ann_pct": float(act_ep.mean()) * 1200.0,
                                "G_ctrl_ann_pct": float(act_c_all.mean()) * 1200.0,
                                "D_ann_pct": d_m * 1200.0,
                                "nw_se_ann_pct": nw_se_m * 1200.0,
                                "nw_t": nw_t, "nw_p": nw_p,
                                "pool_ep_pct_rank": float(np.mean(act_c_all.mean(axis=1) <= act_ep.mean())),
                                "TO_ep_monthly": to_ep, "TO_ctrl_monthly": to_c,
                            })

                    # 4: rolling_formation_pseudo_oos (stitched non-overlapping 60m windows!)
                    roll_act_by_s = {s: np.empty(T_eval, dtype=float) for s in strats}
                    roll_to_by_s = {s: [] for s in strats}
                    for w_start, w_end, sc_r in roll_windows:
                        ep_r = np.sort(np.argsort(sc_r)[N - K:])[None, :]
                        # Slice with 12m pre-window warm-up
                        R_win = R_eval_block[w_start:w_end + 12, :]
                        res_w = _eval_strategies_on_subsets(
                            R_win, ep_r, L=L, eval_start=12, strategies=strats, vol_window=12, tc_bps=tc_bps
                        )
                        for s in strats:
                            roll_act_by_s[s][w_start:w_end] = res_w[s][0][0]
                            roll_to_by_s[s].append(float(res_w[s][1][0]))

                    for s in strats:
                        act_ep = roll_act_by_s[s]
                        to_ep = float(np.mean(roll_to_by_s[s]))
                        act_c_all, to_c = ctrl_res[s][0], float(ctrl_res[s][1].mean())
                        d_ser = act_ep - act_c_all.mean(axis=0)
                        d_m = float(d_ser.mean())
                        _, nw_se_m, _ = newey_west_se(d_ser, max_lag=6)
                        nw_t = d_m / nw_se_m if nw_se_m > 0 else 0.0
                        nw_p = float(2.0 * stats.norm.sf(abs(nw_t)))
                        rows.append({
                            "panel": panel_name, "eval_start": str(dates[idx_eval0]), "eval_end": str(dates[-1]),
                            "n_eval_months": T_eval, "warmup_months": 12,
                            "selection_mode": "rolling_formation_pseudo_oos",
                            "evidence_label": "HISTORICAL_ROLLING_PSEUDO_OOS",
                            "K": K, "L": L, "tc_bps": tc_bps, "strategy": s,
                            "G_ep_ann_pct": float(act_ep.mean()) * 1200.0,
                            "G_ctrl_ann_pct": float(act_c_all.mean()) * 1200.0,
                            "D_ann_pct": d_m * 1200.0,
                            "nw_se_ann_pct": nw_se_m * 1200.0,
                            "nw_t": nw_t, "nw_p": nw_p,
                            "pool_ep_pct_rank": float(np.mean(act_c_all.mean(axis=1) <= act_ep.mean())),
                            "TO_ep_monthly": to_ep, "TO_ctrl_monthly": to_c,
                        })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "d4_kf49_paired_selection_modes.csv", index=False)
    print(f"[D4] Paired 4-mode selection comparison written ({len(df)} rows) in {time.time()-t0:.2f}s")
    return df


# ---------------------------------------------------------------------------
# D.5: Bounded Lognormal Compounding Extension (Proposition 7)
# ---------------------------------------------------------------------------
def run_d5_bounded_compounding(out_dir: Path, seed: int = 20261289, smoke: bool = False) -> pd.DataFrame:
    """
    Valid bounded simple returns R_{i,t} = exp(mu_i + sigma_i * eps_{i,t}) - 1 > -1.
    Tests homoskedastic & heteroskedastic (equal-arithmetic-mean Jensen drag vs equal-log-mean)
    under both compound and arithmetic sum ex-post selection!
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    N, K, L = 49, 15, 3
    B = 400 if smoke else 2500
    T_list = [12, 120] if smoke else [12, 60, 240]
    strats = ["L-MOM", "LO-MOM", "IVOL"]

    scenarios = [
        ("Homosk_M0", "homosk", 0.0, 0.055, False),
        ("Homosk_M1", "homosk", 0.004, 0.055, False),
        ("Hetero_EqualArithMean_JensenDrag", "hetero", 0.0, 0.0, True),
        ("Hetero_EqualLogMean", "hetero", 0.0, 0.0, False),
    ]

    rows = []
    for sc_name, kind, sig_mu, sig0, eq_arith in scenarios:
        for T in T_list:
            acc = {(sel, s): [] for sel in ["compound", "sum"] for s in strats}
            vol_diff_acc = {"compound": [], "sum": []}
            for _ in range(B):
                if kind == "homosk":
                    sig = np.full(N, sig0)
                    base_mu = np.log(1.008) - 0.5 * sig0**2
                    mu_log = base_mu + (rng.normal(0.0, sig_mu, size=N) if sig_mu > 0 else np.zeros(N))
                else:
                    # Equal mix of low-vol (0.03) and high-vol (0.10) industries
                    sig = np.where(rng.random(N) < 0.5, 0.03, 0.10)
                    if eq_arith:
                        # Equal arithmetic expected simple return E[R]=0.008 -> mu_log = ln(1.008) - 0.5*sig^2
                        mu_log = np.log(1.008) - 0.5 * sig**2
                    else:
                        # Equal log drift mu_log = 0.008 -> high-vol has HIGHER arithmetic mean!
                        mu_log = np.full(N, 0.008)

                r_log = mu_log[None, :] + rng.normal(0.0, 1.0, size=(T, N)) * sig[None, :]
                R_TN = np.expm1(r_log)  # strictly > -1 always!

                ep_comp = np.sort(np.argsort(r_log.sum(axis=0))[N - K:])[None, :]
                ep_sum = np.sort(np.argsort(R_TN.sum(axis=0))[N - K:])[None, :]
                ctrl = np.arange(K)[None, :]  # i.i.d. exchangeable assets!

                vol_diff_acc["compound"].append(float(sig[ep_comp[0]].mean() - sig[ctrl[0]].mean()))
                vol_diff_acc["sum"].append(float(sig[ep_sum[0]].mean() - sig[ctrl[0]].mean()))

                res = _eval_strategies_on_subsets(
                    R_TN, np.vstack([ep_comp, ep_sum, ctrl]), L=L, eval_start=L, strategies=strats, vol_window=L, compute_turnover=False
                )
                for s in strats:
                    act = res[s][0]
                    g_comp = float(act[0].mean())
                    g_sum = float(act[1].mean())
                    g_ctrl = float(act[2].mean())
                    acc[("compound", s)].append((g_comp - g_ctrl) * 1200.0)
                    acc[("sum", s)].append((g_sum - g_ctrl) * 1200.0)

            for sel in ["compound", "sum"]:
                vdiff = float(np.mean(vol_diff_acc[sel]))
                for s in strats:
                    arr = np.asarray(acc[(sel, s)], dtype=float)
                    m_val = float(arr.mean())
                    se_val = float(arr.std(ddof=1) / math.sqrt(len(arr)))
                    rows.append({
                        "scenario": sc_name, "N": N, "K": K, "T": T, "L": L, "B": B,
                        "selection_mode": sel, "strategy": s,
                        "selected_minus_ctrl_sigma": vdiff,
                        "D_ann_pct": m_val, "D_se_ann_pct": se_val,
                        "t_stat": m_val / se_val if se_val > 0 else 0.0,
                        "ci95_lo": m_val - 1.96 * se_val,
                        "ci95_hi": m_val + 1.96 * se_val,
                    })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "d5_bounded_compounding_extension.csv", index=False)
    print(f"[D5] Bounded lognormal compounding extension written ({len(df)} rows) in {time.time()-t0:.2f}s")
    print(df[df["T"] == max(T_list)][["scenario", "selection_mode", "strategy", "selected_minus_ctrl_sigma", "D_ann_pct", "t_stat"]].to_string(index=False))
    return df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=str, default="results-v2/tables")
    parser.add_argument("--stages", type=str, default="all", help="Comma-separated stages from d1,d2,d3,d4,d5 or 'all'")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    stage_set = {"d1", "d2", "d3", "d4", "d5"} if args.stages == "all" else set(s.strip().lower() for s in args.stages.split(","))

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = out_dir.parent / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    t_all = time.time()
    d1_stats = run_d1_holm_audit(out_dir) if "d1" in stage_set else {}

    import yaml
    kf_cfg = yaml.safe_load(Path("configs/exp_empirical_kf49.yaml").read_text(encoding="utf-8"))
    kf_cfg["output_dir"] = str(log_dir)
    kf_manifest = fetch_and_prepare_kf49(kf_cfg)

    def _load_balanced(csv_path: Path) -> pd.DataFrame:
        df_raw = pd.read_csv(csv_path, index_col=0)
        df_raw.index = df_raw.index.astype(str).str.slice(0, 7)  # YYYY-MM
        df_bal = df_raw.loc["1969-07":].copy()
        assert not df_bal.isna().any().any(), f"Unexpected NaNs in balanced panel {csv_path}"
        return df_bal

    panels = {
        "KF49_VW": _load_balanced(Path(kf_cfg["processed_dir"]) / "kf49_vw_monthly.csv"),
        "KF49_EW": _load_balanced(Path(kf_cfg["processed_dir"]) / "kf49_ew_monthly.csv"),
    }

    counts = {}
    if "d2" in stage_set:
        counts["d2"] = len(run_d2_three_tier_uncertainty(panels, out_dir, smoke=args.smoke))
    if "d3" in stage_set:
        counts["d3"] = len(run_d3_coverage_calibration(out_dir, smoke=args.smoke))
    if "d4" in stage_set:
        counts["d4"] = len(run_d4_paired_selection_modes(panels, out_dir, smoke=args.smoke))
    if "d5" in stage_set:
        counts["d5"] = len(run_d5_bounded_compounding(out_dir, smoke=args.smoke))

    summary = {
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "stages": sorted(stage_set),
        "smoke": args.smoke,
        "elapsed_s": round(time.time() - t_all, 2),
        "kf49_archive_sha256": kf_manifest["archive_sha256"],
        "d1_holm_audit": d1_stats,
        "row_counts": counts,
    }
    (log_dir / "wp_d_empirical_v2_run.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[WP-D DONE] Stages={sorted(stage_set)} | Total elapsed: {summary['elapsed_s']}s")


if __name__ == "__main__":
    main()
