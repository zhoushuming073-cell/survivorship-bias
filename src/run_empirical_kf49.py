"""
Work Package D: Public-Data Empirical Validation on Kenneth French 49 Industry Portfolios
+ Structured RQ4 Real-Market Data Feasibility Audit.

Strictly separates:
  1. Pool-sampling uncertainty on the fixed historical market path (2,000 random K-of-49 draws)
  2. Time-series uncertainty of the monthly active-return difference series (Newey-West HAC & block bootstrap)
  3. Ex-post full-sample selection vs Formation-only out-of-sample selection on identical evaluation calendar
  4. Scope boundary: 49 industry portfolios test EX-POST SELECTION only, NOT real-market stock/fund survivorship bias.

Usage:
    PYTHONPATH=. python3 -m src.run_empirical_kf49 --config configs/exp_empirical_kf49.yaml
"""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import yaml
from scipy import stats

from src.fetch_kf49 import fetch_and_prepare_kf49
from src.selection import compute_full_period_score
from src.strategies import compute_rolling_signals, evaluate_strategies_on_pool
from src.metrics import newey_west_se, circular_block_bootstrap_ci, holm_bonferroni


STRATS_EMP = ["EW", "L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"]


def _apply_tc_from_gross_dw(
    base_res: Dict[str, Dict[str, np.ndarray]],
    strats: List[str],
    tc_bps: float,
) -> Dict[str, Dict[str, np.ndarray]]:
    """Derive exact net returns and active returns for any tc_bps from precomputed gross + dw_l1."""
    if tc_bps == 0.0:
        return base_res
    tc_rate = tc_bps / 1e4
    ew_net = base_res["EW"]["period_gross"] - tc_rate * base_res["EW"]["period_dw_l1"]
    ew_mean = ew_net.mean(axis=1)
    out: Dict[str, Dict[str, np.ndarray]] = {}
    for s in strats:
        if s not in base_res:
            continue
        r_net = base_res[s]["period_gross"] - tc_rate * base_res[s]["period_dw_l1"]
        act = r_net - ew_net
        out[s] = {
            "mean_ret": r_net.mean(axis=1),
            "mean_ew": ew_mean,
            "G": act.mean(axis=1),
            "period_active": act,
            "mean_turnover": base_res[s]["mean_turnover"],
        }
    return out


def _eval_single_subperiod(
    df_ret: pd.DataFrame,
    panel_label: str,
    period_name: str,
    K_list: List[int],
    L_list: List[int],
    tc_bps_list: List[float],
    sel_modes: List[str],
    n_draws: int,
    nw_lags: int,
    boot_len: int,
    boot_n: int,
    seed: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Evaluate Ex-Post Top-K vs Random K-of-49 Control on a clean balanced DataFrame (T x 49)."""
    rng = np.random.default_rng(seed)
    N = df_ret.shape[1]
    T = df_ret.shape[0]
    R_mat = df_ret.to_numpy().T  # (N, T)
    R_1 = R_mat[None, :, :]  # (1, N, T)

    # Precompute ex-post scores per selection mode and random control indices per K (shared across sel_modes & L!)
    scores_by_mode = {m: compute_full_period_score(R_1, mode=m)[0] for m in sel_modes}
    idx_ctrl_by_K: Dict[int, np.ndarray] = {}
    for K in K_list:
        K = int(K)
        if K < N:
            u = rng.random((n_draws, N))
            idx_ctrl_by_K[K] = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)

    rows = []
    rev_rows = []

    for L in L_list:
        L = int(L)
        strats = [s for s in STRATS_EMP if not (s == "IVOL" and L < 2)]
        # Precompute rolling signals ONCE on the 49 industries!
        sig_49, vol_49 = compute_rolling_signals(R_mat, L=L, skip=0, need_vol=(L >= 2))
        need_tc_sweep = (L == 3) and any(float(tc) > 0.0 for tc in tc_bps_list)

        for K in K_list:
            K = int(K)
            # Evaluate random control pool ONCE per (K, L) — independent of sel_mode & tc_bps!
            if K == N:
                res_ct_base = evaluate_strategies_on_pool(
                    R_1,
                    strats,
                    L=L,
                    tc_bps=0.0,
                    compute_turnover=True,
                    precomputed_sig=sig_49[None, :, :],
                    precomputed_vol=(vol_49[None, :, :] if vol_49 is not None else None),
                    return_gross_and_dw=need_tc_sweep,
                )
            else:
                idx_ctrl = idx_ctrl_by_K[K]
                R_ctrl = R_mat[idx_ctrl, :]
                res_ct_base = evaluate_strategies_on_pool(
                    R_ctrl,
                    strats,
                    L=L,
                    tc_bps=0.0,
                    compute_turnover=need_tc_sweep,
                    precomputed_sig=sig_49[idx_ctrl],
                    precomputed_vol=(vol_49[idx_ctrl] if vol_49 is not None else None),
                    return_gross_and_dw=need_tc_sweep,
                )

            for sel_mode in sel_modes:
                if sel_mode == "sum" and L != 3:
                    continue
                scores = scores_by_mode[sel_mode]
                idx_ep = np.sort(np.argpartition(scores, N - K)[N - K :]) if K < N else np.arange(N)
                R_ep = R_mat[idx_ep, :][None, :, :]
                res_ep_base = evaluate_strategies_on_pool(
                    R_ep,
                    strats,
                    L=L,
                    tc_bps=0.0,
                    compute_turnover=True,
                    precomputed_sig=sig_49[idx_ep][None, :, :],
                    precomputed_vol=(vol_49[idx_ep][None, :, :] if vol_49 is not None else None),
                    return_gross_and_dw=need_tc_sweep,
                )

                for tc_bps in tc_bps_list:
                    tc_bps = float(tc_bps)
                    if sel_mode == "sum" and tc_bps != 0.0:
                        continue
                    if tc_bps > 0.0 and L != 3:
                        continue

                    res_ep = _apply_tc_from_gross_dw(res_ep_base, strats, tc_bps)
                    res_ct = _apply_tc_from_gross_dw(res_ct_base, strats, tc_bps)

                    for s in strats:
                        if s == "EW":
                            continue
                        a_ep = float(res_ep[s]["mean_ret"][0])
                        b_ep = float(res_ep[s]["mean_ew"][0])
                        g_ep = float(res_ep[s]["G"][0])
                        g_ep_ts = res_ep[s]["period_active"][0]  # (T_eval,)

                        c_ct_draws = res_ct[s]["mean_ret"]
                        d_ct_draws = res_ct[s]["mean_ew"]
                        g_ct_draws = res_ct[s]["G"]
                        g_ct_ts_mean = res_ct[s]["period_active"].mean(axis=0)

                        g_ct_mean = float(g_ct_draws.mean())
                        d_mean = g_ep - g_ct_mean
                        # Pool-sampling uncertainty on the FIXED historical path
                        if K < N:
                            ctrl_draw_sd = float(g_ct_draws.std(ddof=1))
                            ctrl_q025, ctrl_q975 = np.percentile(g_ct_draws, [2.5, 97.5])
                            ep_pct_rank = float(np.mean(g_ct_draws <= g_ep))
                        else:
                            ctrl_draw_sd = 0.0
                            ctrl_q025, ctrl_q975 = g_ep, g_ep
                            ep_pct_rank = 1.0

                        # Time-series uncertainty of d_t = g_ep,t - mean_draw(g_ctrl,t)
                        d_ts = g_ep_ts - g_ct_ts_mean
                        if K == N:
                            nw_se, nw_t, boot_lo, boot_hi = 0.0, 0.0, 0.0, 0.0
                        else:
                            _, nw_se, nw_t = newey_west_se(d_ts, max_lag=nw_lags)
                            boot_lo, boot_hi = circular_block_bootstrap_ci(
                                d_ts, block_len=boot_len, n_boot=boot_n, seed=seed + K * 17 + L
                            )

                        tie_tol = 1e-12
                        pop_g_flip = bool((g_ep * g_ct_mean < 0.0) and abs(g_ep) > tie_tol and abs(g_ct_mean) > tie_tol)
                        draw_g_flip = (
                            0.0
                            if K == N
                            else float(np.mean((g_ep * g_ct_draws < 0.0) & (np.abs(g_ct_draws) > tie_tol)))
                        )

                        to_ct_val = float(np.nanmean(res_ct[s]["mean_turnover"])) if np.isfinite(res_ct[s]["mean_turnover"]).any() else np.nan
                        rows.append({
                            "panel": panel_label,
                            "period": period_name,
                            "start_date": df_ret.index.min().strftime("%Y-%m"),
                            "end_date": df_ret.index.max().strftime("%Y-%m"),
                            "n_months": T,
                            "n_eval_months": T - L,
                            "selection_mode": sel_mode,
                            "N": N,
                            "K": K,
                            "q_ratio": K / N,
                            "L": L,
                            "tc_bps": tc_bps,
                            "strategy": s,
                            "A_strat_ep": a_ep,
                            "B_ew_ep": b_ep,
                            "G_ep": g_ep,
                            "C_strat_ctrl_mean": float(c_ct_draws.mean()),
                            "D_ew_ctrl_mean": float(d_ct_draws.mean()),
                            "G_ctrl_draw_mean": g_ct_mean,
                            "D_mean_monthly": d_mean,
                            "D_mean_ann_pct": d_mean * 12.0 * 100.0,
                            "pool_ctrl_draw_sd": ctrl_draw_sd,
                            "pool_ctrl_q025": float(ctrl_q025),
                            "pool_ctrl_q975": float(ctrl_q975),
                            "pool_ep_pct_rank": ep_pct_rank,
                            "ts_nw_se": nw_se,
                            "ts_nw_tstat": nw_t,
                            "ts_boot_ci95_lo": boot_lo,
                            "ts_boot_ci95_hi": boot_hi,
                            "pop_G_sign_flip": pop_g_flip,
                            "draw_G_flip_rate": draw_g_flip,
                            "TO_ep": float(res_ep[s]["mean_turnover"][0]),
                            "TO_ctrl_mean": to_ct_val,
                        })

                    # Rank reversals on primary L in (3, 6), tc=0, compound
                    if sel_mode == "compound" and tc_bps == 0.0 and L in (3, 6):
                        pairs = [("L-MOM", "L-REV"), ("LO-MOM", "EW"), ("LO-TOPQ", "EW"), ("POS-MOM", "EW")]
                        if L >= 2:
                            pairs.extend([("LO-MOM", "IVOL"), ("LO-REV", "IVOL"), ("LO-TOPQ", "IVOL"), ("POS-MOM", "IVOL")])
                        for s1, s2 in pairs:
                            d_ep_pair = float(res_ep[s1]["G"][0] - res_ep[s2]["G"][0])
                            d_ct_draws_pair = res_ct[s1]["G"] - res_ct[s2]["G"]
                            d_ct_mean_pair = float(d_ct_draws_pair.mean())
                            tie = (abs(d_ep_pair) <= 1e-12) | (np.abs(d_ct_draws_pair) <= 1e-12)
                            rev_draw = ((d_ep_pair * d_ct_draws_pair) < 0.0) & (~tie)
                            pop_rev = bool((d_ep_pair * d_ct_mean_pair < 0.0) and abs(d_ep_pair) > 1e-12 and abs(d_ct_mean_pair) > 1e-12)
                            rev_rows.append({
                                "panel": panel_label,
                                "period": period_name,
                                "K": K,
                                "L": L,
                                "pair": f"{s1} vs {s2}",
                                "is_mechanical_mirror": set([s1, s2]) == {"L-MOM", "L-REV"},
                                "diff_ctrl_mean": d_ct_mean_pair,
                                "diff_ep": d_ep_pair,
                                "pop_strict_reversal": pop_rev,
                                "draw_strict_rev_rate": 0.0 if K == N else float(rev_draw.mean()),
                                "draw_tie_rate": float(tie.mean()),
                            })

    return pd.DataFrame(rows), pd.DataFrame(rev_rows)


def _eval_formation_vs_expost_oos(
    df_ret: pd.DataFrame,
    panel_label: str,
    form_start: str,
    form_end: str,
    eval_start: str,
    eval_end: str,
    K_list: List[int],
    L: int,
    n_draws: int,
    nw_lags: int,
    boot_len: int,
    boot_n: int,
    seed: int,
) -> pd.DataFrame:
    """
    Out-of-sample formation-only control on identical evaluation calendar [eval_start, eval_end]:
      1) U_form   : Top-K selected ONLY using formation period [form_start, form_end] (NO look-ahead in eval!)
      2) U_expost : Top-K selected using evaluation period [eval_start, eval_end] (EX-POST look-ahead!)
      3) U_ctrl   : Random K-of-49 control pools on [eval_start, eval_end]
    All three are evaluated on the EXACT SAME calendar [eval_start, eval_end].
    """
    rng = np.random.default_rng(seed + 777)
    df_form = df_ret.loc[form_start:form_end]
    df_eval = df_ret.loc[eval_start:eval_end]
    N = df_eval.shape[1]
    R_form = df_form.to_numpy().T[None, :, :]
    R_eval_mat = df_eval.to_numpy().T
    R_eval_1 = R_eval_mat[None, :, :]

    sc_form = compute_full_period_score(R_form, mode="compound")[0]
    sc_eval = compute_full_period_score(R_eval_1, mode="compound")[0]
    sig_49, vol_49 = compute_rolling_signals(R_eval_mat, L=L, skip=0, need_vol=(L >= 2))

    strats = [s for s in STRATS_EMP if not (s == "IVOL" and L < 2)]
    rows = []

    for K in K_list:
        K = int(K)
        if K == N:
            continue
        idx_form = np.sort(np.argpartition(sc_form, N - K)[N - K :])
        idx_ep = np.sort(np.argpartition(sc_eval, N - K)[N - K :])
        overlap = len(set(idx_form.tolist()) & set(idx_ep.tolist()))

        u = rng.random((n_draws, N))
        idx_ctrl = np.sort(np.argpartition(u, K, axis=1)[:, :K], axis=1)

        res_form = evaluate_strategies_on_pool(
            R_eval_mat[idx_form, :][None, :, :], strats, L=L, compute_turnover=False,
            precomputed_sig=sig_49[idx_form][None, :, :],
            precomputed_vol=(vol_49[idx_form][None, :, :] if vol_49 is not None else None),
        )
        res_ep = evaluate_strategies_on_pool(
            R_eval_mat[idx_ep, :][None, :, :], strats, L=L, compute_turnover=False,
            precomputed_sig=sig_49[idx_ep][None, :, :],
            precomputed_vol=(vol_49[idx_ep][None, :, :] if vol_49 is not None else None),
        )
        res_ct = evaluate_strategies_on_pool(
            R_eval_mat[idx_ctrl, :], strats, L=L, compute_turnover=False,
            precomputed_sig=sig_49[idx_ctrl],
            precomputed_vol=(vol_49[idx_ctrl] if vol_49 is not None else None),
        )

        for s in strats:
            if s == "EW":
                continue
            g_form = float(res_form[s]["G"][0])
            g_ep = float(res_ep[s]["G"][0])
            g_ct_mean = float(res_ct[s]["G"].mean())
            g_ct_ts = res_ct[s]["period_active"].mean(axis=0)

            d_form_vs_ctrl = g_form - g_ct_mean
            d_ep_vs_ctrl = g_ep - g_ct_mean
            d_ep_vs_form = g_ep - g_form

            _, _, nw_t_f = newey_west_se(res_form[s]["period_active"][0] - g_ct_ts, max_lag=nw_lags)
            _, _, nw_t_ep = newey_west_se(res_ep[s]["period_active"][0] - g_ct_ts, max_lag=nw_lags)
            _, nw_se_ef, nw_t_ef = newey_west_se(
                res_ep[s]["period_active"][0] - res_form[s]["period_active"][0], max_lag=nw_lags
            )
            lo_ef, hi_ef = circular_block_bootstrap_ci(
                res_ep[s]["period_active"][0] - res_form[s]["period_active"][0],
                block_len=boot_len, n_boot=boot_n, seed=seed + K * 31
            )

            rows.append({
                "panel": panel_label,
                "formation_window": f"{df_form.index.min().strftime('%Y-%m')}..{df_form.index.max().strftime('%Y-%m')}",
                "eval_window": f"{df_eval.index.min().strftime('%Y-%m')}..{df_eval.index.max().strftime('%Y-%m')}",
                "eval_months": int(len(df_eval)),
                "K": K,
                "L": L,
                "overlap_form_vs_ep": overlap,
                "strategy": s,
                "EW_form": float(res_form[s]["mean_ew"][0]),
                "EW_ep": float(res_ep[s]["mean_ew"][0]),
                "EW_ctrl": float(res_ct[s]["mean_ew"].mean()),
                "G_form_oos": g_form,
                "G_ep_in_eval": g_ep,
                "G_ctrl_mean": g_ct_mean,
                "D_form_oos_minus_ctrl": d_form_vs_ctrl,
                "nw_t_form_vs_ctrl": nw_t_f,
                "D_ep_minus_ctrl": d_ep_vs_ctrl,
                "nw_t_ep_vs_ctrl": nw_t_ep,
                "D_ep_minus_form_oos": d_ep_vs_form,
                "nw_se_ep_vs_form": nw_se_ef,
                "nw_t_ep_vs_form": nw_t_ef,
                "boot_ci95_lo_ep_vs_form": lo_ef,
                "boot_ci95_hi_ep_vs_form": hi_ef,
            })

    return pd.DataFrame(rows)


def build_rq4_data_feasibility_audit() -> pd.DataFrame:
    """Structured RQ4 real-market survivorship data feasibility audit (no unverified real-stock claims)."""
    rows = [
        {
            "data_source": "Yahoo Finance / yfinance",
            "access_tier": "Free (Unofficial)",
            "pit_historical_universe": "缺失（仅现存代码列表，无完整历史在市总体）",
            "delisting_and_liquidation_returns": "缺失（退市股票多被移除或缺失场外退市结算价）",
            "identifier_continuity": "弱（Ticker 复用/变更，无永久证券主键如 PERMNO）",
            "license_redistribution": "禁止商业再分发与镜像打包",
            "usable_for_RQ4_real_survivorship": "否（仅适合探索演示，不可宣称无幸存者偏差）",
        },
        {
            "data_source": "Alpaca Market Data API (Free Tier)",
            "access_tier": "Free Account",
            "pit_historical_universe": "不完整（历史覆盖短且不保证全部退市证券）",
            "delisting_and_liquidation_returns": "缺失（无退市代码与 OTC 清算回报）",
            "identifier_continuity": "弱（Ticker 为主，历史更名/并购映射不完整）",
            "license_redistribution": "受 API 协议限制，不可再分发原始行情",
            "usable_for_RQ4_real_survivorship": "否",
        },
        {
            "data_source": "SEC EDGAR / API",
            "access_tier": "Free Public",
            "pit_historical_universe": "部分可核验申报实体（CIK），但非可直接交易的交易所上市总体表",
            "delisting_and_liquidation_returns": "无日/月交易价格与分红拆股总回报序列",
            "identifier_continuity": "强（CIK + Accession Number）",
            "license_redistribution": "公开监管记录，须遵守 Fair Access 限速",
            "usable_for_RQ4_real_survivorship": "否（仅可作公司事件与身份辅助核验，无法独立构建回报面板）",
        },
        {
            "data_source": "Kenneth French Data Library (49 Industries)",
            "access_tier": "Free Academic",
            "pit_historical_universe": "聚合行业组合（底层已由作者基于 CRSP 构造，无个股明细）",
            "delisting_and_liquidation_returns": "不适用（无个股退市记录；仅 49 个固定行业持续存在）",
            "identifier_continuity": "强（固定 49 行业代码，1969-07 起完全平衡）",
            "license_redistribution": "学术免费下载，建议脚本在线获取而不直接打包再分发",
            "usable_for_RQ4_real_survivorship": "否（仅适用于 P3 事后选择机制验证，绝不可冒充真实个股幸存者偏差）",
        },
        {
            "data_source": "Open Source Asset Pricing (Chen & Zimmermann 2022)",
            "access_tier": "Free Academic",
            "pit_historical_universe": "仅提供已计算因子组合与信号值，不含底层 CRSP 个股价格与在市标志",
            "delisting_and_liquidation_returns": "不提供原始 CRSP 退市收益底表",
            "identifier_continuity": "衍生数据（依赖机构 CRSP/Compustat 重跑原始代码）",
            "license_redistribution": "开源代码/衍生信号可用，禁止再分发受许可 CRSP 底表",
            "usable_for_RQ4_real_survivorship": "否（无机构 CRSP 时无法自建个股级事后池 vs PIT 总体四格对照）",
        },
        {
            "data_source": "CRSP US Stock + Mutual Fund Database (via WRDS)",
            "access_tier": "Commercial / Institutional Subscription",
            "pit_historical_universe": "完整（NYSE/AMEX/Nasdaq 1926+ 全历史上市与退市股票；公募基金 1962+）",
            "delisting_and_liquidation_returns": "完整（含 DLRET/DLSTCD，须记录 SIZ vs CIZ 2025 版本差异 [N012] 与缺失新基金 [L018]）",
            "identifier_continuity": "强（PERMNO / CRSP_FUNDNO 永久主键）",
            "license_redistribution": "严格商业许可，严禁上传原始数据至公开仓库",
            "usable_for_RQ4_real_survivorship": "是（RQ4 唯一可信学术级前提；本轮无机构订阅故明确暂缓）",
        },
    ]
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, default="configs/exp_empirical_kf49.yaml")
    args = parser.parse_args()

    t0 = time.time()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    out_dir = Path(cfg["output_dir"])
    tables_dir = out_dir / "tables"
    logs_dir = out_dir / "logs"
    tables_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    manifest = fetch_and_prepare_kf49(cfg)
    proc_dir = Path(cfg["processed_dir"])
    vw_full = pd.read_csv(proc_dir / "kf49_vw_monthly.csv", index_col="date", parse_dates=True)
    ew_full = pd.read_csv(proc_dir / "kf49_ew_monthly.csv", index_col="date", parse_dates=True)

    vw_bal_start = manifest["vw_monthly"]["continuous_balanced_start"]
    ew_bal_start = manifest["ew_monthly"]["continuous_balanced_start"]
    vw = vw_full.loc[vw_bal_start:].copy()
    ew = ew_full.loc[ew_bal_start:].copy()
    assert vw.isna().sum().sum() == 0, "VW balanced panel contains NaN!"
    assert ew.isna().sum().sum() == 0, "EW balanced panel contains NaN!"

    all_main = []
    all_rev = []
    all_oos = []

    for panel_label, df_panel in [("KF49_VW", vw), ("KF49_EW", ew)]:
        for sp in cfg["subperiods"]:
            t_sp = time.time()
            sub_df = df_panel.loc[sp["start"] : sp["end"]]
            L_use = cfg["L_list"] if sp["name"] == "Full_Balanced" else [3, 6]
            tc_use = cfg["tc_bps_list"] if sp["name"] == "Full_Balanced" else [0.0]
            modes = ["compound", "sum"] if sp["name"] == "Full_Balanced" else ["compound"]
            df_m, df_r = _eval_single_subperiod(
                df_ret=sub_df,
                panel_label=panel_label,
                period_name=sp["name"],
                K_list=cfg["K_list"],
                L_list=L_use,
                tc_bps_list=tc_use,
                sel_modes=modes,
                n_draws=int(cfg["n_random_draws"]),
                nw_lags=int(cfg["nw_lags"]),
                boot_len=int(cfg["block_boot_len"]),
                boot_n=int(cfg["block_boot_n"]),
                seed=int(cfg["seed"]) + (0 if panel_label == "KF49_VW" else 1000),
            )
            all_main.append(df_m)
            all_rev.append(df_r)
            print(f"  [KF49] {panel_label} / {sp['name']} done in {time.time() - t_sp:.1f}s ({len(df_m)} rows)")

        fe = cfg["formation_eval_split"]
        for L_oos in [3, 6]:
            df_oos = _eval_formation_vs_expost_oos(
                df_ret=df_panel,
                panel_label=panel_label,
                form_start=fe["formation_start"],
                form_end=fe["formation_end"],
                eval_start=fe["eval_start"],
                eval_end=fe["eval_end"],
                K_list=cfg["K_list"],
                L=L_oos,
                n_draws=int(cfg["n_random_draws"]),
                nw_lags=int(cfg["nw_lags"]),
                boot_len=int(cfg["block_boot_len"]),
                boot_n=int(cfg["block_boot_n"]),
                seed=int(cfg["seed"]) + L_oos * 13 + (0 if panel_label == "KF49_VW" else 1000),
            )
            all_oos.append(df_oos)
        print(f"  [KF49] {panel_label} / Formation-vs-ExPost OOS done")

    df_main_all = pd.concat(all_main, ignore_index=True)
    df_main_all["ts_nw_pval"] = 2.0 * stats.norm.sf(np.abs(df_main_all["ts_nw_tstat"]))
    df_main_all["ts_nw_pval_holm"] = np.nan
    for _, grp in df_main_all.groupby(["panel", "period", "strategy"]):
        df_main_all.loc[grp.index, "ts_nw_pval_holm"] = holm_bonferroni(grp["ts_nw_pval"].to_numpy())

    df_rev_all = pd.concat(all_rev, ignore_index=True)
    df_oos_all = pd.concat(all_oos, ignore_index=True)
    df_rq4 = build_rq4_data_feasibility_audit()

    df_main_all.to_csv(tables_dir / "emp_kf49_main_and_sensitivity.csv", index=False)
    df_rev_all.to_csv(tables_dir / "emp_kf49_rank_reversals.csv", index=False)
    df_oos_all.to_csv(tables_dir / "emp_kf49_formation_vs_expost_oos.csv", index=False)
    df_rq4.to_csv(tables_dir / "rq4_data_feasibility_audit.csv", index=False)

    elapsed = time.time() - t0
    log_payload = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(elapsed, 2),
        "vw_balanced_span": f"{vw.index.min().strftime('%Y-%m')}..{vw.index.max().strftime('%Y-%m')} ({len(vw)} mos)",
        "ew_balanced_span": f"{ew.index.min().strftime('%Y-%m')}..{ew.index.max().strftime('%Y-%m')} ({len(ew)} mos)",
        "row_counts": {
            "main_and_sensitivity": len(df_main_all),
            "rank_reversals": len(df_rev_all),
            "formation_vs_expost_oos": len(df_oos_all),
            "rq4_audit": len(df_rq4),
        },
    }
    (logs_dir / "empirical_kf49_run.json").write_text(
        json.dumps(log_payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"[KF49] Empirical validation done in {elapsed:.2f}s! Tables written to {tables_dir}")


if __name__ == "__main__":
    main()
