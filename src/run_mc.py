"""
Reproducible Monte Carlo experiment runner for Work Package C.

Usage:
    PYTHONPATH=. python3 -m src.run_mc --config configs/exp_main_v1.yaml
    PYTHONPATH=. python3 -m src.run_mc --config configs/exp_smoke.yaml
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import yaml

from src.dgp import generate_panel
from src.selection import select_expost_topk, select_control_random, select_fixed_threshold
from src.strategies import evaluate_strategies_on_pool, evaluate_masked_variable_pool
from src.metrics import summarize_four_cell, summarize_rank_reversal, holm_bonferroni
from src.theory_exact import (
    theory_gaussian_linear_mom,
    theory_fixed_threshold_gaussian,
    theory_lo_mom_k2_gaussian,
)


def _git_sha() -> str:
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def _add_holm(df: pd.DataFrame, group_cols: List[str] | None = None) -> pd.DataFrame:
    df = df.copy()
    if group_cols is None:
        df["D_pval_holm"] = holm_bonferroni(df["D_pval"].to_numpy())
    else:
        df["D_pval_holm"] = np.nan
        for _, grp in df.groupby(group_cols, dropna=False):
            df.loc[grp.index, "D_pval_holm"] = holm_bonferroni(grp["D_pval"].to_numpy())
    return df


def run_e1_twoperiod_theory(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """E1: 2-period Model M0/M1 exact theory verification & refutation of P0 conjecture P1-MFP."""
    rng = np.random.default_rng(seed)
    N = int(cfg["e1_N"])
    sigma = float(cfg["e1_sigma"])
    n_rep = int(cfg["n_rep_e1"])
    strats = ["L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"]
    rows = []

    for sigma_mu in cfg["e1_sigma_mu_list"]:
        R, _, _ = generate_panel(
            rng, n_rep, N, 2, "gaussian_re", {"mu0": 0.005, "sigma_mu": float(sigma_mu), "sigma": sigma}
        )
        for K in cfg["e1_K_list"]:
            K = int(K)
            idx_ep = select_expost_topk(R, K=K, mode="sum")
            idx_ct = select_control_random(rng, n_rep, N, K)
            res_ep = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ep[:, :, None], axis=1), strats, L=1)
            res_ct = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ct[:, :, None], axis=1), strats, L=1)

            th_lin = theory_gaussian_linear_mom(N=N, K=K, T=2, sigma_mu=float(sigma_mu), sigma=sigma, lam=1.0)
            th_k2 = theory_lo_mom_k2_gaussian(N=N, sigma_mu=float(sigma_mu), sigma=sigma) if K == 2 else None

            for s in strats:
                st = summarize_four_cell(res_ep[s], res_ct[s])
                row: Dict[str, Any] = {
                    "experiment": "E1_twoperiod_gaussian_re",
                    "N": N,
                    "K": K,
                    "q_ratio": K / N,
                    "T": 2,
                    "L": 1,
                    "sigma": sigma,
                    "sigma_mu": float(sigma_mu),
                    "strategy": s,
                    **st,
                }
                if s == "L-MOM":
                    row["theory_D"] = th_lin["D_mom"]
                    row["theory_G_ep"] = th_lin["G_ep"]
                    row["theory_G_ctrl"] = th_lin["G_ctrl"]
                    row["theory_kappa"] = th_lin["kappa"]
                    row["theory_sigma_mu_ep_star"] = th_lin["sigma_mu_ep_star"]
                elif s == "L-REV":
                    row["theory_D"] = th_lin["D_rev"]
                    row["theory_G_ep"] = -th_lin["G_ep"]
                    row["theory_G_ctrl"] = -th_lin["G_ctrl"]
                    row["theory_kappa"] = th_lin["kappa"]
                    row["theory_sigma_mu_ep_star"] = th_lin["sigma_mu_ep_star"]
                elif s == "LO-MOM" and th_k2 is not None:
                    row["theory_D"] = th_k2["D_lo_mom"]
                    row["theory_G_ep"] = th_k2["G_ep"]
                    row["theory_G_ctrl"] = th_k2["G_ctrl"]
                    row["theory_kappa"] = np.nan
                    row["theory_sigma_mu_ep_star"] = np.nan
                else:
                    row["theory_D"] = np.nan
                    row["theory_G_ep"] = np.nan
                    row["theory_G_ctrl"] = np.nan
                    row["theory_kappa"] = np.nan
                    row["theory_sigma_mu_ep_star"] = np.nan

                if np.isfinite(row["theory_D"]):
                    tol = max(3.5 * row["D_se"], 1e-5)
                    row["abs_err_theory_D"] = abs(row["D_mean"] - row["theory_D"])
                    row["within_theory_tol"] = bool(row["abs_err_theory_D"] <= tol)
                else:
                    row["abs_err_theory_D"] = np.nan
                    row["within_theory_tol"] = np.nan
                rows.append(row)

    df = pd.DataFrame(rows)
    return _add_holm(df, group_cols=["strategy"])


def run_e1b_fixed_threshold(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """E1b: Fixed threshold selection U_c verifying Theorem 4A (independent ctrl) and 4B (same-panel ctrl)."""
    rng = np.random.default_rng(seed + 101)
    N = 20
    T = 2
    sigma = float(cfg["e1_sigma"])
    n_rep = int(cfg["n_rep_e1"])
    rows = []

    for sigma_mu in [0.0, 0.02, 0.05]:
        R, _, _ = generate_panel(rng, n_rep, N, T, "gaussian_re", {"mu0": 0.0, "sigma_mu": sigma_mu, "sigma": sigma})
        R_indep, _, _ = generate_panel(rng, n_rep, N, T, "gaussian_re", {"mu0": 0.0, "sigma_mu": sigma_mu, "sigma": sigma})
        tau = np.sqrt(T**2 * sigma_mu**2 + T * sigma**2)
        for a_std in [-0.5, 0.0, 0.5, 1.0, 1.4]:
            c = a_std * tau
            th = theory_fixed_threshold_gaussian(N=N, T=T, c=c, mu0=0.0, sigma_mu=sigma_mu, sigma=sigma, lam=1.0)
            sel = select_fixed_threshold(R, c=c, rng=rng, mode="sum")
            ev_ep = evaluate_masked_variable_pool(R, sel["ep_mask"], ["L-MOM", "LO-MOM"], L=1)
            ev_ct_same = evaluate_masked_variable_pool(R, sel["ctrl_mask"], ["L-MOM", "LO-MOM"], L=1)
            ev_ct_indep = evaluate_masked_variable_pool(R_indep, sel["ctrl_mask"], ["L-MOM", "LO-MOM"], L=1)

            for s in ["L-MOM", "LO-MOM"]:
                st_indep = summarize_four_cell(ev_ep[s], ev_ct_indep[s], valid_mask=sel["valid_mask"])
                st_same = summarize_four_cell(ev_ep[s], ev_ct_same[s], valid_mask=sel["valid_mask"])
                # Zero-fill unconditional D (independent ctrl)
                d_zero_fill = np.where(sel["valid_mask"], ev_ep[s]["G"] - ev_ct_indep[s]["G"], 0.0)
                rows.append({
                    "experiment": "E1b_fixed_threshold",
                    "N": N,
                    "T": T,
                    "sigma": sigma,
                    "sigma_mu": sigma_mu,
                    "a_std": a_std,
                    "threshold_c": c,
                    "strategy": s,
                    "p_empty_mc": sel["p_empty"],
                    "p_single_mc": sel["p_single"],
                    "p_valid_mc": sel["p_valid"],
                    "p_valid_theory": th["p_valid"],
                    "mean_K_valid": float(sel["K_c"][sel["valid_mask"]].mean()),
                    "G_ep_cond": st_indep["G_ep_mean"],
                    "G_ep_theory": th["G_ep_cond_valid"] if s == "L-MOM" else np.nan,
                    "G_ctrl_indep_cond": st_indep["G_ctrl_mean"],
                    "G_ctrl_indep_theory": th["G_ctrl_cond_valid"] if s == "L-MOM" else np.nan,
                    "D_indep_cond": st_indep["D_mean"],
                    "D_indep_se": st_indep["D_se"],
                    "D_indep_theory": th["D_mom_cond_valid"] if s == "L-MOM" else np.nan,
                    "G_ctrl_same_cond": st_same["G_ctrl_mean"],
                    "G_ctrl_same_theory": th["G_ctrl_cond_same_panel"] if s == "L-MOM" else np.nan,
                    "D_same_cond": st_same["D_mean"],
                    "D_same_se": st_same["D_se"],
                    "D_same_theory": th["D_mom_cond_same_panel"] if s == "L-MOM" else np.nan,
                    "D_uncond_zero_fill": float(d_zero_fill.mean()),
                    "D_uncond_theory": th["D_mom_uncond_zero_fill"] if s == "L-MOM" else np.nan,
                })
    return pd.DataFrame(rows)


def run_e1c_logconcave_drifts(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """E1c: Theorem 2A verification across non-Gaussian log-concave drifts (Laplace, Uniform)."""
    rng = np.random.default_rng(seed + 151)
    N, K, T = 30, 6, 2
    sigma = float(cfg["e1_sigma"])
    n_rep = int(cfg["n_rep_e1"])
    rows = []
    for dgp_type in ["gaussian_re", "laplace_re", "uniform_re"]:
        for sigma_mu in [0.02, 0.05, 0.10]:
            R, _, _ = generate_panel(rng, n_rep, N, T, dgp_type, {"mu0": 0.005, "sigma_mu": sigma_mu, "sigma": sigma})
            idx_ep = select_expost_topk(R, K=K, mode="sum")
            idx_ct = select_control_random(rng, n_rep, N, K)
            ep = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ep[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
            ct = evaluate_strategies_on_pool(np.take_along_axis(R, idx_ct[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
            for s in ["L-MOM", "LO-MOM"]:
                st = summarize_four_cell(ep[s], ct[s])
                rows.append({"experiment": "E1c_logconcave_drifts", "dgp_type": dgp_type, "N": N, "K": K, "T": T, "sigma_mu": sigma_mu, "strategy": s, **st})
    return _add_holm(pd.DataFrame(rows), group_cols=["strategy"])


def run_e2_heteroskedastic(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """E2: Pure heteroskedasticity M3 testing Theorem 2B (L-MOM < 0 universally) & Prop 6B (IVOL < 0)."""
    rng = np.random.default_rng(seed + 202)
    N = 40
    n_rep = int(cfg["n_rep_e2"])
    dgp_specs = [
        ("discrete_2pt_extreme", "heteroskedastic_discrete", {"mu0": 0.005, "sigmas": [0.02, 0.20], "probs": [0.80, 0.20]}),
        ("lognormal_vol", "heteroskedastic_lognormal", {"mu0": 0.005, "vol_log_mean": float(np.log(0.05)), "vol_log_sd": 0.80}),
        ("pareto_heavy_vol", "heteroskedastic_pareto", {"mu0": 0.005, "pareto_alpha": 3.0, "pareto_scale": 0.025}),
    ]
    rows = []
    for label, dgp_type, params in dgp_specs:
        for T, L in [(2, 1), (12, 3)]:
            R, _, sig_mat = generate_panel(rng, n_rep, N, T, dgp_type, params)
            strats = ["L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"] + (["IVOL"] if L >= 2 else [])
            for q in [0.10, 0.20, 0.50, 0.80]:
                K = int(round(q * N))
                idx_ep = select_expost_topk(R, K=K, mode="sum")
                idx_ct = select_control_random(rng, n_rep, N, K)
                R_ep = np.take_along_axis(R, idx_ep[:, :, None], axis=1)
                R_ct = np.take_along_axis(R, idx_ct[:, :, None], axis=1)
                ep = evaluate_strategies_on_pool(R_ep, strats, L=L, compute_turnover=False)
                ct = evaluate_strategies_on_pool(R_ct, strats, L=L, compute_turnover=False)

                # Also record exact empirical Theorem 1 components: Var(S)/T^2 vs mean(sigma^2)/T
                S_ep = R_ep.sum(axis=2)
                sig_ep = np.take_along_axis(sig_mat, idx_ep, axis=1)
                sig_ct = np.take_along_axis(sig_mat, idx_ct, axis=1)
                th1_pred_lmom = ((K - 1) / K) * (
                    np.var(S_ep, axis=1, ddof=1).mean() / (T**2) - (sig_ep**2).mean() / T
                )
                vol_shift = float((sig_ep**2).mean() - (sig_ct**2).mean())

                for s in strats:
                    st = summarize_four_cell(ep[s], ct[s])
                    rows.append({
                        "experiment": "E2_heteroskedastic_M3",
                        "vol_regime": label,
                        "N": N,
                        "K": K,
                        "q_ratio": q,
                        "T": T,
                        "L": L,
                        "strategy": s,
                        "mean_sig2_ep": float((sig_ep**2).mean()),
                        "mean_sig2_ctrl": float((sig_ct**2).mean()),
                        "vol2_selection_shift": vol_shift,
                        "th1_decomp_pred": th1_pred_lmom if s == "L-MOM" else np.nan,
                        **st,
                    })
    return _add_holm(pd.DataFrame(rows), group_cols=["vol_regime", "T", "strategy"])


def run_e3_superstar_phase(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """E3: Non-log-concave superstar mixture M2b testing Theorem 5 double zero-crossing in K/N."""
    rng = np.random.default_rng(seed + 303)
    N = int(cfg["e3_N"])
    n_rep = int(cfg["n_rep_e3"])
    p_star, m_star, sigma = 0.05, 0.20, 0.05
    rows = []

    for T, L in [(2, 1), (12, 3)]:
        R, _, _ = generate_panel(
            rng, n_rep, N, T, "superstar_mixture", {"mu0": 0.0, "p_star": p_star, "m_star": m_star, "sigma": sigma}
        )
        S = R.sum(axis=2)
        order = np.argsort(S, axis=1)
        strats = ["L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"] + (["IVOL"] if L >= 2 else [])
        var_pop_S = (T**2) * (p_star * (1.0 - p_star) * (m_star**2)) + T * (sigma**2)

        for K in cfg["e3_K_list"]:
            K = int(K)
            idx_ep = np.sort(order[:, N - K :], axis=1)
            idx_ct = select_control_random(rng, n_rep, N, K)
            R_ep = np.take_along_axis(R, idx_ep[:, :, None], axis=1)
            R_ct = np.take_along_axis(R, idx_ct[:, :, None], axis=1)
            ep = evaluate_strategies_on_pool(R_ep, strats, L=L, compute_turnover=False)
            ct = evaluate_strategies_on_pool(R_ct, strats, L=L, compute_turnover=False)

            var_ep_S = float(np.var(R_ep.sum(axis=2), axis=1, ddof=1).mean())
            th_var_formula = ((K - 1) / K) * (var_ep_S - var_pop_S) / (T**2)

            for s in strats:
                st = summarize_four_cell(ep[s], ct[s])
                rows.append({
                    "experiment": "E3_superstar_mixture_M2b",
                    "N": N,
                    "K": K,
                    "q_ratio": K / N,
                    "T": T,
                    "L": L,
                    "p_star": p_star,
                    "m_star": m_star,
                    "sigma": sigma,
                    "strategy": s,
                    "var_S_ep": var_ep_S,
                    "var_S_pop": var_pop_S,
                    "th_vardiff_D_lmom": th_var_formula if s == "L-MOM" else np.nan,
                    **st,
                })
    return _add_holm(pd.DataFrame(rows), group_cols=["T", "strategy"])


def run_e4_multiperiod_and_reversals(cfg: Dict[str, Any], seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    E4: Multi-period rolling evaluation + non-mirrored strict rank reversals across 3 economic regimes:
      - Regime_A_Gaussian_RE    : sigma_mu = 0.015 (inside G_ep sign-flip band for moderate T)
      - Regime_B_Heterosked     : pure heteroskedastic LogNormal vol
      - Regime_C_LowVol_Anomaly : mild negative mu-sigma slope (IVOL > LO-REV in ctrl, flips in EP!)
    """
    rng = np.random.default_rng(seed + 404)
    N = int(cfg["e4_N"])
    n_rep = int(cfg["n_rep_e4"])
    regimes = [
        ("Regime_A_Gaussian_RE", "gaussian_re", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05}),
        ("Regime_B_Heterosked", "heteroskedastic_lognormal", {"mu0": 0.005, "vol_log_mean": float(np.log(0.05)), "vol_log_sd": 0.75}),
        ("Regime_C_LowVol_Anomaly", "correlated_mu_sigma", {"mu0": 0.005, "sigmas": [0.025, 0.11], "probs": [0.55, 0.45], "gamma": -0.15, "extra_sigma_mu": 0.005}),
    ]
    strat_rows = []
    rev_rows = []

    for reg_name, dgp_type, params in regimes:
        for T in cfg["e4_T_list"]:
            T = int(T)
            R, _, _ = generate_panel(rng, n_rep, N, T, dgp_type, params)
            for K in cfg["e4_K_list"]:
                K = int(K)
                idx_ep = select_expost_topk(R, K=K, mode="sum")
                idx_ct = select_control_random(rng, n_rep, N, K)
                R_ep = np.take_along_axis(R, idx_ep[:, :, None], axis=1)
                R_ct = np.take_along_axis(R, idx_ct[:, :, None], axis=1)

                for L in cfg["e4_L_list"]:
                    L = int(L)
                    strats = ["EW", "L-MOM", "L-REV", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM"] + (["IVOL"] if L >= 2 else [])
                    ep = evaluate_strategies_on_pool(R_ep, strats, L=L, compute_turnover=False)
                    ct = evaluate_strategies_on_pool(R_ct, strats, L=L, compute_turnover=False)

                    for s in strats:
                        if s == "EW":
                            continue
                        st = summarize_four_cell(ep[s], ct[s])
                        strat_rows.append({
                            "experiment": "E4_multiperiod",
                            "regime": reg_name,
                            "N": N,
                            "K": K,
                            "q_ratio": K / N,
                            "T": T,
                            "L": L,
                            "strategy": s,
                            **st,
                        })

                    # Evaluate strict rank reversal pairs (separating mechanical mirror from non-mirrored pairs!)
                    pairs = [("L-MOM", "L-REV"), ("LO-MOM", "EW"), ("LO-TOPQ", "EW"), ("POS-MOM", "EW")]
                    if L >= 2:
                        pairs.extend([
                            ("LO-MOM", "IVOL"),
                            ("LO-REV", "IVOL"),
                            ("LO-TOPQ", "IVOL"),
                            ("POS-MOM", "IVOL"),
                            ("IVOL", "EW"),
                        ])
                    for s1, s2 in pairs:
                        rv = summarize_rank_reversal(s1, s2, ep, ct)
                        rev_rows.append({
                            "experiment": "E4_rank_reversals",
                            "regime": reg_name,
                            "N": N,
                            "K": K,
                            "q_ratio": K / N,
                            "T": T,
                            "L": L,
                            **rv,
                        })

    df_s = _add_holm(pd.DataFrame(strat_rows), group_cols=["regime", "strategy"])
    df_r = pd.DataFrame(rev_rows)
    return df_s, df_r


def run_stress_tests(cfg: Dict[str, Any], seed: int) -> pd.DataFrame:
    """S1–S5 Exploratory Stress Tests (strictly separate table from main theory verification)."""
    rng = np.random.default_rng(seed + 505)
    n_rep = int(cfg["n_rep_stress"])
    N, K, T, L = 40, 8, 24, 3
    strats = ["L-MOM", "LO-MOM", "LO-REV", "LO-TOPQ", "POS-MOM", "IVOL"]
    rows = []

    def _eval_case(group: str, label: str, R: np.ndarray, sel_mode: str = "sum", tc_bps: float = 0.0):
        idx_ep = select_expost_topk(R, K=K, mode=sel_mode)
        idx_ct = select_control_random(rng, n_rep, N, K)
        ep = evaluate_strategies_on_pool(
            np.take_along_axis(R, idx_ep[:, :, None], axis=1),
            strats, L=L, tc_bps=tc_bps, compute_turnover=(tc_bps > 0.0 or group == "Baseline"),
        )
        ct = evaluate_strategies_on_pool(
            np.take_along_axis(R, idx_ct[:, :, None], axis=1),
            strats, L=L, tc_bps=tc_bps, compute_turnover=(tc_bps > 0.0 or group == "Baseline"),
        )
        for s in strats:
            st = summarize_four_cell(ep[s], ct[s])
            rows.append({
                "stress_group": group,
                "scenario": label,
                "N": N, "K": K, "T": T, "L": L,
                "selection_mode": sel_mode,
                "tc_bps": tc_bps,
                "strategy": s,
                **st,
            })

    # Baseline Gaussian RE (sigma_mu=0.015, sigma=0.05)
    R_base, _, _ = generate_panel(rng, n_rep, N, T, "gaussian_re", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05})
    _eval_case("Baseline", "Gaussian_RE_sum_0bps", R_base, sel_mode="sum", tc_bps=0.0)

    # S1: Common Factor (homogeneous beta=1 vs heterogeneous beta_sd=0.4)
    R_cf_hom, _, _ = generate_panel(rng, n_rep, N, T, "common_factor", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05, "beta_mean": 1.0, "beta_sd": 0.0})
    R_cf_het, _, _ = generate_panel(rng, n_rep, N, T, "common_factor", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05, "beta_mean": 1.0, "beta_sd": 0.4})
    _eval_case("S1_CommonFactor", "Homogeneous_beta_1.0", R_cf_hom)
    _eval_case("S1_CommonFactor", "Heterogeneous_beta_sd0.4", R_cf_het)

    # S2: Heavy-tailed Student-t (df=3, df=5) & Bounded LogNormal simple returns (R > -1)
    R_t5, _, _ = generate_panel(rng, n_rep, N, T, "student_t", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05, "df": 5.0})
    R_t3, _, _ = generate_panel(rng, n_rep, N, T, "student_t", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05, "df": 3.0})
    R_ln, _, _ = generate_panel(rng, n_rep, N, T, "lognormal_bounded", {"mu0": 0.005, "sigma_mu": 0.015, "sigma": 0.05})
    _eval_case("S2_NonGaussian", "Student_t_df5_sum", R_t5, sel_mode="sum")
    _eval_case("S2_NonGaussian", "Student_t_df3_sum", R_t3, sel_mode="sum")
    _eval_case("S2_NonGaussian", "LogNormal_Bounded_sum", R_ln, sel_mode="sum")

    # S3: Compounding selection vs Additive sum selection (on LogNormal bounded returns AND Gaussian RE)
    _eval_case("S3_CompoundVsSum", "LogNormal_Bounded_compound", R_ln, sel_mode="compound")
    _eval_case("S3_CompoundVsSum", "Gaussian_RE_compound", R_base, sel_mode="compound")

    # S4: Transaction costs & turnover friction (10, 30, 50 bps)
    for tc in [10.0, 30.0, 50.0]:
        _eval_case("S4_TransactionCosts", f"Gaussian_RE_tc_{int(tc)}bps", R_base, sel_mode="sum", tc_bps=tc)

    # S5: Correlated (mu_i, sigma_i) scanning gamma from -2.0 to +2.0 (Open Problem C2)
    for gamma in [-2.0, -0.5, 0.0, 0.5, 2.0]:
        R_corr, _, _ = generate_panel(
            rng, n_rep, N, T, "correlated_mu_sigma",
            {"mu0": 0.005, "sigmas": [0.025, 0.12], "probs": [0.50, 0.50], "gamma": gamma, "extra_sigma_mu": 0.0},
        )
        _eval_case("S5_CorrelatedMuSigma", f"gamma_{gamma:+.1f}", R_corr)

    return _add_holm(pd.DataFrame(rows), group_cols=["stress_group", "strategy"])


def run_independent_seed_check(cfg: Dict[str, Any], seed_rep: int) -> pd.DataFrame:
    """Verify headline results across E1, E2, E3, E4 with a completely independent RNG seed."""
    rng = np.random.default_rng(seed_rep)
    n_rep = min(int(cfg["n_rep_e1"]), 10000)
    rows = []

    # 1) E1 headline: N=30, K=6, T=2, sigma_mu=0.05 (P1-MFP refutation)
    R1, _, _ = generate_panel(rng, n_rep, 30, 2, "gaussian_re", {"mu0": 0.005, "sigma_mu": 0.05, "sigma": 0.05})
    ep1 = evaluate_strategies_on_pool(np.take_along_axis(R1, select_expost_topk(R1, 6)[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
    ct1 = evaluate_strategies_on_pool(np.take_along_axis(R1, select_control_random(rng, n_rep, 30, 6)[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
    for s in ["L-MOM", "LO-MOM"]:
        rows.append({"check_case": "E1_Refute_P1MFP_sigmu0.05", "seed": seed_rep, "strategy": s, **summarize_four_cell(ep1[s], ct1[s])})

    # 2) E2 headline: Extreme heteroskedastic M3, T=12, L=3, N=40, K=8
    R2, _, _ = generate_panel(rng, n_rep, 40, 12, "heteroskedastic_discrete", {"mu0": 0.005, "sigmas": [0.02, 0.20], "probs": [0.80, 0.20]})
    ep2 = evaluate_strategies_on_pool(np.take_along_axis(R2, select_expost_topk(R2, 8)[:, :, None], axis=1), ["L-MOM", "LO-MOM", "IVOL"], L=3)
    ct2 = evaluate_strategies_on_pool(np.take_along_axis(R2, select_control_random(rng, n_rep, 40, 8)[:, :, None], axis=1), ["L-MOM", "LO-MOM", "IVOL"], L=3)
    for s in ["L-MOM", "LO-MOM", "IVOL"]:
        rows.append({"check_case": "E2_Heterosked_M3_T12", "seed": seed_rep, "strategy": s, **summarize_four_cell(ep2[s], ct2[s])})

    # 3) E3 headline: Superstar mixture M2b double-crossing points K=3, K=15, K=80
    R3, _, _ = generate_panel(rng, n_rep, 100, 2, "superstar_mixture", {"mu0": 0.0, "p_star": 0.05, "m_star": 0.20, "sigma": 0.05})
    for K in [3, 15, 80]:
        ep3 = evaluate_strategies_on_pool(np.take_along_axis(R3, select_expost_topk(R3, K)[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
        ct3 = evaluate_strategies_on_pool(np.take_along_axis(R3, select_control_random(rng, n_rep, 100, K)[:, :, None], axis=1), ["L-MOM", "LO-MOM"], L=1)
        for s in ["L-MOM", "LO-MOM"]:
            rows.append({"check_case": f"E3_Superstar_K{K}", "seed": seed_rep, "strategy": s, **summarize_four_cell(ep3[s], ct3[s])})

    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, required=True)
    parser.add_argument("--stages", type=str, default="all", help="Comma-separated stages: e1,e1b,e1c,e2,e3,e4,stress,rep or all")
    args = parser.parse_args()

    t0 = time.time()
    cfg_path = Path(args.config)
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    out_root = Path(cfg["output_dir"])
    tables_dir = out_root / "tables"
    logs_dir = out_root / "logs"
    tables_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    seed_main = int(cfg["seed_main"])
    seed_rep = int(cfg["seed_replication"])
    all_stages = {"e1", "e1b", "e1c", "e2", "e3", "e4", "stress", "rep"}
    stages = all_stages if args.stages.strip().lower() == "all" else {s.strip().lower() for s in args.stages.split(",") if s.strip()}

    print(f"[MC] Running {cfg['version']} (seed={seed_main}, stages={sorted(stages)}) -> {out_root}")
    if "e1" in stages:
        df_e1 = run_e1_twoperiod_theory(cfg, seed_main)
        df_e1.to_csv(tables_dir / "mc_e1_twoperiod_theory.csv", index=False)
        e1_lmom = df_e1[(df_e1["strategy"] == "L-MOM") & (df_e1["K"] == 6)].copy()
        e1_lmom[["N", "K", "sigma_mu", "G_ctrl_mean", "G_ep_mean", "D_mean", "D_se", "theory_D", "pop_G_sign_flip"]].to_csv(
            tables_dir / "mc_failed_p0_conjecture_p1mfp.csv", index=False
        )
        print(f"  E1 done: {len(df_e1)} rows | theory tol pass rate = {df_e1['within_theory_tol'].dropna().mean():.4f}")
    else:
        df_e1 = pd.read_csv(tables_dir / "mc_e1_twoperiod_theory.csv")

    if "e1b" in stages:
        df_e1b = run_e1b_fixed_threshold(cfg, seed_main)
        df_e1b.to_csv(tables_dir / "mc_e1b_fixed_threshold.csv", index=False)
        print(f"  E1b done: {len(df_e1b)} rows")
    else:
        df_e1b = pd.read_csv(tables_dir / "mc_e1b_fixed_threshold.csv")

    if "e1c" in stages:
        df_e1c = run_e1c_logconcave_drifts(cfg, seed_main)
        df_e1c.to_csv(tables_dir / "mc_e1c_logconcave_drifts.csv", index=False)
        print(f"  E1c done: {len(df_e1c)} rows")
    else:
        df_e1c = pd.read_csv(tables_dir / "mc_e1c_logconcave_drifts.csv")

    if "e2" in stages:
        df_e2 = run_e2_heteroskedastic(cfg, seed_main)
        df_e2.to_csv(tables_dir / "mc_e2_heteroskedastic.csv", index=False)
        print(f"  E2 done: {len(df_e2)} rows")
    else:
        df_e2 = pd.read_csv(tables_dir / "mc_e2_heteroskedastic.csv")

    if "e3" in stages:
        df_e3 = run_e3_superstar_phase(cfg, seed_main)
        df_e3.to_csv(tables_dir / "mc_e3_superstar_phase.csv", index=False)
        print(f"  E3 done: {len(df_e3)} rows")
    else:
        df_e3 = pd.read_csv(tables_dir / "mc_e3_superstar_phase.csv")

    if "e4" in stages:
        df_e4_s, df_e4_r = run_e4_multiperiod_and_reversals(cfg, seed_main)
        df_e4_s.to_csv(tables_dir / "mc_e4_multiperiod_strategies.csv", index=False)
        df_e4_r.to_csv(tables_dir / "mc_e4_rank_reversals.csv", index=False)
        print(f"  E4 done: {len(df_e4_s)} strategy rows, {len(df_e4_r)} rank-reversal rows")
    else:
        df_e4_s = pd.read_csv(tables_dir / "mc_e4_multiperiod_strategies.csv")
        df_e4_r = pd.read_csv(tables_dir / "mc_e4_rank_reversals.csv")

    if "stress" in stages:
        df_stress = run_stress_tests(cfg, seed_main)
        df_stress.to_csv(tables_dir / "mc_stress_all.csv", index=False)
        print(f"  Stress S1-S5 done: {len(df_stress)} rows")
    else:
        df_stress = pd.read_csv(tables_dir / "mc_stress_all.csv")

    if "rep" in stages:
        df_rep = run_independent_seed_check(cfg, seed_rep)
        df_rep.to_csv(tables_dir / "mc_e5_independent_seed_check.csv", index=False)
        print(f"  Independent seed check done: {len(df_rep)} rows")
    else:
        df_rep = pd.read_csv(tables_dir / "mc_e5_independent_seed_check.csv")

    if not (tables_dir / "mc_failed_p0_conjecture_p1mfp.csv").exists():
        e1_lmom = df_e1[(df_e1["strategy"] == "L-MOM") & (df_e1["K"] == 6)].copy()
        e1_lmom[["N", "K", "sigma_mu", "G_ctrl_mean", "G_ep_mean", "D_mean", "D_se", "theory_D", "pop_G_sign_flip"]].to_csv(
            tables_dir / "mc_failed_p0_conjecture_p1mfp.csv", index=False
        )

    elapsed = time.time() - t0
    log_payload = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "git_sha": _git_sha(),
        "config_file": str(cfg_path),
        "stages_run": sorted(stages),
        "config": cfg,
        "elapsed_seconds": round(elapsed, 2),
        "row_counts": {
            "e1": len(df_e1),
            "e1b": len(df_e1b),
            "e1c": len(df_e1c),
            "e2": len(df_e2),
            "e3": len(df_e3),
            "e4_strategies": len(df_e4_s),
            "e4_reversals": len(df_e4_r),
            "stress": len(df_stress),
            "seed_rep": len(df_rep),
        },
        "e1_theory_tol_pass_rate": float(df_e1["within_theory_tol"].dropna().mean()),
    }
    log_file = logs_dir / f"mc_run_{cfg['version']}.json"
    log_file.write_text(json.dumps(log_payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[MC] Finished in {elapsed:.2f}s. Log saved to {log_file}")


if __name__ == "__main__":
    main()
