"""
Work Package C Runner: Finite-N Double Zero-Crossing, Fixed-r Extinction Boundary,
50-Digit mpmath Cross-Check, Adaptive Paired MC Wide-Pool Verification, and
LO-MOM vs LO-TOPQ vs L-MOM Migration + General-K LO-m Verification.

Outputs (all under results-v2/tables/ and results-v2/logs/):
  - c1_finite_n_exact_full_k.csv
  - c2_finite_n_phase_diagram.csv
  - c2b_fixed_r_extinction_boundary.csv
  - c3_mpmath_cross_check.csv
  - c4_mc_wide_pool_verification.csv
  - c5_lomom_vs_lmom_migration.csv
  - c6_general_k_lom_t2_verification.csv
"""

from __future__ import annotations

import argparse
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import yaml
from scipy import optimize

from src.finite_n_exact import (
    classify_ordered_k_sign_changes,
    d_lmom_exact_finite_n,
    delta_v_continuous_q,
    delta_v_finite_n_mpmath,
    delta_v_finite_n_quad,
    find_continuous_zeros,
)


def _lam_factor(T: int, L: int) -> float:
    """Exact Theorem 1 prefactor lambda(T, L) for L-MOM active return."""
    # Note: In L-MOM, w_{i,t} = (1/K)*(r_{i,t-L:t-1} - rbar_{t-L:t-1}),
    # where signal is the mean over the L-period lookback window.
    # For any L in {1, ..., T-1}, the coefficient of s^2_{Sbar} in E[G | S] is 1.0!
    # Double check: R_s = sum_i w_{i,t} r_{i,t} = (1/K) sum_i (Sbar_i - Sbarbar + etabar_i)(Sbar_i + eta_{i,t})
    # E[etabar_i * eta_{i,t}] = -sigma^2/T (independent of L!).
    # Wait: Sbar_i = S_i / T, so Var(Sbar_i) = (sigma^2/T) * Var(Y_i).
    # Therefore E[D_LMOM] = ((K-1)/K) * (sigma^2/T) * Delta_V(N, K; p, theta) with lam = 1.0!
    return 1.0


def run_c1_orig_full_k(cfg: dict, out_dir: Path) -> pd.DataFrame:
    t0 = time.time()
    c = cfg["orig_e3"]
    N, p, m, sigma, L = int(c["N"]), float(c["p"]), float(c["m"]), float(c["sigma"]), int(c["L"])
    rows = []
    for T in c["T_list"]:
        T = int(T)
        theta = math.sqrt(T) * m / sigma
        for K in range(2, N + 1):
            ex = d_lmom_exact_finite_n(N=N, K=K, T=T, p=p, m=m, sigma=sigma, lam=_lam_factor(T, L))
            dv = ex["delta_v"]
            err = ex["err_est"]
            if K == N:
                sign_label = "STRUCTURAL_ZERO"
                dv_cont = 0.0
            else:
                cont = delta_v_continuous_q(K / N, p, theta)
                dv_cont = cont["psi"]
                thresh = 10.0 * max(err, 1e-14)
                if dv > thresh:
                    sign_label = "POS"
                elif dv < -thresh:
                    sign_label = "NEG"
                else:
                    sign_label = "INDETERMINATE"
            rows.append({
                "N": N, "K": K, "q": K / N, "r": N - K, "T": T, "L": L,
                "p": p, "m": m, "sigma": sigma, "theta": theta,
                "delta_v_exact": dv,
                "quad_err_est": err,
                "within_diff": ex["within_diff"],
                "weight_exp": ex["weight_exp"],
                "gap_shift": ex["gap_shift"],
                "delta_v_cont": dv_cont,
                "finite_n_minus_cont": dv - dv_cont,
                "D_lmom_exact_bp": ex["D_lmom_exact"] * 1e4,
                "D_lmom_err_bp": ex["D_lmom_err_est"] * 1e4,
                "sign_label": sign_label,
            })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c1_finite_n_exact_full_k.csv", index=False)
    print(f"[C1] Full K=2..{N} exact table written ({len(df)} rows) in {time.time()-t0:.2f}s")
    for T in c["T_list"]:
        sub = df[df["T"] == T]
        cl = classify_ordered_k_sign_changes(sub["K"].values, sub["delta_v_exact"].values, N=N, tol=1e-11)
        print(f"     T={T:2d}: regime={cl['regime']}, crossings={cl['brackets']}, indet={cl['indeterminate_ks']}")
    return df


def run_c2_phase_diagram(cfg: dict, out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    pd_cfg = cfg["phase_diagram"]
    N_list = [30, 50, 100] if smoke else [int(x) for x in pd_cfg["N_list"]]
    p_list = [0.05] if smoke else [float(x) for x in pd_cfg["p_list"]]
    theta_list = [4.0, 5.656854249492381, 13.856406460551018, 20.0] if smoke else [float(x) for x in pd_cfg["theta_list"]]

    rows = []
    for p in p_list:
        for theta in theta_list:
            cz = find_continuous_zeros(p, theta)
            has_pos_cont = bool(cz["has_positive_region"])
            q1 = cz["q1_star"]
            q2 = cz["q2_star"]
            eps2 = cz["eps2_star"]
            for N in N_list:
                # For large N (e.g., 500), scan strategic K grid + dense around roots & wide pool r=1..10
                if N <= 100:
                    ks = list(range(2, N + 1))
                else:
                    k_set = set(range(2, 25)) | set(range(N - 15, N + 1))
                    # Dense around continuous roots & peak
                    for q_anchor in [q1, cz["q_max"], q2]:
                        if q_anchor is not None:
                            kc = int(round(q_anchor * N))
                            for dk in range(-10, 11):
                                if 2 <= kc + dk <= N:
                                    k_set.add(kc + dk)
                    # Uniform coarse grid
                    for qg in np.linspace(0.02, 0.98, 50):
                        k_set.add(max(2, min(N - 1, int(round(qg * N)))))
                    ks = sorted(k_set)

                dvs = []
                max_err = 0.0
                for K in ks:
                    r_q = delta_v_finite_n_quad(N, K, p, theta)
                    dvs.append(r_q["delta_v"])
                    max_err = max(max_err, r_q["err_est"])

                cl = classify_ordered_k_sign_changes(ks, dvs, N=N, tol=max(1e-11, 10.0 * max_err))
                dv_map = dict(zip(ks, dvs))
                int_pairs = [(k, v) for k, v in zip(ks, dvs) if k < N]
                k_peak, dv_peak = max(int_pairs, key=lambda kv: kv[1])

                b1 = cl["brackets"][0] if len(cl["brackets"]) >= 1 else None
                b2 = cl["brackets"][1] if len(cl["brackets"]) >= 2 else None
                rows.append({
                    "N": N, "p": p, "theta": theta,
                    "cont_has_pos": has_pos_cont,
                    "cont_q1_star": q1 if q1 is not None else np.nan,
                    "cont_q2_star": q2 if q2 is not None else np.nan,
                    "cont_eps2_star": eps2 if eps2 is not None else np.nan,
                    "N_times_eps2_star": (N * eps2) if eps2 is not None else np.nan,
                    "regime": cl["regime"],
                    "n_internal_crossings": cl["n_internal_crossings"],
                    "k1_lo": b1["k_left"] if b1 else np.nan,
                    "k1_hi": b1["k_right"] if b1 else np.nan,
                    "k2_lo": b2["k_left"] if b2 else np.nan,
                    "k2_hi": b2["k_right"] if b2 else np.nan,
                    "K_peak": k_peak,
                    "dv_peak": dv_peak,
                    "dv_K_N_minus_1": dv_map.get(N - 1, np.nan),
                    "dv_K_N_minus_2": dv_map.get(N - 2, np.nan),
                    "dv_K_N_minus_3": dv_map.get(N - 3, np.nan),
                    "max_quad_err": max_err,
                    "second_crossing_survives": cl["n_internal_crossings"] >= 2,
                })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c2_finite_n_phase_diagram.csv", index=False)
    print(f"[C2] Phase diagram written ({len(df)} rows) in {time.time()-t0:.2f}s")
    return df


def run_c2b_fixed_r_boundary(cfg: dict, out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    """
    Find exact upper critical theta_crit(N, p, r) where Delta_V(N, N-r; p, theta) = 0
    (going from negative to positive as theta increases -> 2nd crossing extinguishes for K <= N-r).
    Compare N * eps2_star(theta_crit, p) against theoretical asymptotic constant exp(psi_digamma(r+1))!
    """
    from scipy.special import digamma

    t0 = time.time()
    fb = cfg["fixed_r_boundary"]
    N_list = [50, 100] if smoke else [int(x) for x in fb["N_list"]]
    p_list = [0.05] if smoke else [float(x) for x in fb["p_list"]]
    r_list = [1, 2] if smoke else [int(x) for x in fb["r_list"]]

    rows = []
    for p in p_list:
        for N in N_list:
            for r in r_list:
                K = N - r
                if K < 2:
                    continue
                # Find bracket [th_lo, th_hi] where dv(th_lo) < 0 and dv(th_hi) > 0
                th_grid = [4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 19.0, 23.0, 28.0, 35.0, 45.0, 60.0]
                vals = [delta_v_finite_n_quad(N, K, p, th)["delta_v"] for th in th_grid]
                bracket = None
                for i in range(len(th_grid) - 1):
                    if vals[i] < 0.0 and vals[i + 1] > 0.0:
                        bracket = (th_grid[i], th_grid[i + 1])
                        break
                if bracket is None:
                    rows.append({
                        "N": N, "p": p, "r": r, "K": K,
                        "theta_crit_2nd": np.nan, "eps2_at_crit": np.nan,
                        "N_eps2_at_crit": np.nan, "theory_exp_digamma_r1": math.exp(float(digamma(r + 1))),
                        "ratio_to_asymptotic": np.nan, "dv_at_crit_check": np.nan,
                    })
                    continue
                th_crit = float(optimize.brentq(
                    lambda th: delta_v_finite_n_quad(N, K, p, float(th))["delta_v"],
                    bracket[0], bracket[1], xtol=1e-7
                ))
                dv_chk = delta_v_finite_n_quad(N, K, p, th_crit)["delta_v"]
                cz = find_continuous_zeros(p, th_crit)
                eps2 = cz["eps2_star"]
                asymp = math.exp(float(digamma(r + 1)))
                rows.append({
                    "N": N, "p": p, "r": r, "K": K,
                    "theta_crit_2nd": th_crit,
                    "eps2_at_crit": eps2,
                    "N_eps2_at_crit": N * eps2,
                    "theory_exp_digamma_r1": asymp,
                    "ratio_to_asymptotic": (N * eps2) / asymp,
                    "dv_at_crit_check": dv_chk,
                })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c2b_fixed_r_extinction_boundary.csv", index=False)
    print(f"[C2b] Fixed-r extinction boundary written ({len(df)} rows) in {time.time()-t0:.2f}s")
    return df


def run_c3_mpmath_check(out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    th2 = math.sqrt(2.0) * 0.20 / 0.05
    th12 = math.sqrt(12.0) * 0.20 / 0.05
    points = [
        (100, 6, 0.05, th2, "N100_T2_cross1_lo"),
        (100, 7, 0.05, th2, "N100_T2_cross1_hi"),
        (100, 15, 0.05, th2, "N100_T2_peak_zone"),
        (100, 49, 0.05, th2, "N100_T2_cross2_lo"),
        (100, 50, 0.05, th2, "N100_T2_cross2_hi"),
        (100, 99, 0.05, th2, "N100_T2_K99"),
        (100, 4, 0.05, th12, "N100_T12_cross1_lo"),
        (100, 5, 0.05, th12, "N100_T12_cross1_hi"),
        (100, 15, 0.05, th12, "N100_T12_peak_zone"),
        (100, 95, 0.05, th12, "N100_T12_K95"),
        (100, 96, 0.05, th12, "N100_T12_K96"),
        (100, 97, 0.05, th12, "N100_T12_K97"),
        (100, 98, 0.05, th12, "N100_T12_K98_cross2_lo"),
        (100, 99, 0.05, th12, "N100_T12_K99_cross2_hi"),
        (50, 49, 0.05, th12, "N50_T12_extinct_K49"),
        (100, 99, 0.05, 15.0, "N100_th15_extinct_K99"),
        (200, 199, 0.05, 16.5, "N200_th16.5_K199"),
        (500, 499, 0.05, 20.0, "N500_th20_extinct_K499"),
    ]
    if smoke:
        points = [points[3], points[4], points[12], points[13], points[14]]

    rows = []
    for N, K, p, th, lbl in points:
        q = delta_v_finite_n_quad(N, K, p, th)
        mp_v = delta_v_finite_n_mpmath(N, K, p, th, dps=50)
        abs_diff = abs(q["delta_v"] - mp_v)
        rel_diff = abs_diff / max(abs(mp_v), 1e-15)
        rows.append({
            "label": lbl, "N": N, "K": K, "p": p, "theta": th,
            "delta_v_gl64": q["delta_v"],
            "quad_err_gl64_32": q["err_est"],
            "delta_v_mp50": mp_v,
            "abs_diff": abs_diff,
            "rel_diff": rel_diff,
            "pass_1e10": abs_diff < 1e-10,
        })
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c3_mpmath_cross_check.csv", index=False)
    print(f"[C3] 50-digit mpmath cross-check ({len(df)} pts): max_abs_diff={df['abs_diff'].max():.3e}, all_pass={bool(df['pass_1e10'].all())} in {time.time()-t0:.2f}s")
    return df


def _fast_lmom_paired_batch(
    rng: np.random.Generator,
    B: int,
    N: int,
    K: int,
    T: int,
    p: float,
    m: float,
    sigma: float,
) -> np.ndarray:
    """
    Exact paired MC simulation of D_L-MOM (L=1) using a single panel per replication:
      U_EP = Top-K by total return S_i = sum_t r_{i,t}
      U_ctrl = uniform random K-subset of the same panel (note: since L-MOM E[G(U_ctrl)]
      is identical for same-panel random K-subset and independent K-subset under Top-K fixed K!).
    Returns array of length B containing D_L-MOM in simple return units per period.
    """
    if K == N:
        return np.zeros(B, dtype=float)
    # Generate B x N x T returns under M2b
    is_star = rng.random((B, N)) < p
    mu = np.where(is_star, m, 0.0)
    R = mu[:, :, None] + rng.normal(0.0, sigma, size=(B, N, T))
    S = R.sum(axis=2)

    # Top-K indices via argpartition
    idx_ep = np.argpartition(S, N - K, axis=1)[:, N - K:]
    # Gather R_ep: (B, K, T)
    b_idx = np.arange(B)[:, None]
    R_ep = R[b_idx, idx_ep, :]  # (B, K, T)
    # Random control: first K assets (since assets are i.i.d. exchangeable before sorting!)
    R_ctrl = R[:, :K, :]

    # Compute L-MOM (L=1): mean over t=1..T-1 of (1/K) sum_i (r_{i,t-1} - rbar_{t-1}) * r_{i,t}
    sig_ep = R_ep[:, :, :-1]
    sig_ep_dm = sig_ep - sig_ep.mean(axis=1, keepdims=True)
    G_ep = (sig_ep_dm * R_ep[:, :, 1:]).mean(axis=(1, 2))

    sig_c = R_ctrl[:, :, :-1]
    sig_c_dm = sig_c - sig_c.mean(axis=1, keepdims=True)
    G_ctrl = (sig_c_dm * R_ctrl[:, :, 1:]).mean(axis=(1, 2))
    return G_ep - G_ctrl


def run_c4_mc_wide_pool(cfg: dict, out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    mc = cfg["mc_wide_pool"]
    seed = int(cfg["seed_v2_finite_n"])
    rng = np.random.default_rng(seed)

    batch_size = 5000 if smoke else int(mc["batch_size"])
    B_min = 10000 if smoke else int(mc["B_min"])
    B_max = 20000 if smoke else int(mc["B_max"])
    rel_tol = float(mc["rel_ci_half_tol"])
    abs_tol_bp = float(mc["abs_ci_half_tol_bp"])

    rows = []
    for case in mc["cases"]:
        N, T, L = int(case["N"]), int(case["T"]), int(case["L"])
        p, m, sigma = float(case["p"]), float(case["m"]), float(case["sigma"])
        k_list = case["K_list"][:3] + case["K_list"][-3:] if smoke else case["K_list"]
        for K in k_list:
            K = int(K)
            ex = d_lmom_exact_finite_n(N=N, K=K, T=T, p=p, m=m, sigma=sigma, lam=_lam_factor(T, L))
            D_exact_bp = ex["D_lmom_exact"] * 1e4
            if K == N:
                rows.append({
                    "case": case["label"], "N": N, "K": K, "T": T, "L": L,
                    "p": p, "m": m, "sigma": sigma, "B_used": 0,
                    "stop_reason": "STRUCTURAL_ZERO",
                    "D_mc_bp": 0.0, "se_bp": 0.0, "ci95_lo_bp": 0.0, "ci95_hi_bp": 0.0,
                    "D_exact_bp": 0.0, "z_vs_exact": 0.0, "mc_sign_verdict": "STRUCTURAL_ZERO",
                })
                continue

            # Online Welford/sum accumulation over batches
            n_tot = 0
            s1 = 0.0
            s2 = 0.0
            stop_reason = "REACHED_B_MAX"
            while n_tot < B_max:
                cur_b = min(batch_size, B_max - n_tot)
                vals_bp = _fast_lmom_paired_batch(rng, cur_b, N, K, T, p, m, sigma) * 1e4
                n_tot += cur_b
                s1 += float(np.sum(vals_bp))
                s2 += float(np.sum(vals_bp * vals_bp))
                mean_bp = s1 / n_tot
                var_bp = max(0.0, (s2 - n_tot * mean_bp * mean_bp) / max(n_tot - 1, 1))
                se_bp = math.sqrt(var_bp / n_tot)
                ci_half = 1.96 * se_bp
                if n_tot >= B_min:
                    if ci_half < abs_tol_bp:
                        stop_reason = "ABS_CI_TOL_MET"
                        break
                    if abs(mean_bp) > 0 and ci_half < rel_tol * abs(mean_bp):
                        stop_reason = "REL_CI_TOL_MET"
                        break

            ci_lo = mean_bp - 1.96 * se_bp
            ci_hi = mean_bp + 1.96 * se_bp
            if ci_lo > 0.0:
                verdict = "POS"
            elif ci_hi < 0.0:
                verdict = "NEG"
            else:
                verdict = "CI_CROSSES_ZERO (INDETERMINATE)"
            z_vs_ex = (mean_bp - D_exact_bp) / se_bp if se_bp > 0 else 0.0
            rows.append({
                "case": case["label"], "N": N, "K": K, "T": T, "L": L,
                "p": p, "m": m, "sigma": sigma, "B_used": n_tot,
                "stop_reason": stop_reason,
                "D_mc_bp": mean_bp, "se_bp": se_bp,
                "ci95_lo_bp": ci_lo, "ci95_hi_bp": ci_hi,
                "D_exact_bp": D_exact_bp, "z_vs_exact": z_vs_ex,
                "mc_sign_verdict": verdict,
            })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c4_mc_wide_pool_verification.csv", index=False)
    print(f"[C4] Adaptive paired MC wide-pool verification written ({len(df)} rows) in {time.time()-t0:.2f}s")
    print(df[df["case"] == "N100_T12_orig"][["K", "B_used", "D_exact_bp", "D_mc_bp", "se_bp", "mc_sign_verdict"]].to_string(index=False))
    return df


def _eval_strategies_batch(R_pool: np.ndarray, K: int) -> Dict[str, np.ndarray]:
    """
    Evaluate L-MOM, LO-MOM (m = floor(K/2)), LO-TOPQ (m = max(1, floor(K/4))), LO-REV (bottom floor(K/2))
    on a batch of pools R_pool of shape (B, K, T) at L=1.
    Returns active returns G_s = mean_t (R_{s,t} - R_{EW,t}) per replication (shape B,).
    """
    B, _, T = R_pool.shape
    sig = R_pool[:, :, :-1]      # (B, K, T-1)
    nxt = R_pool[:, :, 1:]       # (B, K, T-1)
    ew = nxt.mean(axis=1)        # (B, T-1)

    # L-MOM: active return = (1/K) sum_i (sig_i - sig_bar) * nxt_i
    sig_dm = sig - sig.mean(axis=1, keepdims=True)
    g_lmom = (sig_dm * nxt).mean(axis=(1, 2))

    # Rank-based long-only rules (no ties almost surely for continuous normal; stable argsort)
    m_half = K // 2
    m_topq = max(1, K // 4)
    # Sort along axis=1 (asset axis) for each (b, t)
    order = np.argsort(sig, axis=1)  # ascending
    # Gather nxt according to order
    nxt_sorted = np.take_along_axis(nxt, order, axis=1)  # (B, K, T-1)

    g_lomom = (nxt_sorted[:, K - m_half:, :].mean(axis=1) - ew).mean(axis=1)
    g_lorev = (nxt_sorted[:, :m_half, :].mean(axis=1) - ew).mean(axis=1)
    g_lotopq = (nxt_sorted[:, K - m_topq:, :].mean(axis=1) - ew).mean(axis=1)

    return {
        "L-MOM": g_lmom,
        "LO-MOM": g_lomom,
        "LO-TOPQ": g_lotopq,
        "LO-REV": g_lorev,
    }


def run_c5_lomom_migration(cfg: dict, out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    t0 = time.time()
    lm_cfg = cfg["lomom_migration"]
    B_tot = 4000 if smoke else int(lm_cfg["B_curve"])
    rng = np.random.default_rng(int(cfg["seed_v2_finite_n"]) + 101)

    rows = []
    for case in lm_cfg["cases"]:
        N, T, L = int(case["N"]), int(case["T"]), int(case["L"])
        p, m, sigma = float(case["p"]), float(case["m"]), float(case["sigma"])
        theta = math.sqrt(T) * m / sigma
        k_list = case["K_list"]

        # Process in chunks of 4,000 panels to bound memory
        chunk = 4000
        strats = ["L-MOM", "LO-MOM", "LO-TOPQ", "LO-REV"]
        acc = {(K, s): [0.0, 0.0, 0.0, 0.0, 0.0] for K in k_list for s in strats}  # sumD, sumD2, sumGep, sumGctrl, n

        done = 0
        while done < B_tot:
            cb = min(chunk, B_tot - done)
            is_star = rng.random((cb, N)) < p
            mu = np.where(is_star, m, 0.0)
            R = mu[:, :, None] + rng.normal(0.0, sigma, size=(cb, N, T))
            S = R.sum(axis=2)
            order_S = np.argsort(S, axis=1)  # ascending total return
            b_idx = np.arange(cb)[:, None]

            for K in k_list:
                if K == N:
                    for s in strats:
                        acc[(K, s)][4] += cb
                    continue
                R_ep = R[b_idx, order_S[:, N - K:], :]
                R_ctrl = R[:, :K, :]
                gep = _eval_strategies_batch(R_ep, K)
                gctrl = _eval_strategies_batch(R_ctrl, K)
                for s in strats:
                    d_bp = (gep[s] - gctrl[s]) * 1e4
                    a = acc[(K, s)]
                    a[0] += float(np.sum(d_bp))
                    a[1] += float(np.sum(d_bp * d_bp))
                    a[2] += float(np.sum(gep[s] * 1e4))
                    a[3] += float(np.sum(gctrl[s] * 1e4))
                    a[4] += cb
            done += cb

        for K in k_list:
            for s in strats:
                s1, s2, sg_ep, sg_c, n = acc[(K, s)]
                mean_d = s1 / n if K < N else 0.0
                var_d = max(0.0, (s2 - n * mean_d * mean_d) / max(n - 1, 1)) if K < N else 0.0
                se_d = math.sqrt(var_d / n) if K < N else 0.0
                m_hold = K // 2 if s in ("LO-MOM", "LO-REV") else (max(1, K // 4) if s == "LO-TOPQ" else K)
                rows.append({
                    "case": case["label"], "N": N, "K": K, "K_parity": "even" if K % 2 == 0 else "odd",
                    "m_hold": m_hold, "T": T, "L": L, "p": p, "m": m, "sigma": sigma, "theta": theta,
                    "strategy": s, "B": int(n),
                    "G_ep_bp": sg_ep / n if K < N else 0.0,
                    "G_ctrl_bp": sg_c / n if K < N else 0.0,
                    "D_mean_bp": mean_d, "D_se_bp": se_d,
                    "ci95_lo_bp": mean_d - 1.96 * se_d,
                    "ci95_hi_bp": mean_d + 1.96 * se_d,
                    "sign_verdict": "STRUCTURAL_ZERO" if K == N else (
                        "POS" if mean_d - 1.96 * se_d > 0 else ("NEG" if mean_d + 1.96 * se_d < 0 else "INDETERMINATE")
                    ),
                })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c5_lomom_vs_lmom_migration.csv", index=False)
    print(f"[C5] LO-MOM vs LO-TOPQ vs L-MOM migration table written ({len(df)} rows) in {time.time()-t0:.2f}s")
    for case in lm_cfg["cases"]:
        lbl = case["label"]
        for s in ["L-MOM", "LO-MOM", "LO-TOPQ"]:
            sub = df[(df["case"] == lbl) & (df["strategy"] == s)].sort_values("K")
            cl = classify_ordered_k_sign_changes(sub["K"].values, sub["D_mean_bp"].values, N=int(case["N"]), tol=1e-9, se=sub["D_se_bp"].values)
            k99 = float(sub[sub["K"] == 99]["D_mean_bp"].iloc[0])
            print(f"     {lbl:15s} {s:7s}: regime={cl['regime']:38s} K99={k99:+7.3f}bp brackets={[(b['k_left'],b['k_right']) for b in cl['brackets']]}")
    return df


def run_c6_general_k_lom_t2(cfg: dict, out_dir: Path, smoke: bool = False) -> pd.DataFrame:
    """
    Numerical verification of Theorem 6A-General (WP-C.6):
    At T=2, L=1, for ALL 2 <= K < N, ALL m in {1, ..., K-1} (even & odd K),
    and ALL log-concave drifts (M0 zero, M1 Gaussian, M2a Exponential),
    E[D_{LO-m}] < 0 strictly!
    """
    t0 = time.time()
    gcfg = cfg["lomom_migration"]["general_k_t2_check"]
    B = 5000 if smoke else int(gcfg["B"])
    N = int(gcfg["N"])
    sigma = float(gcfg["sigma"])
    rng = np.random.default_rng(int(cfg["seed_v2_finite_n"]) + 202)

    rows = []
    for dcfg in gcfg["drift_configs"]:
        dname = dcfg["drift"]
        sm = float(dcfg["sig_mu"])
        if dname == "M0_zero":
            mu = np.zeros((B, N))
        elif dname == "M1_gauss":
            mu = rng.normal(0.0, sm, size=(B, N))
        elif dname == "M2a_exp":
            mu = rng.exponential(scale=sm, size=(B, N)) - sm
        else:
            raise ValueError(dname)
        R = mu[:, :, None] + rng.normal(0.0, sigma, size=(B, N, 2))
        S = R.sum(axis=2)
        order_S = np.argsort(S, axis=1)
        b_idx = np.arange(B)[:, None]

        for K in gcfg["K_list"]:
            K = int(K)
            R_ep = R[b_idx, order_S[:, N - K:], :]
            R_c = R[:, :K, :]
            m_candidates = sorted(set([1, max(1, K // 4), K // 2, K - 1]))
            # Sort by period-1 return r_{i,0}
            ord_ep = np.argsort(R_ep[:, :, 0], axis=1)
            ord_c = np.argsort(R_c[:, :, 0], axis=1)
            r2_ep_s = np.take_along_axis(R_ep[:, :, 1], ord_ep, axis=1)
            r2_c_s = np.take_along_axis(R_c[:, :, 1], ord_c, axis=1)
            ew_ep = R_ep[:, :, 1].mean(axis=1)
            ew_c = R_c[:, :, 1].mean(axis=1)
            for m_hold in m_candidates:
                g_ep = r2_ep_s[:, K - m_hold:].mean(axis=1) - ew_ep
                g_c = r2_c_s[:, K - m_hold:].mean(axis=1) - ew_c
                d_bp = (g_ep - g_c) * 1e4
                mean_bp = float(d_bp.mean())
                se_bp = float(d_bp.std(ddof=1) / math.sqrt(B))
                rows.append({
                    "drift": dname, "sig_mu": sm, "N": N, "K": K,
                    "K_parity": "even" if K % 2 == 0 else "odd",
                    "m_hold": m_hold, "B": B,
                    "D_mean_bp": mean_bp, "D_se_bp": se_bp,
                    "t_stat": mean_bp / se_bp if se_bp > 0 else 0.0,
                    "strictly_negative_95": (mean_bp + 1.96 * se_bp) < 0.0,
                })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "c6_general_k_lom_t2_verification.csv", index=False)
    print(f"[C6] General-K LO-m T=2 verification ({len(df)} rows): all_strictly_neg={bool(df['strictly_negative_95'].all())} in {time.time()-t0:.2f}s")
    return df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=str, default="configs/exp_finite_n_v2.yaml")
    parser.add_argument("--out-dir", type=str, default="results-v2/tables")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = out_dir.parent / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    t_all = time.time()
    c1 = run_c1_orig_full_k(cfg, out_dir)
    c2 = run_c2_phase_diagram(cfg, out_dir, smoke=args.smoke)
    c2b = run_c2b_fixed_r_boundary(cfg, out_dir, smoke=args.smoke)
    c3 = run_c3_mpmath_check(out_dir, smoke=args.smoke)
    c4 = run_c4_mc_wide_pool(cfg, out_dir, smoke=args.smoke)
    c5 = run_c5_lomom_migration(cfg, out_dir, smoke=args.smoke)
    c6 = run_c6_general_k_lom_t2(cfg, out_dir, smoke=args.smoke)

    summary = {
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "smoke": args.smoke,
        "elapsed_s": round(time.time() - t_all, 2),
        "seed_v2_finite_n": cfg["seed_v2_finite_n"],
        "row_counts": {
            "c1": len(c1), "c2": len(c2), "c2b": len(c2b),
            "c3": len(c3), "c4": len(c4), "c5": len(c5), "c6": len(c6),
        },
        "mpmath_max_abs_diff": float(c3["abs_diff"].max()),
        "mpmath_all_pass": bool(c3["pass_1e10"].all()),
        "general_k_lom_all_neg": bool(c6["strictly_negative_95"].all()),
    }
    (log_dir / "wp_c_finite_n_run.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[WP-C DONE] Total elapsed: {summary['elapsed_s']}s")


if __name__ == "__main__":
    main()
