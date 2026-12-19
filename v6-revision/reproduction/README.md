# Reproduction Package for the Revised Manuscript (`v6-revision/`)

This directory contains all scripts, executed outputs, checksums, and build instructions needed to reproduce every table, figure, and numerical diagnostic in `v6-revision/manuscript/main.pdf` (*Exact Unbiased Evaluation of Nested Gaussian Rankings*), without modifying any archived files in `v6/`, `v5/`, or `paper-v4/`.

## Provenance & Environment

- **Repository:** `https://github.com/zhoushuming073-cell/survivorship-bias`
- **Git HEAD audited:** `3656f1156d966359bbbb95db11139303ca62f74b` (`docs: unify repository navigation across the preserved V4–V6 research line`)
- **Archived V6 paper commit:** `59a89cd2064e9d354a7fb5b783fbb8b2bfda9d5f` (`git diff` confirms `v6/` is identical between `59a89cd` and `3656f11`)
- **Archived input checksums verified:**
  - `v6/out/endpoint.csv`: SHA-256 `ae270940bfd4ec6b30a9647f8e128d98a711fc911f8e955fb18aee9e3c137270`
  - `v6/review/rank_quadrature.csv`: SHA-256 `53c13711236bad99cb8cc3a0be2d173dabfc66d152d3855ee62bfd44af47dfbb`
- **Runtime environment verified:** Ubuntu 24.04 Linux, Python `3.12.16`, `numpy==2.3.5`, `scipy==1.17.0`, `matplotlib`, TeX Live (`pdflatex` + `bibtex`).
- **Thread determinism:** Run with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` from repository root.

---

## A. Recomputing Original Baseline Results (Executed & Verified)

These commands audit the archived V6 baseline code and outputs (`v6/out/endpoint.csv` and `v6/review/rank_quadrature.csv`), compute single-panel SD, MSE, RMSE, and MCSE for all 12 baseline rows (Table 3), and replay the exact PCG64 streams (`[20261217, cell, 0]`, $M = 240{,}000$) to obtain exact paired $\Delta\mathrm{MSE}$ and $\Delta\mathrm{RMSE}$ standard errors (Table 4, Cells 0–3).

### Commands

```bash
# 1. Verify archived unit tests and 400-path nontrigonometric identity
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6/test_v6.py -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6/review/pathwise.py

# 2. Recompute all 12 baseline rows + exact paired risk table (Cells 0-3)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6-revision/reproduction/recompute_original_metrics.py
```

### Executed Run Record & Outputs

- `v6/test_v6.py -v`: **5/5 tests passed** (`0.635 s`).
- `v6/review/pathwise.py`: **400/400 pathwise checks passed**, max discrepancy `1.39e-17`.
- `recompute_original_metrics.py`: **Passed** exact replay assertion (`max_abs_diff < 1e-15` against `v6/out/endpoint.csv` for both means and sample SDs in all 4 equality cells).
- Saved outputs:
  - `out/original_12rows_metrics.csv` — all 12 baseline rows with QMC, Quad-144, Mean, Bias, MCSE, $z$, SD, RMSE (bp), and MSE ($\text{bp}^2$).
  - `out/original_4cells_paired_risk.csv` — exact paired $\Delta\mathrm{MSE}$, $\Delta\mathrm{RMSE}$, SEs, $z_{\Delta\mathrm{MSE}}$, RMSE ratio, correlation, and facet SD for Cells 0–3.
  - `out/original_recompute_meta.json` — git HEAD, input SHA-256 hashes, Python/NumPy versions, and confirmation that corrected RMSE exceeds omitted-facet RMSE in **3 of 4** baseline cells (Cells 1, 2, 3; lower in Cell 0).

---

## B. Post-Review Exploratory Supplementary Experiments & Figures (Executed & Verified)

All experiments in this category are **post-review exploratory checks** added during manuscript revision and are explicitly separated from the original frozen baseline design in Section 6.3, Tables 4–5, and Figure 3.

### 1. Dropping Two Assets ($N=5, K=3, r=2, T=8, L=3$) under $\rho = +0.65$ and $\rho = -0.35$

- **Configuration:**
  - $\mu = (0.045, 0.020, 0.008, 0.007, -0.020)$, $\sigma = (0.030, 0.047, 0.028, 0.075, 0.038)$, $\Sigma_{ij} = \sigma_i\sigma_j\rho^{|i-j|}$.
  - **S1\*** ($\rho = +0.65$): $\lambda_{\min}(\Sigma) = 2.79 \times 10^{-4} > 0$, $\kappa(\Sigma) = 26.60$.
  - **S2\*** ($\rho = -0.35$): $\lambda_{\min}(\Sigma) = 5.72 \times 10^{-4} > 0$, $\kappa(\Sigma) = 10.54$.
  - Regimes: equality ($\lambda_* = 0.6$, paired `corrected` vs. `omit_facet` on common random numbers) and strict interior ($\lambda = 1.2$, independent stream).
  - Pre-specified seed: PCG64 `[20261218, case_idx, role_idx]`, $M = 240{,}000$ replications per regime.
  - Dual independent references: $12 \times 2^{16}$ split-rank scrambled Sobol QMC + deterministic Gauss–Legendre orthant quadrature (`v6/review/ranking_oracle.py`) at orders $48, 96, 144$.
  - Code-level invariants: 200-path nontrigonometric equality check, common-shift invariance, and coordinate permutation invariance.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6-revision/reproduction/run_supplementary_n5k3.py
```

- **Executed Run Record & Outputs (~95 s total):**
  - QMC vs. Quad-144 max absolute difference across all 4 targets: `0.0086 bp` (`<= 0.009 bp`); Quad-48 to Quad-144 drift `<= 0.0007 bp`.
  - Pathwise nontrigonometric max error: `1.04e-17` (S1*), `1.39e-17` (S2*); shift invariance `<= 5.56e-16`; permutation invariance `<= 1.39e-17`.
  - Calibration: S1* equality $z = +0.86$ (omit facet $z = +43.36$); S2* equality $z = +0.17$ (omit facet $z = +25.41$).
  - Paired risk: corrected RMSE exceeds omitted-facet RMSE in both cases (S1*: $88.99$ vs. $58.58$ bp, $+51.9\%$, $z_{\Delta\mathrm{MSE}} = +233.4$; S2*: $120.40$ vs. $72.82$ bp, $+65.3\%$, $z_{\Delta\mathrm{MSE}} = +274.1$).
  - Saved outputs: `out/supplementary_n5k3_metrics.csv`, `out/supplementary_n5k3_paired_risk.csv`, `out/supplementary_n5k3_meta.json`.

### 2. Pedagogical 3-Asset Example & Single-Thread Enumeration Timing

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6-revision/reproduction/pedagogical_and_scaling.py
```

- Computes exact values for Figure 1 and Section 1–2 (`mu = (0.014, 0.011, 0)`, `sigma = 0.05 I_3`, `T=120, L=20, lambda=0.2`: $g_{\{1,2\}} = 2.26$, $g_{\{1,3\}} = 43.69$, $g_{\{2,3\}} = 28.24$ bp; $p_{\{1,2\}} = 0.9242$; screened avg $5.10$ bp vs. uniform avg $24.73$ bp $\Rightarrow \Psi_{0.2} = -19.63$ bp) and 1,000-panel direct enumeration timings (`0.016 ms` at $(5,4)$, `0.013 ms` at $(5,3)$, `0.518 ms` at $(10,5)$, `2.49 ms` at $(12,6)$).
- Saved output: `out/pedagogical_and_scaling.json`.

### 3. Vector Figures and Manuscript PDF Compilation

```bash
python3 v6-revision/reproduction/generate_figures.py
bash v6-revision/manuscript/build.sh
```

- Generates `v6-revision/manuscript/figures/{fig1_two_benchmarks.pdf, fig2_information_boundary.pdf, fig3_risk_tradeoff.pdf}` and compiles `v6-revision/manuscript/main.pdf` (30 pages, zero LaTeX/BibTeX warnings).

---

## C. Design-Only / Not Executed Items (Future Work Plan)

The following extensions are discussed in Sections 5.4, 6.4, and 7 of the manuscript as methodological remarks or open directions and were **not** executed as simulation experiments in this revision:

1. **Partial Rao–Blackwellization over the $(T-1)$-dimensional residual subspace ($T > 3$):**
   - *Design:* For $T > 3$, replace the single fixed Helmert pair $(C_1, D)$ in Algorithm 1 by an average over $B_{\mathrm{RB}}$ random orthonormal pairs drawn from the $(T-1)$-dimensional orthogonal complement of $\mathbf{1}_T$ (and/or average the leading term over $\vartheta \in [0,2\pi)$). Preserves exact unbiasedness for $\Psi_{\lambda_*}$ while monotonically reducing variance toward the abstract UMVUE.
   - *Status:* Not implemented or benchmarked here; noted in Section 5.4 and Section 7.
2. **Large-$N$ numerical benchmarking of the $O(N^3)$ hypergeometric reduction (Remark 2):**
   - *Design:* Replace the explicit $\binom{N}{K}$-pool loop in Algorithm 1 Line 12 by the exact binomial product in eq. (28) and the sorted rank-weight reduction in Appendix C.2. Algebraic equivalence was verified symbolically and on small $(N,K,r)$ test vectors during proof checking, but large-$N$ runtime and floating-point precision benchmarks ($N \in \{50, 100, 500\}$) were not run.
   - *Status:* Algebraic remark only; explicitly disclaims unbenchmarked large-universe scalability (Section 6.4).
3. **Bias–variance competition against regularized / empirical-Bayes / shrinkage estimators on the same target $\Psi_\lambda$:**
   - *Design:* Compare exact unbiased estimators (including partially Rao–Blackwellized variants) against regularized or empirical-Bayes plug-in estimators targeting the same $\Psi_\lambda$ across regimes of signal-to-noise ratio and $T$.
   - *Status:* Identified as the priority open question in Section 7; not run.
4. **Departures from i.i.d. Gaussian assumptions:**
   - *Design:* Evaluate finite-sample bias and variance of Algorithm 1 under heavy-tailed (Student-$t$) innovations, weak serial dependence, or rank-deficient covariance matrices.
   - *Status:* Explicitly out of scope for this revision (Section 7).
