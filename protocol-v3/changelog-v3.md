# Changelog V3 (From PR #3 / V2.0 to V3.0)

1. **R1 (Theorem 5B Retraction & Exact Finite-$N$ High-SNR Replacement)**:
   - Withdrew the false universal claim in PR #3 Theorem 5B that $\lim_{\theta\to\infty}\Delta_V(N, N-1; p, \theta) = +\infty$ for all $N \ge 3$ and $p \in (0, 1/2)$.
   - Verified Referee's exact rational counterexamples $C(3, 2; 0.4) = -3/125 = -0.024$ and $C(4, 3; 0.4) = -6/625 = -0.0096$, plus $N=4, p=0.05$ high-SNR all-positive behavior ($C(4,2;0.05)=+3059/80000, C(4,3;0.05)=+17005/1200000$).
   - Proved **Theorem 5-V3**: exact closed-form $C(N, N-1; p)$, unique sparsity phase boundary $p^*_N \in [1/3, 1/2)$, strictly negative $O(\theta)$ tie-breaker $C_1(N, N-1; p^*_N) < 0$ at $C=0$, and exact closed-form $K=2$ discriminant $C(N, 2; p) = p(1-p)[\frac{N}{2}(1-p)^{N-2}-1]$.
   - Strictly separated terminal sign, positive-region existence, crossing count, 2nd-crossing extinction, and critical-$\theta$ uniqueness.
2. **R2 (Exhaustive 180-Point Discrete Phase Diagram & Figure 2 Rebuild)**:
   - Replaced partial-$K$ scan for $N > 100$ with exhaustive integer evaluation $K = 2,\dots,N-1$ across all 180 C2 points (~28,800 `(N, K)` pairs).
   - Replaced erroneous `theta_min = 4.02` with exact continuous tangency $\theta_{\min}(0.05) = 4.24147$ ($y_{\text{tan}} = 1.33676$), verified globally across all 6 $p$ values.
   - Rebuilt Figure 2 directly from computed discrete nodes showing all observed regimes (`ALL_NEGATIVE`, `DOUBLE_NEG_POS_NEG`, `SINGLE_NEG_TO_POS`, `SINGLE_POS_TO_NEG`, `ALL_POSITIVE`, plus indeterminate/multi-crossing detection) with a pytest regression guard catching PR #3's 11/40 mismatches and asserting 0/40 mismatches in V3.
   - Added fixed-sample-size ($B=200,000$) independent MC checks removing adaptive-stopping CI bias.
3. **R3 (Size-Biased Gamma Scaling Proof Audit & Error Separation)**:
   - Corrected PR #3 proof line 272 sign error (`ln(F_Y(y)/\varepsilon_2^*) < 0` on the left tail).
   - Explicitly downgraded joint $(N, \theta)$ $\mathrm{Gamma}(r+1,1)$ scaling to **Numerical Scaling Law / Conjecture 5C**, listing exact missing uniform-control steps.
   - Separated standardized boundary ratio error ($N\varepsilon_2^*/e^{\psi(r+1)} - 1$) from explicit $\theta_{\text{crit}}$ prediction error (~20.3% at $N=100, p=0.05$) into distinct columns/tables.
4. **R4 (Universal Theorem 6A Proof, Fixed 6B Scaling, Rebuilt 6C & Arcsin Analysis)**:
   - Proved **Theorem 6A-Universal** extending $\mathbb{E}[D_{\text{LO-}m}] < 0$ from $T=2$ to **ALL $T \ge 2$ and ALL $L \in \{1,\dots,T-1\}$** via exact Gaussian conditional projection ($\beta_{T,L} = -L/(T-L)$) and explicit codimension-1 boundary-density surface integral for $H_{ik} < 0$.
   - Corrected Proposition 6B threshold scaling ($m_0/T$), `vol_floor`, and tradable history ($T\ge 3, L_{\text{vol}}\ge 2$).
   - Verified Referee's $K=3, m=1$ `arcsin` first-order $\gamma$-derivative for `LO-REV` and contrasted it with exact even-$K$ ($K=2m$) sign-flip symmetry ($P_i \equiv 1/2$, zero first-order term).
   - Separated unconditionally proved non-mirrored rank reversal on common tradable dates (`IVOL vs EW` and `IVOL vs L-REV`) from conditional continuity corollary (`IVOL vs LO-REV`).
   - Renamed "有界对数正态简单收益" to "下界为 $-1$、上方无界的对数正态简单收益" and separated D5 equal-arithmetic-mean vs equal-log-mean results cleanly.
5. **R5 (Paired CRN Bootstrap Variance Decomposition & Compound/IVOL Calibration)**:
   - Introduced exact $O(N)$ analytical uniform random-subset average for `L-MOM`/`L-REV` (zero inner pool-sampling noise).
   - Paired fixed-$U_{EP}$ vs re-selected-$U_{EP}^*$ on the identical resampled panels (CRN) and added inner-$M_{\text{sub}} \in \{10, 50, 200\}$ convergence sweep isolating true re-selection uncertainty from inner pool-draw noise.
   - Expanded coverage calibration to include `compound` selection and `IVOL` with Clopper–Pearson exact binomial CIs and truth MC SE; removed uncentered bootstrap $p$-value claims and Tier-1 CI conflation.
6. **R6 (Unified-Coordinate Cross-Window Rolling TC)**:
   - Replaced per-window weight reset in D4 with full 49-industry coordinate holdings propagation across all 60-month window boundaries for BOTH strategy and EW legs, decomposing exit/entry/retain turnover.
   - Verified with 6 hand-calculable regression tests, recomputed full D4 & Table 6, reported exact before-vs-after diffs, listed all configs exceeding `0.04 pp/yr`, and explicitly distinguished D2 (`vol_window=3`) from D4 (`vol_window=12`).
7. **Paper V3 Clean Academic Positioning**:
   - Removed all internal workflow/PR numbers, fake referee Q&A, and unsupported priority claims ("彻底攻克"/"首次"); added explicit economic magnitude caveats (`0.0078 bp/期`) and granular literature-inheritance vs novelty matrix.
