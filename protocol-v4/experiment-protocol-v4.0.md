# Experiment Protocol V4.0 (Pre-Registered & Frozen Before V4 Execution)

- **Machine-Readable Specification**: `protocol-v4/protocol-v4.0.json`
- **Data Integrity Manifest**: `protocol-v4/data-manifest-v4.json`
- **Research Baseline (Untouched)**: PR #4 commit `56b95758e3ac54b6c011bddc80c05cca8ec0ccde` (`research/pr3-major-revision`)
- **Review Reference (Read-Only)**: `origin/main` commit `a3d0d9699c7a6caad637bccc356255449d98d4c9` (`docs/reviews/pr4/`)
- **Target Branch**: `research/pr4-reproducible-v4`

## 1. Pre-Registered Design Commitments (Zero Unlogged Deviations)
1. **Part A (Theorem 6A & Proposition 6C)**:
   - Retract the false equal-magnitude mirror formula $D_{\mathrm{LO-REV}, m} = -D_{\mathrm{LO-MOM}, m}$ for general $m \neq K/2$; establish the exact zero-cost poolwise complementary identity $D_{\mathrm{bottom}, m} = -\frac{K-m}{m}D_{\mathrm{top}, K-m}$, proving strict positivity $\mathbb{E}[D_{\mathrm{bottom}, m}] > 0$ for all $m \in \{1,\dots,K-1\}$ while separating sign, magnitude, and ranking.
   - Verify the $N=4, K=3, T=2, L=m=1$ counterexample independently of `check_pr4.py`'s trapezoidal rule via both piecewise Gauss-Legendre integration (`GL64` vs `GL96`) and fixed-$B=2,000,000$ paired Monte Carlo with paired SE.
   - Tighten Theorem 6A strictness (real-analytic Gaussian convolution strict log-concavity; fix heteroskedasticity remark so $\beta_{T,L}$ invariance vs common-scale/exchangeability breakdown is exact) and test asymmetric log-concave (shifted Exponential, Gamma), degenerate drift, and $L = T - 1$.
   - Prove the exact general-$(K, m)$ zero-slope first-order derivative sign under i.i.d. random positive scales ($\text{sgn}(K - 2m)$), cleanly distinguishing random i.i.d. scales from fixed heteroskedastic vectors and separating `IVOL vs EW`, `IVOL vs L-REV`, and conditional (H0) `IVOL vs LO-REV`.
2. **Part B (General-$K$ Finite-$N$ Theory & Phase Diagram)**:
   - Prove the exact general-$K$ identity $\frac{C(N,K;p)}{p(1-p)} = \frac{N(N-1)}{K(K-1)}\mathbb{E}\bigl[\frac{(K-1-X)_+}{N-1-X}\bigr] - 1$ ($X \sim \mathrm{Bin}(N-2, p)$), establishing a **unique exact sparsity phase boundary $p^*_{N,K} \in (0, 1)$ for EVERY $2 \le K \le N-1$**, plus the **strictly negative $O(\theta)$ tie-breaker $C_1(N, K; p^*_{N,K}) < 0$** (controlling the no-misordering tail without pretending conditioned $Z \mid E_\theta$ is independent normal!), closing $K = 2$ equality and general-$K$ equality simultaneously!
   - Fix `p*_5 = 0.38936508` and `p*_10 = 0.44482325` typos; label $\theta_{\min}(0.05) \approx 4.24147$ explicitly as a numerically localized tangency estimate; keep Conjecture 5C downgraded; recompute and compare all 180 sequences and 31,320 points.
3. **Part C (Exact Basis-Point KF49 Signals & Clean Boundary TC Attribution)**:
   - Enforce strict data-manifest validation (SHA-256, shape `(688, 49)`, dates `1969-07..2026-10`, exact 49 ordered column names — hard `ValueError` on mismatch!).
   - Compute KF49 rolling $L$-month momentum signals in **exact integer basis points** (`R_bp = rint(R * 10000)`), eliminating cross-environment $10^{-17}$ CSV float-parsing drift (verified by synthetic $10^{-16}$ perturbation invariance tests!). Keep simulated continuous returns unrounded.
   - Pre-specify **`tie_average`** as primary deterministic tie rule and **`index_lexicographic`** as secondary sensitivity rule across ALL estimators (point estimate, fixed/reselected bootstrap, exact control, rolling TC), unifying `vol_floor = 1e-4` everywhere.
   - Run clean boundary-toggle attribution (`boundary_tc_enabled = False vs True` on frozen panels/pools/signals/controls), equal-frequency 60m rolling random-pool control sensitivity, and full 192-pair / 576-row reporting (including near-zero sign flip `EW full_compound K=10 L=12 L-MOM` and `VW rolling K=25 L=3 LO-MOM`, with zero presupposition on 29 vs 30).
4. **Part D (Zero-Noise Exact Hypergeometric Control, Direct IVOL Quantile Convergence & Order-Independent 6-Scenario D2 Calibration)**:
   - Use **exact $O(N)$ analytical control** for `L-MOM` and **exact hypergeometric rank-weight analytical control** ($w_r = \frac{K}{Nm}\mathbb{P}(\mathrm{Hypergeom}(N-1,r,K-1) \le m-1)$ with tie averaging) for `LO-MOM` and `LO-REV` — ZERO inner pool-sampling noise for 3 of 4 strategies!
   - For `IVOL`, measure direct empirical quantile-width convergence across $M_{\mathrm{sub}} \in \{10, 50, 100, 200, 500\}$ and 5 independent seeds (reporting seed-to-seed MC SE, with ZERO ad-hoc variance subtraction!).
   - Assign every D2 scenario and role an **order-independent `SeedSequence`** stream (guaranteeing bit-for-bit identical output whether run sequentially, in parallel, reversed, or single-scenario!), covering all 6 scenarios (`M0_Homo_Sum`, `M1_Homo_Sum`, `M1c_Homo_Compound`, `M2_Hetero_Sum`, `M3_Hetero_Compound`, plus exploratory stress test `M4_Exploratory_FactorAR1_Compound`), reporting truth MC SE, Clopper–Pearson 95% CI, and truth-uncertainty sensitivity (`truth ± 1.96*SE`).
