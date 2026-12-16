# The price of evaluating a screened pair

**Exact unbiasedness and deceptive bootstrap coverage after ex-post asset selection**

Working paper V5 | 16 December 2026 | Research draft, not peer reviewed

## Abstract

When the two best full-history assets are retained, can the same data support unbiased evaluation of a lagged trading rule on a new panel? In an independent Gaussian return model the answer is no for hard screening, even when the variances are known. If the selection scores acquire Gaussian noise of variance $\lambda$ times the original score variance, exact unbiased estimation of the **changed** fresh-panel contrast is possible exactly when $T/(1+\lambda)+L\le T$, where $T$ is panel length and $L$ the signal lookback. The equality case requires a separate construction. A second problem survives even as mean reuse bias vanishes. At a local tie between assets of unequal volatility, the pool-specific payoff jumps. Replaying selection in a block bootstrap gives random mixture weights and an inconsistent distribution estimate, yet ideal percentile coverage at an exact tie converges to its nominal level. In 1,200 simulated panels of length 1,920, frozen and replayed 95% intervals cover the same-history mean in 0% and 94.6% of cases; changing the signed gap to minus one standard error gives 35.8% and 86.0%. An industry-portfolio application illustrates selection instability, not a test of individual-stock delistings.

**Keywords:** ex-post selection; evaluation bias; Gaussian randomization; nonregular inference; block bootstrap.

## 1. The question behind an apparently successful interval

A trading rule can use yesterday's information at every trade and still be evaluated on an asset pool chosen with tomorrow's data. Holding the selected assets fixed when resampling ignores the pool construction. Repeating the screen looks like an obvious fix. We ask what distribution this second procedure estimates, and whether its mean can be used to correct selection bias.

The earlier [V4 study](../paper-v4/manuscript-v4.md) compared fixed and replayed pools in a broad calibration. Its factor-plus-autoregression experiment prompted the present question; it did not establish general validity. We narrow the problem to a pair with a one-position momentum rule. This restriction permits an exact separation of three issues: a repeated-panel expectation, the cost of evaluating on the same data, and uncertainty about which pair will be chosen. The empirical exercise later restores the 49-industry universe, not the assumptions of the theorem.

Post-selection failures, Gaussian sample splitting, and unbiased evaluation of shallower selectors are not new. [Chen et al. (2026, Appendix B.1)](https://arxiv.org/abs/2511.11862v2) study selection utility in the Gaussian sequence model. [Shah and Li (2026, Theorems 2 and 4)](https://arxiv.org/abs/2610.08719) give a sharp depth condition for best-of-$N$ evaluation and a Gaussian two-candidate estimator. With equal noise, subtracting the midpoint in their equation (3) gives exactly our inner payoff kernel. Their Proposition 3 and Appendix A also use the complex Gaussian likelihood and Fourier argument. In contrast to their one-stage impossibility at full depth, the nested gate here contributes a two-dimensional corner factor and admits equality at the combined information boundary. [García Rasines and Young (2023)](https://academic.oup.com/biomet/article/110/3/597/6955603) analyze Gaussian randomized splitting. Our candidate contribution is narrower: the continuous information boundary, including equality, for a **top-two gate multiplied by a different, lag-dependent selection payoff**, together with the local coverage and correction laws for this contrast. Neither the general idea of a depth constraint nor the one-pair kernel alone is claimed as original. The [prior-art audit](theory/PRIOR_ART.md) and [second collision check](review/COLLISIONS.md) give comparisons and search limits.

This framing differs from [Andrews, Kitagawa and McCloskey (2024)](https://doi.org/10.1093/qje/qjad043), where inference concerns the selected winner. The nearby obstacles here are random bootstrap rank laws in [Hall and Miller](https://arxiv.org/abs/0911.3749) and local distribution-estimation failures in [Leeb and Pötscher](https://arxiv.org/abs/0704.1584). The industrial panel addresses the type of look-ahead problem considered by [Daniel, Sornette and Wohrmann](https://arxiv.org/abs/0810.1922), not a reconstruction of historical index membership.

## 2. One statistic, two expectations

For $N\ge3$, let $X_{it}$ be independent normal observations on $T$ dates, with unrestricted means $\mu_i$ and positive variances $\sigma_i^2$. Treat them as arithmetic statistical returns. Select the two highest sample means $S_i$. For each pair $j=(i,k)$ set $Y_{jt}=X_{it}-X_{kt}$ and define

$$
G_j=\frac{1}{T-L}\sum_{t=L+1}^T
\left(\mathbf1\left\{\sum_{r=1}^L Y_{j,t-r}>0\right\}-\frac12\right)Y_{jt}.
$$

Here $1\le L<T$; $G_j$ is the lagged winner's return less the same pair's equal-weight return. Write $C=\binom{N}{2}$, $w_j(S)=\mathbf1\{j\text{ selected}\}-1/C$ and $D_T=\sum_j w_j(S)G_j$. Averaging all pairs integrates out a uniform same-size control on that very panel. No market factor or independently simulated control appears.

Let $p_j$ denote the selection probability, $\Delta_j=\mu_i-\mu_k$, $s_j^2=\sigma_i^2+\sigma_k^2$, and $g_j(x)=x[\Phi(\sqrt L\,x/s_j)-1/2]$. Define

$$
\theta_T=E D_T,\quad
\theta_{\rm new}=\sum_j(p_j-1/C)g_j(\Delta_j),\quad
R_T=\theta_T-\theta_{\rm new}.
$$

The second expectation uses the original screen and an independent panel for all payoffs. It averages over screens. It is not a conditional forecast given today's chosen assets. The difference $R_T$ is the sum of selection-payoff covariances. The raw statistic is unbiased for $\theta_T$ by construction. A biased estimate of the second target need not overstate it.

## 3. Exact correction has an information cost

Replace the screen by $A=S+\eta$, with independent Gaussian noise of variance $\lambda\sigma_i^2/T$ in coordinate $i$. Denote the resulting fresh-panel target by $\psi_\lambda$, so $\psi_0=\theta_{\rm new}$. The following result concerns an estimator integrable and unbiased for **every** mean vector, not an estimator at a finite grid of parameters.

**Boundary theorem.** With known variances, $\psi_\lambda$ admits such an estimator if and only if

$$
\frac{T}{1+\lambda}+L\le T
\qquad\Longleftrightarrow\qquad
\lambda\ge\frac{L}{T-L}.
$$

The result extends to unknown positive marginal variances when $T\ge3$ under the same independent Gaussian model. It does not authorize substituting estimated variances in the confidence interval below. In particular, no unbiased correction for the hard-screen fresh target exists on the full family. A randomized procedure does not evade this statement: changing the screen changes the target.

**Proof outline.** Above the boundary, $U=S-\eta/\lambda$ is independent of $A$ with effective sample size $n=T\lambda/(1+\lambda)>L$. For $b^2=s_j^2/L-s_j^2/n$ define

$$
H_{n,j}(x)=x[\Phi(x/b)-1/2]-\frac{s_j^2}{nb}\phi(x/b).
$$

Using $H_{n,j}(U_i-U_k)$ as payoff gives the required expectation by Gaussian convolution. For the original same-history mean, conditioning $D_T$ on $S$ instead gives the no-higher-variance Rao–Blackwell statistic $D_{\rm RB}=\sum_j w_j(S)H_{T,j}(S_i-S_k)$. These are different uses of the same identity. At equality $b=0$, direct substitution is invalid. Integrating the missing density term at zero conditional on the scores cancels the extra expectation in the absolute spread. The unknown-variance construction uses two orthogonal residual contrasts and an angular integral.

For necessity, extend the expectation of any candidate estimator analytically along the complex mean ray $z(\sigma_1^2,-\sigma_2^2,0,\ldots,0)$. On $z=it$ its magnitude cannot grow faster than a constant times $\exp(Ts_{12}^2t^2/2)$. The outer selection probability for pair 12 has a quadrant Fourier integral with a strictly positive corner coefficient. Its product with the payoff grows in magnitude as a positive constant times $t^{-2}\exp[(T/(1+\lambda)+L)s_{12}^2t^2/2]$. Every competing pair has a strictly smaller exponential rate. The growth rates conflict below the boundary. See [Appendix A, §§2–3](theory/RESULTS.md) and [Appendix B](theory/UNKNOWN_VARIANCE.md) for the complete arguments.

## 4. Why the reselected bootstrap can appear calibrated

For $N=3$ fix $a>0$ and put $\mu_T=(a,h s_{23}/(2\sqrt T),-h s_{23}/(2\sqrt T))$. The standardized observed gap $\widehat h=h+Z$ has $Z$ standard normal. Asset 1 is included with probability approaching one. The choice between assets 2 and 3 changes the limiting pair payoff by $J=g_{12}(a)-g_{13}(a)$, nonzero when their variances differ. Writing $d_{13}$ for the limiting pair-13 payoff minus the uniform control, we have

$$
D_T=d_{13}+J\mathbf1\{\widehat h>0\}+O_{L^2}(T^{-1/2}),\qquad
R_T=-A(a)\phi(h)/\sqrt T+O(T^{-1}),
$$

where $A(a)=[\sigma_2^2g'_{12}(a)+\sigma_3^2g'_{13}(a)]/s_{23}>0$. Thus **dispersion can persist while reuse bias vanishes**. Replacing unknown $a,h$ in this leading correction with sample estimates smooths $\phi(h)$ to $\phi(h/\sqrt2)/\sqrt2$ in expectation. The leading absolute bias can grow rather than shrink when $|h|>\sqrt{6\log2}$.

Our circular blocks carry both the score contributions and all already evaluated pair payoffs. The first $L$ payoff rows are zero; subsequent rows are multiplied by $T/(T-L)$. Resampling preserves the original lag history attached to each date, not a rebuilt strategy across a splice. All assets travel together. This differs from applying a strategy anew to a concatenated path. Under fixed separation, growing blocks of length $o(T)$ recover the ordinary centered root-$T$ law. Locally, assume $J\ne0$ throughout the following comparisons. The true limiting probability on the pair-12 atom is $\Phi(h)$. For a full-size replay the corresponding conditional weight is approximately $\Phi(h+Z)$; freezing uses an indicator instead. Neither converges to the required weight. At $h=0$ the replay probability itself approaches a uniform law. A smaller replay of length $m$ with $m/T\to0$ restores the unscaled law at the exact tie but puts weight $1/2$ on both atoms for every fixed local gap.

For ideal percentile endpoints and $J\ne0$, the replay interval straddles the mean when the random weight lies between the two tail probabilities. Limiting coverage at nominal 95% is

$$
\Phi(1.95996-h)-\Phi(-1.95996-h).
$$

It equals 95% at the exact tie despite inconsistency. The frozen interval misses asymptotically. A conventional correction $2D_T-E^*D_T^*$ moves the realized atom farther from its mixture mean for either outcome, increasing limiting MSE at every fixed local $h$. At $h=0$ the corrected-to-raw limiting MSE ratio is $7/3$, obtained by integrating $(2\mathbf1\{u>1/2\}-u-1/2)^2$ over the unit interval and dividing by $1/4$.

A conservative alternative projects a simultaneous Gaussian mean box through possible pair probabilities and payoffs, adding a covariance bound for reuse. It covers $\theta_T$ with at least 95% probability in the specified known-variance model. It cannot guarantee narrow intervals: even the two-point local experiment rules out a common consistent estimator at distinct $h$ when $J\ne0$. Full proofs and exact qualifications appear in [Appendix A, §§4–6](theory/RESULTS.md).

## 5. Finite panels and the price of correction

The [protocol](PROTOCOL.md) specifies 25 designs, plus two independent-seed replications. A [supplement](SUPPLEMENT.md) adds three $h=3$ cells and randomized corrections. A separate internal reviewer had evaluated the original deterministic oracle before the supplement. No supplemental outcomes or outer simulations had been run. This is a versioned computational design, not an externally registered or fully blind study.

We use $a=.04$, $(\sigma_1,\sigma_2,\sigma_3)=(.03,.015,.09)$, and $L=1$. A fixed difference of .02 separates the two competitors in the regular design. Controls equalize their standard deviations to .045 or swap them. Separate stationary Gaussian AR(1) checks use coefficient .4 with unchanged marginal variances. Each of 30 runs has 1,200 independently generated panels, 499 full-length paired bootstrap draws per panel, and 499 smaller draws at $m=\lfloor T^{.7}\rfloor$. Circular blocks have length nearest to the cube root of the resample size. Quantiles use linear interpolation.

Truth is obtained by integrating over a single standardized pair-score difference. Conditioning a Gaussian time series on that difference also allows the AR checks. Summing over the three possible winning pairs gives a finite-$T$ target, not its limiting approximation. Independent checks using 250,000 Gaussian score draws per iid cell or 100,000 full AR panel pairs per dependent cell place all same-history and fresh-panel discrepancies within 2.50 Monte Carlo standard errors. The quadrature routine's reported errors are numerical diagnostics, not formal enclosures.

**Table 1.** Coverage of $\theta_T$ in percent. Standard errors in parentheses are Monte Carlo percentage points, not empirical uncertainty. The last column is mean width of the replay interval in basis points per period.

| $T$ | Gap | Frozen | Replay | Projection | Width |
|---:|:---|---:|---:|---:|---:|
| 120 | Tie | 61.0 (1.4) | 96.4 (0.5) | 100.0 | 170.1 |
| 480 | Tie | 10.8 (0.9) | 94.8 (0.6) | 100.0 | 126.7 |
| 1,920 | Tie | 0.0 | 94.6 (0.7) | 99.8 | 105.0 |
| 1,920 | $h=-1$ | 35.8 (1.4) | 86.0 (1.0) | 99.9 | 97.6 |
| 1,920 | $h=1$ | 45.8 (1.4) | 96.8 (0.5) | 100.0 | 92.0 |
| 1,920 | $h=2$ | 91.5 (0.8) | 97.2 (0.5) | 100.0 | 60.4 |
| 1,920 | $h=3$ | 94.1 (0.7) | 95.3 (0.6) | 100.0 | 38.7 |
| 1,920 | Fixed | 94.0 (0.7) | 94.0 (0.7) | 100.0 | 30.7 |

Wilson endpoints at zero or all hits are rounded to the probability boundary. At zero hits the upper Wilson 95% endpoint is 0.32%, not zero. At the long tie the replay interval's Wilson limits are 93.15% and 95.73%. Its width exceeds the frozen width by 76.81 basis points (paired SE 0.63); projection costs another 33.82 basis points on average. The independent seed at $T=480$ gives 10.1% frozen and 95.3% replay coverage at the tie. Full [coverage](out/coverage.csv), [paired differences](out/paired.csv) and [weights](out/weights.csv) include all cells; no selection for statistical significance was made.

![Tie experiment: Wilson bars for coverage and cross-panel standard deviation of the pair-12 selection weight. Dashed lines mark nominal 95% coverage and the uniform standard deviation.](out/tie.svg)

The mean replay weight at the long tie is 0.509, near the population value of 0.5. The exact-tie limiting coverage with 499 draws and linear quantiles is 94.8%, not 95%: the count on the lower atom mixes a binomial over a uniform probability, so counts 0 through 499 are equiprobable and 13 through 486 cover the midpoint. The replay weight's cross-panel standard deviation is 0.287, near $1/\sqrt{12}$ rather than zero. The smaller replay reduces this to 0.122. When $h=1$, however, its mean is 0.617 against the required 0.841. A less variable weight need not be a better estimate.

**Where the limit is a poor guide.** At $h=3$ the ideal asymptotic coverage is about 14.9%, far from the observed 95.25%. The limiting target sits only $|J|\Phi(-3)$, about 0.12 basis point, from the closer atom; the finite frozen half-width is about 14.6 basis points. Finite within-pair dispersion is still decisive. Even $h=1$ and $h=-1$ show a sizable asymmetry absent from the ideal limit. The simulation neither establishes that limit nor identifies a practical sample length at which it applies.

Equalizing competitors' variances removes the payoff jump. At $T=1920$ the frozen interval then covers 96.5%, rather than zero. Swapping unequal variances gives 0% and 95.25% frozen and replay coverage; this is a relabeling check, not a new population. In the AR stress at $T=480$ and $h=1$, coverage is 85.0% versus 98.2%. No projection guarantee is applied there.

**Table 2.** Fresh-panel RMSE in basis points at $T=1920$. The first five columns of [point-estimator results](out/estimators.csv) identify each design and method; the file includes bias, standard errors and paired MSE differences.

| Estimator | $h=-1$ | Tie | $h=1$ | $h=2$ | Fixed |
|:---|---:|---:|---:|---:|---:|
| Raw | 35.41 | 45.42 | 31.71 | 14.33 | 8.09 |
| Conditional | 35.12 | 44.91 | 30.90 | 12.84 | 4.53 |
| Leading plug-in | 35.53 | 44.94 | 30.68 | 12.69 | 4.53 |
| Replay mean | 24.72 | 26.73 | 23.19 | 12.74 | 8.08 |
| Smaller replay mean | 18.82 | 14.37 | 27.62 | 25.41 | 8.13 |
| Twice raw minus replay | 52.48 | 69.02 | 48.34 | 22.30 | 8.12 |

At the tie, the finite-sample reuse term is negative: $-10.83$, $-5.41$ and $-2.70$ basis points at the three horizons. At $T=1920$ the correction adds about 2,701 squared basis points to fresh-target MSE (paired SE 56). The smaller replay mean performs well at the tie but loses to the raw estimate at $h=2$. The plug-in does not uniformly dominate the conditional estimate. These are not a tournament to pick a trading rule.

**Randomized evaluation.** At $T=1920,h=1$, light randomization $\lambda=2/(T-2)$ leaves two effective evaluation observations. Its RMSE is 193.2 basis points against its own target, which moves by less than 0.02 basis point. With $\lambda=1$ the RMSE falls to 34.4 basis points, but the target moves by $-6.35$ basis points. Unbiasedness can be expensive; comparing these errors without their [target shifts](out/randomized.csv) would be misleading.

A separate, exploratory [boundary check](theory/boundary_check.csv) uses four designs, each with 400,000 Gaussian draws. The known-variance and angular constructions differ from the randomized oracle by at most 1.26 Monte Carlo standard errors. Omitting the density correction misses by at least 167. A second [raw-panel implementation](review/angular_check.csv) checks the unknown-variance estimator at equality and in the interior over eight runs of 100,000 panels each. These are checks against coding errors, not proofs of unbiasedness.

## 6. Industry portfolios: what the data can show

We use the [Kenneth French 49 Industry Portfolios](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_49_ind_port.html), value- and equal-weighted, from July 1969 through October 2026. The archived hash and ordering match V4. All 688 months are complete in this window. This is one revised industry history, not an as-released stock database. The screen deliberately looks forward; only the trading signal within a given pool is restricted to past observations.

The primary exercise uses two industries with one lag. The V4 bridge selects 15 and holds the top seven by past three-month sum; both bridge contrasts match V4 to within $10^{-13}$ in monthly decimal units. Signals split exact cutoff ties, and the uniform control integrates over every same-size pool via V4's hypergeometric weights. The 1,999 shared calendar draws at each block length resample precomputed signals with their original evaluation dates. The same-history statistic uses all months for screening, excluding the initial lag from evaluation. No claim is made to reproduce V4's original path-resampling intervals.

**Table 3.** Historical contrasts and descriptive bootstrap ranges, basis points per month. Block length 12. Replacement is the mean fraction of positions in the original screened **pool** replaced, not trading turnover. The last column compares a screen based on 1997 onward with one fixed through December 1996, both evaluated on January 1997 through October 2026.

| Panel | $K$ | $D_T$ | Frozen 95% range | Replay 95% range | Replaced | Split difference |
|:---|---:|---:|:---|:---|---:|---:|
| VW | 2 | -16.57 | [-43.44, 10.29] | [-35.28, 58.82] | 64.6% | -47.48 |
| EW | 2 | -9.69 | [-31.86, 12.43] | [-55.04, 51.24] | 62.2% | -7.02 |
| VW | 15 | 8.57 | [-0.30, 16.73] | [-12.17, 13.78] | 40.2% | 29.32 |
| EW | 15 | -5.28 | [-15.38, 5.20] | [-14.82, 11.74] | 30.4% | 3.93 |

The two leading VW industries, Smoke and Guns, stay together in only 11.6% of primary resamples. Their frozen mean is negative, while the mean of the replayed contrast is positive. Across the two-asset VW checks at six and 24 months, average replacement remains around 65%. Every primary empirical range includes zero. The positive and negative split differences concern screens built from unequal windows in different market regimes; they do not identify $R_T$. The split is not an untouched validation sample. [Full levels and pool identities](out/kf_levels.csv) and [all lengths](out/kf_blocks.csv) are archived.

## 7. Limits and implications

The target must be specified before choosing an interval. A stable winner permits conventional inference in this model. A noisy boundary with unequal attainable payoffs can instead leave permanent uncertainty over the selected rule, even when the expected cost of reuse is small. An interval can look calibrated at a single tie while estimating the wrong law. Adding noise to the selector supports a different question; it does not deliver a free correction for the original one.

The sharp result is for a fixed number of independent Gaussian assets, a top-two outer screen, a single lag-based holding and a same-pool arithmetic benchmark. Unknown variances are not the same as unknown dependence. The empirical results neither verify those assumptions nor prove a profitable anomaly. Extending the information boundary to correlated returns or larger outer pools remains open here. Publication priority and validity outside these restrictions require further review.

**Reproducibility.** The [study guide](README.md) links the implementation, independent checks, chronology and data requirements. Appendices contain the full mathematical details. The material is a research draft and needs human authorship, citation and attribution review before submission.
