# The information boundary of nested Gaussian rankings

**Exact unbiased evaluation with the screening and evaluation budget exhausted**

V6 working paper | 16 December 2026 | Internal technical replication, not external peer review

## Abstract

A manager first retains the top $K$ assets by a noisy full-history score, then uses a distinct lagged rule to rank and hold $r$ of them. Can a length-$T$ panel support exact unbiased evaluation of the policy on a fresh history? For independent Gaussian dates and positive definite cross-sectional covariance, the exact criterion for $2\le K<N$ and $1\le r<K$ is $T/(1+\lambda)+L\le T$. Here $\lambda$ is the added outer-score variance relative to its original variance, and $L$ counts observations in the inner lag signal. The result permits unknown covariance when $T\ge3$. Below the boundary a complex Gaussian likelihood bound contradicts the joint growth of the outer ranking probability and the inner expected payoff. At equality the loss of a separate payoff observation can be remedied: conditioning a Gaussian surface term gives an ordinary finite-variance statistic, or, without knowing covariance, averaging over two roots of a shared residual rotation does so. The simulations validate the implementation at the boundary, not the necessity argument. Hard screening remains outside the unbiased region. Changing the screen changes the parameter.

## 1. The evaluation problem

Let $X_t$, $1\le t\le T$, be independent Gaussian $N_N(\mu,\Sigma)$ vectors with $\mu$ unrestricted and $\Sigma\succ0$. Returns are arithmetic statistical variables, not a model of compounded wealth. The outer score $A$ is the sample mean plus independent Gaussian noise with covariance $\lambda\Sigma/T$, $\lambda\ge0$. Define $q=T/(1+\lambda)$ and call $q$ the effective information in $A$, because $\operatorname{Cov}(A)=\Sigma/q$. It need not be an integer.

For a subset $V$ of size $K$, let $p_V$ be the probability that $A$ admits exactly $V$. Let $B$ be a fresh, independent $L$-date average with law $N_N(\mu,\Sigma/L)$. Within $V$, take the top $r$ scores by $B$ and put equal weight on them. Subtract the equal-weight return on all of $V$. Write $w_V(B)$ for these net weights, extended by zero outside $V$. The independent fresh payoff has conditional mean $\mu$, so the population payoff for this fixed pool is $g_V(\mu)=E[w_V(B)]^\top\mu$. The target is the scalar

$$
\Psi_\lambda(\mu,\Sigma)=\sum_{|V|=K}
  \left(p_V-\binom NK^{-1}\right)g_V(\mu).
$$

The control is uniform over all pools of size $K$. This is an **unconditional** policy evaluation: it averages over the outer screen, not just the realized winner. It is neither a conditional winner interval nor the expectation of a statistic that reuses its original screen history for payoffs. The latter is an easier estimand: its original plug-in panel statistic is unbiased by definition. For the hard screen $\Psi_0$, exact unbiased estimation is a different question.

## 2. Exact boundary, not just a splitting rule

**Theorem.** For fixed known $\Sigma\succ0$, $N\ge3$, $2\le K<N$, $1\le r<K$, $1\le L<T$, there is an integrable estimator unbiased for $\Psi_\lambda$ at every $\mu$ if and only if

$$
q+L\le T
\quad\Longleftrightarrow\quad
\lambda\ge \frac{L}{T-L}.
$$

When $T\ge3$, the same assertion holds simultaneously over unrestricted $\mu$ and all unknown $\Sigma\succ0$. At and above the boundary the constructions have finite variance. See the [mathematical supplement](theory/FRONTIER.md) for proofs and the parameter-domain details.

Above the boundary, combine $S$ and the outer perturbation into independent outer and evaluation scores. The evaluation score has information $n=T-q>L$. A second Gaussian contrast reserves exactly $L$ information for the inner ranking while creating an independent unbiased payoff evaluation. Above-boundary variance need not be small; the coefficient of the payoff contrast in this simple split diverges as $n$ decreases to $L$.

At equality, no mean-information budget remains for a third independent Gaussian payoff score alongside the two prescribed score laws. For unknown covariance let $C,D$ be orthogonal contrasts of the observed residuals, available for $T\ge3$. They each have covariance $\Sigma$ and are independent of the sample mean and each other. If covariance is known, one can instead draw auxiliary Gaussian contrasts without the residual requirement. Write $A=S+bC$, $U=S-cC$, with $b=\sqrt{\lambda/T}$ and $c=1/\sqrt{T\lambda}$. Then $U$ has exactly the desired inner law and is independent of $A$. Plugging $U$ into both the inner score and payoff yields a mean plus a correction: every exposed tie $U_i=U_j$ contributes a Gaussian surface term proportional to the variance of the spread, and only ties with exactly $r-1$ higher scores matter. In the known-covariance case the density contribution can be conditioned on $S$.

In the unknown-covariance case, estimate the spread variance by $(D_i-D_j)^2$. Do not divide by an estimated covariance or evaluate a delta function on historical data. Consider the entire residual pair under a shared rotation $C(\vartheta)=C\cos\vartheta+D\sin\vartheta$. The derivative of the payoff-side difference with respect to angle is the orthogonal spread, multiplied by $-c$. At a simple root $U_i(\vartheta)=U_j(\vartheta)$, the squared spread divided by the absolute derivative is its absolute spread divided by $c$. Summing the contributions at the two angles where the tie occurs yields a finite, explicit correction, weighted by whether the rotated outer screen admits the pool and whether the rotated inner tie is actually at the cutoff. Rotating **all coordinates at once** preserves the unknown joint covariance; separate rotations would generally fail. In either construction the initially singular boundary term becomes an ordinary random variable. Its upper bound is proportional to the Gaussian residual radius and ensures finite variance.

## 3. Why the lower bound is sharp

A normal location statistic integrable at every real mean has a complex-analytic restriction. Let $a=e_1-e_2$, $d=a^\top\Sigma a$, and extend along $\mu=z\Sigma a$. Any such statistic's mean on $z=it$ has magnitude at most a finite constant times $\exp(Tdt^2/2)$. This is the Gaussian likelihood ratio at the zero mean, not a bootstrap or a large-sample approximation.

Here the candidate payoff also extends analytically. For any retained pool containing both 1 and 2, condition on all scores other than those of assets 1 and 2, including the outsider maximum. Both admitted scores must beat it; integrating the Gaussian Fourier term on the quadrant gives a common-sign leading corner term of order $t^{-2}\exp(qdt^2/2)$. The inner payoff has an exposed tie where the same two coordinates straddle the inner cutoff. The rank weights jump there. The Gaussian tilt along the same spread gives an inner leading term with a strict opposite sign and rate $\exp(Ldt^2/2)$. Every pool containing both assets has the same sign in its leading product. Pools missing at least one of the two coordinates have strictly smaller Gaussian information in the payoff tilt by positive definiteness and the Schur complement. The uniform subtraction lacks the outer exponential rate. Consequently cancellation cannot remove the leading product rate.

An estimator's analytic growth is therefore too small if $q+L>T$. The polynomial prefactor does not rule out equality, and the construction in §2 attains it. This matters: a necessity argument based only on a scalar inner winner at its full depth incorrectly suggests equality should also fail for the nested parameter.

## 4. What was already known

[Shah and Li, *Holdout Best-of-N*](https://arxiv.org/abs/2610.08719), Proposition 3, Theorem 4 and equation (3), provide the closest comparison: a one-stage winner's expected payoff has a strict holdout-depth boundary; their Gaussian impossibility proof uses the same analytic/Fourier device. When their two candidates have equal noise, subtracting the midpoint in their conditional estimator gives the same one-pair kernel used in V5. We make no claim of invention for that kernel or proof device.

[Chen et al., *Compound Selection Decisions*](https://arxiv.org/abs/2511.11862v2), Appendices B.1 and D, already show related Gaussian unbiasedness obstructions and how randomization changes the estimand for linear selected welfare. [García Rasines and Young](https://academic.oup.com/biomet/article/110/3/597/6955603) and [Dharamshi et al.](https://arxiv.org/abs/2409.11497) supply context for splitting Gaussian information, including with unknown covariance. [Chen and Gao](https://arxiv.org/abs/2610.17458) use shared Gaussian rotations under unknown covariance for selective tests after clustering. Their proposition and appendix are antecedents to the rotation method, not the specific two-root facet correction. [Mikkelsen and Hansen](https://arxiv.org/abs/1601.03524), Theorem 2.4, and [Tibshirani](https://arxiv.org/abs/1402.1920) account for discontinuity contributions to Gaussian integration by parts. Neither Gaussian splitting nor a Gaussian facet identity is claimed as new.

The precise candidate increment is the combined boundary for an **outer rank-set gate times a different inner rank payoff**, the non-cancellation argument across all retained sets, and a constructive **attained** endpoint with unknown joint covariance. This is not a priority claim: a general Gaussian functional theorem may imply the boundary or a version of the rotation identity. Targeted [literature comparisons](review/REFEREE.md#closest-prior-art-and-publication-recommendation) and the [theory source ledger](theory/SOURCES.md) are not an exhaustive citation index or external review.

## 5. Targeted implementation checks

The [protocol](PROTOCOL.md) froze four diagnostic cells before new computations. We vary outer and inner dimensions and positive within-date correlation. Each configuration and each noise level uses 240,000 independent Gaussian draws with stream keys fixed in code. At equality we run the shared-angle estimator and a negative control omitting the facet. At twice the boundary noise we use the independent interior split. The fresh reference is computed directly from two separate rank distributions by randomized quasi-Monte Carlo. An internal referee computes a second reference via deterministic integration over ordered Gaussian contrasts, with separate paths and convergence checks. Neither reference uses the angle correction.

In the table, values are basis points per period. “Error” is estimate minus the independent split-rank QMC reference for that exact noise level, with its combined Monte Carlo standard error in parentheses. It is not error relative to the hard-screen target. The omitted-facet column applies only at equality.

| Cell | $(N,K,r)$ | $(T,L)$ | QMC truth at equality | Equality error | Interior error | Omitted-facet error |
|:--|:--|:--|--:|--:|--:|--:|
| V5 tie | (3,2,1) | (120,1) | 36.46 | -0.008 (0.366) | -0.850 (0.618) | -52.42 |
| Correlated 3-of-4 | (4,3,1) | (7,2) | 26.80 | 0.117 (0.361) | 0.974 (0.514) | -46.19 |
| Two inner positions | (4,3,2) | (7,2) | 6.53 | 0.014 (0.224) | -0.385 (0.298) | -19.63 |
| Correlated 4-of-5 | (5,4,2) | (8,3) | -26.81 | -0.045 (0.137) | -0.005 (0.213) | 6.49 |

All corrected endpoint discrepancies are below 0.34 combined standard error. All interior discrepancies are below 1.90. Omission errs in both directions, with a minimum absolute discrepancy above 68 standard errors in these cells. The maximum difference between the two reference implementations is $1.30\times10^{-6}$ in decimal return units, or about 0.013 basis point. Differences across quadrature orders are reported as diagnostics, not certified bounds. These experiments do not demonstrate low estimator risk or establish exact unbiasedness at untested settings. The [complete table](out/endpoint.csv) retains variance, source values and changed-target comparisons.

## 6. Exclusions that change the answer

**No gate or no inner selection.** If $K=N$ or $r=K$, the particular contrast in §1 is identically zero; the positive-noise threshold is unnecessary. If instead the inner step is replaced by a nonzero, linear payoff directly from the outer-ranked pool, the one-stage boundary is strict, not what one obtains by substituting $L=0$ into our weak inequality. The distinction concerns different target functions.

**Singularity.** Let $\Sigma=\sigma^2\mathbf 1\mathbf 1^\top$. Spread noise is zero. The realized return differences reveal all rankings and net payoffs exactly, so hard-screen evaluation is unbiased. This contradicts any extension of the stated threshold to arbitrary positive semidefinite covariance. Full positive definiteness is a sufficient domain assumption here, not a claim of necessity for every single singular matrix.

**Inference and data.** The theorem says nothing about the empirical coverage of a confidence interval. The [V5 study](../v5/PAPER.md) shows that reselecting near a payoff jump can give nominal-looking percentile coverage at one parameter point despite an inconsistent bootstrap law. No V5 market history is reused as a test of this boundary. No assertion is made here about serial dependence, missing delistings, compounding, a portfolio's expected future return, or submission suitability.

## 7. Decision

The V5 result for two-member pools under diagonal covariance survives internal technical challenge. The extension allows arbitrary nontrivial fixed rank dimensions and positive definite contemporaneous covariance, keeps dates independent, and resolves equality without a separately observed payoff. It does not solve hard-screen evaluation. The single-pair kernel and general proof components should be credited, not sold as independent innovations. The versioned analysis, independent verification and claims decisions are in the [reproduction guide](README.md). Specialist review of the nested Gaussian transform remains warranted before submitting.

## References

- Chen, J., Lei, L., Sudijono, T., Sun, L., & Xie, T. (2026). Compound selection decisions: An almost SURE approach. [arXiv:2511.11862v2](https://arxiv.org/abs/2511.11862v2).
- Chen, Y. T., & Gao, L. L. (2026). Selective inference for clustering under unknown covariance. [arXiv:2610.17458](https://arxiv.org/abs/2610.17458).
- Dharamshi, A. A., et al. Decomposing Gaussians with unknown covariance. [Biometrika, doi:10.1093/biomet/asaf057](https://doi.org/10.1093/biomet/asaf057).
- García Rasines, D., & Young, G. A. (2023). Splitting strategies for post-selection inference. [Biometrika, doi:10.1093/biomet/asac070](https://doi.org/10.1093/biomet/asac070).
- Mikkelsen, F. R., & Hansen, N. R. (2018). Degrees of freedom for piecewise Lipschitz estimators. [Annales de l'Institut Henri Poincaré; preprint](https://arxiv.org/abs/1601.03524).
- Shah, S., & Li, Y. (2026). Holdout best-of-N: Unbiased evaluation and its cost. [arXiv:2610.08719](https://arxiv.org/abs/2610.08719).
- Tibshirani, R. J. (2015). Degrees of freedom and model search. [Statistica Sinica, 25, 1265–1296](https://www3.stat.sinica.edu.tw/sstest/j25n3/j25n323/j25n323.html).
