# Round 2 independent priority and equivalence check

Reviewed the three round-one candidate arguments in `sharp.md`, `minimax.md` and `alternative.md` on 2026-12-19 UTC. The scope is theorem equivalence and attribution. The comparisons refer to the nested deterministic expected gain, with the two benchmarks preserved. The links identify the exact versions checked.

## Recommendation

Lead with the two allocation-dependent rates and use the sharp constant for a two-member shortlist as the main refinement. The sharp result has the cleanest distinction from the closest one-stage work. The covariance distinction is broader and matters for the interpretation of an unbiasedness penalty. Keep the isolated-tie risk crossover as a short consequence illustrating the role of the comparator. The Haar projection and Gaussian contraction arguments have particularly close general precedents.

| Candidate | Existing coverage | Specific additional claim worth testing |
| --- | --- | --- |
| Sharp two-group constant | Pair coefficient and small-slack scale in Shah–Li Theorem 4 and Corollary 1. Their Appendix D exposes two winners by sending other means down. | Matching global upper bound over all mean sequences, with the additional contribution of every low-group pair to the signed control, even at a random-gate endpoint. |
| All-rank minimax bounds | One-stage unbiased versus unrestricted rates, weak-limit lower bound, Gaussian contraction, testing inequalities and jump identities. | Contributions from both ranking boundaries and the criterion of equal contrast variances for avoiding the q/(LT) risk term. The unknown-scale term 1/(qT) requires outer precisions approaching zero. |
| Risk crossover | Its two scalar risk formulas follow from Shah–Li and Nabeya. | Isolated-tie reduction for the signed nested gain and transfer to an estimator simultaneously unbiased over covariances. |
| Projection cost | Haar conditioning, variance reduction, order-two U-statistic contraction, Hermite-rank correlation inequality. | Identifying the coefficient through covariance derivatives and giving a dimension-independent remainder factor in this representation. |

## A. Sharp constant and multiple ties

[Shah and Li v1, 6 October 2026](https://arxiv.org/html/2610.08719v1) give the fixed-subset rate in Theorem 3. Their text following that theorem leaves the all-means-tied problem separate. Theorem 4 computes the two-candidate centered contribution after the midpoint is removed. Proposition 1 gives the pair minimax constant for one unused score. Corollary 1 gives the tied risk with vanishing relative slack. Their Appendix D equations (13)–(14) already use the limiting experiment in which two means tie and all other candidates recede. These precedents prevent a novelty claim based only on choosing two high equal means, the factor 1/(π√2), or the scale 1/√(Tm) with m=T−L.

At K=2, r=1 and Σ=I, write a=1/binom(N,2). On a sequence with a separated highest pair and a flat lower group, the selected pair enters with weight 1−a and each lower pair enters with weight −a. The surviving diagonal contributions therefore yield

    [(1−a)² + binom(N−2,2) a²] / (π√2).

One cannot infer the extra term from the scalar tied-mean result alone. Giving all lower candidates the same low mean in the old proof does not account for their individual contributions. That proof conditions on the high pair, which removes the leading lower-pair fluctuations. The difference is strictly positive precisely for N≥4. With N=4 the multiplier of 1/(π√2) is 26/36 instead of 25/36. The maximizing configuration need not be advertised as unique.

The substantive upper-bound step is to retain the square of the conditional gate probability minus a inside each diagonal contribution. Distinct pair contrasts have a nonsingular bivariate normal density, even if the pairs share one coordinate. Products on different facets have expectation O(T⁻¹). Each individual diagonal conditions on a different tie, so summing its conditional probabilities to one would be incorrect. The normal density-ratio bound √2 restores a common unconditional experiment. The comparison by pair averages and the exclusion of any third candidate at the same outer scale when u>1/2 are additional steps. These are absent from the Shah–Li proof. I checked the endpoint algebra of the convex bound in the candidate and its special case N=3. In the density substitution use the corrected prefactor √(Tm)√T/(L²c)=(T/L)^(3/2), with the factor d outside.

The appropriate scope is fixed N, K=2, r=1, m=o(T), 1≤q≤m, and risk at identity covariance. For the covariance-free class, its unbiasedness property may range over all positive definite matrices while the maximum in this particular risk ranges only over means at Σ=I. This qualification rules out interpreting the same sharp constant as a supremum over a covariance band.

## B. Heterogeneous covariance and the two boundaries

The two one-dimensional lower bounds have the same underlying scalar law as Shah–Li equations (3)–(4) after whitening. At a high inner tie the coefficient comes from the combinatorial chance that the uniform pool preserves all higher ranks. At an outer tie the coefficient −1/K arises from the within-pool reference. The uniform-pool contribution through the inner comparison must also be retained. Neither one-dimensional comparison controls the full leading-term variance when the scores are dependent given the mean.

The condition that all dᵢⱼ coincide is intrinsic to the contrast space. It need not imply equal marginal variances or full exchangeability of the original Gaussian scores. On the centered subspace the covariance is minus one half of the doubly centered spread matrix. This elementary identity explains the sufficient symmetry. The more distinctive converse is that unequal incident spreads produce a nonzero swap at some common strictly positive vector of higher means, by analytic continuation and the isolated inner comparison. At q≫L the swap changes a payoff at scale 1/√L through a gate operating at scale 1/√q. This yields the squared-risk contribution q/(LT). The converse for a fixed covariance does not imply a uniform lower constant as heterogeneity tends to zero. The additional term 1/(qT) in the unknown-scale problem is absorbed into 1/T for q≥1 and cannot be separated on q+L=T with integer T,L.

Three related sources illustrate the distinctions.

- [Gu and Koenker, v3, 15 September 2021](https://arxiv.org/pdf/2012.12550v3), Proposition 4.1, derive a posterior-tail decision threshold under heterogeneity, a capacity restriction and marginal false-discovery control. Their loss ranks decisions under a mixing model. It does not estimate the expected gain of a specified nested policy.
- [Joo, v2, 17 October 2025](https://arxiv.org/pdf/2509.03796v2), Theorem 2.1, characterizes a minimax selection decision via a least favorable prior in a best-population problem. The optimizer chooses an arm. In the candidate the decision rule is fixed and the optimizer reports a real estimate of its expected incremental payoff.
- [Mikkelsen and Hansen, v3, 10 February 2017](https://arxiv.org/pdf/1601.03524v3), Theorem 2.4, gives the boundary correction for piecewise Lipschitz maps. Applying that identity after whitening to the two independent ranking score vectors gives the two families of jumps. The extra issue here is their observable construction and uniform second moments. [Deledalle, Peyré and Fadili, v1, 24 January 2013](https://arxiv.org/pdf/1301.5874v1), Theorem 1, gives a consistent smoothed hard-threshold degrees-of-freedom estimate as dimension grows. It neither requires finite-sample exactness nor analyzes this allocation model.

For conditional correlation contraction cite [Nourdin, Peccati and Yang, 2019](https://doi.org/10.1214/19-ECP241), [journal PDF](https://bura.brunel.ac.uk/bitstream/2438/24526/1/FullText.pdf), Theorem 2.3, equation (2.7). Using Hermite rank at least one gives the required Gaussian correlation bound, valid also for singular dependence at equality by Cauchy–Schwarz. Controlling its product with the conditional probability of crossing a shortlist boundary is the application-specific step.

## C. The risk crossover is an elementary scalar consequence after isolation

Let β=L/T and k²=(1−β)/β. In the reduced known-covariance experiment divide the centered pair risk by the common squared scale. The corrected contribution is exactly

    C(β) = [arcsin β + β/√(1−β²)]/(2π)

by Shah–Li Theorem 4, equation (4), after removing the midpoint and changing variance units. For the equally conditioned omission take Z, ξ₁, ξ₂ independent standard normals. Its second moment is E[|Z+kξ₁| |Z+kξ₂|]/4. The two arguments have marginal variance 1/β and correlation β. [Nabeya, 1951](https://doi.org/10.1007/BF02949770), [original text, absolute moment (1,1)](https://www.ism.ac.jp/editsec/aism/pdf/003_1_0002.pdf), gives

    O(β) = [arcsin β + √(1−β²)/β]/(2π).

Subtracting yields (2β²−1)/(2πβ√(1−β²)). Thus the sign threshold is the direct algebraic comparison of two published formulas. The reduction must establish the same affine component, its orthogonality to each even pair function, the factor B²d/r², negligible errors away from the isolated tie, and negligible additional projection risk for unknown covariance. This comparison is specific to an equally conditioned omission. Shah–Li's biased row-maximum comparator is different. At the equality of these leading terms, a finite-sample ordering requires further analysis.

## D. Attribution of projection inequalities

For fixed sample mean, symmetrize the two-row input in its rows and average over all pairs of residual rows. Conditional expectation given the Gram matrix is unchanged by permutation. By the exact Hoeffding variance calculation in [Shah–Li Appendix F](https://arxiv.org/html/2610.08719v1), order two gives the factor 2/m immediately, followed by conditional variance contraction. [Guo and Zhang v2, 9 August 2020](https://arxiv.org/pdf/1904.12897v2), Theorem 3, equation (31), provides the related maximal correlation result for symmetric functions with overlapping index sets. The 2/m inequality is consequently standard. For the higher-order bound, average under reflection and subtract the constant and degree-two Gaussian terms before applying Gebelein's inequality above with Hermite rank at least four. For a fixed rotation the relevant correlation is the operator norm of the leading two-by-two block. Averaging its fourth power gives the 48/[m(m+2)] bound by the fourth moments of Haar entries. This independently verifies a short route to the claimed remainder. The covariance derivative calculation identifies the degree-two contribution. I found no exact match for the full conditional expansion applied to this estimator.

## Additional query log and limitations

Public web and arXiv full-text discovery were supplemented by reading the theorem statements at the linked sources. Further representative queries were

- `"Holdout Best-of-N" "tied" Gaussian minimax sharp multiple tied groups minimax risk best-of-N fixed pool winner ties`
- `"unbiased minimax" "Holdout" tied Gaussian depth winner subset expected reward equal means`
- `"nested" "Gaussian" "unbiased evaluation" "ranking" shortlist welfare risk holdout`
- `"ties" "minimax" "selected population" heterogeneous variances unknown Gaussian maximum expected mean random selection`
- `"estimated welfare" "threshold" "unbiased" optimal Gaussian decisions regret heteroscedastic ranking covariance`
- `Nabeya 1951 absolute moments bivariate normal arcsin E |X| |Y| standard formula proof theorem`
- `maximal correlation Wishart sum sample covariance normal Gaussian Rao Blackwell variance Hermite degrees Dembo Kagan Shepp`
- `Gebelein inequality Gaussian functionals Theorem 6 covariance bound Nourdin Peccati Yang Gaussian maximal correlation`

No equivalent global two-group upper bound or contrast-variance minimax dichotomy emerged in this search. The finding is bounded by searchable texts and the versions examined. It does not establish priority. The review checks reductions and bibliographic overlap, with no independent numerical replication or complete referee verification of all proofs.
