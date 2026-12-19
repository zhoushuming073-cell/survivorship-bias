# Round 1 adversarial checks on V6 and candidate V7 risk claims

The calculations below are independent of the numerical audit. All rates refer to mean squared error at fixed nondegenerate dimensions. Constants may depend on dimensions and a fixed positive definite covariance, or on fixed lower and upper spectral bounds. The suprema run over unrestricted means. A scale factor multiplying the covariance multiplies all risks. Without scale control the unknown-covariance minimax MSE is infinite by scaling any nontrivial two-point problem.

## Summary of rates and scope

Write m=T−L, n=T−q, b²=n/(Tq), c²=m/(TL), and restrict to 0<q≤m except when explicitly discussing biased estimation. For known exchangeable covariance the unrestricted and globally unbiased minimax risks satisfy, respectively,

\[
 R\asymp T^{-1},\qquad U\asymp [T\min(m,n)]^{-1/2}.
\]

Here exchangeability of the contrast distribution suffices. In particular there are two inequivalent endpoint obstructions. The ratio diverges both when L/T approaches 1 and when L/T approaches 0 at q=T−L. No diverging ratio occurs for balanced proportions. This is an order comparison, with no assertion that the constants agree. For arbitrary fixed positive definite covariance the first obstruction still gives the same sharp rates when L≥T/2. For L small the second lower bound still holds, but a different obstruction can overwhelm it even for unrestricted procedures.

For known covariance with worst case also taken over a spectral box with nonempty interior, the rates become

\[
 R\asymp (1+q/L)/T,\qquad U\asymp (1+q/L)/T+1/\sqrt{Tm}.
\]

The same pair holds for unknown covariance in that box for q≥1. For 0<q<1, add 1/(Tq) to both rates for unknown covariance. This last penalty is absent in the known-covariance problem. The arguments for unknown covariance use T≥4 for the asymptotic upper bound. The T=3 endpoint follows directly from V6. Uniform interior bounds at T=3 are left open here. No claim about T=2 with unknown covariance is made.

## Common bounds and the unrestricted problem

Let h_V(s) be the top-r average in V minus the V-average. It is 2-Lipschitz in the sup norm. Replacing the best K entries of s by the indices selected from s+z changes their sorted s-values by at most 2‖z‖∞, by applying order-statistic stability first in the full vector and then within the chosen pool. Thus

\[
 |h_{\mathrm{top}_K(s+z)}(s)-h_{\mathrm{top}_K(s)}(s)|\le4\|z\|_\infty.
\]

Write g_{u,V}(s)=E w_V(s+uZ)^T s for Z Gaussian with covariance Σ and noise standard deviation multiplier u. It differs from h_V(s) by at most C u, and is uniformly Lipschitz in s. Indeed the weight derivative after Gaussian convolution is multiplied by s. In the score term one can subtract h_V(s) since the score has mean zero. The residual payoff discrepancy is bounded by 2u‖Z‖∞ by stability of the top-r objective. The score is O(‖Z‖/u) and the direct weight derivative term is bounded. For exchangeable contrasts the function is identical in sorted pool coordinates across all pools. Consequently switching pools as above changes g by O(‖z‖∞) in this case and O(‖z‖∞+u) in general.

Weighting g_{u,V}(s) by outer probabilities at noise scale v and subtracting the uniform average therefore gives Lipschitz constant C(1+u/v) by the same score argument, subtracting the payoff of the best K at s. It gives C under exchangeability. Taking u=1/√L and v=1/√q proves the stated plug-in bounds, also for q=T. For unknown Σ project the sample covariance in Frobenius norm onto the spectral box. Its squared error is O(1/T) by Gaussian fourth moments and nonexpansiveness. Differentiating each Gaussian density along the box in a unit covariance direction gives a centered score bounded by C(1+‖Z‖²) in standardized coordinates. The same subtractions bound covariance sensitivity by C(u+v), uniformly in s. This proves the unknown plug-in upper bound.

A universal lower bound C/T follows by sending consecutive ranked gaps to infinity. The limiting functional is linear with nonzero coefficient on the best candidate, (1−K/N)(1/r−1/K). Compare means separated on that candidate by a fixed small multiple of T^{-1/2}. Gaussian testing affinity stays bounded below and the target separation tends to the linear separation. For each fixed T all limits sending gaps to infinity are lower bounds on the supremum.

### Obstruction from unequal inner spread laws

Take the first K−1 means equal to a/√L, the next two equal to zero, and any remaining means sent down to minus infinity. Use independent coordinates, unit variance on the first K−1, and distinct variances on the two tied low candidates. For a pool containing all high candidates and one low candidate of variance v,

\[
 g=\frac a{\sqrt L}\left(\frac1K-\frac{P_v(\text{low ranks in top }r)}r\right).
\]

For a sufficiently large fixed a the probability at v=1 is below 1/2, while its limit as v increases to infinity is 1/2. It is real analytic in v>0 by Gaussian density integration, hence takes distinct values in any nonempty open interval. Rescale to fit the desired spectral box. Thus the two candidate pools have a payoff difference of order 1/√L even at an exact outer tie.

When q/L is sufficiently large, perturb one low mean by h/√T for fixed small h. The change in its pairwise outer win probability is at least c h√(q/T). Errors from treating the high candidates as sure inclusions in this probability *difference* are bounded by C h√(q/T) exp(−c' q/L), by integrating the outer location score along the perturbation and using Cauchy–Schwarz on the high-candidate failure event. All payoffs are O(1/√L) among the displayed candidates, and payoff changes including the uniform benchmark are O(h/√T) by the Lipschitz estimate above. If there are further candidates, first take their means to minus infinity at fixed T. Their screened terms vanish by Gaussian tails, while the uniform benchmark differences retain the Lipschitz bound. The target separation is therefore at least c h√(q/(TL)). Testing gives the lower bound q/(TL). For bounded q/L the linear lower bound suffices. This invalidates a covariance-uniform 1/T claim and can remove a diverging relative price of unbiasedness at small L.

### Obstruction from estimating covariance at q near zero

Let only the first mean be nonzero, equal to a/√q, a>0. For diagonal Σ with all other variances fixed, the target is exactly

\[
 \frac a{\sqrt q}\big(P_v(1\text{ in outer top }K)-K/N\big)
 \left(P_v(1\text{ in inner top }r\mid\text{fixed pool containing 1})/r-1/K\right).
\]

For large fixed a the outer probability at unit variance exceeds 1/2 and tends to 1/2 as first-coordinate variance v tends to infinity. Hence its derivative is nonzero somewhere in every open interval by analyticity. As q/L tends to zero the second factor in parentheses tends to 1/r−1/K and its variance derivative tends to zero uniformly on compact variance intervals, by Gaussian tails and the density score bound. Compare v to v+h/√T near a point of nonzero derivative. Product Gaussian KL is O(h²) and separation is of order 1/√(Tq). For q bounded below the linear lower bound suffices to cover 1/(Tq).

## Known-covariance unbiased upper bounds

Use the V6 conditional facet formula for independent marginal A,B of precisions q,L, conditioning on S. Given S=s, write A=s+bX, B=s+cY, with X,Y centered Gaussian of covariance Σ and cross covariance −ρΣ, ρ=1/(Tbc)≤1. Such a coupling exists precisely in the feasible region. The same kernel proof as V6 works, since ρ=1 is its endpoint and ρ<1 is nonsingular. Denote by F the conditional h_V(B) term and J the subtracted conditional facet term. This statistic is the UMVU by completeness.

When L≥T/2, F differs uniformly by O(c) from the outer b-smoothed weighted average of h_V(s) minus the uniform average. The latter is uniformly Lipschitz by the score argument. Hence Var F=O(1/T). Each facet term is bounded by

\[
 C(Lc)^{-1}\exp[-(s_i-s_j)^2/(2c^2d_{ij})].
\]

The squared envelope integrates to at most C min(1,c√T)/(Lc)²=O(1/√(Tm)). This proves the upper bound for all fixed Σ in this regime.

When L≤T/2, replace the conditional X,Y by independent copies as a proxy. Applying Stein to Y shows the proxy equals the outer b-smoothed weighted average of g_{c,V}(s) minus its uniform counterpart, plus an error bounded by C/(Tc), since 1/L−c²=1/T. Its variance is at most C/T for exchangeable Σ. For general Σ and q≤T/2 it is at most C(1+q/L)/T by the Lipschitz bound. For q>T/2 use the uniformly Lipschitz h proxy and the deterministic O(c) discrepancy, giving O(1/L).

Here are details controlling the decoupling error. Put D(s)=min_{i<j}|s_i−s_j|. Subtract the topK(s) indicator from the outer indicator since the marginal Y law stays fixed. The resulting integrand vanishes unless ‖X‖∞≥D(s)/(2b). Couple Y=−ρX+√(1−ρ²)Z to independent Z. The leading h term changes by at most C cρ exp(−κ D(s)²/b²) in expectation, by Gaussian tails. For a facet let t=(s_i−s_j)/(c√d_{ij}). After whitening and aligning the constrained Y projection with one coordinate, integrate the absolute difference of joint densities on that slice, retaining the restriction on X. For ρ≤1/2 the correlation derivative of the joint density is bounded by C(1+‖x‖²+‖y‖²) exp[−κ(‖x‖²+‖y‖²)]. Integration and the mean value theorem give Cρ exp(−κ' D(s)²/b²), including the standardized marginal density on the slice. For ρ≥1/2 bound the two laws separately. Their standardized slice density is φ(t) and X conditional on the slice has mean of norm O(|t|) and bounded covariance, possibly singular. If |t| is large compared with D(s)/b use φ(t), otherwise use the Gaussian tail of X. This gives the same bound after a constant change. Restoring the facet prefactor gives Cρ/(Lc) times the exponential. Since c² is comparable to 1/L, both errors are bounded by C/(Tb) times this exponential. The squared expectation bound is

\[
 C\frac{\min(1,b\sqrt T)}{T^2 b^2}=O(1/\sqrt{Tn})
\]

by a finite union over contrasts. This proves the exchangeable upper. For general Σ this error is absorbed by (1+q/L)/T, using n≥L when q>T/2.

## Matching lower obstructions for every globally unbiased estimator

### Inner tie when m/T is small

Place one tied pair at ranks r,r+1 and give all other consecutive gaps size M/√q, with M a large fixed constant. Both tied candidates enter the deterministic outer pool. Consider S in a fixed box about μ of radius C/√T and |S_i−S_j|≤c. Its probability is at least κ c√T by the positive Gaussian density in normalized coordinates. Conditional on S and B_i=B_j the Y regression offset is bounded and so is the X offset. Since b≤1/√q, c≤1/√q in this regime, a large M ensures with probability at least 1−ε the deterministic pool is selected and the inner pair exposes its facet. The conditional sum of uniform terms for that pair is at most K(K−1)/(N(N−1))<1. Choose ε less than half the remaining margin. All other pair densities are exponentially small in M²/(qc²), so the total J is bounded below by κ/(Lc) on this event. As E|J|≤C/√L by integrating its envelope, Var J≥κ'/√(Tm)−C/T. The leading term has variance O(1/T), hence the reverse triangle inequality for centered L² gives the sharp lower bound for m/T sufficiently small. The universal parametric lower handles the rest. This argument avoids relying on a nonzero coefficient at μ=0, where centering can cancel in symmetric examples with q/m small.

### Outer tie when n/T is small

Send all gaps except one tie at ranks K,K+1 to infinity. The inner top r in the screened pool becomes deterministic, while the chosen low candidate gets weight −1/K. The limiting screened functional contains −1/K times the one-stage winner mean for that pair. All other screened terms are linear. The uniform benchmark still has some inner ties, whose conditioned contributions have uniformly O(1/T) variance when L≤T/2. Indeed its conditional statistic is the average of g_{c,V}(S) plus O(1/(Tc)) by the decoupled Stein identity. For fixed T the screened limit holds in centered L² by Gaussian tail bounds on wrong separated rankings (including polynomial factors from the diverging gaps) and the conditional facet envelope. For the tied pair itself, no screened pool includes both except on an error event tending to zero, also under the conditional facet law for almost every fixed normalized S.

Put x=S_i−S_j and d=d_{ij}. Conditioning the one-stage winner mean gives the exact statistic

\[
 (S_i+S_j)/2+x[\Phi(x/(b\sqrt d))-1/2]
 -\frac dT\phi_{b^2 d}(x),
\]

where φ denotes a centered normal density indexed by variance. This follows by Gaussian integration by parts in S. The first two terms have variance O(1/T) at the tie. For x distributed as N(0,d/T), the last term has variance

\[
 \frac{d}{2\pi T^2 b^2}
 \left[(1+2/(Tb^2))^{-1/2}-(1+1/(Tb^2))^{-1}\right].
\]

This is comparable to 1/√(Tn) as n/T tends to zero. Its nonzero coefficient −1/K survives the remaining O(1/T) variances by the reverse triangle inequality. This obstruction persists under exchangeability and is separate from the unequal-payoff phenomenon above.

## Unknown covariance transfer

For T≥4, use disjoint triples of orthonormal residual contrasts to generate X,Y and an independent D. Rotate the entire Y,D pair as in V6 keeping the third contrast Z fixed, with X=−ρY+√(1−ρ²)Z. This preserves joint laws and implements the conditional facet statistic without Σ, with conditional expectation given S equal to the known-covariance UMVU. Interfering ties are null by the V6 argument or by nonsingularity in the strict interior. The square of a single angular correction is bounded in expectation by C min(1,c√T)/(Lc)², since its absolute value is at most C R/(Lc) times the indicator |S_i−S_j|≤cR, and the independent residual radius R has bounded second and third moments.

Averaging over floor((T−1)/3) disjoint triples preserves unbiasedness and divides the conditional variance by that number. For the leading term subtract the S-measurable h_topK(S)(S) minus the uniform average. The discrepancy is bounded by C(b‖X‖∞+c‖Y‖∞) by sorted stability. Thus the added variance is at most C(b²+c²)/T plus the single angular bound divided by order T. This proves the stated transfer. For bounded T=3 the V6 strict split has an artificial divergence as q approaches m, so a uniform statement there needs care. One can instead rotate both residuals and use a different identity, or restrict the result to T≥4. No T=3 interior uniform proof is claimed here. The endpoint itself uses V6 directly.

## V6 audit and failed attacks

* The corner integration sign, the Schur-complement strict inequality, the coarea normalizer, and the square-root angular factor all check out. The open natural parameter argument is unaffected by singular sample scatter. I found no defect in the principal V6 boundary theorem.
* The assertion that dropping the within-pool benchmark removes common-shift invariance requires qualification. Individual pool total payoffs then shift by the common level, but their centered aggregate remains invariant because the centered outer probabilities sum to zero.
* Increasing adjacent spread variances changes radius distributions, but by itself does not prove a monotone SD effect for the full estimator. The signs and covariance of all terms matter. The numerical comparison establishes the observed SD change.
* Averaging independent random frames decreases variance in expectation, not pathwise. The statement that a single orientation is not UMVU is plausible and can be established by showing the leading term varies on a positive-measure residual circle while the angular correction is invariant under its phase. Merely counting the residual coordinates used does not prove strict improvement.
* The split blowup at q+L=T is not itself a minimax lower bound. Fixed balanced proportions have finite order 1/T unbiased risk, even arbitrarily near that split singularity. The true exceptional regimes above arise from the separate limits q/T or L/T approaching one.
* A comparison with the omitted-facet estimator at finitely many parameter points cannot identify either minimax ratio. A local lower bound at the null can also lose the uniform-control signal. The isolated-tie constructions avoid those failures.
