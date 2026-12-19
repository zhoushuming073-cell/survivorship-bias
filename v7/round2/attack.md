# Round 2 hostile review and a sign reversal near the switch

## Verdict

The two independent arguments in sharp.md and alternative.md survive my checks, within their stated scopes. The former needs the corrected change-of-variable factor already identified by its author. The latter's leading-order indifference at the exact critical fraction hides a genuine difference between covariance experiments. I obtain opposite risk orderings on an explicit integer subsequence using its chaos expansion. This is a refinement of the result, not a counterexample to its stated conclusion.

## Sharp arbitrary-N constant for K=2 and identity covariance

* Recomputing the diagonal term gives the prefactor
  \[
  d\sqrt{Tm}\frac{c\sqrt T}{L^2c^2}
  =d(T/L)^{3/2}.
  \]
  Delete the erroneous earlier display. The limiting normalizer is \(\phi(0)\int\phi^2=1/(2\pi\sqrt2)\). In particular \(d=2\) gives \(1/(\pi\sqrt2)\).
* Shared vertices of distinct edges do not invalidate the product bounds. Two distinct standardized contrasts have correlation 0 or ±1/2. Their joint density is uniformly bounded on the normalized scale. The two kernels thus contribute \(O(c^2T/(Lc)^2)=O(T/L^2)\) to the cross term. The leading variance times the correction variance has square root \(O(T^{-1/2}(Tm)^{-1/4})\), which becomes \(O((m/T)^{1/4})\) after scaling. No independence between the leading term and spikes is needed.
* Conditioning on a fixed y in a close pair shifts the mean of S by a bounded multiple of \(1/\sqrt T\) and leaves its covariance bounded by \(I/T\). Thus the b-scale perturbation vanishes. For distant pairs use density domination directly. At correlation one, conditioning on the pair difference can make its internal ordering deterministic. Membership of the pair as a whole only involves comparisons with outsiders, each retaining a Gaussian component. Infinite limiting b-scale means are safely treated by first discarding competitors with infinite gaps, or setting the win probability to zero if someone is infinitely higher.
* The ordinary contest is common to all edges in the subsequence. This justifies the sum-of-probabilities inequality, despite each conditional kernel using a different y coordinate. The change of measure from a standard normal to variance 1/2 costs at most √2. Under identity covariance the mean of the two scores and all outsiders remain independent of the conditioned difference. This is essential to \(p_e(y)\le u_e\) and does not extend automatically to unequal variances.
* In the all-small case, sum the inequality \((p-a)^2\le a^2+(1/2-2a)_+p\). For N≥4 the margin from \((1-a)^2\) is \(1-1/\sqrt2+(2\sqrt2-3)a+a^2>0\) for \(0<a\le1/6\). N=3 has bound 1/3 versus 4/9. In the large case \(u_e>1/2\) excludes every outsider whose b-scale mean reaches that of either member. A close edge sharing either index would violate this exclusion. The remaining edges are disjoint from e, although they may intersect each other. If an outside pair average beats all outsiders to that pair, it beats both members of e. This excludes the event defining \(u_e\). Their ordinary wins are also disjoint and imply this exclusion. The proposed convex upper envelope is therefore valid for N≥4, with its maximum at v=0. For N=3 a direct bound on the one remaining summand is necessary when \(u_e<2a\). The two flat groups attain equality without any need to optimize over noncompact means.
* The block argument for unknown covariance is valid for q≥1. It proves the same sharp risk at identity for estimators unbiased on the entire covariance cone. It does not imply a uniform sharp supremum over covariance matrices. If q can tend to zero, the raw block cost \(O(1/(Tq))\) need not be negligible. The condition \(q\gg\sqrt{m/T}\) would suffice for that transfer.

## Isolated tie and the Haar bounds

The exposed tie count is exactly the proposed binomial coefficient, including r+1=K. Each pool containing both tied members but missing a higher candidate includes both in its top r. The uniform benchmark still includes pools with only one tied candidate, whose contributions are linear. With gaps fixed and both q,L growing polynomially, the angular good event yields negligible errors even after multiplying by fixed-degree polynomial scores. Conditional projection contracts the L² errors. The possible correlation between the centered linear statistic and the pair difference does not affect the even-function cancellations.

Direct integration gives \(E F_k G_k=k\sqrt{k^2+2}/(2\pi)\). The numerator after putting the difference over a common denominator is \(1-2k^2-k^4\), which gives \(2\beta^2-1\) after multiplication by \(\beta^2\). Thus the threshold and the sign orientation are correct. For q growing as a sublinear power, the diagonal contribution dominates and the stated constant survives both covariance projections.

For the Haar proof, the whitened row action commutes with the column covariance factor and preserves all Gaussian degrees. Support on two rows constrains every input tensor slot. Applying this support to one slot of an invariant output tensor gives exactly the factor \(2/(T-1)\) in squared norm by row permutation symmetry. For degrees ≥4, applying support on both sides of the inner product restricts the row action to the two-by-two corner. Its fourth operator moment is bounded by four times the sum of the four entrywise fourth moments, giving \(48/[(T-1)(T+1)]\). Odd degrees vanish. The score covariance check \(E J_HJ_K=2(T-1)\operatorname{tr}(HK)\) fixes the second-degree multiplier. These bounds are loose at small residual dimension but valid. No smoothness of the ranks or full rank of the sample covariance is required.

## New consequence. Opposite finite-sample signs along Pell designs

Retain all isolated-tie assumptions and notation of alternative.md. Take
\[
 T+\sqrt2 L=(3+2\sqrt2)^j,\qquad q=T-L.
\]
These are admissible integers with \(T^2-2L^2=1\). Denote by \(\Delta_K\) and \(\Delta_U\) the risks of corrected minus equally conditioned omission in the known and unknown covariance experiments, respectively. Then
\[
 \Delta_K\sim -\frac{b_0^2}{\pi T^3},\qquad
 \Delta_U\sim +\frac{(5-3\sqrt2)b_0^2}{\pi T^2}.
\]
Thus eliminating bias helps in the known experiment but hurts in the unknown one for all sufficiently large j. The comparison is with the respective projected omissions, and the effect is lower order than either individual risk.

**Proof.** Balanced fractions make the isolated-order reduction exponentially accurate even in the risk expansion. Applying the known formula with the actual \(\beta=L/T\) gives
\[
 \Delta_K=\frac{b_0^2}{T}\frac{2\beta^2-1}{2\pi\beta\sqrt{1-\beta^2}}+O(e^{-cT}).
\]
The Pell identity gives \(2\beta^2-1=-T^{-2}\), proving the first result.

Differentiate the reduced conditional estimators with respect to covariance, keeping S fixed. Put \(a=e_i-e_j\), \(u=\Sigma^{1/2}a/\sqrt d\), \(P=uu^\top\). The differential of \(\log d\) in the whitened direction H is \(\operatorname{tr}(PH)\). Accordingly the scale \(b_0\) and standardized variable Z have opposite half-log derivatives. From \(F_k-zF_k'=k\phi(z/k)\) and \(G_k-zG_k'=G_k(1+z^2/k^2)\), the derivative matrices are
\[
 D_o=\frac{b_0}{2\sqrt T}k\phi(Z/k)P,\qquad
 D_c=D_o-\frac{b_0}{2\sqrt T}G_k(Z)(1+Z^2/k^2)P
\]
up to exponentially small L² errors. To justify differentiating the reduced formulas, use the reduced raw angular statistics, defined by freezing the deterministic ordering away from the tied pair. They are covariance-free functions on the full residual space. Their differences from the actual raw statistics vanish on the uniform-angle good event and have bounded fourth moments. The score of the two residual rows has bounded fourth moment in each fixed matrix direction. Conditional Cauchy–Schwarz or Jensen and the Gaussian tail bound therefore give exponentially small L² derivative differences. No derivative of a small numerical remainder is assumed.

Since each raw statistic has MSE \(O(T^{-1})\), the chaos remainder in each risk is \(O(T^{-3})\). As \(\|P\|_F=1\), their difference satisfies
\[
 \Delta_U-\Delta_K=\frac{b_0^2}{2T(T-1)}
 E\!\left[G_k^2\left\{(1+Z^2/k^2)^2-
 \frac{2k^2}{1+k^2}(1+Z^2/k^2)\right\}\right]+O(T^{-3}).
\]
At the limit \(s=k^2=\sqrt2-1\), \(E G_k^2=1/\pi\), and under the normalized \(G_k^2\)-weighted law the centered normal \(Z/k\) has variance \(1/(s+2)=s\). The factor \(2s/(1+s)=1-s\). The bracket has weighted mean \(1+2s+3s^2-(1-s)(1+s)=2s+4s^2\). This gives the second result since \(s+2s^2=5-3\sqrt2\).

## Repair of the T=3 interior uniformity caveat from my first note

The following two-residual construction works throughout the strict interior. Set \(b^2=1/q-1/T\), \(c^2=1/L-1/T\), \(\cos\alpha=1/(Tbc)\), \(0<\alpha<\pi/2\). Use the V6 simultaneous rotation \(C_\theta,D_\theta\) of two independent residuals. Define
\[
 A=S+bC_\theta,\quad B_\pm=S-cC_{\theta\pm\alpha},\quad
 P_\pm=S-\frac{C_\theta}{Tb}
 \pm\frac{D_\theta}{\sin\alpha}\left(\frac1{Tc}+\frac{\cos\alpha}{Tb}\right).
\]
Each triple \((A,B_\pm,P_\pm)\) has the required means and ranking variances and zero pairwise covariances. Average the V6 split statistic over the signs and uniform angle. The divergent D coefficient multiplies the rank-weight difference at angles \(\theta+\alpha\) and \(\theta-\alpha\). Every pair of B coordinates crosses at most twice around the circle almost surely. Thus the weights differ only on arcs of total length \(O_N(\alpha)\), canceling the divergence because \(\alpha/\sin\alpha\) stays bounded. Sorted stability and the top-r objective bound show that, after subtracting the deterministic active screened-minus-uniform payoff at S, the result is bounded in absolute value by
\[
 C_N(b+c+1/(Tb)+1/(Tc))(\|C_0\|+\|D_0\|).
\]
The deterministic term has uniformly bounded Lipschitz constant. For T=3 this proves uniform variance \(O(1+1/q)\) through the open interior, and V6 handles equality. This also provides a two-row input for the chaos inequalities without the raw split divergence.
