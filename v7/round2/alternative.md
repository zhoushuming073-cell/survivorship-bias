# Round 2 adversarial audit

I checked minimax.md, attack.md and refinement.md. I found no invalid rate or missing allocation in the combined argument for fixed dimensions, a fixed positive spectral band, and unknown covariance at \(T\ge3\). The following simplifications remove the most delicate unknown-covariance steps, give a direct scale lower bound, and specify the scope of the claims.

## One transfer proof for every \(T\ge3\)

Use the two-facet Gaussian representation of minimax.md **only for known covariance**. Write \(h_\Sigma(S)\) for its conditional unbiased estimator. For transfer, any square-integrable unbiased statistic \(W(S,C,D)\) built from two independent residual contrasts has \(E[W\mid S]=h_\Sigma(S)\) by completeness of the Gaussian location family at fixed \(\Sigma\). With \(M=\lfloor(T-1)/2\rfloor\) disjoint orthonormal residual pairs, average the corresponding statistics. Given \(S\) the pairs are independent and identically distributed. Hence

\[
 \operatorname{Var}(\overline W)
 = \operatorname{Var}(h_\Sigma(S)) + M^{-1} E\operatorname{Var}(W\mid S)
 \le \operatorname{Var}(h_\Sigma(S))+M^{-1}\operatorname{Var}(W).
\]

Here \(M\ge T/4\) for every \(T\ge3\). It suffices to ensure \(\operatorname{Var}(W)\le C(1+1/q)\), uniformly over the spectral band and unrestricted means. This turns the small-sample sign-pairing argument from minimax.md into a full proof for all \(T\), with no three-residual rotation.

Put \(n=T-q\), \(b^2=n/(Tq)\), \(a_*^2=q/(Tn)\), \(e^2=1/L-1/n\), and \(F(A,B)=\sum_V a_V(A)w_V(B)\). For \(e>0\) rotate \((C,D)\) into \((C_\theta,D_\theta)\) as in V6, with \(C_\theta'=D_\theta\), and put \(A=S+bC_\theta\), \(U=S-a_* C_\theta\). Suppress the angle on the right. Average over \(\theta\) with normalized Lebesgue measure and over both signs \(\sigma=\pm1\) the scalar

\[
 (U-\sigma D_\theta/(ne))^\top F(A,U+\sigma eD_\theta).
\]

Each summand has the V6 independent-split law for each fixed angle and sign. Thus the average is unbiased. For the \(U\) part subtract the deterministic quantity

\[
 H(\mu)=h_{\operatorname{top}_K(\mu)}(\mu)
   -\operatorname{avg}_V h_V(\mu),\quad h_V(x)=w_V(x)^\top x.
\]

Uniformly in the ordering, the resulting discrepancy is bounded by

\[
 C(\|U-\mu\|_\infty+\|U+\sigma eD_\theta-\mu\|_\infty+\|A-\mu\|_\infty).
\]

This follows by bounded weights, optimization of the inner objective, and the sorted-value stability argument of attack.md for the outer change of pool. Its squared expectation is at most \(C(1/n+1/L+1/q)\). Jensen applies to the average, with no need to bound \(H(\mu)\).

For the \(D_\theta\) part the two signs form an inner weight difference. At each angle match every entering winner with a departing one. Each such pair reverses comparison, and the within-pool benchmark cancels. Summing over finitely many pools gives the absolute envelope

\[
 \frac C{ne}\sum_{v=e_i-e_j,\ i<j}
 |v^\top D_\theta|\,\mathbf 1\{|v^\top U|\le e|v^\top D_\theta|\}.
\]

Write \(R_v^2=(v^\top C)^2+(v^\top D)^2\) and replace the indicator threshold by \(eR_v\). On the two monotone arcs of \(v^\top U\), its derivative has magnitude \(a_*|v^\top D_\theta|\). Substitution bounds the unnormalized integral per pair before the prefactor by \(4eR_v/a_*\). The case \(R_v=0\) is zero directly. The angular average is therefore bounded by

\[
 C \sum_v R_v/(na_*)=C\sqrt{1/n+1/q}\sum_v R_v.
\]

This is bounded in squared mean by \(C(1+1/q)\) for every positive slack, including \(q\downarrow0\) and \(n-L\downarrow0\). Only the angular integral needs exact evaluation here. Its integrand before the bound is piecewise linear in \(1,\sin\theta,\cos\theta\), with breakpoints at score ties, so a finite exact partition is available.

At equality \(e=0\) use the V6 angular estimator directly. Its leading term obeys the same deterministic comparison with \(B=U\), and its correction is bounded by \(C\sum_v R_v/(La_*)\), precisely the same bound because \(n=L\). Thus the single proof covers \(T=3\) and all higher sample sizes. Every block is unbiased over the entire positive definite cone. Even if the risk domain is restricted, conditioning at each fixed covariance remains valid. For a restricted unknown family its complete-statistic projection need not be asserted UMVU.

## Simpler unknown-scale lower bound

Take \(\Sigma=u^2 I\) with \(u\) in a compact subinterval of the open scale range and \(\mu=e_1/\sqrt q\). Let \(p_{d,k}(z)\) be the probability that \(z+Z_1\) ranks in the top \(k\) among itself and \(d-1\) independent standard normals. If \(M\) is the \(k\)-th largest of the remaining scores, then \(p_{d,k}(z)=E\Phi(z-M)\), \(p_{d,k}'(z)=E\phi(z-M)>0\), and \(p_{d,k}(0)=k/d\). Exactly,

\[
 \sqrt q\,\Psi=
 (p_{N,K}(1/u)-K/N)
 (p_{K,r}(\sqrt{L/q}/u)/r-1/K).
\]

Only pools containing index 1 can contribute and all their inner payoffs coincide. For every \(q\le1\), \(L\ge1\), both factors are uniformly positive and decreasing in \(u\), and the first has derivative bounded away from zero in magnitude. The product derivative has the same property. A scale displacement \(c/\sqrt T\) therefore yields target gap at least \(c'/\sqrt{Tq}\), with KL at most \(C c^2\). This proves the bound for the entire small-\(q\) range without taking a limit, including the exactly homogeneous class. Larger \(q\) is covered by the basic \(1/T\) bound.

## Checks on remaining fragile steps

- The conditional two-score correlation in minimax.md is negative. At equality it equals \(-1\) and ordinary Cauchy–Schwarz gives the same covariance inequality. For \(L<T/2\), multiplying the conditional order-flip slab bound by \(q/(nm)\) gives at most \(\sqrt{q/n}/m\le2/\sqrt{Tn}\). For larger \(L\) Jensen suffices. The centered Gaussian score and optimization subtractions remove dependence on the common mean and on arbitrarily large gaps.
- At the outer isolated tie, a uniform pool with both tied candidates contributes a nonlinear term only when exactly \(r-1\) of the \(K-1\) higher candidates are included. Such pools may be impossible, in which case the corresponding probability is zero and the screened coefficient \(-1/K\) still survives. The perturbation direction \(\Sigma v/d\) makes the one-dimensional contrast sufficient. Weak compactness at zero and testing against every Gaussian likelihood ratio avoids any unjustified exchange of a supremum and a gap limit. The spike calculation gives the stated constants, with the base lower bound covering all bounded spike multiples.
- For refinement.md the normalized directional derivative at zero heterogeneity is indispensable for uniformity. The compact parameter set includes those zero-radius triples. The contrast forms of a centered trace-free unit matrix cannot all coincide, and the separated-pair derivative is nonzero even at radius zero. Probability errors times the linear payoff vanish by the Gaussian score second-moment argument. A finite witness cover is valid. The smooth homogeneous contribution has derivative \(O(1/s)\) even when the true outer law is heterogeneous, since the inner selected payoff is permutation invariant. The threshold \(\eta s\) large controls both that error and the finite-family normalized errors. In bounds written with \(\min(h,1)\), the cap for \(h>1\) uses the fixed-band bound \(\eta\le 2b\sqrt N\).
- At \(q=T\) the unrestricted upper and lower arguments still work. The unbiased constructions are only defined for \(q+L\le T\). Infeasibility everywhere else follows by fixing one allowed covariance. For unknown covariance at \(T=2\), none of these transfer arguments resolves unbiased attainability. No proof here asserts an asymptotically sharp minimax constant, rates uniform in dimension, or a covariance-uniform result without a scale bound.
