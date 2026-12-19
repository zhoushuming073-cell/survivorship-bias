# Global minimax risk for the nested Gaussian target

## Statement

Use the V6 model and squared error, with fixed nontrivial dimensions. Write
\(n=T-q, m=T-L\). Let \(R\) be the infimum over estimators of the supremum MSE over all means, and \(U\) its restriction to globally unbiased estimators. Write \(J=0\) when all \(d_{ij}=(e_i-e_j)'\Sigma(e_i-e_j)\) are equal and \(J=1\) otherwise. For **fixed known** SPD covariance, uniformly over all allowed allocations,
\[
 R\asymp (1+J q/L)/T,\qquad
 U\asymp R + (Tn)^{-1/2}+(Tm)^{-1/2}\quad(q+L\le T).
\]
Constants here may depend on the fixed covariance. Outside feasibility \(U=+\infty\) by V6. For **unknown covariance** with supremum also over \(aI\preceq\Sigma\preceq bI\), fixed \(0<a<b<\infty\), and \(T\ge3\),
\[
 R\asymp (1+q/L+1/q)/T,\qquad
 U\asymp R + (Tn)^{-1/2}+(Tm)^{-1/2}\quad(q+L\le T).
\]
The upper construction is unbiased simultaneously over all SPD matrices. The same unknown-covariance result holds with the term \(q/L\) removed if that band is restricted to matrices with equal spread variances. Unnormalized minimax risk over the full SPD cone is infinite, even for unrestricted estimators, by simultaneous rescaling of means and standard deviations in the first lower bound below. All comparisons are for the same target within each experiment.

At equality with \(L\ll T\), the unknown full-band worst case is already of order \(1/L\) without unbiasedness, while the homogeneous known-covariance price ratio is of order \(\sqrt{T/L}\). With \(q=T-L\ll T\) and \(q\ge1\), both models have ratio of order \(\sqrt{T/q}\). No singularity in \(T-q-L\) remains at an interior point of the allocation edge.

## Basic bounds

Write \(h_V(x)=w_V(x)'x\). For a mean \(x\), inner score \(B=x+Z/\sqrt L\), and centered Gaussian \(Z\) with covariance \(\Sigma\), optimization over the finite weights gives
\[
 0\le h_V(x)-w_V(B)'x\le 4\|Z\|_\infty/\sqrt L.
\]
Thus the variance of \(w_V(B)'x\) is at most \(C/L\). All constants below are uniform on spectral bands unless specified. The gradient of \(g_V(x)\) is uniformly bounded. The direct derivative contributes a bounded weight and differentiating the density contributes the expectation of the displayed error times a score of order \(\sqrt L\) in RMS (subtract the constant \(h_V(x)\) inside the score expectation). Differentiation in any unit covariance direction contributes at most \(C/\sqrt L\), since the corresponding Gaussian covariance score has bounded second moment. Density differentiation follows by local Gaussian domination.

Let \(V(y)=\mathrm{top}_K(y)\). For almost every \(y\), along the line from \(x\) to \(y\), each pair crosses at most once. At a cutoff swap at \(z\), the two pools have identical \(h(z)\), so their \(g(z)\) differ by at most \(C/\sqrt L\). With equal pair variances the difference is zero, since the centered Gaussian scores on each pool have the same law after relabeling (double centering the spread matrix gives minus twice the centered covariance). Lipschitz continuity gives
\[
 |g_{V(y)}(x)-g_{V(x)}(x)|\le C(\|y-x\|+J/\sqrt L).
\]
Initial ties allow a finite chain of swaps at the initial point. Consequently \(\operatorname{Var} g_{V(A)}(x)\le C(1/q+J/L)\). Applying the outer Gaussian score identity to this centered variable yields
\[
 \|\nabla_x\Psi\|\le C(1+J\sqrt{q/L}),\qquad
 \|\nabla_\Sigma\Psi\|\le C(q^{-1/2}+L^{-1/2}).
\]
The second bound uses the covariance score for the outer law, plus the inner covariance derivative. Plug in \(S\), and for unknown covariance the sample covariance projected in Frobenius norm onto the closed convex spectral band, intersected with the linear equal-spread restrictions if applicable. The mean and covariance squared errors are \(O(1/T)\) by Gaussian second and fourth moments and projection contraction. This proves the unrestricted upper bounds, including the hard screen.

## Lower bounds without unbiasedness

We use the elementary two-point bound. If KL divergence is bounded by a small constant then maximal squared risk is at least a fixed multiple of the squared target gap by testing at the midpoint and Pinsker's inequality.

1. Send strictly ordered mean gaps to infinity at fixed \(T,q,L\), and perturb the highest mean by \(c/\sqrt T\). The target gap tends to \((1-K/N)(1/r-1/K)c/\sqrt T\), since Gaussian misranking probabilities decay exponentially in squared gaps. KL is constant and can be made small. This also proves the scale claim by multiplying the vectors and perturbation by a common scale and the covariance by its square.

2. Suppose pair variances differ. Some \(a,i,j\) satisfy \(d_{ai}\ne d_{aj}\), because incident edges connect the complete graph. Fix a common set \(H\) of \(K-1\) candidates containing \(a\) and excluding \(i,j\). With inner precision one and \(x_i=x_j=0\), the function
\(D(x_H)=g_{H+i}(x)-g_{H+j}(x)\)
is real analytic by Gaussian convolution. It is nonzero somewhere in the strictly positive orthant. Otherwise it would vanish everywhere, whereas keeping \(x_a=1\), sending \(r-1\) of the other common means to plus infinity and the remaining \(K-r-1\) to minus infinity gives
\((\Phi(1/\sqrt{d_{ai}})-\Phi(1/\sqrt{d_{aj}}))/r\ne0\).
Fix such positive means and all outside means strictly negative.

Put \(s=\sqrt{q/L}\) and choose \(\mu=x/\sqrt L+t e_i/\sqrt q\), \(0\le t\le c\). In normalized units \(\sqrt L\Psi\), the inner functions are evaluated at \(x+t e_i/s\), with derivatives in \(t\) bounded by \(C/s\). The outer score after scaling has mean \(sx+te_i\) and covariance \(\Sigma\). As \(s\to\infty\), the derivative in \(t\) of the normalized target converges uniformly on this interval to
\(D(x_H)\phi(t/\sqrt{d_{ij}})/\sqrt{d_{ij}}\).
Indeed the outer event agrees with the two-way comparison except with probability \(O(e^{-c_0s^2})\), and the derivative of its error is bounded by Cauchy–Schwarz with the Gaussian location score. Take endpoints \(0,c\sqrt{q/T}\). Their KL is small and the target gap is at least a constant times \(\sqrt{q/(LT)}\) for all sufficiently large \(s\). Bounded \(s\) is covered by step 1. The full covariance band contains a fixed heterogeneous matrix.

3. For unknown covariance use the scalar subfamily \(\Sigma=u^2 I\), \(u\) interior to \((\sqrt a,\sqrt b)\). Choose a strictly ordered vector \(z\) for which \(h_{V(z)}(z)\) differs from the uniform average (make its leading coordinate large). For \(x=kz\), at mean \(x/\sqrt q\), the scaled target \(\sqrt q\Psi\) tends as \(q\downarrow0\) to
\[
 F(u)=\mathbb E h_{V(x+uZ)}(x)-\mathrm{avg}_V h_V(x),\qquad Z\sim N(0,I).
\]
The convergence is locally uniform in value and first derivative, uniformly in \(L\ge1\), by the inner approximation and covariance score bound above in scaled units with inner precision \(L/q\). A choice of \(k>0\) gives nonzero derivative at some interior \(u\). Indeed as a function of \(u/k\), \(F(u)/k\) has different limits at zero and infinity and is differentiable. Rescale the argument of a nonzero derivative into the band. Perturb \(u\) by \(c/\sqrt T\) within that neighborhood. Normal scale KL is \(O(c^2)\), while the target gap is at least a constant times \(1/\sqrt{qT}\) for sufficiently small \(q\). Larger \(q\) is covered by step 1.

## Exactly unbiased lower bounds from isolated pairs

For a pair contrast \(v=e_i-e_j\), write \(d=v'\Sigma v\) and \(b_v=\Sigma v/d\). Use a base mean \(M x\) tied only at this pair with \(x_i=x_j=0\), and perturb by \(t b_v\). Then \(Y=v'S\sim N(t,d/T)\) is sufficient for this submodel by the likelihood ratio. If a globally unbiased estimator has bounded maximal variance, condition it on \(Y\) separately for each \(M\) and subtract the target at \(t=0\). In \(L^2(N(0,d/T))\) these functions have squared norm at most that maximal variance. A subsequence as \(M\to\infty\) converges weakly with this same bound. Its expectation at every \(t\) is the limiting target difference because each likelihood ratio belongs to this same Hilbert space. Such an estimator is unique there by completeness (the Gaussian-weighted Laplace transform is entire, and uniqueness of the Fourier transform applies). Thus passing to infinitely separated means is justified without any assumption of uniform convergence of estimators.

Write \(f_p(t)=t[\Phi(t\sqrt{p/d})-1/2]\). Its unique estimator for \(p<T\) is
\[
 u_p(Y)=Y[\Phi(Y/h_p)-1/2]-(d/T)\phi(Y/h_p)/h_p,
 \qquad h_p^2=d(1/p-1/T).
\]
Stein's identity proves this formula. The first term has null RMS at most \(C/\sqrt T\). The correction has null squared norm
\[
 \frac{d p}{2\pi T(T-p)}\sqrt{\frac{T-p}{T+p}},
\]
of order \(1/\sqrt{T(T-p)}\) whenever \(p\ge T/2\). Linear terms with bounded slopes have estimators of null RMS \(O(T^{-1/2})\).

* Tie ranks \(r,r+1\) globally. The selected pool contains both candidates and the \(r-1\) higher ones with probability tending to one. The limiting target difference is linear plus \((1-\pi)f_L(t)/r\), where \(\pi\) is the uniform probability of containing both and all higher candidates. This is strictly below one.
* Tie ranks \(K,K+1\) globally. The common \(K-1\) higher candidates contain all inner winners for screened pools in the limit. Only the within-pool benchmark varies with the outer comparison. The limiting difference is linear minus \(f_q(t)/K\) minus \(\pi' f_L(t)/r\), where \(\pi'\) is the uniform probability of including both and exactly \(r-1\) higher candidates.

In each case all other misrankings have Gaussian tails dominating the linear growth in \(M\). The surviving pair comparison is independent of all other decisions in the limiting calculation because those decisions have deterministic limits, apart from the second case where the random inner comparison occurs only in the uniform control. Slopes are bounded in terms of the fixed covariance and dimensions. For the second lower bound when \(q\ge T/2\), feasibility gives \(L\le T/2\), so \(u_L\) has squared norm \(O(1/T)\). The triangle inequality and step 1 now imply both claimed spike bounds, using step 1 alone whenever the spike is only a bounded multiple of \(1/T\).

## Upper bound for exact unbiasedness

### A joint representation

Take independent centered vectors \(C,E,D\) with covariance \(\Sigma\), Gaussian and independent of \(S\). Put
\[
 b=\sqrt{n/(Tq)},\quad c=\sqrt{m/(TL)},\quad
 \rho=-\sqrt{qL/(nm)},\quad
 A=S+bC,\qquad B=S+c(\rho C+\sqrt{1-\rho^2}E).
\]
The two scores are unconditionally independent with the required marginal laws. Feasibility is exactly \(|\rho|\le1\). Write
\(F(A,B)=\sum_V a_V(A)w_V(B)\).
Start from \(S'F\). The conditional mean of \(S-\mu\) given \(A,B\) is \([q(A-\mu)+L(B-\mu)]/T\), by joint normality. Consequently the bias is a sum of *two* Gaussian boundary integrals, one for each score, each with prefactor \(1/T\). More explicitly, for \(Z=A,B\) and each \(v=e_i-e_j\), subtract the expectation
\[
 \frac1T\mathbb E\big[\delta(v'Z)\,v'\Sigma\,\Delta_{Z,v}F\big].
\]
Here expectation against a delta means density at zero times conditional expectation, and \(\Delta\) is the vector jump going from \(v'Z<0\) to \(v'Z>0\) on that hyperplane. This follows by integration by parts on the finitely many ranking cones for each independent score, since the Gaussian derivative is \(-p\Sigma^{-1}(Z-\mu)\) times its density for precision \(p\), with inward normal \(v/\|v\|\) on the positive side. All jumps are bounded, multiple ties have zero surface measure, and the outer and inner jumps are taken separately. This formula holds also at equality.

### Known covariance

Condition the leading term and both corrections on \(S\). Conditional correction means use the density of \(v'Z\mid S\) at zero times the conditional jump regression, as in V6. For a score of precision \(p=q,L\) set \(b_p^2=(T-p)/(Tp)\). Each correction is bounded in absolute value by
\[
 \frac{C}{Tb_p}\exp[-(v'S)^2/(2d b_p^2)].
\]
The squared expectation bound (second moment) is \(C(Tb_p)^{-2}\min(1,b_p\sqrt T)\) by the maximum density of \(v'S\). This is at most \(C/\sqrt{T(T-p)}\) for every \(p\), by splitting at \(p=T/2\).

We prove that the conditional leading term also has the required variance. Replacing its explicit payoff \(S\) by \(\mu\) costs \(O(1/T)\) in mean square because \(F\) is bounded. Write
\[
 \mu'w_V(B)=g_V(\mu)+\xi_V(B),\qquad \mathbb E\xi_V^2\le C/L.
\]
For the part with \(g_V\), the conditional expectation given \(S\) has variance at most
\((q/T)\operatorname{Var}(g_{V(A)}(\mu))\le C(1+Jq/L)/T\).
Here and below we use Gaussian correlation contraction. For two whitened standard normal vectors with cross covariance \(uI\), conditional expectation on centered square-integrable functions has norm at most \(|u|\). Indeed the Gaussian exponential generating function shows that products of Hermite polynomials of total degree \(k\) map to the same products times \(u^k\), and polynomials are dense by the Laplace-transform argument for completeness. Cauchy–Schwarz gives the corresponding covariance bound. At \(|u|=1\) ordinary Cauchy–Schwarz suffices.

For each remaining term separate
\[
 \mathbb E[a_V(A)\xi_V(B)\mid S]
 =\mathbb E[a_V(A)\mid S]\mathbb E[\xi_V(B)\mid S]
 +\operatorname{Cov}(a_V(A),\xi_V(B)\mid S).
\]
The first part has second moment at most \((L/T) C/L\) by contraction. If \(L\ge T/2\), direct Jensen suffices for the entire term. Otherwise conditional contraction gives the squared covariance bound
\[
 \frac{C\rho^2}{L}\operatorname{Var}(a_V(A)\mid S)
 (1+T\|S-\mu\|^2).
\]
Indeed the optimization inequality at the start holds with error \(4\|B-\mu\|_\infty\), and conditionally \(B=S+cZ_0\) with \(Z_0\) centered Gaussian. The expectation of the product of the last two factors is \(O(\min(1,b\sqrt T))\). To see this, bound the conditional variance by the probability that a pair order changes from \(S\) to \(S+bC\), summed over all pairs. For fixed \(C\) the event forces \(|v'S|\le b|v'C|\). Multiplying the Gaussian density of \(S\) by \(1+T\|S-\mu\|^2\) is bounded by a constant times the density with doubled covariance, whose contrast density is bounded by \(C_0\sqrt T\). Integrate this slab and then average over the noise. Thus the squared covariance contributes at most
\[
 C\frac{q}{nm}\min(1,\sqrt{n/q})\le C/\sqrt{Tn},
\]
since \(m\ge T/2\). This completes the known upper bound. In particular, omitting the conditional covariance term or treating the two scores as conditionally independent would give an invalid argument near the edge.

### Unknown covariance for T at least four

Form \(\lfloor(T-1)/3\rfloor\) independent blocks \((C,E,D)\) using disjoint orthonormal contrasts in the residual subspace. These are independent of \(S\). Average the block leading terms \(S'F\). Conditional independence gives additional variance over the known conditional leading term at most
\[
 C T^{-1}(T^{-1}+1/q+1/L).
\]
Indeed the unconditional variance of one block has this bound without the leading \(T^{-1}\), by replacing the payoff by \(\mu\), decomposing as above, using bounded indicators and the outer swap bound. The number of blocks is at least a fixed positive multiple of \(T\).

For each correction use a single block. Denote the standardized residual entering \(Z=S+b_p G\) by \(G\) and its orthogonal partner in the \((C,E)\) plane by \(H\). Thus the other score is \(S+b_{p'}(\rho G+\sqrt{1-\rho^2}H)\) with the sign of \(H\) chosen accordingly, also meaningful at equality. Replace \(v'\Sigma\Delta F\) by \((v'D)D'\Delta F\). Rotate \((G,D)\) simultaneously in their plane through angle \(\theta\), retaining \(H\), and evaluate both scores at the rotated residuals. Write \(G_\theta=G\cos\theta+D\sin\theta\), \(D_\theta=-G\sin\theta+D\cos\theta\). The observable correction is
\[
 \frac1{2\pi T b_p}
 \sum_{\theta:\ v'S+b_p v'G_\theta=0}
 \operatorname{sign}(v'D_\theta)D_\theta'\Delta_{Z,v}F_\theta ,
\]
with zero assigned if there are no simple roots. Indeed the derivative is \(b_p v'D_\theta\), canceling one spread factor. For full justification replace the delta by the symmetric box kernel and extend the jump off the plane using the projection of its score onto the plane, keeping the other score unchanged. Unconditionally the expectation converges to the desired surface integral by independence of \(D\), Gaussian regression, and zero probability of other ties conditionally on this tie (the two scores are independent). Rotation leaves the joint law unchanged. Almost surely there are no repeated roots by continuity of \(v'S\) given residuals. At roots, other nonparallel ties are null by conditioning on the residuals and \(v'S\), since the remaining contrasts have positive conditional variance. A parallel tie in the other score would require
\((1-b_{p'}\rho/b_p)v'S+b_{p'}\sqrt{1-\rho^2}v'H=0\),
a null event since the first coefficient is positive. Changing variable on the two monotone arcs cancels the derivative and bounds the whole kernel integral by \(C(\|G\|+\|D\|)/(Tb_p)\), an integrable bound. This proves the formula by dominated convergence. Its square vanishes unless \(|v'S|\le b_p(|v'G|+|v'D|)\). Conditional on the residuals this slab has probability at most \(C\sqrt T b_p(|v'G|+|v'D|)\). Gaussian third moments give the same second-moment bound as in the known case. Block counts and residual simulation involve no fitted covariance.

### The small case T = 3

At equality, V6's unknown estimator has bounded correction second moment on a spectral band since \(q=3-L\ge1\), and its leading term has bounded variance by the swap and optimization inequalities above. In the interior use V6's independent split
\[
 A=S+bC,\quad U=S-\sqrt{q/(Tn)}C,\quad
 B=U+eD,\quad P=U-D/(ne),\qquad e^2=1/L-1/n.
\]
For \(n-L\ge1/2\), its raw variance is \(O(1+1/q)\) by replacing \(P\) by \(\mu\) and applying the same inequalities. For smaller positive slack, \(q\ge1/2\). Average this estimator over simultaneous planar rotations of \((C,D)\), and over the two signs of \(D_\theta\) at each orientation. The payoff component involving \(U_\theta\) has bounded variance by the same argument, since \(n\ge1\). The remaining term involves
\[
 \frac{D_\theta'[w_V(U_\theta+eD_\theta)-w_V(U_\theta-eD_\theta)]}{2ne}
\]
times a bounded outer indicator. Its numerator in absolute value is bounded by a constant times
\(\sum_v |v'D_\theta|\mathbf 1\{|v'U_\theta|\le e|v'D_\theta|\}\).
Indeed each entering winner can be matched to a departing one, and each such pair reverses order. For one contrast put \(R_v=\sqrt{(v'C)^2+(v'D)^2}\). Enlarge the event to \(|v'U_\theta|\le eR_v\). Since \(|(v'U_\theta)'_{\theta}|=\sqrt{q/(Tn)}|v'D_\theta|\), integrating over the two monotone arcs gives a bound of \(4 eR_v/\sqrt{q/(Tn)}\) before division by \(2ne\). The resulting second moment is bounded uniformly in the slack. This proves the stated small-sample bound without a third residual direction.

## Limitations and checks for the next round

The fixed-covariance constants in the heterogeneous lower bound can degenerate as the spread matrix approaches equality. The proof as stated gives sharp rates for each fixed matrix and over fixed spectral bands, with no claim about a uniform lower bound for shrinking heterogeneity. The analytic continuation argument suggests a refinement via the derivative in a normalized covariance perturbation about the equal-spread model. No growing-dimension rate or leading minimax constant is asserted. The proof does not resolve simultaneous unknown-covariance unbiasedness at T = 2. The two derivative corrections are useful for the bounds even when V6's simpler endpoint statistic is available. The variance of a raw split or a single raw orientation alone cannot establish a minimax lower bound.
