# Independent analysis of optimal risk for V7

All arguments below use the Gaussian experiment, notation and two-residual estimators of V6. The comparisons fix the **same** target at each sample size. An asymptotic design may vary that target across sample sizes.

## 1. A conditional risk expansion for both covariance experiments

Let \(m=T-1\ge2\). Apply an orthonormal contrast matrix to the archive to obtain the \(m\times N\) residual matrix \(Y\), with independent rows of law \(N(0,\Sigma)\) independent of \(S\). Set \(G=Y^\top Y\). Let \(W=f(S,Y_1,Y_2)\) denote the angular endpoint statistic, the interior split or the omitted-facet control. None uses \(\Sigma\). All grow at most linearly in the data for fixed design. Define

\[
 h_\Sigma(s)= E f(s,Y_1,Y_2),\qquad
 U(s,G)=\int_{O(m)} f(s,(QY)_1,(QY)_2)\,dQ ,
\]

where Haar probability is used. The integral depends only on \(G\) since two configurations with equal Gram matrices are related by an isometry of their column spans, extendible to an orthogonal map of the whole space. A measurable representative can be obtained from the ordered eigenvalues and a Borel orthonormal eigenbasis of the Gram matrix, with zero padding up to \(m\) rows. Left invariance of the law of \(Y\) gives \(U=E[W\mid S,G]\) by testing against bounded functions of \((S,G)\). There is no rank assumption. For either unbiased input, \(h_\Sigma(S)\) and \(U(S,G)\) are the unique UMVUEs in the known and unknown experiments respectively. Indeed \(S\) and \((S,G)\) are sufficient by factorization, and complete by uniqueness of the Laplace transform of the weighted pushforward measure for the Gaussian exponential family, whose natural parameter space is open (V6 completeness appendix). Thus conditioning every globally unbiased competitor gives the same statistic. For the control, the projections preserve its expectation and reduce MSE at every target.

Here is a quantitative improvement over this qualitative argument. For symmetric \(H\) define \(D(s)\) by

\[
 \operatorname{tr}(D(s)H)=\left.\frac{d}{dt}
 h_{\Sigma^{1/2}(I+tH)\Sigma^{1/2}}(s)\right|_{t=0},
 \qquad V(s)=\operatorname{Var}(W\mid S=s).
\]

For any scalar target \(\theta\), write \(R(F)=E(F-\theta)^2\). Then

\[
 R(U)-R(h_\Sigma)=\frac{2}{m}E\|D(S)\|_F^2+\mathcal R_m,
 \qquad
 0\le\mathcal R_m\le\frac{48}{m(m+2)}EV(S),
 \qquad
 R(U)-R(h_\Sigma)\le\frac{2}{m} EV(S).
 \tag{1}
\]

In particular the cost of an unspecified covariance has a computable leading term and a dimension-free remainder multiplier. The quantity \(EV(S)\) itself can depend on dimension. All three inequalities also apply to the omitted-facet input.

### Proof

Hold \(s\) fixed and whiten \(Y=Z\Sigma^{1/2}\). Gaussian density differentiation is justified locally by the linear growth bound times a polynomial and Gaussian envelope. It gives

\[
 D(s)=\tfrac12 E\left[f(s,Y_1,Y_2)
 \sum_{j=1}^2 (Z_j^\top Z_j-I)\right]
\]

with rows viewed as row vectors. Decompose the centered input into orthogonal Gaussian Hermite degrees. The following details record exactly which properties are used. For a standard Gaussian vector \(z\) in \(\mathcal H=\mathbb R^m\otimes\mathbb R^N\), expand \(\exp(t\langle u,z\rangle-t^2\|u\|^2/2)\) in powers \(t^k/k!\). Its degree-\(k\) coefficient identifies a symmetric tensor \(u^{\otimes k}\) with a Gaussian polynomial. Taking expectations of products of two generating functions gives \(\exp(tt'\langle u,v\rangle)\). Thus different degrees are orthogonal and the squared norm within degree \(k\) is \(k!\) times tensor squared norm, by polarization. These polynomials span a dense subspace since orthogonality to all polynomials forces the Gaussian-weighted Laplace transform to vanish by Taylor expansion and Cauchy–Schwarz, hence the weighted measure vanishes. Row rotations act on each tensor factor. The input uses only the first two rows, so all its degree tensors are supported on \((P\mathcal H)^{\otimes k}\) for the projection \(P\) to those rows.

Haar averaging acts as orthogonal projection \(\Pi_k\) onto invariant tensors. Odd degrees vanish under \(-I_m\). The invariant second degree consists of \(J_H=\sum_{j=1}^m (Z_j H Z_j^\top-\operatorname{tr}H)\), by row sign flips and permutations, with symmetric \(H\). Since \(E[J_H J_K]=2m\operatorname{tr}(HK)\) by Gaussian fourth moments, and \(E[WJ_H\mid s]=2\operatorname{tr}(D(s)H)\), the second degree projection is \(J_{D(s)}/m\), with variance \(2\|D(s)\|_F^2/m\).

For any positive degree \(k\), put \(u=\Pi_k v\) for the input tensor \(v\). Invariance and row permutation symmetry give \(\|(P\otimes I^{\otimes(k-1)})u\|^2=(2/m)\|u\|^2\). Taking the inner product with \(v\) and using Cauchy–Schwarz gives \(\|u\|^2=\langle v,u\rangle\le\|v\|\sqrt{2/m}\|u\|\). For \(k\ge4\), the support restriction on both sides gives the stronger bound

\[
 \|\Pi_k v\|^2=E_Q\langle v,(Q\otimes I_N)^{\otimes k}v\rangle
 \le \|v\|^2 E_Q\|Q_{1:2,1:2}\|_{\rm op}^4
 \le \frac{48}{m(m+2)}\|v\|^2 .
\]

Indeed the corner block is a contraction. Its fourth operator norm power is at most the squared sum of its four squared entries, bounded by four times the sum of fourth powers. Each entry has fourth moment \(3/[m(m+2)]\) by writing a standard Gaussian as independent radius and direction and dividing its coordinate fourth moment by the radial fourth moment. Summing degrees gives the conditional bounds. Finally \(E[U\mid S]=h_\Sigma(S)\) gives (1) by Pythagoras.

For example, under \(\mu=a\mathbf 1+u/\sqrt T\) and fixed feasible fractions \(q/T,L/T\) along an integer subsequence, the centered and rescaled function \(\sqrt T f(a\mathbf 1+s/\sqrt T,Y_1,Y_2)\) is a single \(T\)-independent function, by direct substitution. Let \(D_*\) denote its corresponding derivative. Then the risk gap is \(2E\|D_*(u+Z_*)\|_F^2/[T(T-1)]+O(T^{-3})\), where \(Z_*\sim N(0,\Sigma)\). This expansion requires no differentiability of rankings.

## 2. A sharp switch in the cost of eliminating bias at equality

Assume \(q+L=T\), \(q/T\to1-\beta\), \(0<\beta<1\), fixed \(N,K,r,\Sigma\). Relabel a fixed mean vector so that its only tie is between \(i=r\) and \(j=r+1\) in descending order, and write \(d=\operatorname{Var}(X_{1i}-X_{1j})\). This tie is strictly inside the outer pool even when \(r+1=K\), since the next candidate is strictly lower. Define

\[
 B=1-\frac{\binom{N-r-1}{K-r-1}}{\binom NK}>0,\qquad
 b_0=B\sqrt d/r .
\]

Write \(U_c,U_o\) for the optimal unbiased estimator and the equally conditioned omitted-facet control in either covariance experiment. Then

\[
 \boxed{\displaystyle
 T\{R(U_c)-R(U_o)\}\longrightarrow
 b_0^2\frac{2\beta^2-1}{2\pi\beta\sqrt{1-\beta^2}} .}
 \tag{2}
\]

Thus exact bias elimination helps below \(\beta=1/\sqrt2\) and hurts above it for this comparator. At equality of the limiting risks the result leaves the finite-sample ordering open. It compares both procedures after eliminating orientation noise. It makes no universal claim against arbitrary biased procedures.

### Proof and stronger endpoint regime

Put \(k=\sqrt{q/L}\), so \(c=k/\sqrt T\), and let \(Z=\sqrt{T/d}(S_i-S_j)\sim N(0,1)\). For the proof also allow \(q\asymp T^a\) with fixed \(0<a<1\). In either design, every error denoted negligible below is smaller in \(L^2\) than every inverse power of \(T\).

Hold the outer pool fixed at the true top \(K\) and all inner comparisons fixed except for the tied pair. On that ordering region the omitted leading term at any vector \(u\) is

\[
 \ell^\top u+\frac{B}{2r}|u_i-u_j|.
\]

Here \(\ell\) is obtained by replacing each exposed tied decision by a half-weight for each of the two candidates in the deterministic selected-minus-uniform difference. In a pool containing both, the pair is exposed precisely when all \(r-1\) higher candidates are present. This counts \(\binom{N-r-1}{K-r-1}\) such pools and proves the coefficient. The population target equals \(\ell^\top\mu\) up to a negligible error, because the tied payoffs coincide.

The reduction also holds at every angular root outside an event of probability \(O(e^{-c_0\min(q,L)})\) for some \(c_0>0\). Indeed the maximum over angles of the absolute perturbation in each coordinate is bounded by \(\max(b,c)(|Y_{1h}|+|Y_{2h}|)\) for coordinate \(h\), with \(b=\sqrt{L/(Tq)}\). Together with the sample mean error these perturbations are smaller than one third the smallest strictly positive mean gap except with the stated Gaussian tail. On this good event no other pair has a root, all irrelevant comparisons are fixed, and the exposure count for the tied pair at each root is exact. The angular correction is bounded by a constant times \((\|Y_1\|+\|Y_2\|)/(Lc)\). This and the linear bounds on leading terms give bounded fourth moments in both regimes, so Cauchy–Schwarz proves the negligible-error assertion. Conditioning preserves the bounds by contraction.

For the known experiment the projected leading term and correction therefore equal, up to negligible errors,

\[
 h_o(S)=\ell^\top S+\frac{b_0}{\sqrt T}F_k(Z),\qquad
 h_o(S)-h_c(S)=\frac{b_0}{\sqrt T}G_k(Z),
\]
\[
 F_k(z)=\frac12 E|z+k\xi|=z(\Phi(z/k)-1/2)+k\phi(z/k),\qquad
 G_k(z)=\frac{1+k^2}{k}\phi(z/k),
\]

where \(\xi\) is an independent standard normal. For the second identity, the reduced angular correction is \(B\sqrt{(R^2-x^2)_+}/(\pi crL)\) with \(x=(S_i-S_j)/c\), \(R^2/d\sim\chi_2^2\) independent of \(S\). Its conditional expectation uses \(E\sqrt{(R^2-x^2)_+}=\sqrt{\pi d/2}\exp[-x^2/(2d)]\), obtained by integrating the exponential density. This recovers the displayed \(G_k\) without differentiating any angular root.

The linear centered term has zero covariance with either even function of \(Z\) by joint reflection symmetry. Consequently the scaled risk difference equals \(b_0^2 E(G_k^2-2F_kG_k)\) up to negligible terms. Gaussian integration gives

\[
 EG_k^2=\frac{(1+k^2)^2}{2\pi k\sqrt{k^2+2}},\qquad
 EF_kG_k=\frac{k\sqrt{k^2+2}}{2\pi}.
\]

For the latter, weighting the standard normal density by \(\phi(z/k)\) gives mass \(k/\sqrt{2\pi(1+k^2)}\) and normalized variance \(k^2/(1+k^2)\). Adding the independent \(k\xi\) and taking its half absolute first moment yields the formula. Substitution of \(L/T=1/(1+k^2)\) proves (2) for known covariance.

For the unknown experiment the unprojected omitted statistic has MSE \(O(T^{-1})\) since the reduced linear and absolute terms fluctuate on scale \(1/\sqrt L\). The angular correction has second moment \(O(1/(Lc)^2)=O(1/q)\) in both regimes. Thus (1) moves the corrected risk by at most \(O(1/(Tq))\) and omitted risk by \(O(T^{-2})\), proving (2) also for unknown covariance.

In the additional regime \(q\asymp T^a\), \(k\to0\), the same calculation gives in **both** experiments

\[
 R(U_c)\sim \frac{B^2d}{2\pi\sqrt2\,r^2\sqrt{Tq}},
 \qquad R(U_o)\le R(W_o)=O(T^{-1}).
 \tag{3}
\]

Indeed the \(EG_k^2\) term dominates, the cross term is bounded and the covariance cost is lower order. The ratio of the risk of **every** globally unbiased estimator to that of the raw or equally conditioned omission is at least order \(\sqrt{T/q}\). The controls have positive risk for large \(T\) since their bias is asymptotic to \(b_0/\sqrt{2\pi L}\). The example need not have a vanishing target. For \(N=3,K=2,r=1,\mu=(0,0,-a_0)\), \(a_0>0\), the limiting target is \(-a_0/3\).

## 3. Qualifications and discarded approaches

- A direct Cramér–Rao bound in the mean alone loses the spike. At an exact tie the derivative of the symmetric pair payoff vanishes. The conditional risk computation measures all Hermite degrees and is essential for (3).
- The raw three-way split can blow up when its payoff precision tends to zero. Applying (1) blindly to that input gives a nonuniform upper bound. It cannot prove risk continuity from the strict interior.
- The sign threshold in (2) is specific to the equally conditioned control and the isolated exact tie with fixed other gaps. A raw control has additional variance and generally a different sign threshold. Multiple ties, shrinking outer gaps and bounded outer precision require separate analyses.
- A disjoint-pairs average gives the simpler bound \(EV(S)/\lfloor m/2\rfloor\) by conditional independence and projection. It suffices for (2) and (3) if space excludes the Hermite proof, but loses the derivative expansion in (1). No argument here addresses unknown covariance at \(T=2\).
