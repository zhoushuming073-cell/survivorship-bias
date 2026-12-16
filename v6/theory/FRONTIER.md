# V6 mathematical supplement: exact information boundary for nested top-K selection

**Baseline.** [V5 at c999667b](https://github.com/zhoushuming073-cell/survivorship-bias/tree/c999667b138f5baffc16268a4d4113592751e0e7/v5), especially V5 Theorem 2 and Corollary U. This proof extends both the outer and inner portfolio dimensions and allows arbitrary positive definite cross-sectional covariance. It is for iid dates and Gaussian arithmetic returns, not for arbitrary time-series dependence or missing delistings. The nested estimability claim is an exact finite-sample statement for one deterministic parameter, not a selective confidence interval.

## 1. Model and theorem

Observe $T$ independent vectors $X_t\sim N_N(\mu,\Sigma)$, $\Sigma\succ0$, $\mu\in\mathbb R^N$ unrestricted. Require $N\ge3$, $2\le K<N$, $1\le r<K$, and integral $1\le L<T$. Let $S=T^{-1}\sum X_t$; let $A=S+\eta$ with $\eta$ independent $N_N(0,\lambda\Sigma/T)$, $\lambda\ge0$. Put $q=T/(1+\lambda)$, so $A\sim N_N(\mu,\Sigma/q)$. Let $\mathcal C$ be the $K$-subsets, $C=|\mathcal C|$, and $a_V(x)=\mathbf1\{\operatorname{top}_K(x)=V\}-1/C$. Deterministic tie-breaking is arbitrary where ties have probability zero.

For fixed $V\in\mathcal C$ and score vector $x_V$, let $w_V(x)$ be the vector supported on $V$ with components

$$
[w_V(x)]_i=\mathbf1\{i\in\operatorname{top}_r(x_V)\}/r-1/K
\quad (i\in V).
$$

In a fresh independent panel, a lagged mean $B$ of $L$ returns has law $N_N(\mu,\Sigma/L)$ and is independent of the next payoff. Its expected active payoff on $V$ is $g_V(\mu)=E[w_V(B)]^\top\mu$. Two overlapping lagged signals in the fresh history need not be independent: linearity of expectation suffices for time-averaged performance. Both $Ew_V$ and $g_V$ are based on the fresh marginal signal, not the same history used for the screen. The deterministic parameter is

$$
\Psi_\lambda(\mu,\Sigma)=\sum_{V\in\mathcal C} E[a_V(A)]\,g_V(\mu).
$$

**Theorem.** For fixed known $\Sigma\succ0$, there exists a statistic of the original sample (possibly with independent parameter-free randomness), integrable and unbiased for $\Psi_\lambda$ at every $\mu$, **if and only if**
$$
q+L\le T \quad\Longleftrightarrow\quad \lambda\ge L/(T-L).
$$
The same criterion holds for a statistic valid simultaneously over all $\mu,\Sigma\succ0$ if $T\ge3$. Both endpoint constructions have finite variance. For known $\Sigma$ and for the stated unknown-$\Sigma$ case, conditioning on complete sufficient statistics produces a UMVU estimator in the class of finite-variance unbiased estimators.

Changing $\lambda$ changes $\Psi_\lambda$. It is not a correction for the original $\Psi_0$. In the natural extension of V5's same-panel statistic, its expectation is already estimated without bias by the raw same-panel contrast; the theorem rules out exact uniform unbiased removal of the difference between that expectation and $\Psi_0$. The theorem does not rule out approximate bias reduction or extra independent evaluation data.

## 2. A Gaussian boundary identity (derivation and attribution)

Use $d_{ik}=(e_i-e_k)^\top\Sigma(e_i-e_k)>0$. For each pair $i<k$ in $V$, the exposed facet in $B_i=B_k$ is the region where exactly $r-1$ other members of $V$ are strictly above their common score. Write $\chi_{V,ik}$ for this facet indicator, evaluated on equality or extended off the facet by using the pair midpoint. Define the finite measure functional
$$
\mathcal F_{V,ik}(h)= f_{B_i-B_k}(0)\,
 E[h(B)\chi_{V,ik}(B)\mid B_i-B_k=0].
$$
The notation $\delta(B_i-B_k)\chi_{V,ik}(B)$ below denotes this density functional, not a random variable defined by evaluating a Dirac delta on an observation.

For any real mean,
$$
g_V(\mu)=E[w_V(B)^\top B]-\frac{1}{rL}\sum_{i<k\in V} d_{ik}\,\mathcal F_{V,ik}(1).
\tag{1}
$$
To see (1), use $\nabla f_B=-L\Sigma^{-1}(x-\mu)f_B$. Split $\mathbb R^N$ into rank chambers and integrate the divergence of the constant field $\Sigma w_V$ against the Gaussian density by parts. Across an exposed $i,k$ facet the normal from $x_i<x_k$ to $x_i>x_k$ is $(e_i-e_k)/\sqrt2$, and the jump of $w_V$ is $(e_i-e_k)/r$. The resulting normal flux is $d_{ik}/(r\sqrt2)$. Passing from surface density to density in $B_i-B_k$ contributes the factor $\sqrt2$, giving (1). All non-exposed pair facets have zero jump. Intersections of two independent tie planes have zero surface measure; large-radius boundary terms vanish by Gaussian tails and bounded weights. Equivalently (1) follows by mollification of these piecewise constant weights.

This is the piecewise Stein correction, not a new identity in general. Compare [Mikkelsen & Hansen, Theorem 2.4](https://arxiv.org/abs/1601.03524) and [Tibshirani, Lemma 5 and discussion](https://arxiv.org/abs/1402.1920). Equation (1) also gives the same-history conditional estimator, by evaluating active payoffs conditional on the entire observed score and accounting for the negative lag/payoff covariance. For $K=2,r=1$ it recovers the V5 scalar kernel, which agrees with Shah–Li in the common-noise integer-depth subcase. Neither step alone proves the estimability boundary.

## 3. Attainability

### 3.1 Interior

When $\lambda>0$ set $n=T-q=T\lambda/(1+\lambda)$. With known $\Sigma$ use $U=S-\eta/\lambda$, independent of $A$ with covariance $\Sigma/n$. If $n>L$, introduce independent $D\sim N_N(0,\Sigma)$, and $e=\sqrt{1/L-1/n}$,
$$
B'=U+eD,\qquad P'=U-D/(ne).
$$
The three vectors $A,B',P'$ are jointly Gaussian and independent: $A$ is independent of $(U,D)$, and $\mathrm{Cov}(B',P')=\Sigma/n-\Sigma/n=0$. Also $B'\sim N_N(\mu,\Sigma/L)$, $EP'=\mu$. Thus
$$
\sum_{V\in\mathcal C}a_V(A)w_V(B')^\top P'
$$
is an unbiased finite-variance statistic, even with one draw. Known-$\Sigma$ Rao–Blackwellization on $S$ removes artificial randomness. For unknown $\Sigma$ use two independent orthonormal residual contrasts
$$
C_1=(X_1-X_2)/\sqrt2,\qquad D=(X_1+X_2-2X_3)/\sqrt6,
$$
so $C_1,D$ are independent $N_N(0,\Sigma)$ and independent of $S$. Set $\eta=\sqrt{\lambda/T}\,C_1$ and proceed identically. In this construction $\eta$ is independent of $S$, not all raw data; the marginal selection law is exactly the required law.

### 3.2 Known-$\Sigma$ endpoint

Now $n=L$. Set $a=e_i-e_k$ for a particular facet, use $U$ as in §3.1, and put $V_{ik}=a^\top U$. The following is an **ordinary statistic**, with conditional expectations only over known auxiliary perturbation law:
$$
\sum_{V\in\mathcal C}\left[
 E_\eta(a_V(A)w_V(U)^\top U\mid S)
 -\frac1{rL}\sum_{i<k\in V}d_{ik}\,f_{V_{ik}\mid S}(0)
 E_\eta(a_V(A)\chi_{V,ik}(U)\mid S,V_{ik}=0)
 \right].
\tag{2}
$$
Each conditional density is a normal density with variance $d_{ik}/(T\lambda)>0$. The notation specifies Gaussian regression, which does not require knowing $\mu$. Absolute integrability and finite second moment follow from bounded weights and bounded conditional densities. To verify expectations, approximate the density evaluation at zero by the kernel $K_\epsilon(x)=\mathbf1\{|x|<\epsilon\}/(2\epsilon)$. Conditional integrands converge at zero by dominated convergence: in the conditional Gaussian distribution the only deterministic rank tie in $U$ is the pair under evaluation, except on a null set; comparisons of other scores with that pair use continuous contrasts. For $A$ any tie with conditional variance zero must involve that same pair, whose resulting difference at the root is $(1+\lambda)(S_i-S_k)\ne0$ almost surely. This follows because $\Sigma\succ0$ makes all distinct pair-contrast directions linearly independent of the fixed contrast, after excluding repeated or reversed pairs. The density bound supplies dominated convergence in $S$. Since $A$ and $U$ are independent before taking the auxiliary expectation, (1) proves (2).

### 3.3 Unknown-$\Sigma$ endpoint via two roots of an angle

Use $S,C_1,D$ from §3.1. Abbreviate $b=\sqrt{\lambda/T}$ and $c=1/\sqrt{T\lambda}$, so $A=S+bC_1$ and $U=S-cC_1$. With weight and payoff notation above, start from the statistic $\sum_V a_V(A)w_V(U)^\top U$. Subtract the following **ordinary** correction for every $V$ and every $i<k$ in $V$.

Let $\gamma=(C_1)_i-(C_1)_k$, $\zeta=D_i-D_k$, $R=\sqrt{\gamma^2+\zeta^2}$ and $x=(S_i-S_k)/c$. If $|x|\ge R$, return zero for that correction. Otherwise take the two angles
$$
\vartheta_{\pm}=\operatorname{atan2}(\zeta,\gamma)\pm\arccos(x/R)
$$
modulo $2\pi$, put $C(\vartheta)=C_1\cos\vartheta+D\sin\vartheta$,
$A(\vartheta)=S+b C(\vartheta)$ and $U(\vartheta)=S-c C(\vartheta)$. Subtract
$$
\frac{\sqrt{R^2-x^2}}{2\pi c r L}
\sum_{\vartheta\in\{\vartheta_+,\vartheta_-\}}
 a_V(A(\vartheta))\chi_{V,ik}(U(\vartheta)).
\tag{3}
$$
At the pair tie use the average of the two numerically computed scores as the common value; in exact arithmetic either is identical. Rotate the **whole** residual vectors, not each asset independently. Arbitrary cross-asset covariance generally invalidates separate coordinate rotations.

*Proof of (3).* Equation (1) suggests estimating the factor $d_{ik}$ with $(D_i-D_k)^2$, independent of $(A,U)$. Insert the bounded kernel $K_\epsilon$ for the payoff-side difference and average the resulting expression over a uniform angle. The law is unchanged by simultaneous rotation $(C_1,D)\mapsto(C(\vartheta),D(\vartheta))$, $D(\vartheta)=-C_1\sin\vartheta+D\cos\vartheta$. The derivative of $U_i(\vartheta)-U_k(\vartheta)$ has absolute value $c|D_i(\vartheta)-D_k(\vartheta)|$. Each simple root contributes squared spread divided by this derivative, hence the factor in (3). For dominated convergence one may integrate in the scalar $y=C_i(\vartheta)-C_k(\vartheta)$, whose angular density is $1/(\pi\sqrt{R^2-y^2})$ on $(-R,R)$. The integrand multiplied by the squared orthogonal spread is now bounded by $R/\pi$ before scaling by $1/(c r L)$; coefficients have absolute value at most one. Since $S$ is independent of $C_1,D$, $|x|=R$ is null, and no other ranking tie interferes at either simple root almost surely. Indeed conditional on $C_1,D$ and the contrast of $S$ determining the root, the other distinct pair contrasts of $S$ have positive conditional variances, while the corresponding outer difference of this pair is $(1+\lambda)(S_i-S_k)$. This also applies to triple ties. The kernel limit in expectation equals the corresponding facet term in (1) by the independence of $D,A,U$. Thus (3) is unbiased for the required correction, integrable, and square-integrable. The leading statistic is linear in the absolute values of Gaussian scores times bounded weights, so it too has finite second moment.

**Variance refinement.** In the known case, $S$ is complete sufficient and Rao–Blackwellization is parameter-free. In the unknown case $(\sum X_t,\sum X_tX_t^\top)$ is complete sufficient: the natural parameter set of the full Gaussian exponential family (linear coefficient arbitrary, quadratic coefficient negative definite) is open in its ambient Euclidean space. No full-rank scatter estimate is required. Rao–Blackwell and Lehmann–Scheffé imply the stated UMVU property when an estimator has finite variance. This theorem identifies an optimal member of the unbiased class abstractly, not its risk relative to a regularized biased estimator or another target.

## 4. Necessity: the two competing rates and why they cannot cancel

It suffices to fix known $\Sigma$; this also proves necessity in the unknown-variance family by restriction. Let $a=e_1-e_2$, $v=\Sigma a$, $d=a^\top\Sigma a$. On the one-dimensional complex ray $\mu=zv$, expectations from the original panel are entire functions
$$
F(z)=E_0[W\exp\{Tz(S_1-S_2)-Tdz^2/2\}]
$$
for any estimator $W$ integrable at every real mean (including any auxiliary draws with parameter-free law). On compact real-part intervals integrability at the two enclosing real shifts gives domination, and the same bound with slightly larger shifts permits derivatives. On the imaginary axis $|F(it)|\le E_0|W|e^{Tdt^2/2}$. A similar likelihood-ratio extension applies to all selection probabilities and all payoff expectations in the target, with $q$ and $L$ in place of $T$. Equality on the real line would imply equality everywhere.

### 4.1 The outer factor

For $V$ containing assets 1 and 2, condition on the remaining score vector under the zero-mean law of $A$. Let $M$ be the maximum of the outsiders to $V$, a nonempty set because $K<N$. Conditional on the remaining scores the event is $A_1-M>0$, $A_2-M>0$ and every remaining admitted score exceeds $M$. Call the latter event $E_V$ (vacant if $K=2$). Let $f_{\rm rem}$ be the conditional density of $(A_1-M,A_2-M)$: it is a shifted nondegenerate bivariate normal by positive definiteness and Schur complementation. The tilted selection probability is
$$
p_V(itv)=e^{qdt^2/2}\,E_0\left[
\mathbf1_{E_V}\int_0^\infty\int_0^\infty e^{iqt(x-y)}\,f_{\rm rem}(x,y)\,dx\,dy
\right].
$$
Integration by parts in both variables leaves a corner and three oscillatory derivative integrals (two boundary, one interior). All derivatives involved are integrable therein. Their $\mathrm L^1$ bounds are uniform in the conditional translations: interior derivatives integrate at most their full-space $\mathrm L^1$ norm, and boundary derivatives integrated along a line have bounded suprema over parallel lines because a Gaussian times a polynomial has Gaussian-integrable tails. Riemann–Lebesgue and dominated convergence yield
$$
p_V(itv)=e^{qdt^2/2}(qt)^{-2}[c_V+o(1)],\quad
c_V=E_0[\mathbf1_{E_V} f_{\rm rem}(0,0)]>0.
\tag{4}
$$
The event $E_V$ has positive probability, and the conditional Gaussian density is strictly positive. For **any** $V$, even if it excludes 1 or 2, the universal bound $|p_V(itv)|\le e^{qdt^2/2}$ suffices.

### 4.2 The inner factor

For a $V$ containing both tilted assets, analytically continue (1). On the imaginary ray, every term on the right of (1) has the common factor $e^{Ldt^2/2}$ and the tilt $e^{iLt(B_1-B_2)}$ against the zero-mean Gaussian expectation or finite facet measure. This follows by applying the normal density ratio on full-dimensional space or the same ratio on a fixed facet, valid on the real ray and then continued as entire functions. The pushforward of the full-dimensional integrable term under $B\mapsto B_1-B_2$ has an integrable density by Fubini. Its normalized term vanishes by Riemann–Lebesgue. For every facet other than that of pair (1,2), the functional $B_1-B_2$ is nonconstant along the facet's hyperplane, so the pushforward of its finite Gaussian surface density is again absolutely continuous, by linear coordinates on the hyperplane and Fubini. Those normalized terms also vanish. On the facet of (1,2) the phase is identically zero and the measure of the exposed portion is strictly positive: the joint Gaussian on that hyperplane is nondegenerate there, and $1\le r<K$ makes exactly $r-1$ members above the tie possible on a relatively open set. Therefore
$$
g_V(itv)=e^{Ldt^2/2}[-b_V+o(1)],\qquad
b_V=\frac{d}{rL}\mathcal F^0_{V,12}(1)>0.
\tag{5}
$$
All leading constants have the same negative sign. No assumption that the unperturbed means or variances are distinct is needed on this zero-mean ray.

If $V$ is missing one or both tilted assets, work only with the marginal $B_V$. The original definition $g_V(zv)=z\, E_{zv}[w_V(B)^\top v]$ gives
$$
|g_V(itv)|\le C_0 |t| e^{Ld_Vt^2/2},\qquad d_V=v_V^\top\Sigma_{VV}^{-1}v_V<d.
$$
For the strict inequality view $d_V$ as the variance of the projection of $B_1-B_2$ on $B_V$ after scaling $B$ to have covariance $\Sigma$. The omitted part of this contrast has a nonzero coefficient on an unobserved coordinate and strictly positive conditional variance by the Schur complement.

### 4.3 Non-cancellation and threshold

Multiplying (4) and (5) and summing the finitely many sets containing 1 and 2 gives
$$
\Psi_\lambda(itv,\Sigma)
=-\left[q^{-2}\sum_{V\ni1,2}c_V b_V+o(1)\right]
 \,t^{-2}\exp\{(q+L)d t^2/2\}.
\tag{6}
$$
Sets missing a tilted asset are exponentially smaller by the previous bounds. Terms due to subtraction of the exact uniform-pool control have no $q$ exponent; they cannot cancel the leading term. The sum of constants in brackets is strictly positive. When $q+L>T$, (6) violates the analytic bound for the expectation of any integrable estimator. At equality it does **not** violate that bound or Fourier decay: the $t^{-2}$ attenuation is substantive. Attainability at equality follows only from (2) or (3), not from (6). This finishes the proof. $\square$

## 5. Auditing the V5 specialization and exposed boundaries

**Pair check.** When $K=2,r=1$ and $V=\{i,k\}$, the facet has no rank count constraint, $w_V(x)^\top x=|x_i-x_k|/2$, and (1) reduces to the absolute-normal expectation minus $d_{ik}f_{B_i-B_k}(0)/L$. At $n>L$, conditioning the inner split on $U$ yields $H_{n,ik}(u)=u[\Phi(u/b_{n,ik})-1/2]-d_{ik}\phi(u/b_{n,ik})/(n b_{n,ik})$ with $b_{n,ik}^2=d_{ik}(1/L-1/n)$. This is precisely V5's inner payoff kernel. At equality, (2) yields V5's conditional density correction; (3) is a different angular construction that needs no independent splitting of assets. For diagonal covariance and $K=2$, the V5 coordinate-wise angular correction also follows by folding each of the two residual-coordinate contributions separately. The general proof verifies, rather than replaces, the pair result on its stipulated model.

**Same-history Rao–Blackwell check.** Consider the actual V4/V5 same-history contrast using $a_V(S)$ and the average active payoff across dates $t>L$. Given $S$, the lag mean has law $N_N(S,\Sigma(1/L-1/T))$ and its cross-covariance with the next payoff is $-\Sigma/T$. Thus $E[G_V\mid S]$ is $E[w_V(B')\mid S]^\top S$ minus $(rT)^{-1}\sum_{i<k\in V}d_{ik}$ times the *conditional* facet functional for this $B'$. This follows from conditional Gaussian regression and (1)'s facet calculation with the specified cross-covariance. Conditional on $S$, the screens are fixed. For $K=2$ this is exactly the first identity of V5 Proposition 1, including the sign and density multiplier. It is not an unbiased estimate of the hard-screen fresh target.

**What changes if there is no inner choice?** Do not extrapolate the weak inequality $q+L\le T$ to '$L=0$'. Consider instead the fresh expected return of the top-$K$ equal-weight portfolio minus the full-universe equal weight, with no lag or inner selection. This nonzero target has exact unbiased estimation **if and only if $\lambda>0$** (known $\Sigma\succ0$; also unknown full $\Sigma$ for $T\ge2$). A positive amount of noise suffices: $a_V(A)$ times the linear fresh payoff estimated on the independent $U$, or directly top-$K$ active weights on $A$ times $U$. One orthonormal residual contrast suffices in the unknown case. At $\lambda=0$, use the one-stage version of (1) on the entire universe with top $K$ weights and Gaussian score covariance $\Sigma/T$. The (1,2) facet again has positive mass; dividing the target at $itv$ by $e^{Tdt^2/2}$ gives a strictly negative limit by the argument of (5). For any integrable estimator this normalized expectation would equal $E_0[W e^{iTt(S_1-S_2)}]\to0$: its signed pushforward has a density with finite absolute integral. Fourier decay rules out equality. Thus the endpoint success above genuinely uses the **separate** outer-gate attenuation; it is not automatic in Gaussian selection. The analogous scalar impossibility is already well known; it is a scope check, not a first discovery.

**Degeneracy and interpretation.** $K=N$ has no outer contrast and $r=K$ has no active weights; both give zero and no lower-bound threshold. If $\Sigma$ is singular, the proof need not apply. For example $\Sigma=\sigma^2\mathbf1\mathbf1^\top$ makes all pair contrasts observed without noise and every relative ranking and contrast determined by observed differences, so the hard-screen target is estimable with deterministic tie-breaking in this submodel. Ties within this degenerate model are not the zero-probability rank ties considered above. We do not settle all singular covariance structures, unknown full covariance for $T=2$, arbitrary screens or costs, a continuously varying covariance parameter across dates, or growing dimensions. The upper results use exact Gaussianity; the nominal or near-nominal coverage of some bootstrap intervals cannot substitute for any of these assumptions. No theorem here implies population-level evidence about investment returns.

