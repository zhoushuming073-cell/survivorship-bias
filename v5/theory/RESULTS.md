# V5 mathematical appendix | Selection at the margin, and the price of unbiased evaluation

**Scope.** These are derivations for a subproblem of the [V4 manuscript, §4](../../paper-v4/manuscript-v4.md). They do not assume V4's calibration is valid outside its experiment. The proofs below are self-contained apart from elementary Gaussian facts, asymptotic probability and explicitly identified classical inequalities. For related results and what is *not* claimed to be new, see [PRIOR_ART.md](PRIOR_ART.md).

## 1. Two experiments, not two estimators of the same thing

Let $N\ge3$, $T>L\ge1$, $X_{it}=\mu_i+\sigma_i\epsilon_{it}$ with independent standard normal innovations across assets and dates, positive known $\sigma_i$, unrestricted fixed means. The observations are arithmetic statistical returns, not a positive wealth model. Let $S_i=T^{-1}\sum_t X_{it}$ and $\Sigma=\mathrm{diag}(\sigma_i^2)$. Select the two largest scores; ties have probability zero. Write $I_j(S)$ for the indicator that pair $j=(i,k)$ wins, $C=\binom N2$, $w_j=I_j-1/C$, $s_j^2=\sigma_i^2+\sigma_k^2$, $\Delta_j=\mu_i-\mu_k$, $Y_{jt}=X_{it}-X_{kt}$, $x_j=S_i-S_k$. Take V4's costless long-only momentum with one holding and pairwise equal-weight benchmark:

$$
G_j=\frac1{T-L}\sum_{t=L+1}^T
\left(\mathbf1\left\{\sum_{r=1}^L Y_{j,t-r}>0\right\}-\frac12\right)Y_{jt},
\qquad D_T=\sum_j w_j(S)G_j.
$$

Subtraction of the uniform same-size control is **exact**: the control is the arithmetic mean of all pair payoffs on this panel. It is neither a market index nor a separately simulated sample. With $\phi,\Phi$ the standard normal density and CDF, put

$$
g_j(x)=x[\Phi(\sqrt L\,x/s_j)-1/2],\quad p_j=P_\mu(I_j(S)=1).
$$

Independence of the current and lagged differences gives $E_\mu G_j=g_j(\Delta_j)$. The following are distinct.

* $\theta_T=E_\mu D_T$ is the finite-window **same-history** contrast. The raw statistic is unbiased by definition.
* $\theta_{\rm new}=\sum_j(p_j-1/C)g_j(\Delta_j)$ uses the old screen but evaluates **all** pair payoffs on a fresh independent panel. It averages over old screens as well. The realized selected-pair value $\sum_j w_j(S)g_j(\Delta_j)$ is random, not this deterministic parameter.
* $R_T=\theta_T-\theta_{\rm new}=\sum_j\mathrm{Cov}_\mu(I_j,G_j)$ measures reuse of performance data. Neither $R_T$ nor $\theta_T$ is a delisting effect. There is no assumed sign.

All finite-sample results in §§2–4 require this Gaussian model. The local limit in §§5–6 is for three assets. There is no extrapolation to 49-asset empirical coverage.

## 2. A conditional identity and a one-dimensional truth oracle

For any real $n>L$ define $r_j=s_j/\sqrt L$, $b_{n,j}^2=r_j^2-s_j^2/n$, and

$$
H_{n,j}(x)=x[\Phi(x/b_{n,j})-1/2]
-\frac{s_j^2}{n b_{n,j}}\phi(x/b_{n,j}).
$$

**Proposition 1.** $E[G_j\mid S]=H_{T,j}(x_j)$ and
$D_{\rm RB}=\sum_j w_j(S)H_{T,j}(x_j)$ is unbiased for $\theta_T$ with variance no greater than that of $D_T$. More generally, if $V\sim N(\Delta_j,s_j^2/n)$ then $E H_{n,j}(V)=g_j(\Delta_j)$.

*Proof.* Given the full vector $S$, the conditional means of each pair's difference path are $x_j$, the residual covariance matrix is $s_j^2(I-\mathbf1\mathbf1^\top/T)$. The past $L$-period average has variance $b_{T,j}^2$ and covariance $-s_j^2/T$ with the current difference. Gaussian regression and $E[Z\mathbf1\{Z>-u\}]=\phi(u)$ give the first identity, with **no factor of one half on the density term**. The law of total variance gives the variance comparison. For the last identity put $v=s_j^2/n$, $b=b_{n,j}$. Independent Gaussian convolution yields $E\Phi(V/b)=\Phi(\Delta_j/r_j)$; integration by parts gives $E[(V-\Delta_j)\Phi(V/b)]=(v/b)E\phi(V/b)$. The subtracted term cancels this covariance exactly. This proof does not need integer $n$. $\square$

**Attribution.** For equal variances and integer $n$, this kernel is exactly [Shah & Li, Theorem 4, equation (3)](https://arxiv.org/pdf/2610.08719) with the common level subtracted. It is not claimed as a new kernel.

For $N=3$ let $l$ denote the remaining asset. Given $x_j=x$, the conditional scores of $i,k$ equal $c_i=\mu_i+\sigma_i^2(x-\Delta_j)/s_j^2$ and $c_k=\mu_k-\sigma_k^2(x-\Delta_j)/s_j^2$ plus the **same** centered Gaussian with variance $\sigma_i^2\sigma_k^2/(Ts_j^2)$. Thus

$$
P(I_j=1\mid x_j=x)
=\Phi\left(\frac{\sqrt T(\min(c_i,c_k)-\mu_l)}
{\sqrt{\sigma_i^2\sigma_k^2/s_j^2+\sigma_l^2}}\right)=Q_j(x).
$$

Integrate $[Q_j(x)-1/3]H_{T,j}(x)$ over $N(\Delta_j,s_j^2/T)$ and sum over pairs to obtain $\theta_T$; replace $H$ by $g_j(\Delta_j)$ to obtain $\theta_{\rm new}$. Split at $x=0$ to handle the cusp. This is an identity, not a prescription that approximate quadrature is error-free.

## 3. When can screen reuse be removed without bias?

Introduce a **different** screen $A=S+\eta$, where $\eta\sim N(0,\lambda\Sigma/T)$ is independent, $\lambda\ge0$. Its score variances grow by the factor $1+\lambda$. Let $p_j^\lambda=P(I_j(A)=1)$ and

$$
\psi_\lambda(\mu)=\sum_j(p_j^\lambda-1/C)g_j(\Delta_j).
$$

The unrandomized fresh target is $\psi_0=\theta_{\rm new}$. Randomization changes the parameter; it is not a costless device to estimate $\psi_0$.

**Theorem 2 (finite-sample unbiased estimability boundary).** For every $N\ge3$, $K=2$, $1\le L<T$, there is a statistic of the original $T$ dates, optionally using independent random numbers, integrable and unbiased for $\psi_\lambda$ at **every** $\mu\in\mathbb R^N$ if and only if

$$
\boxed{\lambda\ge L/(T-L).}
$$

In particular, there is no such estimator of $\theta_{\rm new}$ or $R_T$ under hard screening. This does not ban pointwise asymptotic approximations, confidence sets, estimators biased at some parameters, or estimation with extra independent observations. It concerns an **unconditional** target even though it is related to post-selection inference.

**Relationship to prior results.** The complex-likelihood and Fourier-decay method for Gaussian unbiasedness has close predecessors in [Chen et al., Appendix B.1](https://arxiv.org/pdf/2511.11862) and [Shah & Li, Appendix A](https://arxiv.org/pdf/2610.08719). The latter's two-candidate standalone problem **excludes** equality. Here a second, outer pair-ranking event changes the transform's boundary behavior; an inner-problem impossibility cannot simply be multiplied by a selection probability. The construction at equality matters. See [the formula-level comparison](PRIOR_ART.md) and [the separate unknown-variance extension for $T\ge3$](UNKNOWN_VARIANCE.md).

### 3.1 Sufficiency above the boundary

For $\lambda>0$ define $U=S-\eta/\lambda$. Then $U\perp A$ by joint Gaussianity and zero cross-covariance. The mean of $U$ is $\mu$ and its covariance is $\Sigma/n$ with $n=T\lambda/(1+\lambda)$. For $\lambda>L/(T-L)$ equivalently $n>L$, an unbiased estimator is

$$
B_\lambda=\sum_{j=(i,k)}w_j(A)H_{n,j}(U_i-U_k).
$$

Independence and Proposition 1 prove the assertion. Conditioning again on $S$ cannot increase variance. The Gaussian split is established prior art, not our discovery. In information units, the screen uses $T/(1+\lambda)$ and the independent evaluation uses $n$, summing to $T$.

### 3.2 Attainment at the boundary without a distribution-valued estimator

At equality $n=L$, put $V_j=U_i-U_k$. Its unconditional law is $N(\Delta_j,r_j^2)$. Given $S$, the conditional density $f_{V_j|S}(0)$ is the normal density at zero with mean $x_j$ and variance $s_j^2/(T\lambda)>0$. Define

$$
B_{\rm bd}(S)=\sum_j\left\{
E_\eta[w_j(A)|V_j|/2\mid S]
-r_j^2 f_{V_j|S}(0)\, E_\eta[w_j(A)\mid S,V_j=0]\right\}.
$$

Here the first term is the expectation of the **product** $w_j(A)\cdot |V_j|/2$. The second conditional expectation means Gaussian regression of the noise onto $\eta_i-\eta_k=\lambda x_j$, leaving a Gaussian common shift for assets $i,k$ and independent continuous noise for all other scores. It is an ordinary bounded function. Ties between a selected candidate and an outsider have probability zero under this conditional law. The displayed estimator has finite second moment; it never evaluates a point mass or divides by a vanishing bandwidth.

Indeed, $E|V_j|/2=g_j(\Delta_j)+r_j\phi(\Delta_j/r_j)$ and $r_j^2 f_{V_j}(0)=r_j\phi(\Delta_j/r_j)$. By independence of $A,U$, the first term averages to $(p_j^\lambda-1/C)E|V_j|/2$. For the second term the identity

$$
E_S[f_{V_j|S}(0)E_\eta(w_j(A)\mid S,V_j=0)]
=f_{V_j}(0)(p_j^\lambda-1/C)
$$

follows by disintegrating the joint Gaussian at $V_j=0$. More explicitly, the identity holds almost everywhere in the conditioning value by Fubini, and extends to zero by continuity: conditional Gaussian density is bounded and continuous, and the selected-pair indicator changes only where a score crosses an outsider, a null event affording dominated convergence. Therefore the extra terms cancel. This endpoint construction is a proof of existence, distinct from the interior simulation estimators.

### 3.3 Necessity: a complex-ray test and the non-cancelling pair

Suppose $W$ is any candidate estimator, integrable under every real mean, including its auxiliary randomization. Let $v=(\sigma_1^2,-\sigma_2^2,0,\ldots,0)$, $d=s_{12}^2=v^\top\Sigma^{-1}v$, and put $\mu=zv$. The Gaussian likelihood ratio makes the entire extension of its expectation

$$
F(z)=E_0[W\exp\{Tz(S_1-S_2)-Tdz^2/2\}],\qquad
|F(it)|\le E_0|W|\,\exp(Tdt^2/2).
$$

Holomorphy follows by compact domination using integrability at two enclosing real shifts (and slightly larger shifts to dominate derivatives). The probabilities $p_j^\lambda(zv)$ likewise extend by the likelihood ratio of $A$, with $m=T/(1+\lambda)$ replacing $T$, so their modulus at $it$ is bounded by $\exp(mdt^2/2)$. The $g_j$ are entire by the integral definition of the normal CDF. Equality on the real line would force $F(z)=\psi_\lambda(zv)$ everywhere by the identity theorem.

An upper bound alone is insufficient. We need a matching exponential rate for **one** pair and must exclude cancellation. Under zero means let $M=\max_{l\ge3}A_l$ and let $f$ be the density of $(A_1-M,A_2-M)$. Conditional on $M$, it is a product of two shifted Gaussian densities. Thus $f(0,0)>0$, and $f$ and its first and mixed derivatives are integrable on the quadrant with integrable boundary traces, by integrating shifted Gaussian absolute derivatives. At $z=it$,

$$
p_{12}^\lambda(itv)=e^{mdt^2/2}
\int_0^\infty\int_0^\infty e^{imt(x-y)} f(x,y)\,dx\,dy
=e^{mdt^2/2}\frac{f(0,0)+o(1)}{(mt)^2}.
$$

For the last equality integrate once by parts in each coordinate: multiplying the integral by $(mt)^2$ leaves the corner value, two oscillatory boundary derivative integrals and one oscillatory mixed derivative integral. All three integrals vanish by Riemann–Lebesgue. Gaussian domination or integrable derivative traces justify the boundary limits.

Since $\int_0^b \exp(u^2/2)\,du\sim\exp(b^2/2)/b$ as $b\to\infty$, for any nonzero $c=v_i-v_k$,

$$
g_j(itc)\sim-\frac{s_j}{\sqrt{2\pi L}}\exp\{Lc^2 t^2/(2s_j^2)\}.
$$

For pair 12, $c^2/s_{12}^2=d$. Every other pair has strictly smaller ratio: for a pair touching only 1 it is $\sigma_1^4/(\sigma_1^2+\sigma_k^2)<d$, similarly for 2, and otherwise $g_j(0)=0$. The subtracted control coefficient $1/C$ contributes no $m$ exponent. Thus
$|\psi_\lambda(itv)|\sim c_0 t^{-2}\exp((m+L)dt^2/2)$ for a strictly positive constant $c_0$. If $m+L>T$ this violates the universal expectation bound, precisely when $\lambda<L/(T-L)$. Subtracting any purported unbiased estimator of $R_T$ from $D_T$ would estimate $\psi_0$, also impossible. $\square$

**Interpretation.** The proof needs an unrestricted location family, not merely a one-parameter simulation grid. For $N=2$ the uniform-control contrast is identically zero, so excluding it is essential. Reversing the pair momentum rule negates the identities. The known-variance impossibility also rules out universal unbiasedness over families containing this submodel. For upper results one must separately consider other loss functions, other $K$, unknown covariance, compound screening, or serial dependence.

## 4. A finite confidence set without a bootstrap claim

Work with $N=3$. Let $z=\Phi^{-1}(1-\alpha/6)$; use the simultaneous intervals $S_i\pm z\sigma_i/\sqrt T$ for $\mu_i$. For each difference take the implied lower and upper endpoints $d^-_{ik},d^+_{ik}$. Bound $g_j$ by its values at the minimum and maximum absolute differences in the interval: $g_j$ is even and nondecreasing in $|x|$. Denote these bounds by $g_j^-,g_j^+$. With $l$ the outsider use

$$
q_{il}^\pm=\Phi(\sqrt T\,d^\pm_{il}/s_{il}),\quad
p_j^-=\max(0,q_{il}^-+q_{kl}^- -1),\quad
p_j^+=\min(q_{il}^+,q_{kl}^+).
$$

These Fréchet bounds follow by intersecting the two score comparisons. Let $\mathcal P$ be the resulting probability box intersected with $\sum p_j=1$. For each vertex evaluate $\sum_j(p_j-1/3)g_j$ over the endpoints of the payoff box (or minimize/maximize each summand separately at that vertex). Call the overall extrema $a_-,a_+$. Linear optimization over each of the two polytopes in turn ensures vertices suffice. Ignoring the simplex and taking the four corner products per pair is valid but looser.

**Proposition 3.** An unconditional finite-sample confidence interval of coverage at least $1-\alpha$ for $\theta_T$ is $[a_- - b,a_+ + b]$, where

$$
b=\sum_j \left[\frac12+\frac{T}{T-L}\phi(1)\right]\frac{s_j}{\sqrt T}
\sqrt{p_j^\circ(1-p_j^\circ)},\qquad
p_j^\circ=\mathrm{clip}(1/2,p_j^-,p_j^+).
$$

*Proof.* On the simultaneous box event, which has probability at least $1-\alpha$ by Bonferroni, $\theta_{\rm new}\in[a_-,a_+]$. Also $H'_{T,j}(x)=\Phi(u)-1/2+[T/(T-L)]u\phi(u)$, $u=x/b_{T,j}$. Its absolute value is at most the bracket in $b$. For a Lipschitz function with constant $c$, $\mathrm{Var}(H(X))\le c^2\mathrm{Var}(X)$ by differencing independent copies. Condition on $S$ in $R_T$ and apply Cauchy–Schwarz to $I_j,H_{T,j}$. Since $p(1-p)$ is maximal at the clipped midpoint, $|R_T|\le b$ on the same event. $\square$

This is a conservative projection argument. The endpoints need not both be attainable. Estimated variances, time-series dependence, and the historical panel do not inherit the coverage assertion.

## 5. Hard selection: an explicit local failure and a partial repair

Set $N=3$, $a>0$, fixed $L,\sigma_i$, and consider

$$
\mu_T=(a,h s_{23}/(2\sqrt T),-h s_{23}/(2\sqrt T)),\qquad
\widehat h=\sqrt T(S_2-S_3)/s_{23}=h+Z,\quad Z\sim N(0,1).
$$

Write $d_j=g_j(\Delta_j^0)-\frac13\sum_l g_l(\Delta_l^0)$ at $\mu^0=(a,0,0)$, $J=d_{12}-d_{13}=g_{12}(a)-g_{13}(a)$. If $\sigma_2\ne\sigma_3$, $J\ne0$: the expected momentum payoff is smaller for a noisier spread at fixed positive mean gap. This is a **jump** in pool-specific payoff, not a continuous maximum with a kink.

**Proposition 4.** Uniformly for $h$ in compact sets,

$$
D_T=d_{13}+J\mathbf1\{\widehat h>0\}+O_{L^2}(T^{-1/2}),\qquad
\theta_T,\theta_{\rm new}\longrightarrow d_{13}+J\Phi(h)
$$

(where the limit statement means vanishing difference from the displayed function). Moreover

$$
R_T=-\frac{A(a)\phi(h)}{\sqrt T}+O(T^{-1}),\quad
A(a)=\frac{\sigma_2^2g'_{12}(a)+\sigma_3^2g'_{13}(a)}{s_{23}}>0.
$$

*Proof.* Asset 1 fails to lead with exponentially small probability by the Gaussian tail bound. Fourth moments are bounded, so ignoring that event contributes an exponentially small error even in $L^2$. For any fixed pair, summands are $L$-dependent with bounded second moment, yielding variance $O(1/T)$. Its mean differs from $g_j(\Delta_j^0)$ by $O(1/\sqrt T)$. Finitely many pairs give the first assertion; fixed-pair expectations on a fresh panel give the second.

For the expansion write $Z_i=\sqrt T(S_i-\mu_i)$, independent $N(0,\sigma_i^2)$. In Proposition 1, $H_{T,j}(x)=g_j(x)+O(T^{-1})$ uniformly in $x$ for $T\ge2L$: the scale derivative is bounded by a constant times $u^2\phi(u)$ and the extra density term is bounded. The second derivative of $g_j$ is bounded, so in $L^1$,

$$
H_{T,1i}(x_{1i})-g_{1i}(\Delta_{1i})
=g'_{1i}(a)(Z_1-Z_i)/\sqrt T+O_{L^1}(T^{-1}),\quad i=2,3.
$$

The control has zero expected error. For $Z=(Z_2-Z_3)/s_{23}$ use $E[Z_2\mathbf1\{Z>-h\}]=\sigma_2^2\phi(h)/s_{23}$ and $E[Z_3\mathbf1\{Z\le-h\}]=\sigma_3^2\phi(h)/s_{23}$. Asset 1 contributes zero by independence. Substitution proves the formula. $\square$

**Two different scales.** The screen can induce $O(1)$ randomness even as reuse bias tends to zero. Conversely, equal $\sigma_2,\sigma_3$ removes the jump but not the leading reuse term. These results do not determine a root-$T$ bootstrap law in that equal-value case.

**Feasible first-order correction for the hard fresh target.** Put $\widehat a=S_1-(S_2+S_3)/2$ and $\widehat D_{\rm plug}=D_{\rm RB}+A(\widehat a)\phi(\widehat h)/\sqrt T$. Under the same model,

$$
E\widehat D_{\rm plug}-\theta_{\rm new}
=\frac{A(a)}{\sqrt T}
\left[\frac{\phi(h/\sqrt2)}{\sqrt2}-\phi(h)\right]+O(T^{-1}).
$$

Indeed $A$ is Lipschitz, $\widehat a-a=O_{L^1}(T^{-1/2})$ and convolution yields $E\phi(h+Z)=\phi(h/\sqrt2)/\sqrt2$. Thus the leading bias changes sign at $|h|=\sqrt{2\log 2}$ and its magnitude exceeds that of the uncorrected estimator when $|h|>\sqrt{6\log 2}$. This is not an RMSE guarantee. The screen margin is noisy even in the limit.

**Corollary 5 (two-point obstruction).** If $J\ne0$, no single estimator based on this panel is consistent for $\theta_T$ along *both* of any two distinct fixed local parameters $h_0,h_1$. The same holds for $\theta_{\rm new}$. Indeed the Gaussian experiment has total variation distance

$$
2\Phi\left(\frac{|h_1-h_0|s_{23}}4
\sqrt{\sigma_2^{-2}+\sigma_3^{-2}}\right)-1<1
$$

at every $T$: whiten the full data and project onto the difference in its two mean vectors, with likelihood cutoff at their midpoint. A consistent estimator would separate the two distinct limits by a midpoint test with both errors tending to zero, contradicting the lower bound $1-\mathrm{TV}$ on the sum of errors. This is compatible with unbiasedness of $D_T$: variance need not vanish. A common bootstrap-law estimate cannot consistently estimate the *unscaled* distribution on both alternatives either, as a bounded continuous test function separating the two atoms would consistently estimate their different mixture weights.

## 6. Bootstrap targets and the percentile paradox

Use the vectors consisting of date-$t$ returns and every realized pair payoff. Encode the first $L$ payoffs as zero and multiply the rest by $T/(T-L)$ so the vector mean is exactly $(S,G)$. Resample blocks of these **vectors**, not paths whose truncated history is then rebuilt. In the circular block bootstrap, a draw of length $n\le T$ consists of independent uniform block starts on the circularized vector array with length $\ell_n\to\infty$, $\ell_n/n\to0$, truncating the last block. Let $n\to\infty$. Reselecting uses $I_j(S^*)$; freezing uses $I_j(S)$. Superscript $*$ denotes resampling conditional on the original data. Quantiles and expectations below are ideal conditional ones, not finite-$B$ approximations.

**Lemma 6 (joint resampling here).** In the fixed-mean case or along the local sequence of §5, the centered vector mean has a joint Gaussian limit at rate $\sqrt T$, and its conditional centered resampled counterpart at rate $\sqrt n$ has the same limit in probability. The covariance is the sum of lag covariances over $-L,\dots,L$ at the limiting means.

*Proof details.* First extend the iid panel through the $L$ unobserved pre-sample dates for a stationary vector. Center at its expectation. Every scalar projection is $L$-dependent with uniformly bounded fourth moments; its length-$b$ sum has fourth moment $O(b^2)$ by expansion (any isolated index has expectation zero, leaving only two clusters or one cluster). Covariances converge by coupling the Gaussian innovations and applying dominated convergence away from null signal ties. Independent successive large blocks of length $\lfloor\sqrt T\rfloor$ separated by gaps $L$ prove the ordinary CLT by Lyapunov, since the omitted sum has variance $o(T)$ and total normalized fourth moments tend to zero. A zero limiting variance gives convergence to zero by Chebyshev.

For a circular length-$b$ block, the empirical second moment of its sum divided by $\sqrt b$ converges to the long-run variance for $b=\ell_n$: non-wrapping expectations converge by the finite lag formula; overlapping or dependent starts contribute $O((b+L)/T)$ to the variance of the average by the fourth-moment bound. The $b-1$ wrapping starts are negligible in mean by splitting at the seam. Recentring at the empirical instead of true mean changes normalized block sums by $O_p(\sqrt{b/T})$. The empirical fourth moment of normalized centered sums is $O_p(1)$ by the same fourth-moment bound. Conditional on the sample, the independent full blocks now satisfy Lyapunov with normalized fourth-moment sum $O_p(\ell_n/n)$, and the truncated last block has normalized variance $O_p(\ell_n/n)$. The initial zero padding and rescaling change the empirical mean by $O_p(T^{-1})$ and normalized block second moments negligibly: the empirical mean squared row perturbation is $O_p(T^{-1})$, so by Cauchy–Schwarz the empirical squared normalized block perturbation is $O_p(b/T)$. Conditional Chebyshev transfers the centered bootstrap law. Apply scalar projection to obtain the vector claim. $\square$

**Theorem 7.** With a fixed positive gap between the second and third population scores, both procedures consistently estimate the centered root-$T$ law of $D_T-\theta_T$ when $n=T$. With the local sequence in §5 and $J\ne0$, neither procedure consistently estimates even the **unscaled** law of $D_T$ when $n=T$. More precisely:

1. For any bounded Lipschitz test $f$, the reselected conditional expectation of $f(D_n^*)$ equals, up to $o_p(1)$,

$$
(1-p_n^*) f(d_{13})+p_n^* f(d_{12}),\qquad
p_n^*=\Phi(\sqrt{n/T}\,\widehat h).
$$

   Freezing replaces $p_n^*$ by $\mathbf1\{\widehat h>0\}$. These are random approximations, not ordinary fixed limiting distributions.
2. At $n=T$, $p_T^*\overset{d}{=}\Phi(h+Z)$, uniformly distributed on $(0,1)$ when $h=0$. At $n/T\to0$, the reselected law at **unit scale** is consistent at the tie $h=0$ but puts limiting probability $1/2$ on each atom regardless of fixed $h$. This fails for every nonzero fixed $h$; it is not a general remedy.
3. For fixed $h$ and ideal two-sided percentile intervals of nominal level $1-\alpha$, limiting coverage for $\theta_T$ is zero under freezing and, for reselecting with $n=T$,

$$
\Phi(z_{1-\alpha/2}-h)-\Phi(-z_{1-\alpha/2}-h).
$$

   In particular, nominal coverage at $h=0$ does **not** prove bootstrap consistency.
4. With $n=T$, $E^*D_T^*-D_T=J[\Phi(\widehat h)-\mathbf1\{\widehat h>0\}]+o_p(1)$ for reselecting. This is generally $O_p(1)$ and not $o_p(1)$, whereas $R_T=O(T^{-1/2})$. For either $\theta_T$ or $\theta_{\rm new}$, the usual $2D_T-E^*D_T^*$ has limiting **mean bias** $J[\Phi(h)-\Phi(h/\sqrt2)]$, and strictly higher limiting MSE than $D_T$.

*Proof.* At separation the wrong pool has exponentially small probability, hence the selected statistic and expectation differ from their deterministic-pool counterparts by $o_{L^1}(T^{-1/2})$. The bootstrap probability of changing that pool is $o_p(1)$ by Lemma 6, sufficient for weak convergence of the centered law. The deterministic-pool contrast is linear in the joint vector. Nondegenerate Gaussian variance additionally yields the usual ideal percentile coverage at separation.

Locally the chance that asset 1 drops out vanishes in both samples. The conditional CLT for $\sqrt n[(S_2^*-S_3^*)-(S_2-S_3)]/s_{23}$ has standard normal limit and therefore uniform CDF convergence in probability. This justifies inserting the random cutoff and ignoring bootstrap ties. Each bootstrap payoff converges to its fixed limiting pair value, even conditionally in mean square by the block variance calculation. This proves (1), also for the identity function. The random weights do not converge in probability to $\Phi(h)$ when $n=T$, proving (2); even centering at the observed statistic fails, as the centered resample has an atom at zero in its limiting mixture while the two target atoms centered at the expectation avoid zero.

For (3), the deterministic target lies strictly inside the two atoms for each fixed finite $h$. Freeze intervals collapse onto one atom; reselect intervals straddle the target exactly in the limit when $\alpha/2<\Phi(h+Z)<1-\alpha/2$ (the endpoints have zero probability). One may formalize this using two fixed neighborhoods separated from the target and the vanishing conditional probability outside them. The sign of $J$ does not matter. The finite experiment uses $B$ resamples and interpolated quantiles, so its exact rank probabilities need not equal this limit.

For (4) use (1), $E\Phi(h+Z)=\Phi(h/\sqrt2)$ and Proposition 4. Uniform integrability follows by bounded fourth moments of each pair average, and of resample averages by Jensen and uniform marginal block sampling. In the limiting mixture write $M=\mathbf1\{\widehat h>0\}$ and $q=\Phi(\widehat h)$. Since $0<q<1$, $2M-q$ lies strictly farther from $\Phi(h)\in(0,1)$ than $M$ for either value of $M$. Multiplying the squared error by $J^2$ and averaging proves the strict MSE comparison. $\square$

**Check at an exact tie.** In the same ideal experiment at $h=0$, $q$ is uniform on $(0,1)$ and $M=\mathbf1\{q>1/2\}$. The limiting MSEs of raw, replay mean and $2D_T-E^*D_T^*$ are respectively $J^2/4,J^2/12,7J^2/12$: integrate the three squared deviations from $1/2$ over $q$. Thus a better mean-square point estimate at a tie is possible even though the bootstrap law fails. These constants are not assertions about a fixed number of Monte Carlo replicates.

**Boundaries of interpretation.** The case $J=0$ is not evidence of validity or failure at root-$T$ scale. The results do not certify the original V4 resampling implementation, a fixed block length, a growing cross-section, a latent unconditional population of random drifts, or an AR process. The historical applications are sensitivity checks, not tests of these Gaussian assumptions.

