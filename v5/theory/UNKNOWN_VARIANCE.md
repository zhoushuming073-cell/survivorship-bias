# Supplement | Unknown marginal variances without extra data

This is a separate extension to [Theorem 2](RESULTS.md). Keep its independent Gaussian location model, sum screen, two holdings in the pool and one position, and $\lambda$ the ratio of added to original score variance. Allow unknown, positive, unequal $\sigma_i$. In this supplement $T\ge3$ and $1\le L<T$.

**Corollary U.** The necessary and sufficient condition $\lambda\ge L/(T-L)$ still holds for integrable unbiased estimation over the full unknown-variance family. There is no claim here for unknown variances at $T=2$. Necessity follows by restriction to any known-variance subfamily. Sufficiency is constructive below. It is specific to iid Gaussian paths; it is not a prescription to plug estimated variances into the confidence set.

## Orthogonal contrasts

Let $C_i=(X_{i1}-X_{i2})/\sqrt2$, $D_i=(X_{i1}+X_{i2}-2X_{i3})/\sqrt6$ (only in this supplement these letters denote residuals). These two vectors are independent $N(0,\Sigma)$ and independent of $S$ by orthogonality and joint normality. Set $b=\sqrt{\lambda/T}$, $c=1/\sqrt{T\lambda}$, $A=S+bC$, $U=S-cC$. The selection law is exactly the law of the randomized score in the theorem; $A$ and $U$ are independent, with covariances $(1+\lambda)\Sigma/T$ and $\Sigma/n$, $n=T\lambda/(1+\lambda)$. The noise is not independent of *every raw observation*; independence from $S$ is what produces the correct marginal selection experiment. We estimate its unconditional fresh target, not the particular returns of a realized pool.

If $n>L$, put $e=\sqrt{1/L-1/n}$, $V=U+eD$, $W=U-D/(ne)$. Then $V,W,A$ are mutually independent by Gaussianity and the covariance cancellation $1/n-e/(ne)=0$. Since $V$ has covariance $\Sigma/L$ and $EW=\mu$, an unbiased statistic is

$$
\sum_{j=(i,k)}w_j(A)(\mathbf1\{V_i>V_k\}-1/2)(W_i-W_k).
$$

It uses no unknown parameter. The exploding coefficient as $n\downarrow L$ is why this argument alone does not settle equality.

## Equality via an angular integral

At $n=L$ let $R_i=\sqrt{C_i^2+D_i^2}$. For each orientation $(i,k)$ of pair $j$ put $z_i=C_k+(S_i-S_k)/c$ and let $A^{(i)}$ replace only $A_i$ by $S_i+bz_i$. Define

$$
F_{i|k}=w_j(A^{(i)})\frac{\sqrt{(R_i^2-z_i^2)_+}}{\pi c L}.
$$

Here $x_+=\max(x,0)$. Define $F_{k|i}$ with $z_k=C_i+(S_k-S_i)/c$ and indices interchanged. The estimator is

$$
\sum_{j=(i,k)}\left[w_j(A)\frac{|U_i-U_k|}{2}-F_{i|k}-F_{k|i}\right].
$$

Every term has finite second moment and uses only the observed panel.

*Verification.* For $K_\epsilon(x)=\mathbf1\{|x|<\epsilon\}/(2\epsilon)$ consider
$E[D_i^2 w_j(A)K_\epsilon(U_i-U_k)/L]$.
By independence of $D_i,A,U$ it converges to
$(\sigma_i^2/L)(p_j^\lambda-1/\binom N2)f_{U_i-U_k}(0)$.
Instead condition on $(S,C_{-i},R_i)$, **not** on $D_i$. The conditional density of $C_i=u$ is $1/(\pi\sqrt{R_i^2-u^2})$ inside the radius by angular uniformity; multiplying by $D_i^2=R_i^2-u^2$ removes the singularity. Because $U_i-U_k=c(z_i-u)$, the conditional integral converges to $F_{i|k}$. The integrand after integration is bounded by $R_i/(\pi c L)$, and a score crossing an outsider exactly at $z_i$ has probability zero by independence and continuity. Dominated convergence proves the asserted expectation for $F_{i|k}$. Adding both orientations produces the correction $r_j^2(p_j^\lambda-1/\binom N2)f_{U_i-U_k}(0)$ in Theorem 2. The absolute-value term has expectation $(p_j^\lambda-1/\binom N2) E|U_i-U_k|/2$ by independence, completing the proof.

## Independent numerical check

[check_boundary.py](check_boundary.py) tests this identity and the known-variance construction at the exact endpoint. Its simulations use the exact joint law of $S,C,D$ (the unused orthogonal components are irrelevant), not bootstrap resampling. For the known-variance check the absolute-value term uses one random draw and the density term integrates out the two candidates' common residual while retaining simulated outsiders; averaging all residuals conditional on $S$ recovers precisely the estimator in §3.2. The reported variances therefore need **not** equal those of the fully integrated estimator. The independent oracle conditions on which candidate is the smaller of the selected two and integrates its score against the other candidate's survival probability and all outsiders' CDFs. No endpoint estimator uses those probabilities.

Run from the repository root: `python v5/theory/check_boundary.py`. The test is exploratory, not part of the frozen design. The design, seeds and number of draws are fixed in that script. No fitted parameters or raw datasets are required; see [boundary_check.csv](boundary_check.csv). Numerical agreement is a diagnostic, not a proof of absence of bias.

