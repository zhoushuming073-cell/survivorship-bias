# R1. Sharp multiple-tie minimax constant (independent lead calculation)

Fixed N≥3, K=2,r=1, Σ=I. Write m=T−L=o(T), 1≤q≤m. Set C=choose(N,2), a=1/C, B=choose(N−2,2). Claim
$$
\lim\sqrt{Tm}\inf_{\rm unbiased}\sup_\mu {\rm MSE}
= {2\over 2\pi\sqrt{2}}[(1-a)^2+B a^2].
$$
This is attained by two widely separated flat groups with sizes 2 and N−2. A *single* exposed tie gives too small a constant for N≥4. Unknown covariance, unbiased on the entire positive definite cone, evaluated at I, has the same limit. Extension to a spectral band with variable Σ is **not claimed**. Need only unknown construction at T≥4.

Let S be the sample mean, b²=1/q−1/T, c²=1/L−1/T. Use A=S+bZ, U=S−cX with standard normal vectors independent of S and Cov(Z,X)=ρI, ρ=1/(Tbc)≤1. Then A and U are independent. For pair e=ij write D_e(s)=s_i−s_j, d=2. Let P_e(s,y) be the probability that e is the top pair of A given S=s and D_e(X)=√d y. For a.e. s, integration by parts in U gives the known covariance UMVU estimator
$$
H(s)=E[\sum_e(1_{\rm top(A)=e}-a)|D_e(U)|/2\mid S=s]
-\sum_e {\sqrt d\over Lc}\phi(y_e)(P_e(s,y_e)-a),\quad y_e=D_e(s)/(c\sqrt d).
$$
Indeed for U spread variance d/L the half-absolute-value bias is d/L times its density at zero. Conditioning replaces this density by the conditional density at zero times the conditional selection probability. This is a pointwise version of a Gaussian disintegration, valid also at ρ=1 by conditioning on the spread before integrating S (ties between e members do not affect inclusion of both). S is complete sufficient.

The first term has variance O(1/T) uniformly. Replacing U by s costs O(c) in sup norm after integration by the triangle inequality. For f_e(s)=|D_e(s)|/2, F(s)=E f_top(s+bZ)(s) has uniformly bounded weak gradient: differentiating the score distribution yields an expectation of Z/b times a difference f_top(s+bZ)(s)−f_top(s)(s) bounded by 2b||Z||∞ via sorted-coordinate stability. Derivatives of each f_e are bounded. Lipschitz and independent copy variance give the claim. The correction has mean O(T^{-1/2}) and pairwise cross-products O(1/T), by bounded one- and two-spread densities on the √T scale (distinct contrast vectors are linearly independent). Thus its diagonal second moments alone survive the scaling, by Cauchy–Schwarz.

Along any sequence pass to a subsequence on which ρ and every √T and b^{-1} scaled mean difference has an extended limit. Call e close if α_e=lim √T D_e(μ)/√d is finite. Close pairs form cliques. Since b√T→∞, their b-scale means coincide. In the e diagonal change variables to y_e=y. The scaled second moment is
$$
{d Tm\over L^2 c}\int\phi(y)^2\phi(c\sqrt{T} y-\sqrt T D_e(\mu)/\sqrt d)\,
 E[(P_e(S,y)-a)^2\mid y_e=y]\,dy .
$$
Here Tm/(L²c) in this display must be read with care: the direct prefactor is
**√(Tm) √T/(L² c) = (T/L)^{3/2}**, not Tm/(L²c). Retain this correction log.
Terms outside close cliques vanish by domination. For close e, conditionally on fixed y, (S−μ)/b→0 in probability. Hence P tends to p_e(y) for a contest of b-scale means plus standard noise, with e's standardized noise contrast conditioned via ρ on y. Infinite gaps are interpreted in order. Comparisons involving an outsider have continuous differences even at |ρ|=1. Consequently the limit divided by d/(2π√2) is
$$
\sum_{e\ {\rm close}} e^{-\alpha_e^2/2} E[(p_e(Y)-a)^2],\quad Y\sim N(0,1/2).
$$

For every close pair let u_e be the chance its average outer score exceeds all outsiders, under ordinary outer Gaussian noise. For that pair the average and outsiders are independent of its difference, so p_e(y)≤u_e. Replacing Y by a standard normal restores the ordinary contest. Hence ∑ E p_e(Y)≤√2 by the normal density ratio and disjoint winning events.

If all u_e≤1/2, the last sum of squares is bounded by a+√2(1/2−2a)_+ < (1−a)^2 (check N=3 separately, for N≥4 subtract and use a≤1/6). Otherwise pick u=u_e>1/2. No outsider can have limiting mean at least that of e, since it would beat its average with probability ≥1/2. Thus at most B further close pairs exist, all disjoint from e. Every such pair f satisfies u_f≤1−u, since its average beating both members of e excludes the event for u. Moreover ∑_{f≠e, close} E p_f(Y)≤√2(1−u) as their ordinary wins also exclude that event. With v=1−u∈[0,1/2), the sum of squares is bounded by
$$
(1+B)a^2 + u(u-2a) + \sqrt2\,v(v-2a)_+ .
$$
For N=3 the u(u−2a) term must have a positive part if u<2a; directly there is only e, and (p−a)^2≤(1−a)^2. For N≥4 this convex expression is maximized at v=0 or v=1/2. The second endpoint is smaller since 1−2a≥2/3>(1+√2)/4. This proves the bound. Taking μ=(h,h,0,...,0), h/b→∞ attains it. A near-supremum subsequence proves interchange with sup.

Unknown covariance: use independent residual triples per block to supply X,D and independent E with Z=ρX+√(1−ρ²)E. Rotate X,D as in V6 while leaving E fixed. The root identity follows by conditioning on E and the same box-kernel limit, D supplying the independent squared spread. Its conditional mean given S is H. The raw leading term differs from the deterministic screened payoff on S by O_{L²}(b+c), by sorted stability; correction O_{L²}(1/(Lc)), by radial domination. Averaging floor((T−1)/3) independent conditional blocks thus costs O(1/T) in excess uniformly for q,m≥1. The known UMVU lower bound applies to every simultaneous unbiased procedure. To implement b without Σ requires only q,T. The limiting risk statement is at Σ=I.

