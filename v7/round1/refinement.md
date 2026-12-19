# Uniform refinement for shrinking heterogeneity

Use the definitions and proofs in minimax.md. Fix \(0<a<b<\infty\) and work throughout the band \(aI\preceq\Sigma\preceq bI\). Put
\[
 Q=\mathbf1\mathbf1'/N,\quad P=I-Q,\quad
 c=\operatorname{tr}(P\Sigma P)/(N-1),\qquad
 \eta=\|P\Sigma P-cP\|_F.
\]
The symbol \(\eta\) here measures covariance heterogeneity and can be renamed to avoid V6's outer perturbation notation. Since double-centering the matrix of spread variances gives \(-2P\Sigma P\), \(\eta\) is equivalent up to dimensional constants to \(\max_{i<j}d_{ij}-\min_{i<j}d_{ij}\) by finite-dimensional norm equivalence on centered trace-free matrices.

For each **known** matrix in the band, with uniform constants,
\[
 R\asymp \frac{1+\eta^2 q/L}{T},\qquad
 U\asymp \frac{1+\eta^2 q/L}{T}+
 \frac1{\sqrt{T(T-q)}}+\frac1{\sqrt{T(T-L)}}\quad(q+L\le T).
\]
For an **unknown** covariance ranging over the part of the band with \(\eta\le h\), replace \(\eta\) by \(\min(h,1)\) and add \(1/(qT)\) in both rates. Constants can depend on \(a,b,N,K,r\) alone. These claims allow all allocations, matrices and thresholds to vary together.

## Upper bounds

For inner ranking, replacing \(\Sigma\) by \(P\Sigma P+aQ\) preserves every ordering probability. Replace this last matrix by \(\Sigma_0=cP+aQ\). Both lie in the band and their difference has Frobenius norm \(\eta\). The inner covariance derivative bound in minimax.md gives \(|g_V^{\Sigma}(x)-g_V^{\Sigma_0}(x)|\le C\eta/\sqrt L\) uniformly. At an outer cutoff mean tie the two pools have equal payoff under \(\Sigma_0\). The swap bound therefore holds with \(\eta\) replacing \(J\), and each subsequent variance term \(Jq/L\) becomes \(\eta^2 q/L\). The covariance projection for unknown matrices is onto a closed convex set since the bound on \(\eta\) is a norm constraint on a linear image. All other upper-bound proofs are unchanged.

## A uniform finite family of witnesses

Write \(H=(P\Sigma P-cP)/\eta\) if \(\eta>0\). Embed these parameters in the compact set of triples \((c,H,u)\) with \(a\le c\le b\), \(H=H'=PHP\), \(\operatorname{tr}H=0\), \(\|H\|_F=1\), \(0\le u\le 2b\sqrt N\), and \(M_u=cP+aQ+uH\) in the band. With inner precision one set
\[
 G_V(x;c,H,u)=\int_0^1 \partial_H g_V^{M_{tu}}(x)\,dt.
\]
Here \(\partial_H\) denotes a covariance directional derivative. This is the normalized difference \((g_V^{M_u}-g_V^{M_0})/u\) for positive \(u\), continuously extended to zero. It is uniformly bounded by the covariance score bound. Its mean gradient is uniformly bounded on each compact set of means, by differentiating the Gaussian integral on a slightly larger spectral band. It is real analytic in the means, including at \(u=0\), since convolution against the Gaussian density or its covariance derivative admits complex shifts dominated on compact sets by integrable polynomial times Gaussian tails.

For every triple there are distinct indices \(a_0,i,j\) for which
\[
 (e_{a_0}-e_i)'H(e_{a_0}-e_i)\ne
 (e_{a_0}-e_j)'H(e_{a_0}-e_j).
\]
Otherwise all contrast quadratic forms agree by connectedness of incident edges, forcing \(H\) to be a scalar multiple of \(P\), contrary to its trace and norm. Take a common set \(D\) of size \(K-1\) containing \(a_0\) and excluding \(i,j\), and set \(x_i=x_j=0\). The normalized jump
\[
 J_D(x)=G_{D+i}(x)-G_{D+j}(x)
\]
cannot vanish throughout the strictly positive orthant of common means. Indeed analytic continuation followed by the separated-means experiment in minimax.md would then force to zero, for \(u>0\),
\[
 \frac{f(2c+u h_i)-f(2c+u h_j)}{ru},
 \quad f(d)=\Phi(1/\sqrt d),\qquad h_k=(e_{a_0}-e_k)'H(e_{a_0}-e_k),
\]
or \(f'(2c)(h_i-h_j)/r\) at zero. Both are nonzero since \(f'<0\). For the derivative limit at zero the wrongly ordered events have exponentially small probability in the squared separation. Their payoff error grows at most linearly with separation and the covariance score has uniformly bounded second moment, so the same limit follows by Cauchy–Schwarz.

Complete such a witness with strictly negative outside means. By continuity each witness persists on a neighborhood of its triple, with absolute jump bounded below by half its witnessed value. A finite subcover yields a *fixed finite* family of witnesses, a uniform positive lower bound on the absolute jump at a suitable member, and a uniform positive separation of all other means from the cutoff.

## Uniform testing lower bound

Let \(s=\sqrt{q/L}\), \(y=x+t e_i/s\), \(\mu=y/\sqrt L\), and \(0\le t\le c_1\) for a small fixed constant. In units of \(\sqrt L\), split the target as the sum of the contribution with inner functions \(g^{M_0}\) and \(\eta\) times the contribution with inner functions \(G\), using the true outer covariance for both. The derivative of the first contribution with respect to \(t\) is \(O(1/s)\) uniformly. This follows from the homogeneous inner swap bound and the outer score argument in minimax.md, which require homogeneity only of the *inner* covariance. Equivalently, at mean \(y\) the normalized outer precision is \(s^2\) and the variance of its selected homogeneous payoff is \(O(1/s^2)\), while the outer location score for \(t\) has bounded second moment.

For \(s\ge1\) the derivative of the normalized \(G\) contribution is
\[
 J_D(x)\phi(t/\sqrt{d_{ij}})/\sqrt{d_{ij}}+O(1/s).
\]
The error bound is uniform. Differentiating the payoffs uses only their bounded gradients on the finite family of compact paths, and replacing their values by those at \(x\) costs \(O(1/s)\) times a bounded score moment. The difference between the actual outer event and the two-way comparison has exponentially small probability in \(s^2\) for large \(s\), uniformly by the finite family and spectral band. Its derivative is controlled by the location score and Cauchy–Schwarz. Thus the total derivative has constant sign and magnitude at least \(c_2\eta\) whenever \(\eta s\) exceeds a fixed sufficiently large constant. Taking endpoints \(0,c_1\sqrt{q/T}\) proves the lower bound \(c_3\eta^2 q/(LT)\) by the same two-point test. For bounded \(\eta s\), the uniform base lower bound suffices. All isolated-pair lower bounds in minimax.md are uniform on the spectral band since the contrast variances are in \([2a,2b]\) and the slopes are bounded there.

Finally the unknown class contains the full scalar segment used in the scale lower bound. It also contains matrices \((a+b)I/2+uH\) for any fixed centered trace-free symmetric unit-Frobenius \(H\) and \(u=\min(h,(b-a)/2)\), giving the required heterogeneity term by the known-matrix lower bound. The comparison between this \(u\) and \(\min(h,1)\) costs constants depending only on the fixed band.
