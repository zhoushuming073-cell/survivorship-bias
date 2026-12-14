# Rebuilt Mathematical Proofs V4 (PR #4 Major Revision)

> **Epistemic Hygiene**: Every theorem below specifies exact assumptions (homoskedasticity vs i.i.d. random scales vs fixed heteroskedastic vector; total-sum vs compound selection; zero-cost poolwise vs cross-window TC; asymptotic order vs finite-$N$ exactness). Every unproved step (Conjecture 5C joint $(N, \theta)$ uniform remainder, Conjecture 5D uniqueness in $\theta$, and heteroskedastic starting gap H0 for `IVOL vs LO-REV`) is explicitly labeled as a Conjecture or Conditional Corollary.

---

## 1. Theorem 6A-V4: Universal Multi-Period Long-Only Momentum Strict Negativity & Exact Complementary Reversal Identity (Part A)

### 1.1 Exact Poolwise Zero-Cost Complementary Identity (Correcting V3 Line 199)
On any $K$-asset pool $U$ ($K \ge 2$) and any tradable date $t$ with strict signal ranking (zero ties a.s. under continuous returns, or tie-averaged fractional weights under discrete signals) and zero transaction costs, let `top-m` equally weight the $m \in \{1, \dots, K-1\}$ assets with highest signal and `bottom-m` equally weight the $m$ assets with lowest signal. Because `bottom-m` and `top-(K-m)` partition the $K$-asset pool $U$ into exact disjoint complements:
$$
m\,\bar{r}_{\mathrm{bottom}, m}(U) + (K - m)\,\bar{r}_{\mathrm{top}, K - m}(U) = K\,\bar{r}_{\mathrm{EW}}(U).
$$
Subtracting $K\,\bar{r}_{\mathrm{EW}}(U)$ from both sides and dividing by $m$ gives the **exact poolwise identity**:
$$
g_{\mathrm{bottom}, m, t}(U)
= \bar{r}_{\mathrm{bottom}, m}(U) - \bar{r}_{\mathrm{EW}}(U)
= -\frac{K - m}{m}\Bigl(\bar{r}_{\mathrm{top}, K - m}(U) - \bar{r}_{\mathrm{EW}}(U)\Bigr)
= -\frac{K - m}{m}\,g_{\mathrm{top}, K - m, t}(U).
$$
Averaging over the same tradable dates $\mathcal{T}$ and taking differences $D_s = G_s(U_{EP}) - G_s(U_{\mathrm{ctrl}})$ under identical pool-selection rules preserves this exact identity:
$$
\boxed{D_{\mathrm{bottom}, m} = -\frac{K - m}{m}\,D_{\mathrm{top}, K - m}.}
$$
**Immediate Consequences (Separating Sign, Magnitude, and Mirror Symmetry)**:
1. **Equal-Magnitude Mirror Holds When $K = 2m$**: If $K = 2m$, then $K - m = m$ and $\frac{K-m}{m} = 1$, so $D_{\mathrm{bottom}, m} = -D_{\mathrm{top}, m}$ identically.
2. **Equal-Magnitude Mirror FAILS Generally When $K \neq 2m$**: Negating signals maps `top-m` to `bottom-m`, which alters the joint distribution of signal rankings and ex-post Top-$K$ inclusion (because $U_{EP}$ selects the *upper* tail of $S_i = \sum r_{i,t}$, breaking global sign-flip symmetry!). For $N = 4, K = 3, T = 2, L = m = 1$ with i.i.d. $\mathcal{N}(0, 1)$ returns, independent piecewise Gauss-Legendre quadrature (`GL64` vs `GL96`, error $< 10^{-11}$) and $B = 2,000,000$ paired Monte Carlo confirm:
   $$
   \mathbb{E}[D_{\mathrm{top}, 1}] = -0.15899430, \qquad
   \mathbb{E}[D_{\mathrm{bottom}, 1}] = +0.19671443 = -2\,\mathbb{E}[D_{\mathrm{top}, 2}], \qquad
   \mathbb{E}[D_{\mathrm{top}, 1} + D_{\mathrm{bottom}, 1}] = +0.03772013 \neq 0.
   $$
   Accordingly, PR #4's equal-magnitude formula $\mathbb{E}[D_{\text{LO-REV-}m}] = -\mathbb{E}[D_{\text{LO-}m}]$ for general $m$ is **retracted**.
3. **Strict Positivity of `bottom-m` STILL Holds for ALL $m \in \{1, \dots, K-1\}$**: Because Theorem 6A-V4 proves $\mathbb{E}[D_{\mathrm{top}, m'}] < 0$ for EVERY $m' \in \{1, \dots, K-1\}$, applying it to $m' = K - m \in \{1, \dots, K-1\}$ immediately yields
   $$
   \mathbb{E}[D_{\mathrm{bottom}, m}] = -\frac{K - m}{m}\,\mathbb{E}[D_{\mathrm{top}, K - m}] > 0 \qquad \forall\, m \in \{1, \dots, K - 1\}.
   $$

### 1.2 Theorem 6A-V4 (Tightened Strictness & Exact Scope of Homoskedasticity)
Under **homoskedastic Gaussian returns** $r_{i,t} = \mu_i + \varepsilon_{i,t}$ ($\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2)$, $\sigma > 0$), i.i.d. finite-variance log-concave drifts $\mu_1, \dots, \mu_N$ (including degenerate point mass $\mu_i \equiv \mu_0$ and asymmetric log-concave laws such as shifted Exponential or Gamma), and **additive total-return screening** ($U_{EP} = \mathrm{Top}\text{-}K$ by $S_i = \sum_{t=1}^T r_{i,t}$): for ALL $T \ge 2$, ALL $L \in \{1, \dots, T-1\}$, ALL $2 \le K \le N-1$, and ALL $1 \le m \le K-1$,
$$
\mathbb{E}\bigl[D_{\mathrm{top}, m}\bigr] < 0 \quad \text{and} \quad \mathbb{E}\bigl[D_{\mathrm{bottom}, m}\bigr] = -\frac{K-m}{m}\mathbb{E}\bigl[D_{\mathrm{top}, K-m}\bigr] > 0.
$$

**Tightened Strictness Verification (Addressing PR #4 Review Section 一)**:
1. **Strict Increasing Hazard Rate of $\bar{r}_i = \mu_i + \bar{\varepsilon}_i$**: Because $\bar{\varepsilon}_i \sim \mathcal{N}(0, \sigma^2/T)$ has a strictly positive, real-analytic, strictly log-concave density on $\mathbb{R}$ (second derivative of $\log \phi_{\sigma/\sqrt{T}}$ is identically $-T/\sigma^2 < 0$), convolving any finite-variance log-concave probability measure $P_\mu$ (even a point mass or an asymmetric Exponential with a linear log-density tail!) with $\mathcal{N}(0, \sigma^2/T)$ produces a **strictly positive, real-analytic, strictly log-concave density $f_{\bar{r}}$ on $\mathbb{R}$**: explicitly, for $X \sim P_\mu$ independent of $Z \sim \mathcal{N}(0, v)$ ($v = \sigma^2/T$), standard Tweedie / exponential-tilting calculation gives
   $$
   \frac{d^2}{dx^2}\log f_{\bar{r}}(x)
   = -\frac{1}{v} + \frac{1}{v^2}\,\mathrm{Var}(X \mid X + Z = x).
   $$
   Wait — let us verify $\mathrm{Var}(X \mid X + Z = x) < v$ strictly! By Prékopa (1973), $f_{\bar{r}}$ is log-concave, so $(\log f_{\bar{r}})''(x) \le 0$ for all $x \in \mathbb{R}$. Could $(\log f_{\bar{r}})''(x) = 0$ on a set of positive measure (an affine segment of $\log f_{\bar{r}}$)? **NO!** Because $f_{\bar{r}}(x) = \int \frac{1}{\sqrt{2\pi v}}e^{-(x-\mu)^2/(2v)}\,dP_\mu(\mu)$ extends to a nowhere-vanishing holomorphic function in a neighborhood of $\mathbb{R}$ in $\mathbb{C}$ (for $P_\mu$ log-concave with finite variance, $\int e^{a|\mu|}\,dP_\mu(\mu) < \infty$? Even without exponential moments: $e^{-(x+iy-\mu)^2/(2v)} = e^{y^2/(2v)}e^{-(x-\mu)^2/(2v)}e^{-iy(x-\mu)/v}$ has modulus $e^{y^2/(2v)}e^{-(x-\mu)^2/(2v)} \le e^{y^2/(2v)}$ uniformly in $\mu \in \mathbb{R}$ — bounded on every horizontal strip $|\mathrm{Im}(z)| \le R$, so $f_{\bar{r}}$ is **ENTIRE on $\mathbb{C}$** for EVERY probability measure $P_\mu$!!). Hence $(\log f_{\bar{r}})''$ is real-analytic on $\mathbb{R}$. If $(\log f_{\bar{r}})''$ vanished on any interval (or even had an accumulation point of zeros), by the identity theorem $(\log f_{\bar{r}})'' \equiv 0$ everywhere on $\mathbb{R}$, forcing $f_{\bar{r}}(x) = C e^{ax}$ — impossible since $\int_{-\infty}^\infty f_{\bar{r}}(x)\,dx = 1 < \infty$! Therefore $(\log f_{\bar{r}})''(x) < 0$ for all $x$ outside a discrete isolated set, which implies $\log f_{\bar{r}}$ is **strictly concave on $\mathbb{R}$**, and consequently the hazard rate $h_{\bar{r}}(x) = f_{\bar{r}}(x)/\bar{F}_{\bar{r}}(x)$ is **strictly increasing everywhere on $\mathbb{R}$** (Bagnoli & Bergstrom 2005, Theorem 1), giving $0 < g'_{m_0}(x) = h_{\bar{r}}(x)/h_{\bar{r}}(g_{m_0}(x)) < 1$ strictly for EVERY $x \in \mathbb{R}$!
2. **Exact Role of Homoskedasticity (Correcting V3 Line 314 Remark)**: For any individual asset $i$ with variance $\sigma_i^2$, BOTH $\mathrm{Cov}(\eta_{i,t}, \bar{\eta}_{i,t} \mid \sigma_i) = -\sigma_i^2 / T$ and $\mathrm{Var}(\bar{\eta}_{i,t} \mid \sigma_i) = \frac{T-L}{TL}\sigma_i^2$ scale by $\sigma_i^2$, so the **per-asset Gaussian projection slope $\beta_{T,L} = -L/(T-L)$ does NOT change under heteroskedasticity!** What homoskedasticity provides — and what breaks under heteroskedasticity — is: (a) a **common conditional signal noise variance** $\tau_{T,L}^2 = \frac{T-L}{TL}\sigma^2$ across all $K$ assets (required for stochastic ordering $p_1(\mathbf{x}) \le \dots \le p_K(\mathbf{x})$ when $x_1 \le \dots \le x_K$!), and (b) **conditional exchangeability of $\bar{r}_i$** across assets under a single log-concave marginal density $f_{\bar{r}}$ (scale mixtures of normals are generally NOT log-concave!).
3. **Boundary Scope**: Theorem 6A-V4 applies to **additive total-return screening** ($S_i = \sum r_{i,t}$); compound wealth screening $\prod(1+r_{i,t})$ on lognormal returns is analyzed separately in Section 4.4 / Table 7.

---

## 2. Proposition 6C-V4: General-$(K, m)$ Zero-Slope First-Order Theorem (i.i.d. Random Scales) & Clean Separation of Strategy Pairs (Part A)

Consider the heteroskedastic Gaussian model $r_{i,t} = \mu_i + \sigma_i z_{i,t}$, $\mu_i = \mu_0 + \gamma\sigma_i$, $z_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$, on common tradable dates $T \ge 3, L_{\mathrm{vol}} \in \{2,\dots,T-1\}, L \in \{1,\dots,T-1\}$ with unified volatility floor $\epsilon_v = 10^{-4}$.

### Proposition 6C-V4(a) (General-$(K, m)$ First-Order Sign Theorem Under i.i.d. Random Positive Scales)
Suppose the cross-sectional scales $\sigma_1, \dots, \sigma_N$ are **i.i.d. draws from a non-degenerate bounded positive distribution $P_\sigma$ supported on $[\sigma_{\min}, \sigma_{\max}]$** ($\sigma_{\min} > \epsilon_v > 0$). Let $K \in \{3, \dots, N-1\}$ and $m \in \{1, \dots, K-1\}$. Then on a random control pool $U_{\mathrm{ctrl}}$, the exact zero-slope first-order $\gamma$-derivative of `LO-REV-m` (`bottom-m`) active return is
$$
\left.\frac{\partial}{\partial \gamma}\mathbb{E}\bigl[G_{\mathrm{LO-REV}, m}(U_{\mathrm{ctrl}})\bigr]\right|_{\gamma=0}
= \frac{K}{m}\,\mathrm{Cov}\bigl(P_m(\sigma_1),\, \sigma_1\bigr)
\begin{cases}
> 0 & \text{if } 1 \le m < K/2 \quad (\text{including all odd } K \text{ with } m = \lfloor K/2 \rfloor), \\
= 0 & \text{if } m = K/2 \quad (\text{even } K), \\
< 0 & \text{if } K/2 < m \le K - 1.
\end{cases}
$$

*Proof*:
1. **Exchangeable Integration Over Other $K-1$ Assets**: At $\gamma = 0$, the lookback signals $M_j = \mu_0 + \sigma_j Z_j / \sqrt{L}$ ($Z_j \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$ independent of $\sigma_j$) are i.i.d. with common continuous symmetric CDF $F(x) := \mathbb{E}_{\sigma}[\Phi(x\sqrt{L}/\sigma)]$ ($F(-x) = 1 - F(x)$, $F(0) = 1/2$) and bounded strictly positive symmetric density $f(x) = \mathbb{E}_\sigma\bigl[\frac{\sqrt{L}}{\sigma}\phi(x\sqrt{L}/\sigma)\bigr] \le \frac{\sqrt{L}}{\sigma_{\min}\sqrt{2\pi}} < \infty$. Integrating out $(\sigma_j, Z_j)_{j \neq 1}$ first (by Fubini's theorem since the indicator is bounded in $[0,1]$), conditional on $\sigma_1 = s$ and $Z_1 = z$, the number of other assets below $M_1 - \mu_0 = sz/\sqrt{L}$ is $\mathrm{Binomial}(K-1, F(sz/\sqrt{L}))$, so the probability that asset 1 falls in the `bottom-m` set given $\sigma_1 = s$ is
   $$
   P_m(s) = \mathbb{E}_{Z \sim \mathcal{N}(0,1)}\!\left[H\bigl(F(sZ/\sqrt{L})\bigr)\right],
   \qquad H(u) := \mathbb{P}\bigl(\mathrm{Bin}(K-1, u) \le m - 1\bigr)
   = c_{K,m}\int_u^1 t^{m-1}(1-t)^{K-1-m}\,dt,
   $$
   where $c_{K,m} = \frac{(K-1)!}{(m-1)!(K-1-m)!} > 0$ and $H'(u) = -c_{K,m}\,u^{m-1}(1-u)^{K-1-m}$.
2. **Dominated Differentiation & $Z \leftrightarrow -Z$ Pairing**: For all $s \in [\sigma_{\min}, \sigma_{\max}]$ and $z \in \mathbb{R}$, $\bigl|\frac{\partial}{\partial s} H(F(sz/\sqrt{L}))\bigr| \le c_{K,m}\cdot\frac{|z|}{\sigma_{\min}\sqrt{2\pi}} \in L^1(\mathcal{N}(0,1))$. Differentiating under the integral sign and pairing $Z > 0$ with $-Z < 0$ (setting $u := F(sZ/\sqrt{L}) \in (1/2, 1)$, so $F(-sZ/\sqrt{L}) = 1 - u$ and $f(-sZ/\sqrt{L}) = f(sZ/\sqrt{L})$) yields
   $$
   \begin{aligned}
   P'_m(s)
   &= \frac{1}{\sqrt{L}}\,\mathbb{E}_{Z > 0}\!\left[Z\,f\!\left(\frac{sZ}{\sqrt{L}}\right)\Bigl(H'(u) - H'(1-u)\Bigr)\right] \\
   &= \frac{c_{K,m}}{\sqrt{L}}\,\mathbb{E}_{Z > 0}\!\left[Z\,f\!\left(\frac{sZ}{\sqrt{L}}\right)\bigl(u(1-u)\bigr)^{m-1}\Bigl(u^{K-2m} - (1-u)^{K-2m}\Bigr)\right].
   \end{aligned}
   $$
   Because $u \in (1/2, 1)$ implies $u > 1 - u > 0$, the factor $u^{K-2m} - (1-u)^{K-2m}$ is **strictly positive** when $2m < K$, **identically zero** when $2m = K$, and **strictly negative** when $2m > K$! Since $Z f(sZ/\sqrt{L}) (u(1-u))^{m-1} > 0$ everywhere on $Z > 0$, $P_m(s)$ is strictly increasing (if $2m < K$), constant $1/2$ (if $2m = K$), or strictly decreasing (if $2m > K$) on $[\sigma_{\min}, \sigma_{\max}]$.
3. **Covariation Sign**: On $U_{\mathrm{ctrl}}$, by independence of next-period innovation $\varepsilon_{i,t}$ from $M_{i,t}$, $\mathbb{E}[G_{\mathrm{LO-REV}, m}(U_{\mathrm{ctrl}})] = \gamma\,\mathbb{E}\bigl[\sum_{i=1}^K (\frac{I_i(\gamma)}{m} - \frac{1}{K})\sigma_i\bigr]$. Because $\mathbb{E}[I_i(\gamma) \mid \sigma_i]$ is continuous at $\gamma = 0$ with $\sum_{i=1}^K (\frac{P_m(\sigma_i)}{m} - \frac{1}{K})$ having zero mean (since $\mathbb{E}[P_m(\sigma_1)] = m/K$), differentiating at $\gamma = 0$ gives $\frac{K}{m}\mathrm{Cov}(P_m(\sigma_1), \sigma_1)$. By Chebyshev's covariance inequality for non-degenerate $\sigma_1$, $\mathrm{sgn}(\mathrm{Cov}(P_m(\sigma_1), \sigma_1)) = \mathrm{sgn}(P'_m) = \mathrm{sgn}(K - 2m)$. $\square$

> **Explicit Scope Note (Random i.i.d. Scales vs Fixed Heteroskedastic Vectors)**: Proposition 6C-V4(a) assumes **i.i.d. random positive scales** $\sigma_i \stackrel{\text{i.i.d.}}{\sim} P_\sigma$ (which matches our data-generating model). For an arbitrary *fixed* deterministic scale vector $(\sigma_1, \dots, \sigma_K)$, exact sign theorems are established for $K = 3, m = 1$ (via the exact bivariate normal `arcsin` quadrant formula) and $K = 2m$ (via exact sign-flip symmetry $P_i \equiv 1/2$), while general fixed-vector $(K, m)$ monotonicity is not claimed here.

### Proposition 6C-V4(b–d) (Three Distinct Strategy-Pair Rank Reversal Statements on Common Tradable Dates)
Fix common tradable dates $T \ge 3$, $L_{\mathrm{vol}} \in \{2,\dots,T-1\}$, $L \in \{1,\dots,T-1\}$ under i.i.d. non-degenerate bounded positive scales $\sigma_i \in [\sigma_{\min}, \sigma_{\max}]$ ($\sigma_{\min} > \epsilon_v > 0$):
- **(b) `IVOL` vs `EW`** *(Unconditionally Proved Locally Near $\gamma = 0^-$)*: There exists $\gamma_1 > 0$ such that for all $\gamma \in (-\gamma_1, 0)$, $\mathbb{E}[G_{\mathrm{IVOL}}(U_{\mathrm{ctrl}})] > 0 = \mathbb{E}[G_{\mathrm{EW}}(U_{\mathrm{ctrl}})]$ while $\mathbb{E}[G_{\mathrm{IVOL}}(U_{EP})] < 0 = \mathbb{E}[G_{\mathrm{EW}}(U_{EP})]$.
- **(c) `IVOL` vs `L-REV`** *(Unconditionally Proved Locally Near $\gamma = 0^-$ for ALL $2 \le K \le N-1$)*: Using the exact scale-mixture integration-by-parts identity $\mathbb{E}[\sigma^2/T \mid X>c_0] - \mathrm{Var}(X\mid X>c_0) = \mathbb{E}[X\mid X>c_0]\mathbb{E}[X-c_0\mid X>c_0] > 0$, there exists $\gamma_2 > 0$ such that for all $\gamma \in (-\gamma_2, 0)$, `IVOL > L-REV` on $U_{\mathrm{ctrl}}$ and `IVOL < L-REV` on $U_{EP}$.
- **(d) `IVOL` vs `LO-REV-m`** *(Explicit Conditional Continuity Corollary for $1 \le m \le K/2$)*: By Part (a), for every $1 \le m \le K/2$ (both even $K=2m$ and odd $K$ with $m=\lfloor K/2 \rfloor$), $\mathbb{E}[G_{\mathrm{LO-REV}, m}(U_{\mathrm{ctrl}})] \le O(\gamma^2)$ for small $\gamma < 0$ (strictly negative at $O(\gamma)$ when $2m < K$), whereas $\mathbb{E}[G_{\mathrm{IVOL}}(U_{\mathrm{ctrl}})] = -\gamma\kappa_{\mathrm{ctrl}} > 0$. Therefore, **if** the zero-slope ex-post starting-gap condition **(H0)**: $\mathbb{E}[G_{\mathrm{LO-REV}, m}(U_{EP}) - G_{\mathrm{IVOL}}(U_{EP})]\big|_{\gamma=0} > 0$ holds, then there exists $\gamma_3 > 0$ such that `IVOL > LO-REV-m` on $U_{\mathrm{ctrl}}$ and `IVOL < LO-REV-m` on $U_{EP}$ for all $\gamma \in (-\gamma_3, 0)$. Condition (H0) remains an explicit unproved hypothesis under general heteroskedasticity.

---

## 3. Theorem 5-V4: Universal General-$K$ Finite-$N$ High-SNR Phase Boundary & Strictly Negative $O(\theta)$ Tie-Breaker (Part B)

### Theorem 5-V4 (Exact High-SNR Phase Boundary $p^*_{N,K}$ for EVERY $N \ge 3$ and EVERY $2 \le K \le N - 1$)
Fix any finite integers $N \ge 3$ and $K \in \{2, \dots, N - 1\}$, and let $p \in (0, 1)$.

**(a) Universal Binomial$(N-2, p)$ Identity**:
$$
\phi_{N,K}(p) := \frac{C(N, K; p)}{p(1 - p)}
= \frac{N(N - 1)}{K(K - 1)}\,\mathbb{E}_{X \sim \mathrm{Bin}(N - 2, p)}\!\left[\frac{(K - 1 - X)_+}{N - 1 - X}\right] - 1.
$$

*Proof of (a)*: From Theorem 5-V3(a), $C(N, K; p) + p(1-p) = \sum_{j=1}^{K-1}\binom{N}{j}p^j(1-p)^{N-j}\frac{j(K-j)}{K(K-1)}$. Substitute $x = j - 1 \in \{0, \dots, K-2\}$. Using the exact factorial identity
$$
j\binom{N}{j} = \frac{N!}{(j-1)!(N-j)!} = \frac{N(N-1)}{N - 1 - x}\cdot\frac{(N-2)!}{x!(N-2-x)!} = \frac{N(N-1)}{N - 1 - x}\binom{N-2}{x},
$$
and $p^j(1-p)^{N-j} = p(1-p)\,p^x(1-p)^{N-2-x}$, dividing by $p(1-p)$ and noting $(K - 1 - x)_+ = 0$ for $x \ge K - 1$ gives (a) identically. $\square$

**(b) Strict Monotonicity & Unique Exact Phase Boundary $p^*_{N,K} \in (0, 1)$ for EVERY $2 \le K \le N-1$**:
Define $h(x) := \frac{(K-1-x)_+}{N-1-x}$ for $x \in \{0, \dots, N-2\}$. On $\{0, \dots, K-1\}$, $h(x) = 1 - \frac{N-K}{N-1-x}$ is **strictly decreasing** (since $N - K \ge 1$) from $h(0) = \frac{K-1}{N-1}$ down to $h(K-1) = 0$, and $h(x) = 0$ for $x \ge K - 1$. Because $X \sim \mathrm{Bin}(N-2, p)$ has strict monotone likelihood ratio in $p \in (0, 1)$ (hence strict first-order stochastic dominance: $p_1 < p_2 \implies X_{p_1} \prec_{\text{st}} X_{p_2}$) and $h$ is non-increasing and non-constant on $\{0,\dots,N-2\}$ (as $K \ge 2 \implies h(0) > h(1)$), the polynomial $\phi_{N,K}(p)$ is **strictly decreasing and continuous on $(0, 1)$**, with endpoint limits:
$$
\lim_{p \to 0^+} \phi_{N,K}(p) = \frac{N(N-1)}{K(K-1)}\cdot\frac{K-1}{N-1} - 1 = \frac{N - K}{K} > 0,
\qquad
\lim_{p \to 1^-} \phi_{N,K}(p) = 0 - 1 = -1 < 0.
$$
Therefore, for **EVERY** $N \ge 3$ and **EVERY** $2 \le K \le N-1$, there exists a **unique exact sparsity boundary $p^*_{N,K} \in (0, 1)$** solving $\phi_{N,K}(p^*_{N,K}) = 0$:
- $K = 2$: $p^*_{N,2} = 1 - (2/N)^{1/(N-2)}$;
- $K = N-1$: $p^*_{N,N-1} \in [1/3, 1/2)$ solves $(N-2) - N\sum_{k=1}^{N-2}p^k = 0$ (specifically $p^*_{3,2} = 1/3$, $p^*_{4,3} = (\sqrt{3}-1)/2 \approx 0.36602540$, $p^*_{5,4} \approx \mathbf{0.38936508}$, $p^*_{10,9} \approx \mathbf{0.44482325}$, correcting the two transcription typos in V3).

**(c) Universal Strictly Negative $O(\theta)$ Tie-Breaker $C_1(N, K; p) < 0$ for EVERY $2 \le K \le N-1$ (Rigorous Misordering-Tail Control)**:
Define the exact separation (no-misordering) event $E_\theta := \{\min_{i: B_i=1} Y_i > \max_{i: B_i=0} Y_i\}$, and define the **unconditioned separated sample variance** $s_{K,\mathrm{sep}}^2$ to be the sample variance of the $K$-tuple formed by taking ALL $J$ stars (if $J < K$) plus the **top $K - J$ out of $N - J$ non-stars** (or the top $K$ stars if $J \ge K$). Notice TWO crucial properties:
1. On $E_\theta$, $s_K^2 \equiv s_{K,\mathrm{sep}}^2$ identically, so
   $$
   \mathbb{E}[s_K^2] = \mathbb{E}[s_{K,\mathrm{sep}}^2] + \mathbb{E}\bigl[(s_K^2 - s_{K,\mathrm{sep}}^2)\mathbf{1}_{E_\theta^c}\bigr].
   $$
   Crucially, $\mathbb{E}[s_{K,\mathrm{sep}}^2]$ is **UNCONDITIONED on $E_\theta$**, so the Gaussian noises $Z_1, \dots, Z_N$ entering $s_{K,\mathrm{sep}}^2$ are **truly exact i.i.d. $\mathcal{N}(0,1)$**!
2. By union bound, $\mathbb{P}(E_\theta^c) \le N^2 \mathbb{P}(Z_1 - Z_2 > \theta) = N^2 \Phi(-\theta/\sqrt{2}) \le N^2 e^{-\theta^2/4}$. Since $0 \le s_K^2, s_{K,\mathrm{sep}}^2 \le \frac{2K}{K-1}(\theta^2 + \max_m Z_m^2)$, Cauchy–Schwarz gives the explicit non-asymptotic misordering-tail bound
   $$
   \bigl|\mathbb{E}\bigl[(s_K^2 - s_{K,\mathrm{sep}}^2)\mathbf{1}_{E_\theta^c}\bigr]\bigr|
   \le \sqrt{\mathbb{E}\bigl[(s_K^2 + s_{K,\mathrm{sep}}^2)^2\bigr]}\cdot\sqrt{\mathbb{P}(E_\theta^c)}
   \le C_{N,K}\,(1 + \theta^2)\,e^{-\theta^2/8} = o(1) \quad (\theta \to \infty).
   $$
3. Expanding $\mathbb{E}[s_{K,\mathrm{sep}}^2 \mid J = j]$ directly:
   - For $j = 0$ or $j \ge K$, $\theta$ cancels identically from $s_{K,\mathrm{sep}}^2$ (zero $O(\theta)$ term).
   - For $1 \le j \le K - 1$, let $A = \sum_{s: B_s=1} Z_s$ ($\mathbb{E}[A] = 0$) and $B = \sum_{r=N-K+1}^{N-j} Z_{(r:N-j)}$ (sum of the **top $K-j$ out of $N-j$** i.i.d. $\mathcal{N}(0,1)$ non-stars). Expanding $(K-1)s_{K,\mathrm{sep}}^2 = \sum Y_i^2 - \frac{1}{K}(\sum Y_i)^2$, the exact coefficient of $\theta$ is $2(1 - j/K)A - \frac{2j}{K}B$. Taking expectation kills $A$ and yields
     $$
     C_1(N, K; p) = -\frac{2}{K(K-1)}\sum_{j=1}^{K-1}\binom{N}{j}p^j(1-p)^{N-j}\,j\,\mathbb{E}\!\left[\sum_{r=N-K+1}^{N-j} Z_{(r:N-j)}\right].
     $$
   Because $1 \le K - j < N - j$ for every $1 \le j \le K - 1$ (since $K < N$), the expected sum of the top $K-j$ of $N-j$ i.i.d. $\mathcal{N}(0,1)$ draws is **strictly positive**! Hence **$C_1(N, K; p) < 0$ strictly for EVERY $N \ge 3$, EVERY $2 \le K \le N-1$, and EVERY $p \in (0, 1)$**!
   In particular, at the exact zero-quadratic boundary $p = p^*_{N,K}$ (including $K = 2$ equality $\frac{N}{2}(1-p)^{N-2} = 1$ AND $K = N-1$ equality!), $\Delta_V(N, K; p^*_{N,K}, \theta) = C_1(N, K; p^*_{N,K})\,\theta + O(1) \to -\infty$. Therefore, for **EVERY $2 \le K \le N-1$**:
   $$
   \lim_{\theta \to \infty} \Delta_V(N, K; p, \theta) = +\infty \iff 0 < p < p^*_{N,K} \text{ (strict inequality)}. \qquad \square
   $$

> **Explicit Epistemic Boundary**: Theorem 5-V4 characterizes the exact $\theta \to \infty$ high-SNR sign for EVERY $(N, K)$ and EVERY $p \in (0,1)$, including the equality boundary $p = p^*_{N,K}$. It does **NOT** prove uniqueness of finite-$\theta$ roots (Conjecture 5D) or joint $(N,\theta)$ Gamma scaling (Conjecture 5C), and our numerical tangency value $\theta_{\min}(0.05) \approx 4.24147$ is explicitly labeled as a **numerically localized tangency estimate** rather than an analytically certified global infimum.
