# Rebuilt Mathematical Proofs V3 (PR #3 Major Revision)

> **Scope & Epistemic Hygiene**: Every theorem below is proved from scratch without invoking PR #3's retracted universal extinction statement or unverified cross-regime citations. Where an analytic step remains unproved (specifically the joint $(N,\theta)$ uniform remainder control in Conjecture 5C, the global uniqueness of $\theta_{\text{crit}}$ in $\theta$, and the heteroskedastic zero-slope starting gap between `LO-REV` and `IVOL`), it is explicitly labeled as a **Conjecture**, **Numerical Scaling Law**, or **Conditional Corollary** — never disguised as a theorem.

---

## 1. Exact Finite-$N$ High-SNR Discriminant Theory (Theorem 5-V3, Addressing R1)

### Setup
Let $Y_1, \dots, Y_N \stackrel{\text{i.i.d.}}{\sim} (1-p)\,\mathcal{N}(0, 1) + p\,\mathcal{N}(\theta, 1)$ with $N \ge 3$, $p \in (0, 1)$, and $\theta > 0$, realized as $Y_i = Z_i + \theta B_i$ where $B_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$ and $Z_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ are mutually independent. For $K \in \{2, \dots, N\}$, let $Y_{(N-K+1:N)} \le \dots \le Y_{(N:N)}$ denote the top-$K$ order statistics and let
$$
s_K^2 := \frac{1}{K-1}\sum_{j=N-K+1}^{N}\bigl(Y_{(j:N)} - \bar{Y}_{\text{top-}K}\bigr)^2
$$
be the unbiased sample variance of the ex-post Top-$K$ pool. Since $\mathrm{Var}(Y_1) = 1 + p(1-p)\theta^2$ is the exact expected sample variance of a uniformly random $K$-subset, the standardized cross-sectional dispersion bias is
$$
\Delta_V(N, K; p, \theta) := \mathbb{E}[s_K^2] - \mathrm{Var}(Y_1).
$$
Notice that at $K = N$, $s_N^2$ is an unbiased estimator of $\mathrm{Var}(Y_1)$, so $\Delta_V(N, N; p, \theta) \equiv 0$ (structural zero).

---

### Lemma 5.1 (Dual Exact Representations of $\Delta_V$)
For every integer $N \ge 3$, $K \in \{2, \dots, N-1\}$, $p \in (0, 1)$, and $\theta > 0$:

1. **Order-Statistic Integral Representation**: Conditioning on the $(N-K)$-th order statistic $T := Y_{(N-K:N)}$ with density $f_{T}(t) = \frac{N!}{(N-K-1)!\,K!} F_Y(t)^{N-K-1}(1-F_Y(t))^K f_Y(t)$, the top-$K$ order statistics conditional on $T = t$ have the exact distribution of the order statistics of $K$ i.i.d. draws from the truncated law $\mathcal{L}(Y \mid Y > t)$. Because $s_K^2$ is symmetric and unbiased for $K \ge 2$,
   $$
   \Delta_V(N, K; p, \theta) = \int_{-\infty}^{\infty} \psi(t; p, \theta)\, f_{Y_{(N-K:N)}}(t)\,dt,
   \qquad \psi(t; p, \theta) := \mathrm{Var}(Y \mid Y > t) - \mathrm{Var}(Y).
   $$
2. **Star-Count Conditioning Representation**: Let $J := \sum_{i=1}^N B_i \sim \mathrm{Binomial}(N, p)$, and conditional on $(J = j, T = t)$ let $H := \sum_{i: Y_i > t} B_i \in \{\max(0, K-(N-j)), \dots, \min(j, K)\}$ be the number of stars among the $K$ selected assets. Conditional on $(J=j, H=h, T=t)$, the $h$ selected stars are i.i.d. $\mathcal{N}(\theta, 1) \mid > t$ (mean $m_1(t)$, variance $v_1(t)$) and the $K-h$ selected non-stars are i.i.d. $\mathcal{N}(0, 1) \mid > t$ (mean $m_0(t)$, variance $v_0(t)$), mutually independent. Direct algebraic expansion of the unbiased sample variance with denominator $K - 1$ gives
   $$
   \mathbb{E}[s_K^2 \mid J=j, H=h, T=t]
   = \frac{h}{K}v_1(t) + \frac{K-h}{K}v_0(t) + \frac{h(K-h)}{K(K-1)}\bigl(m_1(t) - m_0(t)\bigr)^2.
   $$

*Proof of Algebraic Identity in (2)*: Write $X_1, \dots, X_h \stackrel{\text{i.i.d.}}{\sim} P_1$ and $X_{h+1}, \dots, X_K \stackrel{\text{i.i.d.}}{\sim} P_0$ independently. Using $s_K^2 = \frac{1}{2K(K-1)}\sum_{a=1}^K\sum_{b=1}^K (X_a - X_b)^2$, there are $h(h-1)$ ordered star-star pairs with $\mathbb{E}[(X_a-X_b)^2] = 2v_1$, $(K-h)(K-h-1)$ ordered non-star pairs with $2v_0$, and $2h(K-h)$ ordered cross pairs with $v_1 + v_0 + (m_1 - m_0)^2$. Summing and dividing by $2K(K-1)$ yields
$$
\frac{h(h-1)v_1 + (K-h)(K-h-1)v_0 + h(K-h)(v_1+v_0) + h(K-h)(m_1-m_0)^2}{K(K-1)}
= \frac{h}{K}v_1 + \frac{K-h}{K}v_0 + \frac{h(K-h)}{K(K-1)}(m_1-m_0)^2. \quad \square
$$

---

### Theorem 5-V3 (Exact Finite-$N$ High-SNR Discriminant, Phase Boundary $p^*_N$, and $C=0$ Tie-Breaker)
Fix integers $N \ge 3$ and $K \in \{2, \dots, N-1\}$, and fix $p \in (0, 1)$.

**(a) Exact High-SNR Limit Coefficient (All $2 \le K \le N-1$)**:
$$
C(N, K; p) := \lim_{\theta \to \infty} \frac{\Delta_V(N, K; p, \theta)}{\theta^2}
= \sum_{j=0}^{K-1} \binom{N}{j} p^j (1-p)^{N-j} \frac{j(K-j)}{K(K-1)} - p(1-p).
$$

*Proof of (a)*: On the probability space supporting $(B_1,\dots,B_N, Z_1,\dots,Z_N)$, let $J = \sum_{i=1}^N B_i$ and $H_0 = \min(J, K)$. Because $N$ is fixed and finite, $\max_{1\le i\le N}|Z_i| < \infty$ almost surely. Hence for every sample path, once $\theta > 2\max_i |Z_i|$, every star $Y_i = \theta + Z_i$ strictly exceeds every non-star $Y_j = Z_j$, so the top-$K$ sample consists of exactly $H_0$ stars and $K - H_0$ non-stars. Dividing by $\theta$, the vector of top-$K$ normalized returns converges almost surely as $\theta \to \infty$ to $H_0$ ones and $K - H_0$ zeros, whose unbiased sample variance (denominator $K - 1$) is
$$
\frac{1}{K-1}\left(H_0 - \frac{H_0^2}{K}\right) = \frac{H_0(K - H_0)}{K(K-1)}
= \begin{cases} \dfrac{J(K-J)}{K(K-1)}, & J \le K - 1, \\[6pt] 0, & J \ge K. \end{cases}
$$
To justify exchanging limit and expectation, note that for all $\theta \ge 1$ and every $i \in \{1,\dots,N\}$,
$$
\left(\frac{Y_i}{\theta}\right)^2 = \left(B_i + \frac{Z_i}{\theta}\right)^2 \le 2\bigl(1 + Z_i^2\bigr) \le 2\Bigl(1 + \max_{1\le m\le N} Z_m^2\Bigr).
$$
Therefore, $0 \le \frac{s_K^2}{\theta^2} \le \frac{K}{K-1}\cdot 2\bigl(1 + \max_{1\le m\le N} Z_m^2\bigr)$. Since $\mathbb{E}[\max_{1\le m\le N} Z_m^2] \le \sum_{m=1}^N \mathbb{E}[Z_m^2] = N < \infty$ for fixed finite $N$, the Dominated Convergence Theorem yields
$$
\lim_{\theta\to\infty}\frac{\mathbb{E}[s_K^2]}{\theta^2} = \sum_{j=0}^{K-1}\binom{N}{j}p^j(1-p)^{N-j}\frac{j(K-j)}{K(K-1)}.
$$
Subtracting $\lim_{\theta\to\infty}\mathrm{Var}(Y_1)/\theta^2 = p(1-p)$ establishes (a). $\square$

**(b) Exact Closed Form and Unique Phase Boundary $p^*_N$ for $K = N - 1$**:
Setting $K = N - 1$ in (a) yields the exact closed form
$$
C(N, N-1; p) = \frac{p(1-p)}{(N-1)(N-2)}\left[(N-2) - N\sum_{k=1}^{N-2} p^k\right].
$$
Define $g_N(p) := (N-2) - N\sum_{k=1}^{N-2} p^k$. On $(0, 1)$, $g_N$ is strictly decreasing with $g_N(0) = N - 2 > 0$ and
$$
g_N\!\left(\tfrac{1}{2}\right) = (N-2) - N\bigl(1 - 2^{-(N-2)}\bigr) = -2 + \frac{N}{2^{N-2}} < 0 \quad \forall N \ge 3.
$$
Consequently, for EVERY integer $N \ge 3$, there exists a **unique exact sparsity boundary** $p^*_N \in [1/3, 1/2)$ solving $g_N(p^*_N) = 0$ (specifically $p^*_3 = 1/3$, $p^*_4 = (\sqrt{3}-1)/2 \approx 0.366025$, $p^*_5 \approx 0.389391$, $p^*_{10} \approx 0.444780$, $p^*_{30} \approx 0.482759$, $p^*_{50} \approx 0.489796$, $p^*_{100} \approx 0.494949$, satisfying $p^*_N = \frac{N-2}{2N-2} + O(2^{-N})$), such that:
- $p < p^*_N \implies C(N, N-1; p) > 0 \implies \Delta_V(N, N-1; p, \theta) \to +\infty$;
- $p > p^*_N \implies C(N, N-1; p) < 0 \implies \Delta_V(N, N-1; p, \theta) \to -\infty$.

*Proof of Closed Form in (b)*: Set $q := 1 - p$. Using the exact Binomial identities $\sum_{j=0}^{N} \binom{N}{j}p^j q^{N-j} j(N-j) = N(N-1)pq$ (whose $j=N$ term is $0$ and $j=N-1$ term is $N(N-1)p^{N-1}q$) and $\sum_{j=0}^{N} \binom{N}{j}p^j q^{N-j} j = Np$ (whose $j=N-1$ term is $N(N-1)p^{N-1}q$ and $j=N$ term is $Np^N$), subtracting the second sum from the first cancels the $j = N - 1$ boundary term identically:
$$
\begin{aligned}
\sum_{j=0}^{N-2}\binom{N}{j}p^j q^{N-j} j(N-1-j)
&= \Bigl(N(N-1)pq - N(N-1)p^{N-1}q\Bigr) - \Bigl(Np - N(N-1)p^{N-1}q - Np^N\Bigr) \\
&= N(N-1)pq - Np(1 - p^{N-1}) \\
&= pq\left[N(N-1) - N\sum_{k=0}^{N-2} p^k\right]
= pq\left[N(N-2) - N\sum_{k=1}^{N-2} p^k\right].
\end{aligned}
$$
Now divide by $K(K-1) = (N-1)(N-2)$ and subtract $pq$:
$$
C(N, N-1; p) = \frac{pq}{(N-1)(N-2)}\left[N(N-2) - N\sum_{k=1}^{N-2}p^k - (N-1)(N-2)\right]
= \frac{pq}{(N-1)(N-2)}\left[(N-2) - N\sum_{k=1}^{N-2}p^k\right].
$$
Every single algebraic step is exact! And checking $g_N(1/2) = -2 + N/2^{N-2}$: at $N=3$, $-2 + 3/2 = -1/2 < 0$; at $N=4$, $-2 + 4/4 = -1 < 0$; and $N/2^{N-2}$ is strictly decreasing for $N \ge 3$, so $g_N(1/2) < 0$ for ALL $N \ge 3$. Finally, $g_N(1/3) = (N-2) - N\cdot \frac{1/3(1 - 3^{-(N-2)})}{2/3} = \frac{N-4}{2} + \frac{N}{2\cdot 3^{N-2}} \ge 0$ for all $N \ge 3$ (equal to $0$ at $N=3$, strictly positive for $N \ge 4$), so $p^*_N \in [1/3, 1/2)$ strictly! $\square$

**(c) Exact $O(\theta)$ Tie-Breaker on the Boundary $p = p^*_N$ (where $C(N, N-1; p^*_N) = 0$)**:
For any $N \ge 3$ and $p \in (0, 1)$, as $\theta \to \infty$,
$$
\Delta_V(N, N-1; p, \theta) = C(N, N-1; p)\,\theta^2 + C_1(N, N-1; p)\,\theta + O(1),
$$
where
$$
C_1(N, N-1; p) = -\frac{2}{(N-1)(N-2)}\sum_{j=1}^{N-2}\binom{N}{j}p^j(1-p)^{N-j}\,j\,\mathbb{E}\bigl[Z_{(N-j:N-j)}\bigr] < 0
$$
is **strictly negative** for EVERY $N \ge 3$ and $p \in (0, 1)$. Consequently, on the exact zero-discriminant boundary $p = p^*_N$, $\Delta_V(N, N-1; p^*_N, \theta) \sim C_1(N, N-1; p^*_N)\,\theta \to -\infty$. Therefore,
$$
\lim_{\theta \to \infty} \Delta_V(N, N-1; p, \theta) = +\infty \iff p < p^*_N \text{ (strict inequality)}.
$$

*Proof of (c)*: On the high-probability separation event $E_\theta := \{\min_{i: B_i=1} Y_i > \max_{i: B_i=0} Y_i\}$ (whose complement has probability $\le N^2 \Phi(-\theta/\sqrt{2}) = O(e^{-\theta^2/4})$, contributing $o(1)$ after multiplying by $\theta^2$ via Cauchy–Schwarz and finite 4th moments), when $J = j \in \{1, \dots, N-2\}$, the single discarded asset is the minimum non-star $Z_{(1:N-j)}$. Let $A = \sum_{s: B_s=1} Z_s$ (mean $0$) and $B = \sum_{b: B_b=0, \text{ kept}} Z_b = \sum_{b: B_b=0} Z_b - Z_{(1:N-j)}$, so $\mathbb{E}[B \mid J=j] = -\mathbb{E}[Z_{(1:N-j)}] = +\mathbb{E}[Z_{(N-j:N-j)}] > 0$ (since $N - j \ge 2$). Expanding $(K-1)s_K^2 = \sum_{i \in \text{kept}} Y_i^2 - \frac{1}{K}(\sum_{i \in \text{kept}} Y_i)^2$ with $K = N-1$, the exact coefficient of $\theta$ is
$$
2 A - \frac{2 j}{N-1}(A + B) = 2\left(1 - \frac{j}{N-1}\right)A - \frac{2j}{N-1}B.
$$
Taking expectation conditional on $J = j$ kills $A$ and yields $-\frac{2j}{N-1}\mathbb{E}[Z_{(N-j:N-j)}]$. For $J \in \{0, N-1, N\}$, all kept assets share the same deterministic shift ($0$ or $\theta$), so the $O(\theta)$ term is identically $0$. Because $\mathrm{Var}(Y_1) = 1 + p(1-p)\theta^2$ has zero $O(\theta)$ term, dividing by $K - 1 = N - 2$ and summing over $j = 1, \dots, N-2$ yields $C_1(N, N-1; p) < 0$. $\square$

**(d) Exact Closed Form for $K = 2$ (Explaining `ALL_POSITIVE` and `SINGLE_POS_TO_NEG` Regimes)**:
Setting $K = 2$ in (a), only $j = 1$ contributes, giving
$$
C(N, 2; p) = \binom{N}{1}p(1-p)^{N-1}\cdot\frac{1\cdot 1}{2\cdot 1} - p(1-p)
= p(1-p)\left[\frac{N}{2}(1-p)^{N-2} - 1\right].
$$
Hence $C(N, 2; p) > 0 \iff \frac{N}{2}(1-p)^{N-2} > 1$. For $p = 0.05$, $\frac{N}{2}(0.95)^{N-2} > 1$ holds for ALL $N \in \{3, 4, \dots, 66\}$ (e.g. $N=4, 30, 50$), proving analytically why $K=2$ turns **strictly positive** at large $\theta$ for $N = 4, 30, 50$ — generating `ALL_POSITIVE` (e.g. $N=4, 50$ at large $\theta$) and `SINGLE_POS_TO_NEG` (e.g. $N=30, \theta=5.657$) rather than `SINGLE_NEG_TO_POS`!

---

### Proposition 5.2 (Clean Separation of Five Finite-$N$ Statements & Global Negativity Below $\theta_{\min}(p)$)
To prevent conflating distinct finite-$N$ properties (R1, R2), we separate:
1. **Global Negativity Below Continuous Tangency** *(Proved)*: Let $\theta_{\min}(p) := \inf\{\theta > 0 : \sup_{y\in\mathbb{R}}\psi(y; p, \theta) > 0\}$. Whenever $0 < \theta \le \theta_{\min}(p)$, $\psi(y; p, \theta) \le 0$ for all $y \in \mathbb{R}$ and is strictly negative on a set of positive Lebesgue measure; because $f_{Y_{(N-K:N)}}(y) > 0$ everywhere on $\mathbb{R}$, Lemma 5.1(1) proves **$\Delta_V(N, K; p, \theta) < 0$ strictly for ALL $N \ge 3$ and ALL $K \in \{2, \dots, N-1\}$** (hence `ALL_NEGATIVE`, 0 crossings). For $p = 0.05$, exact tangency yields $\theta_{\min}(0.05) = 4.24147$ at $y_{\text{tan}} = 1.33676$ (replacing PR #3's unsubstantiated `4.02`).
2. **High-SNR Terminal Sign at $K = N-1$** *(Proved in Theorem 5-V3(b–c))*: Positive for large $\theta$ if and only if $p < p^*_N$; negative for large $\theta$ if $p \ge p^*_N$.
3. **High-SNR Small-Pool Sign at $K = 2$** *(Proved in Theorem 5-V3(d))*: Positive for large $\theta$ if and only if $\frac{N}{2}(1-p)^{N-2} > 1$.
4. **Full Discrete-Grid Crossing Count** *(Characterized Exhaustively Numerically; NOT Determined by $K=N-1$ Alone)*: Even for $p < p^*_N$, the discrete sequence $\{\Delta_V(N, K)\}_{K=2}^{N-1}$ exhibits **at least five distinct exact regimes** across $(N, p, \theta)$: `ALL_NEGATIVE` (`-`), `DOUBLE_NEG_POS_NEG` (`-+-`), `SINGLE_NEG_TO_POS` (`-+`), `SINGLE_POS_TO_NEG` (`+-`), and `ALL_POSITIVE` (`+`).
5. **Existence & Uniqueness of Critical $\theta_{\text{crit}}(N, r; p)$ for Fixed $r = N - K$** *(Existence Proved when $C(N, N-r; p) > 0$ via Intermediate Value Theorem between $\theta_{\min}(p)$ and $\infty$; Global Uniqueness in $\theta$ Remains a Numerically Supported Conjecture — NOT Claimed as a Theorem)*.

---

## 2. Size-Biased Gamma Scaling: Sign-Error Correction & Explicit Downgrade (Conjecture / Numerical Scaling Law 5C, Addressing R3)

### Diagnosis of PR #3 Proof Defect (Line 272)
In PR #3 `theory-v2/rebuilt-proofs.md` line 272, the left-tail approximation of $\psi(y; p, \theta)$ near the left root $y_2^* < 0$ (where $F_Y(y_2^*) = \varepsilon_2^*$) wrote a positive leading factor multiplied by $\ln(\varepsilon_2^* / F_Y(y))$, which is **positive** when $F_Y(y) < \varepsilon_2^*$ — the **exact opposite sign** of the true left-tail behavior $\psi(y; p, \theta) < 0$ for $y < y_2^*$!

### Corrected Heuristic Asymptotic Derivation (Fixed-$\theta$ Local Linearization)
For fixed $p \in (0, 1/2)$ and large $\theta$, on the far left tail $y < 0$ where $1 - F_Y(y) = 1 - \varepsilon$ with $\varepsilon = F_Y(y) \approx (1-p)\Phi(y) \ll 1$, a direct expansion of $\mathrm{Var}(Y \mid Y > y) - \mathrm{Var}(Y)$ via truncated standard normal moments gives:
- Posterior star weight $w_1(y) = \frac{p}{1 - \varepsilon} = p + p\varepsilon + O(\varepsilon^2)$, so $w_0(y)w_1(y) - p(1-p) = p(1-2p)\varepsilon + O(\varepsilon^2)$;
- Mean shift $m_0(y) = \frac{\phi(y)}{1 - \Phi(y)} \approx \frac{\phi(y)}{1} \approx \frac{|y|\,\varepsilon}{1-p}$ (using the Mills ratio $\phi(y)/\Phi(y) \sim |y| = -y > 0$ as $y \to -\infty$, where **carefully distinguishing $y < 0$ from $|y| = -y > 0$** is critical!), so $(m_1(y) - m_0(y))^2 - \theta^2 = (\theta - m_0(y))^2 - \theta^2 = -2\theta m_0(y) + O(m_0^2) \approx -\frac{2\theta |y|}{1-p}\varepsilon$;
- Variance truncation of non-stars: $v_0(y) - 1 = y\lambda_0(y) - \lambda_0(y)^2 \approx -|y|^2 \frac{\varepsilon}{1-p}$ (strictly **negative**!).
Combining all three $O(\varepsilon)$ terms gives the **correctly signed** left-tail formula:
$$
\psi(y; p, \theta) = \varepsilon\,\Bigl[p(1-2p)\theta^2 - 2p\theta\,|y| - |y|^2 + O(1)\Bigr] + O(\varepsilon^2).
$$
Factoring the quadratic in $|y| > 0$, its positive root satisfies $|y_2^*| = \sqrt{p(1-p)}\,\theta - p\theta + O(\theta^{-1})$ (so $\psi > 0$ for $|y| < |y_2^*|$, i.e. $y > y_2^*$ / $F_Y(y) > \varepsilon_2^*$, and **$\psi < 0$ for $|y| > |y_2^*|$, i.e. $y < y_2^*$ / $F_Y(y) < \varepsilon_2^*$**!).
Expanding around $|y| = |y_2^*|$ using $|y|^2 - |y_2^*|^2 \approx 2\ln(\varepsilon_2^*/\varepsilon) = -2\ln(\varepsilon/\varepsilon_2^*)$ yields the **correctly signed** local linearization:
$$
\psi(y; p, \theta) \approx A(p, \theta)\,\varepsilon\,\ln\!\left(\frac{\varepsilon}{\varepsilon_2^*}\right),
\qquad A(p, \theta) > 0,
$$
which is strictly **negative** when $\varepsilon = F_Y(y) < \varepsilon_2^*$ and strictly **positive** when $\varepsilon > \varepsilon_2^*$!

Now let $U = N F_Y(Y_{(r:N)}) \xrightarrow{d} \mathrm{Gamma}(r, 1)$ for fixed $r = N - K \ge 1$. Formally substituting $\varepsilon = U/N$ into the integral $\mathbb{E}[\psi(Y_{(r:N)})] = 0$ produces the size-biased $\mathrm{Gamma}(r+1, 1)$ equation:
$$
\int_0^\infty u^r e^{-u}\,\ln\!\left(\frac{u}{N\varepsilon_2^*}\right)du = 0
\iff \ln(N\varepsilon_2^*) = \frac{1}{r!}\int_0^\infty u^r e^{-u}\ln u\,du = \psi_{\text{digamma}}(r+1)
\iff N\varepsilon_2^* \approx e^{\psi_{\text{digamma}}(r+1)}.
$$

### Explicit Status Downgrade (Conjecture / Numerical Scaling Law 5C)
We **explicitly downgrade** this scaling law from "Theorem" to **Conjecture & Numerical Scaling Law 5C** because converting the formal fixed-$\theta$ substitution above into a rigorous joint-limit theorem as $N \to \infty$ with $\theta = \theta(N) \to \infty$ requires three non-trivial uniform analytic estimates that are **NOT proved** in this work:
1. Uniform error control of $\psi(y; p, \theta(N)) / [A(p, \theta(N)) F_Y(y)\ln(F_Y(y)/\varepsilon_2^*)]$ over the entire random support of $Y_{(r:N)}$ in the joint regime $N\varepsilon_2^*(\theta(N)) = \Theta(1)$;
2. Uniform integrability of the weighted logarithmic extreme-order-statistic tail (including the deep left tail $U \to 0^+$ and the upper tail $U \gg 1$ where the linearization breaks down);
3. Analytic proof of local monotonicity and uniqueness of the root $\theta_{\text{crit}}(N, r; p)$ along the $r$-th branch.

Furthermore, we strictly distinguish two completely different accuracy metrics (never conflating them!):
- **Standardized Boundary Ratio**: $R_{\text{scale}}(N, r; p) := \frac{N\varepsilon_2^*(\theta_{\text{crit}})}{e^{\psi_{\text{digamma}}(r+1)}}$ (which empirically approaches $1$ within $<1\%$ for $N=500, p=0.05$);
- **Explicit $\theta_{\text{crit}}$ Inversion Approximation**: Solving the crude asymptotic inversion for $\theta_{\text{crit}}$ directly exhibits ~20% relative error at $N=100, p=0.05$ (`17.115` vs exact `14.2291`) because logarithmic errors in $\varepsilon_2^*(\theta)$ amplify slowly decaying $O(\ln\theta / \theta)$ subleading terms in $|y_2^*(\theta)|$. Both errors are reported separately across all $(r, p, N)$ in Table A2.

---

## 3. Universal Multi-Period Theorem 6A: Long-Only Momentum Strict Negativity for ALL $T \ge 2$ and ALL $L \in \{1, \dots, T-1\}$ (Addressing R4)

### Model & Statement
Consider $N \ge 3$ independent assets over $T \ge 2$ periods with Gaussian returns
$$
r_{i,t} = \mu_i + \varepsilon_{i,t}, \qquad \varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2), \quad \sigma > 0,
$$
where the cross-sectional drifts $\mu_1, \dots, \mu_N$ are i.i.d. draws from a **finite-variance log-concave distribution** $P_\mu$ (including any degenerate point mass $\mu_i \equiv \mu_0$ or Gaussian $\mathcal{N}(\bar{\mu}, \sigma_\mu^2)$), independent of $\{\varepsilon_{i,t}\}$.
Fix any pool size $K \in \{2, \dots, N-1\}$, any lookback horizon $L \in \{1, \dots, T-1\}$, and any long-only selection breadth $m \in \{1, \dots, K-1\}$. At each tradable date $t \in \{L+1, \dots, T\}$, define the lookback momentum signal $M_{i,t} := \frac{1}{L}\sum_{s=t-L}^{t-1} r_{i,s}$. On any $K$-asset pool $U$, the `LO-m` strategy equally weights the $m$ assets in $U$ with the largest $M_{i,t}$ (ties have probability $0$), yielding period-$t$ active return over the pool equal-weight benchmark:
$$
g_{\text{LO-}m, t}(U) := \frac{1}{m}\sum_{i \in U} \mathbf{1}\!\left\{M_{i,t} \text{ in Top-}m(U)\right\} r_{i,t} - \frac{1}{K}\sum_{i \in U} r_{i,t},
\qquad G_{\text{LO-}m}(U) := \frac{1}{T-L}\sum_{t=L+1}^{T} g_{\text{LO-}m, t}(U).
$$
Let $U_{EP}$ be the ex-post Top-$K$ pool ranked by total sample return $S_i := \sum_{t=1}^T r_{i,t}$ (equivalently sample mean $\bar{r}_i := S_i / T$), and let $U_{\text{ctrl}}$ be an independent uniformly random $K$-subset. Define the ex-post selection distortion $D_{\text{LO-}m} := G_{\text{LO-}m}(U_{EP}) - G_{\text{LO-}m}(U_{\text{ctrl}})$.

### Theorem 6A-Universal (Complete Zero-Gap Proof for All $T \ge 2, L \in \{1, \dots, T-1\}, 2 \le K \le N-1, 1 \le m \le K-1$)
Under the model above, for **EVERY** $T \ge 2$, **EVERY** $L \in \{1, \dots, T-1\}$, **EVERY** $2 \le K \le N-1$, and **EVERY** $1 \le m \le K-1$:
$$
\mathbb{E}\bigl[D_{\text{LO-}m}\bigr] < 0 \quad \text{(strictly)},
$$
and symmetrically $\mathbb{E}\bigl[D_{\text{LO-REV-}m}\bigr] = -\mathbb{E}\bigl[D_{\text{LO-}m}\bigr] > 0$ strictly (when `LO-REV-m` holds the Bottom-$m$ assets and $m$ is replaced symmetrically via sign inversion of $M_{i,t}$).

### Proof (Five Elementary, Self-Contained Steps)

**Step 1 (Sufficiency of Sample Means & Exact Gaussian Conditional Projection)**:
For each asset $i \in \{1, \dots, N\}$, decompose $r_{i,s} = \bar{r}_i + \eta_{i,s}$ where $\bar{r}_i = \frac{1}{T}\sum_{u=1}^T r_{i,u}$ and $\eta_{i,s} := r_{i,s} - \bar{r}_i = \varepsilon_{i,s} - \bar{\varepsilon}_i$. Because $(\varepsilon_{i,1}, \dots, \varepsilon_{i,T}) \sim \mathcal{N}(0, \sigma^2 I_T)$, the residual vector $\boldsymbol{\eta}_i = (\eta_{i,1}, \dots, \eta_{i,T})^\top$ is jointly Gaussian, **completely independent of $\bar{r}_i$** (and of $\mu_i$), with mean $0$ and exact covariance
$$
\mathrm{Var}(\eta_{i,s}) = \left(1 - \frac{1}{T}\right)\sigma^2, \qquad \mathrm{Cov}(\eta_{i,s}, \eta_{i,u}) = -\frac{1}{T}\sigma^2 \quad (s \neq u).
$$
Fix any tradable date $t \in \{L+1, \dots, T\}$, and define the lookback mean residual $\bar{\eta}_{i,t} := \frac{1}{L}\sum_{s=t-L}^{t-1} \eta_{i,s}$, so that $M_{i,t} = \bar{r}_i + \bar{\eta}_{i,t}$. Direct computation yields
$$
\mathrm{Var}(\bar{\eta}_{i,t})
= \frac{1}{L^2}\left[L\left(1 - \frac{1}{T}\right) + L(L-1)\left(-\frac{1}{T}\right)\right]\sigma^2
= \frac{T - L}{TL}\,\sigma^2 =: \tau_{T,L}^2 > 0,
$$
and because $t \notin \{t-L, \dots, t-1\}$,
$$
\mathrm{Cov}(\eta_{i,t}, \bar{\eta}_{i,t}) = \frac{1}{L}\sum_{s=t-L}^{t-1} \mathrm{Cov}(\eta_{i,t}, \eta_{i,s}) = -\frac{1}{T}\sigma^2.
$$
Hence the exact bivariate Gaussian linear projection of $\eta_{i,t}$ onto $\bar{\eta}_{i,t}$ has regression slope
$$
\beta_{T,L} := \frac{\mathrm{Cov}(\eta_{i,t}, \bar{\eta}_{i,t})}{\mathrm{Var}(\bar{\eta}_{i,t})} = \frac{-1/T}{(T-L)/(TL)} = -\frac{L}{T - L},
$$
producing the orthogonal decomposition
$$
\eta_{i,t} = -\frac{L}{T-L}\,\bar{\eta}_{i,t} + \xi_{i,t}, \qquad \xi_{i,t} \perp\!\!\!\perp \bigl(\bar{\eta}_{i,t}, \bar{\mathbf{r}}\bigr), \quad \mathbb{E}[\xi_{i,t}] = 0.
$$
Substituting $\bar{\eta}_{i,t} = M_{i,t} - \bar{r}_i$ gives
$$
r_{i,t} = \bar{r}_i + \eta_{i,t} = \frac{T}{T-L}\,\bar{r}_i - \frac{L}{T-L}\,M_{i,t} + \xi_{i,t}.
$$

**Step 2 (Exact Evaluation of Conditional Active Return $\Phi_{K,m,T,L}(\bar{\mathbf{r}})$)**:
Since assets are independent across $i$, conditioning on $\bar{\mathbf{r}} = (\bar{r}_1, \dots, \bar{r}_N)$ leaves $\mathbf{M}_t = (M_{i,t})_{i \in U} \sim \mathcal{N}(\bar{\mathbf{r}}_U, \tau_{T,L}^2 I_K)$ independent of $\boldsymbol{\xi}_t = (\xi_{i,t})_{i \in U}$. Moreover, both $U_{EP}$ and $U_{\text{ctrl}}$ are measurable with respect to $(\bar{\mathbf{r}}, \text{independent randomization})$, so conditioning on $(U, \bar{\mathbf{r}}_U = \mathbf{x})$ with $\mathbf{x} = (x_1, \dots, x_K) \in \mathbb{R}^K$ is identical for every $t \in \{L+1, \dots, T\}$. Letting $I_i := \mathbf{1}\{M_i \text{ in Top-}m(\mathbf{M})\}$ (measurable w.r.t. $\mathbf{M}$ alone, independent of $\boldsymbol{\xi}$), we have $\mathbb{E}[I_i \xi_i \mid \mathbf{x}] = \mathbb{E}[I_i \mid \mathbf{x}]\mathbb{E}[\xi_i] = 0$, and therefore
$$
\Phi_{K,m,T,L}(\mathbf{x}) := \mathbb{E}\bigl[g_{\text{LO-}m, t}(U) \mid \bar{\mathbf{r}}_U = \mathbf{x}\bigr]
= \frac{T}{T-L}\sum_{i=1}^K x_i \frac{p_i(\mathbf{x})}{m} - \frac{L}{T-L}\,F_{T,L}(\mathbf{x}) - \frac{1}{K}\sum_{i=1}^K x_i,
$$
where $p_i(\mathbf{x}) := \mathbb{P}(M_i \text{ in Top-}m(\mathbf{M}) \mid \mathbf{x})$ and
$$
F_{T,L}(\mathbf{x}) := \mathbb{E}\!\left[\frac{1}{m}\sum_{r=K-m+1}^{K} M_{(r:K)} \,\Big|\, \mathbf{x}\right]
= \mathbb{E}\!\left[\max_{S \subset [K], |S|=m} \frac{1}{m}\sum_{i \in S} (x_i + \tau_{T,L} Z_i)\right].
$$
Because $\mathbf{x} \mapsto \max_{|S|=m}\frac{1}{m}\sum_{i\in S}(x_i + \tau_{T,L} Z_i)$ is convex, globally $1$-Lipschitz in $\ell_1$, and differentiable a.e. with unique maximizer a.s. (Gaussian ties have probability $0$), dominated convergence gives
$$
\frac{\partial F_{T,L}}{\partial x_i}(\mathbf{x}) = \frac{p_i(\mathbf{x})}{m}, \qquad \sum_{i=1}^K \frac{p_i(\mathbf{x})}{m} = 1.
$$

**Step 3 (Explicit Codimension-1 Boundary-Density Surface Integral for Off-Diagonal Hessian $H_{ik} < 0$)**:
Write $p_i(\mathbf{x})$ explicitly by conditioning on $M_i = u$:
$$
p_i(\mathbf{x}) = \int_{-\infty}^{\infty} \phi_{\tau}(u - x_i)\,\mathbb{P}\!\left(\#\{j \neq i : M_j > u\} \le m - 1\right) du,
$$
where $\tau := \tau_{T,L} > 0$ and $\phi_{\tau}(z) := \frac{1}{\tau\sqrt{2\pi}}e^{-z^2/(2\tau^2)}$. Fix $k \neq i$, and split the event $\{\#\{j \neq i : M_j > u\} \le m - 1\}$ according to whether $M_k > u$ or $M_k \le u$:
$$
\mathbb{P}\!\left(\#\{j \neq i : M_j > u\} \le m - 1\right)
= \mathbb{P}\!\left(N_{-ik}(u) \le m - 2\right) + \bigl(1 - \bar{\Phi}_{\tau}(u - x_k)\bigr)\,\mathbb{P}\!\left(N_{-ik}(u) = m - 1\right),
$$
where $N_{-ik}(u) := \#\{j \notin \{i, k\} : M_j > u\}$ is independent of $(M_i, M_k)$ and $\bar{\Phi}_{\tau}(u - x_k) := \mathbb{P}(M_k > u) = \Phi\!\left(\frac{x_k - u}{\tau}\right)$ satisfies $\frac{\partial}{\partial x_k}\bigl(1 - \bar{\Phi}_{\tau}(u - x_k)\bigr) = -\phi_{\tau}(u - x_k)$. Since $\phi_{\tau}(u - x_i)\phi_{\tau}(u - x_k) \le \frac{1}{2\pi\tau^2}\phi_{\tau}(u - x_i)$ is integrable uniformly on compact sets of $x_k$, differentiating under the integral sign yields the **exact codimension-1 tie-boundary surface integral**:
$$
H_{ik}(\mathbf{x}) := \frac{\partial^2 F_{T,L}}{\partial x_i \partial x_k}(\mathbf{x}) = \frac{1}{m}\frac{\partial p_i}{\partial x_k}(\mathbf{x})
= -\frac{1}{m}\int_{-\infty}^{\infty} \phi_{\tau}(u - x_i)\,\phi_{\tau}(u - x_k)\,\mathbb{P}\!\left(N_{-ik}(u) = m - 1\right) du < 0.
$$
Because $1 \le m \le K - 1$ implies $0 \le m - 1 \le K - 2 = |[K]\setminus\{i,k\}|$ and every independent Gaussian $M_j$ ($j \notin \{i,k\}$) has strictly positive tail probabilities $0 < \mathbb{P}(M_j > u) < 1$ for every $u \in \mathbb{R}$, the integrand is strictly positive everywhere on $\mathbb{R}$, proving $H_{ik}(\mathbf{x}) < 0$ strictly for ALL $i \neq k$ and ALL $\mathbf{x} \in \mathbb{R}^K$! Moreover, translation invariance $F_{T,L}(\mathbf{x} + c\mathbf{1}) = F_{T,L}(\mathbf{x}) + c$ implies $\sum_{k=1}^K H_{ik}(\mathbf{x}) = 0$, so $H_{ii}(\mathbf{x}) = -\sum_{k \neq i} H_{ik}(\mathbf{x}) > 0$.

**Step 4 (Exact Cancellation to Coefficient $1$ in Every Pairwise Spacing Derivative)**:
By permutation symmetry of $\Phi_{K,m,T,L}$, assume $x_1 \le x_2 \le \dots \le x_K$ and reparameterize by the minimum $x_1$ and nonnegative spacings $d_j := x_{j+1} - x_j \ge 0$ ($j = 1, \dots, K-1$), so $x_k = x_1 + \sum_{j=1}^{k-1} d_j$. Translation invariance yields $\partial \Phi / \partial x_1 \equiv 0$. For each $j \in \{1, \dots, K-1\}$, differentiating w.r.t. $d_j$ applies the directional derivative $\sum_{k=j+1}^K \frac{\partial}{\partial x_k}$:
$$
\begin{aligned}
\frac{\partial \Phi_{K,m,T,L}}{\partial d_j}
&= \frac{T}{T-L}\sum_{k=j+1}^K \frac{p_k}{m} + \frac{T}{T-L}\sum_{i=1}^K x_i \sum_{k=j+1}^K H_{ik} - \frac{L}{T-L}\sum_{k=j+1}^K \frac{p_k}{m} - \frac{K-j}{K} \\
&= \underbrace{\left(\frac{T}{T-L} - \frac{L}{T-L}\right)}_{=\,1}\sum_{k=j+1}^K \frac{p_k}{m} - \frac{K-j}{K} + \frac{T}{T-L}\sum_{i=1}^K x_i \sum_{k=j+1}^K H_{ik}.
\end{aligned}
$$
Now rewrite the Hessian double sum using symmetry $H_{ik} = H_{ki}$ and row-sum zero $\sum_{k=1}^K H_{ik} = 0$:
$$
\begin{aligned}
\sum_{i=1}^K x_i \sum_{k=j+1}^K H_{ik}
&= \sum_{i=1}^j \sum_{k=j+1}^K x_i H_{ik} + \sum_{i=j+1}^K x_i \left(-\sum_{k=1}^j H_{ik}\right)
= \sum_{i=1}^j \sum_{k=j+1}^K (x_k - x_i)\bigl(-H_{ik}(\mathbf{x})\bigr).
\end{aligned}
$$
Therefore, for EVERY $T \ge 2$, EVERY $L \in \{1,\dots,T-1\}$, and EVERY $j \in \{1,\dots,K-1\}$:
$$
\frac{\partial \Phi_{K,m,T,L}}{\partial d_j}(\mathbf{x})
= \left[\sum_{k=j+1}^K \frac{p_k(\mathbf{x})}{m} - \frac{K-j}{K}\right]
+ \frac{T}{T-L}\sum_{i=1}^j \sum_{k=j+1}^K (x_k - x_i)\bigl(-H_{ik}(\mathbf{x})\bigr).
$$
Check the sign of both brackets:
- First bracket: since $x_1 \le \dots \le x_K$, coupling $M_r = x_r + \tau Z_r$ shows $p_1(\mathbf{x}) \le \dots \le p_K(\mathbf{x})$, with strict inequality $p_1 < p_K$ whenever $x_1 < x_K$. By Chebyshev's sum inequality, $\frac{1}{K-j}\sum_{k=j+1}^K \frac{p_k}{m} \ge \frac{1}{K}\sum_{k=1}^K \frac{p_k}{m} = \frac{1}{K}$, hence the first bracket is $\ge 0$ (strictly $> 0$ whenever $x_1 < x_K$).
- Second bracket: since $x_k \ge x_i$ for $k > j \ge i$ and $-H_{ik}(\mathbf{x}) > 0$ strictly by Step 3, every term is $\ge 0$ (strictly $> 0$ whenever $x_K > x_1$).

Thus $\frac{\partial \Phi_{K,m,T,L}}{\partial d_j}(\mathbf{x}) > 0$ strictly on the open cone $\{x_1 < \dots < x_K\}$!

**Step 5 (Log-Concave Hazard-Rate Contraction Coupling)**:
Since $\mu_i$ has a finite-variance log-concave law and $\bar{\varepsilon}_i \sim \mathcal{N}(0, \sigma^2/T)$ is strictly log-concave, their convolution $\bar{r}_i = \mu_i + \bar{\varepsilon}_i$ has a smooth strictly log-concave density $f_{\bar{r}}$ on $\mathbb{R}$ (Prékopa 1973), which implies a **strictly increasing hazard rate** $h_{\bar{r}}(x) := f_{\bar{r}}(x) / (1 - F_{\bar{r}}(x))$ on $\mathbb{R}$ (Bagnoli & Bergstrom 2005, Theorem 1).
Condition on the $(N-K)$-th order statistic $\bar{r}_{(N-K:N)} = m_0 \in \mathbb{R}$. Given $\bar{r}_{(N-K:N)} = m_0$, the $K$ sample means in $U_{EP}$ are i.i.d. draws from the left-truncated law $F_{m_0}(y) := \frac{F_{\bar{r}}(y) - F_{\bar{r}}(m_0)}{1 - F_{\bar{r}}(m_0)}$ ($y > m_0$). Couple $K$ i.i.d. control draws $X_1, \dots, X_K \stackrel{\text{i.i.d.}}{\sim} F_{\bar{r}}$ to $K$ i.i.d. truncated draws $Y_i := g_{m_0}(X_i)$ via the strictly increasing quantile map
$$
g_{m_0}(x) := F_{m_0}^{-1}\bigl(F_{\bar{r}}(x)\bigr) = F_{\bar{r}}^{-1}\!\Bigl(1 - \bigl(1 - F_{\bar{r}}(m_0)\bigr)\bigl(1 - F_{\bar{r}}(x)\bigr)\Bigr).
$$
Because $g_{m_0}(x) > x$ for every $x \in \mathbb{R}$ and $h_{\bar{r}}$ is strictly increasing, differentiating gives
$$
g'_{m_0}(x) = \frac{(1 - F_{\bar{r}}(m_0)) f_{\bar{r}}(x)}{f_{\bar{r}}(g_{m_0}(x))} = \frac{h_{\bar{r}}(x)}{h_{\bar{r}}(g_{m_0}(x))} \in (0, 1) \qquad \forall x \in \mathbb{R}.
$$
Hence for ordered draws $X_{(1)} < \dots < X_{(K)}$ (strict a.s.) and $Y_{(k)} = g_{m_0}(X_{(k)})$, the Mean Value Theorem gives **strict contraction of every spacing**:
$$
Y_{(j+1)} - Y_{(j)} = g_{m_0}(X_{(j+1)}) - g_{m_0}(X_{(j)}) < X_{(j+1)} - X_{(j)} \qquad \forall j \in \{1, \dots, K-1\} \text{ a.s.}
$$
By Step 4 (strict spacing monotonicity of $\Phi_{K,m,T,L}$), $\Phi_{K,m,T,L}(\mathbf{Y}) < \Phi_{K,m,T,L}(\mathbf{X})$ almost surely. Integrating over $m_0 = \bar{r}_{(N-K:N)}$ and averaging over $t = L+1, \dots, T$ yields
$$
\mathbb{E}\bigl[D_{\text{LO-}m}\bigr] = \mathbb{E}\bigl[\Phi_{K,m,T,L}(\bar{\mathbf{r}}_{U_{EP}}) - \Phi_{K,m,T,L}(\bar{\mathbf{r}}_{U_{\text{ctrl}}})\bigr] < 0. \qquad \square
$$

> **Remark on Generality**: This resolves the major open problem left by PR #3 (which only proved $T=2, L=1$). Notice that the exact same Gaussian conditional projection fails if returns are heteroskedastic across assets ($\sigma_i$ varies across $i$), which is precisely why heteroskedasticity breaks homoskedastic symmetry and enables the rank-reversal phenomena analyzed next!

---

## 4. Heteroskedastic IVOL, Odd- vs Even-$K$ Arcsin Effect, and Rebuilt Rank-Reversal Theory (Propositions 6B-V3 & 6C-V3, Addressing R4)

### Proposition 6B-V3 (Corrected Threshold Scaling, Volatility Floor, and Tradable History for IVOL)
Let $T \ge 3$ and volatility estimation window $L_{\text{vol}} \in \{2, \dots, T-1\}$ (so sample standard deviation $\hat{\sigma}_{i,t} := \max\!\bigl(\epsilon_v, \sqrt{\frac{1}{L_{\text{vol}}-1}\sum_{s=t-L_{\text{vol}}}^{t-1}(r_{i,s} - \bar{r}_{i,t})^2}\bigr)$ with floor $\epsilon_v > 0$ is well-defined on tradable dates $t \in \{L_{\text{vol}}+1, \dots, T\}$). Let $r_{i,t} = \mu_i + \sigma_i z_{i,t}$ with $z_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$, non-degenerate bounded $\sigma_i \in [\sigma_{\min}, \sigma_{\max}]$ ($\sigma_{\min} > \epsilon_v > 0$), and $\mu_i = \mu_0 + \gamma \sigma_i$.

1. **Exact Threshold Scaling Correction**: If ex-post Top-$K$ screening selects assets with total sample return $S_i = \sum_{t=1}^T r_{i,t} > m_0$, then on sample-mean scale the truncation threshold is $\bar{r}_i > m_0 / T$ (NOT $m_0$!), so the conditional mean of $\bar{r}_i$ given $(\sigma_i, S_i > m_0)$ is
   $$
   \mathbb{E}\bigl[\bar{r}_i \mid \sigma_i, S_i > m_0\bigr]
   = \mu_0 + \gamma \sigma_i + \frac{\sigma_i}{\sqrt{T}}\,\lambda\!\left(\frac{(m_0 / T) - \mu_0 - \gamma \sigma_i}{\sigma_i / \sqrt{T}}\right),
   $$
   where $\lambda(z) = \phi(z)/(1-\Phi(z))$ is the inverse Mills ratio.
2. **Exact Zero-Slope Symmetry and Local Linear Response for `IVOL`**: Because $w^{\text{IVOL}}_{i,t}(U) = \hat{\sigma}_{i,t}^{-1} / \sum_{j\in U}\hat{\sigma}_{j,t}^{-1}$ depends on $(\varepsilon_{i,t-L_{\text{vol}}},\dots,\varepsilon_{i,t-1})$ ONLY through within-window sample variance $\hat{\sigma}_{i,t}^2$, which is **independent of $\bar{r}_i$ only when $L_{\text{vol}}$ is disjoint from future $\bar{r}_i$** — wait: CAREFUL! Let us check the exact dependence between $\hat{\sigma}_{i,t}$ and $S_i$!
   - By Basu's Theorem / Cochran's Theorem, for ANY asset $i$ with Gaussian i.i.d. returns $r_{i,1}, \dots, r_{i,T}$, the full-sample mean $\bar{r}_i = S_i/T$ is **statistically independent of the ENTIRE vector of residuals** $\boldsymbol{\eta}_i = (r_{i,1}-\bar{r}_i, \dots, r_{i,T}-\bar{r}_i)$!
   - And the rolling sample variance $\hat{\sigma}_{i,t}^2 = \frac{1}{L_{\text{vol}}-1}\sum_{s=t-L_{\text{vol}}}^{t-1}(r_{i,s} - \bar{r}_{i,t})^2 = \frac{1}{L_{\text{vol}}-1}\sum_{s=t-L_{\text{vol}}}^{t-1}(\eta_{i,s} - \bar{\eta}_{i,t})^2$ is a **measurable function solely of $\boldsymbol{\eta}_i$**!
   - Furthermore, $\hat{\sigma}_{i,t}^2$ is an **even** function of $\boldsymbol{\eta}_i$ ($\hat{\sigma}_{i,t}^2(-\boldsymbol{\eta}_i) = \hat{\sigma}_{i,t}^2(\boldsymbol{\eta}_i)$), whereas $\eta_{i,t}$ is an **odd** function of $\boldsymbol{\eta}_i$ with $\boldsymbol{\eta}_i \stackrel{d}{=} -\boldsymbol{\eta}_i$!
   - Therefore, conditional on $(\boldsymbol{\sigma}_U, \bar{\mathbf{r}}_U)$, $\mathbb{E}[w^{\text{IVOL}}_{i,t}(U)\,\eta_{i,t} \mid \boldsymbol{\sigma}_U, \bar{\mathbf{r}}_U] \equiv \mathbf{0}$ **IDENTICALLY** for EVERY $T \ge 3$ and EVERY $L_{\text{vol}} \in \{2, \dots, T-1\}$!!
   - Hence, for ANY pool $U$ (both $U_{\text{ctrl}}$ and $U_{EP}$!), the exact conditional active return of `IVOL` is purely a cross-sectional covariance between inverse-volatility weight and sample mean:
     $$
     \mathbb{E}\bigl[G_{\text{IVOL}}(U) \mid \boldsymbol{\sigma}_U, \bar{\mathbf{r}}_U\bigr]
     = \sum_{i \in U} \left(\mathbb{E}\bigl[w^{\text{IVOL}}_{i,t}(U) \mid \boldsymbol{\sigma}_U\bigr] - \frac{1}{K}\right)\bar{r}_i!
     $$
   Look how clean and exact that is! From this exact identity:
   - On $U_{\text{ctrl}}$: $\mathbb{E}[\bar{r}_i \mid \sigma_i] = \mu_0 + \gamma\sigma_i$, so
     $$
     \mathbb{E}\bigl[G_{\text{IVOL}}(U_{\text{ctrl}})\bigr] = \gamma\,\mathbb{E}\!\left[\sum_{i \in U_{\text{ctrl}}}\left(w^{\text{IVOL}}_{i,t} - \frac{1}{K}\right)\sigma_i\right] =: -\gamma\,\kappa_{\text{ctrl}},
     $$
     where $\kappa_{\text{ctrl}} > 0$ strictly (since $w^{\text{IVOL}}_{i,t}$ is stochastically decreasing in $\sigma_i$ for non-degenerate bounded $\sigma_i > \epsilon_v$). Thus $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] > 0$ for $\gamma < 0$ and $= 0$ at $\gamma = 0$.
   - On $U_{EP}$ at $\gamma = 0$: $\mathbb{E}[\bar{r}_i \mid \sigma_i, S_i > m_0] = \mu_0 + \frac{\sigma_i}{\sqrt{T}}\lambda\!\left(\frac{m_0/T - \mu_0}{\sigma_i/\sqrt{T}}\right)$. Setting $z := (m_0/T - \mu_0)/(\sigma_i/\sqrt{T})$, direct differentiation w.r.t. $\sigma_i > 0$ gives
     $$
     \frac{\partial}{\partial \sigma_i}\!\left[\frac{\sigma_i}{\sqrt{T}}\lambda(z)\right]
     = \frac{1}{\sqrt{T}}\bigl[\lambda(z) - z\lambda'(z)\bigr]
     = \frac{\lambda(z)}{\sqrt{T}}\Bigl[\underbrace{1 + z\lambda(z) - \lambda(z)^2}_{=\,\mathrm{Var}(Z\mid Z>z)\,>\,0} + \bigl(\lambda(z) - z\bigr)^2\Bigr] > 0
     \qquad \forall z \in \mathbb{R},
     $$
     since $\lambda'(z) = \lambda(z)(\lambda(z) - z)$ and $(1 + z\lambda - \lambda^2) + (\lambda - z)^2 = 1 - z\lambda + z^2 = 1 - z(\lambda - z)$ identically!
   Therefore, at $\gamma = 0$, $\mathbb{E}[\bar{r}_i \mid \sigma_i, S_i > m_0]$ is strictly increasing in $\sigma_i$ for EVERY threshold $m_0 \in \mathbb{R}$, while $\mathbb{E}[w^{\text{IVOL}}_{i,t} \mid \boldsymbol{\sigma}_U]$ is strictly decreasing in $\sigma_i$, proving by Chebyshev's covariance inequality:
   $$
   \mathbb{E}\bigl[G_{\text{IVOL}}(U_{EP})\bigr]\Big|_{\gamma=0} < 0 = \mathbb{E}\bigl[G_{\text{IVOL}}(U_{\text{ctrl}})\bigr]\Big|_{\gamma=0}
   \implies \mathbb{E}\bigl[D_{\text{IVOL}}\bigr]\Big|_{\gamma=0} < 0 \quad \text{strictly for ALL } T \ge 3,\; L_{\text{vol}} \in \{2,\dots,T-1\}! \qquad \square
   $$

---

### Proposition 6C-V3 (Exact Odd- vs Even-$K$ Arcsin Effect & Rebuilt Non-Mirrored Rank Reversal)

**(a) Odd-$K$ First-Order `arcsin` Effect vs Even-$K$ Exact Symmetry for `LO-REV`** *(Addressing Referee R4 Counterexample)*:
Let $K = 3, m = 1$ (holding the single asset with the lowest lookback signal $M_{i,t}$) with $\mu_i = \mu_0 + \gamma \sigma_i$ and non-degenerate bounded $\sigma_i > 0$. At $\gamma = 0$, the lookback signals on $U_{\text{ctrl}}$ are independent zero-mean Gaussians $M_i \sim \mathcal{N}(0, \sigma_i^2/L)$, and the exact probability that asset $i$ is the minimum is the bivariate normal quadrant probability (Referee R4):
$$
P_i(\boldsymbol{\sigma}) = \mathbb{P}\!\left(M_i - M_j < 0,\; M_i - M_k < 0\right)
= \frac{1}{4} + \frac{1}{2\pi}\arcsin\!\left(\frac{\sigma_i^2}{\sqrt{(\sigma_i^2 + \sigma_j^2)(\sigma_i^2 + \sigma_k^2)}}\right),
$$
which is **strictly increasing in $\sigma_i$**! Consequently, the first-order $\gamma$-derivative of control-pool `LO-REV` active return at $\gamma = 0$ is
$$
\left.\frac{\partial}{\partial \gamma}\mathbb{E}\bigl[G_{\text{LO-REV}}(U_{\text{ctrl}})\bigr]\right|_{\gamma=0}
= \mathbb{E}\!\left[\sum_{i=1}^3 \left(P_i(\boldsymbol{\sigma}) - \frac{1}{3}\right)\sigma_i\right] > 0 \quad \text{(strictly)}.
$$
Thus PR #3's assertion that $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = O(\gamma^2)$ is **FALSE for odd $K$ with $m \neq K/2$** (specifically $K = 3, m = 1$ has a strictly positive $O(\gamma)$ slope, making $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] < 0$ for small $\gamma < 0$!).

By contrast, for **every even $K = 2m$** ($m = K/2$), sign-flip symmetry $\mathbf{M} \stackrel{d}{=} -\mathbf{M}$ at $\gamma = 0$ maps the Bottom-$m$ set bijectively onto the Top-$m$ set (its exact complement!), forcing
$$
P_i(\text{Bottom-}m \mid \boldsymbol{\sigma}, \gamma=0) \equiv \frac{1}{2} \qquad \forall i \in \{1,\dots,K\},\; \forall \boldsymbol{\sigma} \in \mathbb{R}_+^K,
$$
so the first-order $\gamma$-derivative of $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})]$ vanishes **identically** for all even $K = 2m$! (And for `L-REV`, $\mathbb{E}[G_{\text{L-REV}}(U_{\text{ctrl}})] = -\frac{K-1}{K}\gamma^2\mathrm{Var}(\sigma_i)$ is **exactly** $O(\gamma^2)$ for EVERY $K \ge 2$, both even and odd!)

**(b) Unconditionally Proved Strict Non-Mirrored Rank Reversal on Common Tradable Dates ($T \ge 3, L_{\text{vol}} \in \{2,\dots,T-1\}, L \in \{1,\dots,T-1\}$)**:
Under the heteroskedastic Gaussian model of Proposition 6B-V3 with ANY non-degenerate bounded volatility distribution $\sigma_i \in [\sigma_{\min}, \sigma_{\max}]$ ($\sigma_{\min} > \epsilon_v > 0$), for EVERY $2 \le K \le N-1$ (even or odd), there exists $\gamma_0 > 0$ such that for all $\gamma \in (-\gamma_0, 0)$:
1. **`IVOL` vs `EW` Strict Rank Reversal** *(Unconditionally Proved)*:
   $$
   \mathbb{E}\bigl[G_{\text{IVOL}}(U_{\text{ctrl}})\bigr] > 0 = \mathbb{E}\bigl[G_{\text{EW}}(U_{\text{ctrl}})\bigr],
   \qquad \text{while}\qquad
   \mathbb{E}\bigl[G_{\text{IVOL}}(U_{EP})\bigr] < 0 = \mathbb{E}\bigl[G_{\text{EW}}(U_{EP})\bigr].
   $$
2. **`IVOL` vs `L-REV` Strict Rank Reversal** *(Unconditionally Proved for ALL $2 \le K \le N-1$, Even and Odd!)*:
   $$
   \mathbb{E}\bigl[G_{\text{IVOL}}(U_{\text{ctrl}})\bigr] > \mathbb{E}\bigl[G_{\text{L-REV}}(U_{\text{ctrl}})\bigr],
   \qquad \text{while}\qquad
   \mathbb{E}\bigl[G_{\text{IVOL}}(U_{EP})\bigr] < \mathbb{E}\bigl[G_{\text{L-REV}}(U_{EP})\bigr].
   $$

*Proof of (b)*:
- **For `IVOL vs EW`**: Proposition 6B-V3 gives $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = -\gamma\kappa_{\text{ctrl}} > 0$ for all $\gamma < 0$, while at $\gamma = 0$, $\mathbb{E}[G_{\text{IVOL}}(U_{EP})]\big|_{\gamma=0} < 0$. By continuity of $\gamma \mapsto \mathbb{E}[G_{\text{IVOL}}(U_{EP})]$ (dominated convergence on bounded $\sigma_i$), there exists $\gamma_1 > 0$ such that $\mathbb{E}[G_{\text{IVOL}}(U_{EP})] < 0$ for all $\gamma \in (-\gamma_1, 0)$.
- **For `IVOL vs L-REV`**: On $U_{\text{ctrl}}$, for EVERY $\gamma < 0$:
  $$
  \mathbb{E}\bigl[G_{\text{IVOL}}(U_{\text{ctrl}})\bigr] = -\gamma\kappa_{\text{ctrl}} > 0 > -\frac{K-1}{K}\gamma^2\mathrm{Var}(\sigma_i) = \mathbb{E}\bigl[G_{\text{L-REV}}(U_{\text{ctrl}})\bigr].
  $$
  On $U_{EP}$ at $\gamma = 0$, decomposing $r_{i,s} = \bar{r}_i + \eta_{i,s}$ per asset (with $\mathrm{Cov}(\bar{\eta}_{i,t}, \eta_{i,t} \mid \sigma_i) = -\sigma_i^2 / T$ independent of $\bar{\mathbf{r}}_U$) gives the exact conditional active return of `L-REV = -L-MOM`:
  $$
  \mathbb{E}\bigl[g_{\text{L-REV}, t}(U) \mid \boldsymbol{\sigma}_U, \bar{\mathbf{r}}_U\bigr]
  = \frac{K-1}{K}\left[\frac{1}{T}\left(\frac{1}{K}\sum_{i \in U} \sigma_i^2\right) - s^2(\bar{\mathbf{r}}_U)\right].
  $$
  Condition on the $(N-K)$-th order statistic threshold $\bar{r}_{(N-K:N)} = c$ (setting $X := \bar{r} - \mu_0$ and $c_0 := c - \mu_0$, so $X \mid \sigma \sim \mathcal{N}(0, \sigma^2/T)$). Because the $K$ kept pairs $(\sigma_i, X_i)$ are i.i.d. draws from $\mathcal{L}(\sigma, X \mid X > c_0)$ and $s^2$ is unbiased for $K \ge 2$,
  $$
  \mathbb{E}\!\left[\frac{1}{K}\sum_{i \in U_{EP}}\frac{\sigma_i^2}{T} - s^2(\bar{\mathbf{r}}_{U_{EP}}) \,\Big|\, \bar{r}_{(N-K:N)} = c\right]
  = \mathbb{E}\!\left[\frac{\sigma^2}{T} \,\Big|\, X > c_0\right] - \mathrm{Var}(X \mid X > c_0).
  $$
  For any normal $X \mid \sigma \sim \mathcal{N}(0, v)$ with $v = \sigma^2 / T$, exact integration by parts gives $\mathbb{E}[X^2 \mid v, X > c_0] = v + c_0\,\mathbb{E}[X \mid v, X > c_0]$. Taking expectation over $v \mid X > c_0$ and subtracting $(\mathbb{E}[X \mid X > c_0])^2$ yields the **exact scale-mixture identity**:
  $$
  \mathbb{E}\!\left[\frac{\sigma^2}{T} \,\Big|\, X > c_0\right] - \mathrm{Var}(X \mid X > c_0)
  = \mathbb{E}[X \mid X > c_0]\cdot \mathbb{E}[X - c_0 \mid X > c_0] > 0 \qquad \forall c_0 \in \mathbb{R}!
  $$
  Both factors are strictly positive for EVERY $c_0 \in \mathbb{R}$ (the first because $\mathbb{E}[X \mid v, X > c_0] = \sqrt{v}\,\lambda(c_0/\sqrt{v}) > 0$; the second because $X > c_0$ strictly a.s.). Integrating over $c = \bar{r}_{(N-K:N)}$ yields
  $$
  \mathbb{E}\bigl[G_{\text{L-REV}}(U_{EP})\bigr]\Big|_{\gamma=0} > 0 > \mathbb{E}\bigl[G_{\text{IVOL}}(U_{EP})\bigr]\Big|_{\gamma=0} \qquad \text{(unconditionally and strictly!)}.
  $$
  By continuity in $\gamma$, there exists $\gamma_2 > 0$ such that $\mathbb{E}[G_{\text{IVOL}}(U_{EP})] < \mathbb{E}[G_{\text{L-REV}}(U_{EP})]$ for all $\gamma \in (-\gamma_2, 0)$. Setting $\gamma_0 = \min(\gamma_1, \gamma_2) > 0$ completes the proof. $\square$

**(c) Conditional Continuity Corollary for `IVOL` vs `LO-REV`** *(Explicitly Conditional)*:
For `IVOL` vs `LO-REV` under heteroskedasticity ($T \ge 3, L_{\text{vol}} \in \{2,\dots,T-1\}$), on $U_{\text{ctrl}}$:
- For **even $K = 2m$**, $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = O(\gamma^2)$ while $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = -\gamma\kappa_{\text{ctrl}} > 0$ for $\gamma < 0$, so `IVOL` strictly beats `LO-REV` on $U_{\text{ctrl}}$ for all sufficiently small $\gamma < 0$;
- For **odd $K$ ($m < K/2$)**, by Part (a), $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = c_{\text{rev}}\gamma + O(\gamma^2) < 0 < -\gamma\kappa_{\text{ctrl}} = \mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})]$ for small $\gamma < 0$, so `IVOL` STILL strictly beats `LO-REV` on $U_{\text{ctrl}}$ for all sufficiently small $\gamma < 0$ (in fact with an even LARGER gap $(\kappa_{\text{ctrl}} + c_{\text{rev}})|\gamma|$)!
Therefore, **IF** the zero-slope ex-post starting-gap condition
$$
\text{(H0):}\qquad \mathbb{E}\bigl[G_{\text{LO-REV}}(U_{EP}) - G_{\text{IVOL}}(U_{EP})\bigr]\Big|_{\gamma=0} > 0
$$
holds, then by continuity in $\gamma$, there exists $\gamma_0 > 0$ such that strict rank reversal (`IVOL > LO-REV` on $U_{\text{ctrl}}$ AND `IVOL < LO-REV` on $U_{EP}$) holds for all $\gamma \in (-\gamma_0, 0)$. Because (H0) is proved unconditionally under homoskedasticity (Theorem 6A-Universal) and verified numerically across heteroskedastic volatility spreads, but NOT proved analytically for arbitrary extreme volatility dispersion, `IVOL vs LO-REV` under heteroskedasticity is stated strictly as a **Conditional Continuity Corollary** under (H0).

---

## 5. Lower-Bounded, Upper-Unbounded Lognormal Simple-Return Extension (Proposition 7-V3)
Under compound lognormal returns $1 + R_{i,t} = \exp(x_{i,t})$ with $x_{i,t} \sim \mathcal{N}(\nu_i, \sigma_i^2)$ (so simple returns $R_{i,t} \in (-1, \infty)$ are **lower-bounded at $-1$ and upper-unbounded**, correcting PR #3's "bounded" phrasing):
- Under **Equal Arithmetic Mean** ($\mathbb{E}[R_{i,t}] = e^{\nu_i + \sigma_i^2/2} - 1 \equiv \mu_0$), compound wealth $\prod_{t=1}^T(1+R_{i,t}) = \exp(\sum_t x_{i,t})$ has log-mean $T(\ln(1+\mu_0) - \sigma_i^2/2)$ which decreases linearly with $\sigma_i^2$ (Jensen drag), while its log-variance grows linearly with $T\sigma_i^2$. Hence for large $T$, compound ex-post Top-$K$ screening selects **lower-volatility** assets (`Delta_vol < 0`), flipping the sign of volatility selection relative to additive sum screening!
- Under **Equal Log Mean** ($\nu_i \equiv \nu_0$), arithmetic mean $e^{\nu_0 + \sigma_i^2/2} - 1$ increases strictly with $\sigma_i^2$, so ex-post Top-$K$ screening selects **higher-volatility** assets AND induces a positive return-volatility slope $\gamma_{\text{eff}} > 0$, flipping the sign of `IVOL` active return difference!
These are two **distinct** model-constructed sign-flip mechanisms occurring under different parameterizations; empirical KF49 tables provide real-market comparison points but cannot causally identify a single mechanism.
