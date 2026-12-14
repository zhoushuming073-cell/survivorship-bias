# 事后选池对动态量化策略的有限样本交互偏差：双穿零消失律、多头迁移与行业实证审计

**作者**：量化金融与计量经济学研究项目组（v2 独立复核与有限样本理论修订稿）  
**日期**：2026 年 12 月 14 日  
**研究代码与可复现归档**：`github.com/zhoushuming073-cell/survivorship-bias`（分支 `research/finite-sample-audit`）

---

> **中文摘要**  
> 在量化策略回测中，研究者常试图在事后选出的历史赢家资产池内，以“策略收益减去同池等权基准收益”来抵消选池造成的前视水平偏移。本文针对该同池比较框架的核心有限样本问题展开严格理论与数值研究：**在有限资产总数 $N$ 与真实可选的整数池规模 $K \in \{2,\dots,N-1\}$ 下，事后选池对线性相对强弱动量（`L-MOM`）的交互偏差 $D_{\text{L-MOM}}$ 何时出现第二次内部变号？该相变能否迁移至可实施的纯多头策略（`LO-MOM`、`LO-TOPQ`）？**  
> 本文取得四项经独立审计与高精度数值交叉核验的结论：第一，重建一般恒负理论边界，严格区分一般对数凹漂移的恒负性（定理 2A-i）与高斯漂移专属闭式/极限性质（定理 2A-ii），并以指数漂移反例证明一般对数凹下交互偏差可在 $T \to \infty$ 时以 $O(1/T)$ 消失；同时以两资产交换耦合补全带波动率下限截断的随机分母逆波动率策略（`IVOL`）负偏证明（命题 6B-V2），并分立打破对照池平局后的非镜像严格排序翻转（命题 6C）。第二，修正稀疏两点超级明星混合的截断方差三项分解（补全此前遗漏的组间均值差收缩项，将大信噪比第二零点修正为 $u_2^* \sim \theta(\sqrt{p(1-p)}-p)$），进而导出固定剔除数 $r = N-K$ 下的**有限 $N$ 第二次变号消失定律**（定理 5B）：固定 $N$ 与 $p$ 存在有限信噪比上界 $\theta_{\text{crit,2nd}}(N, p)$，其一阶渐近服从尺寸偏置标度律 $N\cdot\varepsilon_2^*(\theta_{\text{crit}}, p) \sim \exp(\psi(r+1))$（对 $r=1$ 为 $1.5262$，在 $N=500$ 处精确度达 $99.72\%$）。50 位十进制精度 `mpmath` 与独立种子自适应蒙特卡洛核验表明，在基准参数 $N=100, p=0.05, m=0.20, \sigma=0.05$ 下，$T=12$（$\theta=13.86 < 14.23$）的第二次内部变号仅在最后一个整数对 $K=98 \to 99$（$+0.0287 \to -0.0078\text{ bp/期}$）勉强存活，而资产数减半至 $N=50$ 或提高至 $\theta=15.0$ 后即彻底消失，揭示 $N\to\infty$ 与 $\theta\to\infty$ 极限不可交换。第三，将线性与可实施多头策略彻底分离：利用高斯平滑最大函数的包络定理与严格对数凹危险率收缩耦合，将 $T=2, L=1$ 的纯多头动量严格恒负定理从 $K=2$ 推广至**任意 $2 \le K < N$（含奇偶 $K$）及任意持仓数 $m \in \{1,\dots,K-1\}$**（定理 6A-General）；在强信号超级明星混合（$m=1.0, \theta=28.28$）下，由于权重封顶令多头漂移杠杆仅线性增长，线性 `L-MOM`（$K=99: +2.90\text{ bp}$）与顶四分位 `LO-TOPQ`（$+6.65\text{ bp}$）均丧失第二次变号，但半池多头 `LO-MOM` 反而强烈保留第二次变号（$-3.58\text{ bp}$）。第四，全面重估 Kenneth French 49 行业组合（1969–2026）：更正既有报告关于 Holm 校正“零显著”的事实错误（原表实有 35/1,080 行 $p_{\text{Holm}}<0.05$，3 行通过 900 行全局 Holm），并建立三层不确定性框架与已知真值覆盖率校准——当由固定事后池条件块自助（Tier 2，6/80 组不跨零）升级为整张面板同步块重抽并重新选池的无条件自助（Tier 3）时，95% 区间中位宽度放大 $1.45\times$ 且 **0/80 组排除零**；配对滚动形成期与合法有界对数正态复利模型（命题 7）进一步表明，异方差 Jensen 波动率拖累（$-\frac{1}{2}\sigma_i^2$）可令复利与加总选池在 `IVOL` 上产生方向翻转。
>
> **关键词**：事后选池；同池等权基准；有限样本双穿零；次序统计量尺寸偏置；纯多头动量；选择后三层推断  
> **JEL 分类**：C12, C15, G11, G12

> **Abstract**  
> Quantitative backtests frequently subtract the within-pool equal-weighted benchmark return from a dynamic strategy return in an attempt to neutralize look-ahead level bias caused by ex-post asset pool selection. Focusing on finite-sample integer pool sizes $K \in \{2,\dots,N-1\}$ out of $N$ assets, this paper answers two central questions: **When does the ex-post selection interaction bias $D_{\text{L-MOM}}$ for linear relative-strength momentum exhibit a second internal sign crossing on a finite integer grid? And how does this phenomenon migrate to implementable long-only momentum rules (`LO-MOM`, `LO-TOPQ`)?**  
> First, we rebuild the theoretical impossibility boundaries, cleanly separating strict negativity under general log-concave drifts (Theorem 2A-i) from Gaussian-specific closed forms and non-vanishing $T\to\infty$ limits (Theorem 2A-ii) via an exact exponential-drift counterexample whose bias vanishes at rate $O(1/T)$. We also complete the random-denominator inverse-volatility (`IVOL`) proof with arbitrary volatility floor via two-asset exchange coupling (Proposition 6B-V2) and separate strict non-mirrored rank reversal under a mild low-volatility anomaly (Proposition 6C). Second, we correct the truncated two-point superstar mixture variance expansion by restoring the omitted between-group mean-gap shrinkage term, yielding $u_2^* \sim \theta(\sqrt{p(1-p)}-p)$, and establish the **Finite-$N$ Second-Crossing Extinction Law** (Theorem 5B): for any fixed $N$ and sparsity $p$, there exists a finite upper threshold $\theta_{\text{crit,2nd}}(N,p)$ governed by the size-biased $\mathrm{Gamma}(r+1,1)$ scaling law $N\cdot\varepsilon_2^*(\theta_{\text{crit}},p) \sim \exp(\psi(r+1))$ ($1.5262$ for $r=N-K=1$, verified to $99.72\%$ accuracy at $N=500$). Cross-checked via 50-digit `mpmath` quadrature and independent adaptive Monte Carlo, the benchmark $N=100, T=12$ ($\theta=13.86 < 14.23$) retains its second crossing only at the final integer pair $K=98\to 99$ ($+0.0287 \to -0.0078$ bp/period), whereas shrinking to $N=50$ or raising $\theta$ to $15.0$ completely extinguishes it, proving non-commutativity of $N\to\infty$ and $\theta\to\infty$. Third, we separate linear from implementable long-only rules: using an envelope representation and log-concave hazard-rate contraction coupling, we extend strict negativity at $T=2, L=1$ from $K=2$ to all $2\le K<N$ and all holding counts $m\in\{1,\dots,K-1\}$ (Theorem 6A-General); under strong superstar signals ($\theta=28.28$), weight capping causes `LO-MOM` to retain a strong second crossing ($-3.58$ bp at $K=99$) even after both `L-MOM` ($+2.90$ bp) and `LO-TOPQ` ($+6.65$ bp) extinguish. Fourth, auditing Kenneth French 49 industry portfolios (1969–2026) corrects a prior factual error on Holm multiplicity (35/1,080 rows are Holm-significant under conditional NW inference, 3 survive global Holm over 900 non-$K=49$ tests), demonstrates that unconditional joint-panel block bootstrap with Top-$K$ re-selection (Tier 3) widens 95% CIs by a median factor of $1.45\times$ so that 0/80 full-sample specifications exclude zero, and explains the divergence between compound and arithmetic-sum selection via Jensen volatility drag in a bounded lognormal return model (Proposition 7).
>
> **Keywords**: Ex-post universe selection; Within-pool equal-weight benchmark; Finite-sample double zero-crossing; Size-biased order statistics; Long-only momentum; Post-selection three-tier inference

---

## 1. 引言与核心科学问题

实务与学术界在评估横截面量化投资策略（动量、反转、低波动等）时，经常在事后筛选出的资产池 $U_{EP}$（例如期末存续股票、历史表现优异的行业或当前指数成分股回填池）上开展回测。一种极具诱惑力的纠偏直觉（如 Daniel, Sornette & Woehrmann 2008/2009 第 5.2 节提出的同库随机组合基准思想）认为：既然事后选池同时抬高了资产池内所有资产的平均收益，只要用策略收益减去**同一有偏池内的同频再平衡等权组合收益** $G_s(U_{EP}) := R_s(U_{EP}) - R_{\text{EW}}(U_{EP})$，即可抵消水平偏差、还原策略真实超额能力。

然而，当策略本身依赖历史收益信号动态调仓时，事后选池不仅改变收益一阶水平，还通过全期总收益条件化深刻改写池内资产的时间残差协方差与截面方差结构，从而导致同池相对收益与事前无偏随机同规模池 $U_{\text{ctrl}}$ 之间出现系统性**交互偏差** $D_s := G_s(U_{EP}) - G_s(U_{\text{ctrl}}) \neq 0$。既有理论已表明，在同方差高斯随机效应与对数凹漂移下，线性相对强弱动量（`L-MOM`）的交互偏差普遍恒负，否定了“提高跨资产漂移离散度可令 $D_{\text{L-MOM}}$ 翻正”的早期直觉；但一旦打破对数凹性（引入稀疏“超级明星”两点混合分布），连续大总体极限 $N\to\infty$ 下 $D_{\text{L-MOM}}$ 关于选池比例 $q = K/N$ 可呈现“负 $\to$ 正 $\to$ 负 $\to 0$”的双穿零非单调相变。

这一连续极限结果引出了本文聚焦的核心科学问题：
1. **有限样本离散化与第二次变号存活边界**：在真实可投资的**有限资产总数 $N$** 与**离散整数池规模 $K \in \{2,\dots,N-1\}$** 上（其中 $K=N$ 属结构性零，不可计入内部穿越），连续极限预言的第二次变号何时依然存活、何时彻底消失？连续极限 $N\to\infty$ 与高信噪比极限 $\theta \to \infty$ 是否可交换？
2. **向可实施纯多头策略的迁移与分化**：线性 `L-MOM` 允许无约束卖空与杠杆随截面离散度二次放大，而实务中大量组合为全额投资、无杠杆、等权持有前 $m$ 只资产的纯多头排序动量（如半池 `LO-MOM` 与顶四分位 `LO-TOPQ`）。对数凹下的恒负性能否从 $K=2$ 推广至一般 $K$？稀疏明星混合下的双穿零相变在可实施多头策略上如何迁移或分化？
3. **恒负边界与行业实证推断的独立再审计**：对既有关于一般对数凹极限、随机分母逆波动率（`IVOL`）证明及 Kenneth French 49 行业公开数据多重检验与不确定性评估的结论进行零信任独立复核，剥离过度外推、纠正事实错误并界定真实市场外部有效性边界。

本文在工作包 A–E 框架下完成全流程独立代码审计（零共享慢速参考实现与全量 $\binom{N}{K}$ 枚举）、数学定理从头重建、50 位十进制精度 `mpmath` 数值积分基准、自适应停止规则配对蒙特卡洛与三层行业实证推断。正文聚焦上述核心主线；全部定理完整证明、反例明细、PR #2 逐表复现差异与 15 项主张审计登记表收录于附录及独立工程目录。

---

## 2. 统一框架、估计对象与恒负理论边界重建

### 2.1 生成结构与统一估计对象

设总体包含 $N \ge 2$ 只资产，在离散期 $t=1,\dots,T$（$T \ge 2$）上的简单收益服从条件高斯面板：
$$r_{i,t} = \mu_i + \sigma_i \varepsilon_{i,t}, \qquad \varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1) \perp\!\!\!\perp (\mu_i, \sigma_i), \qquad \mathbb{P}(\sigma_i > 0)=1,\; \mathbb{E}[\mu_i^2], \mathbb{E}[\sigma_i^2] < \infty.$$
记资产 $i$ 的全期总收益与期均收益为 $S_i = \sum_{t=1}^T r_{i,t}$、$\bar{r}_i = S_i/T$，时间去均值残差为 $\eta_{i,t} = r_{i,t} - \bar{r}_i$。全期 Top-$K$ 事后池定义为 $U_{EP} := \{i : S_i > S_{(N-K)}\}$（$2 \le K \le N-1$；$K=N$ 为全总体）。策略权重 $w_{i,t}(U)$ 严格可测于截至 $t-1$ 期的历史信息 $\mathcal{F}_{t-1}(U)$，选池前视信息**仅**通过集合 $U_{EP}$ 进入。

统一估计对象严格区分为：
- **同池主动收益均值（样本值）**：$G_s(U) := \frac{1}{T_{\text{eval}}}\sum_{t} (R_{s,t}(U) - R_{\text{EW},t}(U))$，其中 $R_{\text{EW},t}(U) = \frac{1}{|U|}\sum_{i\in U} r_{i,t}$；
- **交互偏差（样本值）**：$D_s := G_s(U_{EP}) - G_s(U_{\text{ctrl}})$，其中 $U_{\text{ctrl}}$ 为同规模 $K$ 的事前均匀随机子池；
- **推断量分列**：下文严格区分单条历史样本点估计、无条件总体期望 $\mathbb{E}[D_s]$、条件期望 $\mathbb{E}[\cdot\mid U_{EP}]$、样本排序翻转率与总体期望严格排序翻转（明确排除对照池打平情形）。

### 2.2 正交分解与恒负边界的精确剥离

由条件高斯正交分解（引理 1：$\boldsymbol{\eta}_i \perp\!\!\!\perp S_i \mid (\mu_i,\sigma_i)$ 且对任意 $t\neq s$ 有 $\mathbb{E}[\eta_{i,t}\eta_{i,s}\mid\boldsymbol{\sigma}] = -\sigma_i^2/T$）与次序统计量条件截断独立性（引理 2），对任意期限 $T \ge 2$ 与任意回看窗口 $L \in \{1,\dots,T-1\}$，线性相对强弱动量 `L-MOM`（主动权重 $w_{i,t}^{\text{act}} = \frac{1}{K}(\bar{r}_{i,t-L:t-1} - \bar{\bar{r}}_{U,t-L:t-1})$）满足精确分解（**定理 1**）：
$$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\Bigl[\bigl(\mathbb{E}[s^2_{\bar{r}}(U_{EP})] - \mathrm{Var}(\bar{r}_1)\bigr) - \frac{1}{T}\bigl(\mathbb{E}[\overline{\sigma^2}(U_{EP})] - \mathbb{E}[\sigma_1^2]\bigr)\Bigr].$$
该式表明 $\mathbb{E}[D_{\text{L-MOM}}]$ 与回看窗口 $L$ 严格无关，在同方差下完全由总收益截面方差的截断变化决定。

本轮独立审计发现，上一轮研究摘要曾将高斯漂移专属闭式公式及“$T\to\infty$ 永不消失、随 $\sigma_\mu^2$ 线性发散”错挂于“任意对数凹漂移”。现通过**定理 2A 的严格拆分**与**指数漂移反例（反例 1B）**彻底廓清边界（完整证明见 `theory-v2/rebuilt-proofs.md`）：

- **定理 2A-i（一般对数凹漂移恒负）**：同方差 $\sigma_i \equiv \sigma > 0$ 且 $\mu_i$ 服从任意有限方差对数凹测度（含退化 $\sigma_\mu=0$）时，因对数凹测度与高斯卷积保持严格对数凹性、左截断方差严格收缩，故对所有 $2 \le K \le N-1$ 严格有 $\mathbb{E}[D_{\text{L-MOM}}] < 0$（$K=N$ 时为 $0$）。
- **反例 1B（指数漂移 $T\to\infty$ 消失与 $\sigma_\mu$ 有界性）**：取对数凹指数漂移 $\mu_i \sim \mathrm{Exp}(\sigma_\mu)$，标准化总收益服从指数修正高斯分布（EMG），其精确闭合导数恒等式 $\alpha f_Y'(t) + f_Y(t) = \phi(t)$（$\alpha = \sqrt{T}\sigma_\mu/\sigma$）与指数无记忆性蕴含 $\lim_{\alpha\to\infty}\Delta_V^{\text{EMG}} = -1$。因此在 $N=20, K=5, \sigma=0.05, \sigma_\mu=0.05$ 下，随 $T$ 从 `2` 增至 `1000`，精确积分给出 $\mathbb{E}[D_{\text{L-MOM}}]$ 由 `-9.7920 bp` 单调衰减至 `-0.0200 bp`（精确按 $-0.8\sigma^2/T = O(1/T) \to 0$ 消失！），且固定 $T=2$ 时随 $\sigma_\mu \to \infty$ 有界收敛至 `-10.0000 bp` 而非发散至 $-\infty$。
- **定理 2A-ii（高斯漂移专属闭式与极限）**：仅当 $\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$ 时，有闭式 $\mathbb{E}[D_{\text{L-MOM}}] = -\frac{K-1}{K}(1-\kappa_{N,K})(\sigma_\mu^2 + \sigma^2/T) < 0$，其中 $\kappa_{N,K} \in (0,1)$ 为标准正态 Top-$K$ 截断方差收缩因子；此时才具有随 $\sigma_\mu^2$ 线性更负与固定 $\sigma_\mu>0$ 下 $T\to\infty$ 永不消失的性质，彻底证伪原 P0 猜想 `P1-MFP`。
- **定理 2B（常数漂移 + 任意有限二阶矩异方差恒负）**：在 $\mu_i \equiv \mu_0$ 与任意满足 $\mathbb{E}[\sigma_i^2]<\infty, \mathbb{P}(\sigma_i>0)=1$ 的截面波动率分布下，由对称混合截断正态 Stein 恒等式导出 $\mathrm{Var}(\bar{r}\mid\bar{r}>m_0) - \frac{1}{T}\mathbb{E}[\sigma^2\mid\bar{r}>m_0] = -\mathbb{E}[\bar{r}\mid\bar{r}>m_0](\mathbb{E}[\bar{r}\mid\bar{r}>m_0]-m_0) < 0$（对一切正负有限 $m_0$ 均严格为负），从而 $\mathbb{E}[D_{\text{L-MOM}}] < 0$ 普遍成立。
- **定理 3 与定理 4A/4B 辨析**：高斯模型下真正过零的是事后池自身主动收益 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})]$，唯一正零点 $\sigma_{\mu,EP}^* = \sigma\sqrt{(1-\kappa_{N,K})/(T\kappa_{N,K})}$（$T\to\infty$ 时按 $O(T^{-1/2})$ 收缩，若 $\sigma_\mu = c/\sqrt{T}$ 则保持非退化）。固定阈值选池 $U_c = \{S_i > c\}$ 在剔除退化池 $\{K_c<2\}$ 后，独立总体对照（4A）与同面板随机 $K_c$ 子池对照（4B）对应**两个合法但不同的估计对象**：精确 $N=3, T=2, \sigma=1, a=0.5$ 手算例给出 $\theta_{4A} = -0.190773$、$\mathbb{E}[G^{(4B)}_{\text{ctrl}}] = +0.022576$、$\theta_{4B} = -0.213349$（差幅 $11.83\%$，与 30 万次独立模拟吻合），研究设计应明确标定估计目标而不混用。

---

## 3. 核心新理论：有限资产数 $N$ 下的双穿零消失标度律

### 3.1 稀疏超级明星混合的三项截断方差修正（定理 5-V2）

在稀疏两点超级明星混合模型 **M2b** 中，设 $\mu_i = \mu_0 + m B_i$（$B_i \sim \mathrm{Bernoulli}(p)$，$p \in (0, 1/2)$，$m > 0$），同方差 $\sigma_i \equiv \sigma > 0$。引入无量纲信噪比 $\theta := \sqrt{T}m/\sigma$ 与标准化变量 $Y_i \sim (1-p)\mathcal{N}(0,1) + p\mathcal{N}(\theta,1)$，定理 1 将任意 $(T, L, m, \sigma)$ 规约至唯一的无量纲函数 $\Delta_V(N, K; p, \theta)$：
$$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\frac{\sigma^2}{T}\Delta_V(N, K; p, \theta), \qquad \Delta_V(N, K; p, \theta) = \mathbb{E}_{M = Y_{(N-K)}}\bigl[\psi(M; p, \theta)\bigr].$$
其中连续极限截断方差增量 $\psi(y; p, \theta) := \mathrm{Var}(Y\mid Y>y) - \mathrm{Var}(Y)$ 满足**精确三项分解**：
$$\psi(y; p, \theta) = \underbrace{-\bigl((1-\tilde{p})\delta(y) + \tilde{p}\delta(y-\theta)\bigr)}_{\text{(I) 组内压缩 } < 0} \;+\; \underbrace{\bigl(\tilde{p}(1-\tilde{p}) - p(1-p)\bigr)\theta^2}_{\text{(II) 组间权重扩张}} \;+\; \underbrace{\tilde{p}(1-\tilde{p})\Delta_\lambda(y)\bigl(2\theta + \Delta_\lambda(y)\bigr)}_{\text{(III) 组间均值差收缩 } < 0},$$
其中 $\Delta_\lambda(y) = \lambda_{\mathrm{M}}(y-\theta) - \lambda_{\mathrm{M}}(y) \in (-\theta, 0)$。本轮审计发现，上一轮推导在宽池左尾 $y = -u \to -\infty$（$\epsilon := F_Y(-u) \sim (1-p)\Phi(-u)$）展开时遗漏了第 (III) 项 $-2p(1-p)\theta\lambda_{\mathrm{M}}(-u) \sim -2p(1-p)\theta u\Phi(-u)$，该项与第 (I) 项同阶。补全全部三项后得到：
$$\psi(-u; p, \theta) = (1-p)\Phi(-u)\Bigl[-u^2 - 2p\theta u + p(1-2p)\theta^2 + O(1)\Bigr].$$
令方括号为零，得修正后的大 $\theta$ 第二零点精确标度：
$$u_2^*(\theta, p) \sim c(p)\,\theta, \qquad c(p) := \sqrt{p(1-p)} - p > 0.$$
以 $p=0.05$ 为例，$c(0.05) = 0.1679$，而原漏项公式 $\sqrt{p(1-2p)} = 0.2121$ 高估 $u_2^*$ 达 $26\%$，导致指数级低估尾概率 $\varepsilon_2^* = F_Y(-u_2^*)$ 逾 **6 倍**（$\theta=30$ 时精确 $u_2^* = 4.9228$，三项修正预测 $5.0383$，误差仅 $2.3\%$）。

### 3.2 固定 $r = N-K$ 宽池边界与有限 $N$ 消失定律（定理 5B）

在连续极限 $N\to\infty$ 下，只要 $\theta > \theta_{\min}(p)$（$p=0.05$ 时约 $4.02$），总存在第二连续零点 $q_2^* = 1 - \varepsilon_2^* < 1$。但 $\varepsilon_2^*(\theta, p) \approx (1-p)\Phi(-c(p)\theta)$ 随 $\theta$ 按 $\exp(-\frac{1}{2}c(p)^2\theta^2)$ **超指数衰减**。在有限资产数 $N$ 下，最宽非退化整数池为 $K = N-1$（$r = N-K = 1$）。

**定理 5B（有限 $N$ 第二次变号消失定律与尺寸偏置标度律）**：固定 $p \in (0, 1/2)$ 与剔除资产数 $r = N-K \ge 1$：
1. **极限不可交换性**：对任意固定有限 $N \ge 3$，存在有限临界信噪比 $\theta_{\text{crit,2nd}}(N, p) < \infty$，使当 $\theta > \theta_{\text{crit,2nd}}(N, p)$ 时连 $K=N-1$ 都严格满足 $\Delta_V(N, N-1; p, \theta) > 0$，第二次内部变号在有限整数网格上彻底消失。
2. **$\mathrm{Gamma}(r+1,1)$ 尺寸偏置标度律**：大 $N$ 固定 $r$ 下，次序统计量满足 $U_r := NF_Y(Y_{(r)}) \xrightarrow{d} \mathrm{Gamma}(r, 1)$。由于 $\psi(Y_{(r)})$ 前导项带有因子 $F_Y(Y_{(r)}) = U_r/N$，该因子对 $\mathrm{Gamma}(r, 1)$ 施加一次**尺寸偏置**（转向 $\mathrm{Gamma}(r+1, 1)$），从而一阶消失条件精确为：
   $$N\cdot \varepsilon_2^*\bigl(\theta_{\text{crit}}(N, p; r),\, p\bigr) \;\sim\; \exp\!\bigl(\psi_{\text{digamma}}(r+1)\bigr),$$
   对 $r=1$（$K=N-1$）为 $e^{1-\gamma_{\text{Euler}}} = \mathbf{1.526205}$，反解即得临界信噪比仅以极慢的 $\sqrt{2\ln N}$ 增长：
   $$\theta_{\text{crit,2nd}}(N, p) \approx \frac{\sqrt{2\ln\bigl((1-p)N / 1.5262\bigr)}}{\sqrt{p(1-p)} - p}.$$

### 3.3 高精度数值积分、50 位 `mpmath` 与自适应 MC 验证

我们构建了零共享代码的无消减对数域 64 点复合 Gauss–Legendre 一维积分引擎（`src/finite_n_exact.py`），并以 50 位十进制精度 `mpmath` 对 18 个关键边界点独立交叉核验，最大绝对误差仅 **$1.36 \times 10^{-12}$**（全部 18/18 远优于 $10^{-10}$ 容限，`c3_mpmath_cross_check.csv`）。图 1、图 2 与表 1、表 2 汇报了核心验证结果：

![图1：原E3参数全整数网格精确积分、宽池放大与独立自适应MC验证](../results-v2/figures/fig1_finite_n_exact_and_mc.png)
<div class="fig-caption">图 1：(a) 原 E3 参数（N=100, p=0.05, m=0.20, σ=0.05）下 T=2 与 T=12 的全整数网格 K=2..99 精确曲线、连续极限虚线及独立种子自适应配对 MC（±1.96 SE）；(b) 按剔除资产数 r=N−K 放大的宽池边界，展示 N=100, T=12 在 r=1 (K=99) 勉强保留 −0.0078 bp，而 N=50, T=12 在 r=1 (K=49) 已升至 +0.0439 bp（第二次变号彻底消失）。</div>

**表 1：有限 $N$ 精确一维积分与独立种子自适应配对蒙特卡洛（`seed=20261241`）核验**（源自 `results-v2/tables/c4_mc_wide_pool_verification.csv`）

| 场景 | 池规模 K | 精确积分 (bp/期) | 独立MC均值 ± SE (bp/期) | 重复次数 B | 95% 区间符号判定 | 与精确值 z 差 |
|---|---:|---:|---:|---:|---|---:|
| N=100, T=2 (θ=5.66) | 6 | -1.4228 | -1.2984 ± 0.1555 | 60,000 | 严格为负 (−) | +0.80 |
| N=100, T=2 (θ=5.66) | 7 | +3.2369 | +3.4331 ± 0.1814 | 40,000 | 严格为正 (+) | +1.08 |
| N=100, T=2 (θ=5.66) | 15 | +14.6822 | +14.8565 ± 0.1132 | 40,000 | 严格为正 (+) | +1.54 |
| N=100, T=2 (θ=5.66) | 49 | +0.0196 | +0.0112 ± 0.0154 | 400,000 | 跨零不确定 | -0.54 |
| N=100, T=2 (θ=5.66) | 50 | -0.2087 | -0.2198 ± 0.0239 | 160,000 | 严格为负 (−) | -0.46 |
| N=100, T=2 (θ=5.66) | 99 | -0.6860 | -0.6805 ± 0.0047 | 40,000 | 严格为负 (−) | +1.15 |
| N=100, T=12 (θ=13.86) | 4 | -0.4866 | -0.5598 ± 0.0707 | 360,000 | 严格为负 (−) | -1.03 |
| N=100, T=12 (θ=13.86) | 5 | +8.2095 | +8.1346 ± 0.2225 | 40,000 | 严格为正 (+) | -0.34 |
| N=100, T=12 (θ=13.86) | 95 | +0.2467 | +0.2502 ± 0.0093 | 40,000 | 严格为正 (+) | +0.38 |
| N=100, T=12 (θ=13.86) | 98 | +0.0287 | +0.0250 ± 0.0030 | 140,000 | 严格为正 (+) | -1.23 |
| N=100, T=12 (θ=13.86) | 99 | -0.0078 | -0.0082 ± 0.0025 | 100,000 | 严格为负 (−) | -0.14 |
| N=100, T=12 (θ=13.86) | 100 | +0.0000 | +0.0000 ± 0.0000 | 0 | 结构性零 (K=N) | +0.00 |
| N=50, T=12 (已消失) | 48 | +0.1759 | +0.1801 ± 0.0115 | 40,000 | 严格为正 (+) | +0.36 |
| N=50, T=12 (已消失) | 49 | +0.0439 | +0.0404 ± 0.0050 | 100,000 | 严格为正 (+) | -0.69 |
| N=50, T=12 (已消失) | 50 | +0.0000 | +0.0000 ± 0.0000 | 0 | 结构性零 (K=N) | +0.00 |

表 1 与图 2 精确解开了上一轮 E3 的悬案：
1. 在原参数 $N=100, T=12$（$\theta = 13.8564$）下，由于 $\theta$ 仅比临界消失阈值 $\theta_{\text{crit,2nd}}(100, 0.05) = \mathbf{14.2291}$ 低 `0.37`，第二次内部变号恰好在**最后一个整数对 $K=98 \to 99$** 勉强存活（$+0.0287 \to -0.0078\text{ bp}$，50 位 `mpmath` 差值 $2.15 \times 10^{-15}$；独立 10 万次自适应 MC 实测 $-0.0082 \pm 0.0025\text{ bp}$，$t=-3.21$，$z=-0.14$）。上一轮 E3 网格止于 $K=95$（$+0.25\text{ bp}$），因此完全错过了该末位穿越。
2. 一旦资产池减半至 $N=50$（$\theta_{\text{crit}} = 12.7628 < 13.8564$），$K=49$ 升至 $+0.0439\text{ bp}$（MC $+0.0404 \pm 0.0050\text{ bp}$），且因期望明星数 $Np=2.5$ 过小连 $K=2$ 亦为正（$\Delta_V=+4.1613$），整个整数网格 $K=2..49$ 零次内部变号；而在 $N=100, \theta=15.0$ 或 $N=500, \theta=20.0$ 下，首次变号保留而第二次变号彻底消失（仅 1 次内部变号）。
3. 如表 2 与图 2(b) 所示，定理 5B 的尺寸偏置比值 $N\cdot\varepsilon_2^*(\theta_{\text{crit}}) / \exp(\psi(r+1))$ 在 $r \in \{1, 2, 3, 5\}$ 上随 $N$ 由 $30$ 增至 $500$ 单调收敛至 $1.000$（$N=500$ 时达 `0.9964–0.9972`，误差 $< 0.36\%$）。

![图2：有限N三机制相图与定理5B尺寸偏置标度律收敛验证](../results-v2/figures/fig2_extinction_phase_and_scaling.png)
<div class="fig-caption">图 2：(a) p=0.05 下的有限 N 三机制相图（区域 I 全负、区域 II 双穿零存活、区域 III 第二变号在有限网格消失），标注临界曲线 θ_crit(N; r) 与基准实测点；(b) 定理 5B 尺寸偏置标度律在 r=1, 2, 3, 5 上的精确收敛验证。</div>

**表 2：固定剔除数 $r = N-K$ 临界消失信噪比与 $\mathrm{Gamma}(r+1,1)$ 尺寸偏置标度律核验（$p=0.05$）**（源自 `results-v2/tables/c2b_fixed_r_extinction_boundary.csv`）

| 剔除数 r=N−K | 资产数 N | 临界消失信噪比 θ_crit | 对应 ε₂*(θ_crit) | N·ε₂*(θ_crit) | 理论常数 exp(ψ(r+1)) | 实测/理论比值 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 30 | 11.6408 | 4.8629e-02 | 1.4589 | 1.5262 | 0.9559 |
| 1 | 50 | 12.7628 | 2.9620e-02 | 1.4810 | 1.5262 | 0.9704 |
| 1 | 100 | 14.2291 | 1.5008e-02 | 1.5008 | 1.5262 | 0.9834 |
| 1 | 200 | 15.6254 | 7.5648e-03 | 1.5130 | 1.5262 | 0.9913 |
| 1 | 500 | 17.3634 | 3.0437e-03 | 1.5219 | 1.5262 | 0.9972 |
| 2 | 100 | 13.1570 | 2.4763e-02 | 2.4763 | 2.5163 | 0.9841 |
| 2 | 500 | 16.4259 | 5.0152e-03 | 2.5076 | 2.5163 | 0.9966 |
| 5 | 100 | 11.3845 | 5.4312e-02 | 5.4312 | 5.5075 | 0.9861 |
| 5 | 500 | 14.8769 | 1.0975e-02 | 5.4876 | 5.5075 | 0.9964 |

---

## 4. 向可实施纯多头策略与非镜像策略的迁移与分化

### 4.1 定理 6A-General：将两期纯多头 `LO-m` 严格恒负从 $K=2$ 推广至一般 $K$

实务中可实施的排序多头动量策略（无杠杆、无卖空，在池内等权持有过去收益最高的 $m$ 只资产，其中半池多头 `LO-MOM` 取 $m = \lfloor K/2 \rfloor$，顶四分位 `LO-TOPQ` 取 $m = \max(1, \lfloor K/4 \rfloor)$）是非线性秩统计量，绝不能直接套用线性 `L-MOM` 的方差公式。本轮取得关键解析突破（完整证明见 `theory-v2/rebuilt-proofs.md` 第五节）：

**定理 6A-General（两期一般 $K$、一般持仓数 $m$ 的纯多头严格恒负定理）**：在 $T=2, L=1$、同方差高斯冲击与**任意有限方差对数凹漂移**（含 M0、M1 与全部 M2a）下，对**任意 $2 \le K \le N-1$（同时覆盖奇数与偶数 $K$）及任意持仓数 $m \in \{1, \dots, K-1\}$**，均有 $\mathbb{E}[D_{\text{LO-}m}] < 0$ 严格成立。

**证明核心机理（两步）**：① 引入高斯平滑最大函数 $F(\mathbf{s}) := \mathbb{E}[\max_{w \in \Delta_{K,m}} w^\top(\mathbf{s}-\boldsymbol{\Delta})]$，由包络定理得条件主动收益 $\Phi_{K,m}(\mathbf{s}) = \mathbf{s}^\top \nabla F(\mathbf{s}) - \frac{1}{2}F(\mathbf{s}) - \frac{1}{2}\bar{s}$，利用非对角黑塞元素 $H_{ik} = \frac{1}{m}\frac{\partial p_k}{\partial s_i} < 0$ 严格证得 $\Phi_{K,m}$ 对每一个递增相邻间距 $d_j = s_{j+1}-s_j$ 均满足 $\frac{\partial \Phi_{K,m}}{\partial d_j} > 0$；② 构造单调分位数耦合 $Y_j = g_{m_0}(X_j) := \bar{F}_S^{-1}(\bar{F}_S(m_0)\bar{F}_S(X_j))$，因严格对数凹密度危险率 $h_S$ 严格递增，故 $g_{m_0}'(x) = h_S(x)/h_S(g_{m_0}(x)) \in (0, 1)$ 逐点严格压缩全部相邻间距，进而 $\Phi_{K,m}(\mathbf{Y}_{(\cdot)}) < \Phi_{K,m}(\mathbf{X}_{(\cdot)})$ 几乎必然成立。独立 63 组跨 M0/M1/指数漂移、奇偶 $K \in \{2,3,4,5,10,15,25\}$ 与多组 $m$ 的数值验证（`c6_general_k_lom_t2_verification.csv`）呈现 **63/63 严格为负**（$t \in [-200.2, -25.6]$）。同时必须诚实注明：**$T \ge 3$ 的一般 $K$ 多头解析证明目前仍属开放问题**（见附录开放问题 OP-1）。

### 4.2 稀疏超级明星混合下的相变分化：为何强信号下 `LO-MOM` 反较 `L-MOM` 更易保留第二次变号？

在稀疏超级明星混合 M2b 中，将线性 `L-MOM` 与可实施多头 `LO-MOM`、`LO-TOPQ` 彻底分列比较，发现了极具实践意义的**反向分化机制**（图 3 与表 3）：

![图3：宽池区线性L-MOM与可实施多头LO-MOM、LO-TOPQ的相变分化](../results-v2/figures/fig3_lomom_vs_lmom_migration.png)
<div class="fig-caption">图 3：(a) 原 E3 T=12 (θ=13.86) 宽池区 K=70..100 对比：LO-MOM 在 K=95..99 呈现清晰负值（−1.55 至 −0.87 bp），L-MOM 仅在 K=99 出现极微弱 −0.008 bp，而 LO-TOPQ 保持严格正值（+0.54 bp）；(b) 强信号反例（N=100, T=2, m=1.0, θ=28.28）：L-MOM (+2.90 bp) 与 LO-TOPQ (+6.65 bp) 均已丧失第二次变号，唯独半池多头 LO-MOM 强存活（−3.58 bp）。</div>

**表 3：线性 `L-MOM` 与可实施多头 `LO-MOM`/`LO-TOPQ` 的跨池规模对比（`B=20,000`）**（源自 `results-v2/tables/c5_lomom_vs_lmom_migration.csv`）

| 场景 (θ) | 池规模 K (奇偶) | L-MOM (bp/期) | LO-MOM 半池多头 (bp/期) | LO-TOPQ 顶四分位 (bp/期) | 宽池迁移特征 |
|---|---:|---:|---:|---:|---|
| 原E3 T=12 (13.86) | 14 (偶) | +43.862 ± 0.155 | +444.432 ± 1.456 | +648.748 ± 3.754 | 奇偶 K 锯齿 (floor(K/2)) |
| 原E3 T=12 (13.86) | 15 (奇) | +42.922 ± 0.148 | +472.567 ± 1.543 | +661.867 ± 3.811 | 奇偶 K 锯齿 (floor(K/2)) |
| 原E3 T=12 (13.86) | 16 (偶) | +41.758 ± 0.144 | +406.042 ± 1.380 | +701.408 ± 2.905 | 奇偶 K 锯齿 (floor(K/2)) |
| 原E3 T=12 (13.86) | 85 (奇) | +1.500 ± 0.024 | +4.129 ± 0.159 | +31.447 ± 0.434 | — |
| 原E3 T=12 (13.86) | 95 (奇) | +0.245 ± 0.013 | -1.329 ± 0.086 | +6.418 ± 0.235 | LO-MOM 显著为负，LO-TOPQ 仍正 |
| 原E3 T=12 (13.86) | 98 (偶) | +0.024 ± 0.008 | -1.357 ± 0.053 | +1.361 ± 0.142 | LO-MOM 显著为负，LO-TOPQ 仍正 |
| 原E3 T=12 (13.86) | 99 (奇) | -0.005 ± 0.006 | -0.872 ± 0.039 | +0.543 ± 0.103 | LO-MOM 显著为负，LO-TOPQ 仍正 |
| 强信号 T=2 (28.28) | 90 (偶) | +38.340 ± 0.473 | -2.146 ± 0.588 | +106.431 ± 1.703 | — |
| 强信号 T=2 (28.28) | 95 (奇) | +17.420 ± 0.322 | -6.984 ± 0.404 | +46.084 ± 1.161 | L-MOM/LO-TOPQ 消失，LO-MOM 强存活 |
| 强信号 T=2 (28.28) | 99 (奇) | +2.898 ± 0.139 | -3.583 ± 0.173 | +6.652 ± 0.496 | L-MOM/LO-TOPQ 消失，LO-MOM 强存活 |

**结构机制解释**：① 权重封顶（$w_i \in \{0, 1/m_{\text{hold}}\}$）令纯多头规则的明星超额漂移增益仅随 $m$ **线性增长**（$\propto p\frac{1-q_s}{q_s}\frac{1-q}{q}m$，其中 $q_s = m_{\text{hold}}/K$），而非像线性 `L-MOM` 随 $m^2$ 二次增长；② 半池多头 `LO-MOM` 的集中度因子 $\frac{1-q_s}{q_s} = 1$ 比顶四分位 `LO-TOPQ`（$\frac{1-0.25}{0.25} = 3$）低 3 倍，从而在宽池区更快被普通资产的时间残差反转压回负值；③ 在奇数 $K$（如 $K=15$，$m_{\text{hold}}=7, q_s=7/15<0.5$）与偶数 $K$（$K=14, 16$，$q_s=0.5$）交替时，`LO-MOM` 呈现清晰的奇偶锯齿波动（表 3 `444.4 -> 472.6 -> 406.0 bp`）。因此，**绝不能用线性 `L-MOM` 的相图直接外推可实施多头策略的第二次变号边界**。

此外，针对非镜像历史波动率倒数策略 `IVOL`，本轮通过**两资产交换耦合**（命题 6B-V2）严格补齐了随机分母 $w_i = X_i/\sum_j X_j$ 且带任意代码下限 `vol_floor` $\epsilon_{\text{vol}} \ge 0$ 时的期望权重单调性证明，并另立**命题 6C** 证明须在温和低波异象 $\gamma < 0$ 下打破零漂移对照池平局，方构成真正的总体非镜像严格排序翻转（完整证明见 `theory-v2/rebuilt-proofs.md`）。

---

## 5. Kenneth French 49 行业实证重估与合法有界复利扩展

> **数据范围红线**：Kenneth French 49 行业月度数据（VW/EW，平衡区间 `1969-07` 至 `2026-10`，共 688 月，在线 ZIP 的 SHA-256 为 `13935b0f6e099f8c...` 与 PR #2 完全一致）在全样本期内无任何行业退市退出，**仅能检验事后池筛选偏差，绝不代表真实股票/基金退市幸存者偏差（RQ4 继续暂缓）**。

### 5.1 多重检验 Holm 审计：更正 PR #2 事实错误

逐行审计 PR #2 原表 `results/tables/emp_kf49_main_and_sensitivity.csv`（1,080 行，含 180 行 $K=49$ 结构性零与 900 行有效检验）发现两项实质问题（`d1_kf49_holm_audit.csv`、`d1b_kf49_holm_sig_rows.csv`）：
1. **更正“零显著”事实错误**：PR #2 `DECISION.md` 与 `REPORT.md` 错误声称“全部 1,080 项经 Holm 校正无一达到 $p_{\text{Holm}}<0.05$”。实测原表共有 **35/1,080 行**（`KF49_EW` 31 行、`KF49_VW` 4 行）满足组内 `ts_nw_pval_holm < 0.05`；剔除 $K=49$ 结构性零行后增至 **39 行**；其中 `KF49_EW Sub1_1969_1996 compound L=6 IVOL` 在 $K \in \{35, 15, 25\}$ 上的 3 行（$t = -4.92, -4.27, -4.24$）甚至通过跨全部 900 条有效检验的**全局 Holm 与全局 BH-FDR 校正**（$p_{\text{global-Holm}} = 0.0008, 0.0173, 0.0204$）。
2. **收窄“100% 方向吻合”范围**：`d1c_kf49_claim_slice_audit.csv` 核实，全样本方向 100% 吻合（50/50）仅限于 `Full_Balanced + compound + L=3 + tc=0` 这一特定切片的点估计；一旦切换至更贴近线性定理的 `sum` 选池（$L=3$），方向吻合率骤降至 **52.0% (26/50)**，`L-MOM` 均值甚至略微转正（$+0.008\%/\text{年}$）。

### 5.2 三层不确定性框架与已知真值覆盖率校准

上述 Holm 显著性均基于将事后池 $U_{EP}$ 视作固定集合的条件 Newey–West $t$ 统计量（Tier 2），忽略了 Top-$K$ 选池本身的选择不确定性（参见 Andrews, Kitagawa & McCloskey 2024 选择后推断理论）。本轮在 49 行业数据上并行报告三层不确定性（表 4 与图 4(a)）：
- **Tier 1（固定路径抽池误差）**：固定实现市场路径，2,000 次均匀随机 $K$ 行业抽池分布；
- **Tier 2（固定 $U_{EP}$ 条件块自助法 / NW HAC）**：固定已选出的 $U_{EP}$，对月度差序列做循环块自助（块长 $b=12$ 月，$B=2,000$）；
- **Tier 3（整张行业面板同步时间块重抽 + 重新选池的无条件联合自助法）**：每次同步重抽 $688 \times 49$ 联合面板并**重新计算全期表现、重新选出 Top-$K$ 池 $U_{EP}^*$**（$b=12$ 月，$B=400$；并对 $K=15$ 附 $b \in \{6, 24\}$ 稳健性）。

**表 4：Kenneth French 49 行业（`1969–2026`, $K=15, L=3, b=12$）三层不确定性对比**（源自 `results-v2/tables/d2_kf49_three_tier_uncertainty.csv`）

| 面板 | 选池口径 | 策略 | 点估计 D_s (%/年) | Tier 1 抽池百分位 | Tier 2 NW t (p) | Tier 2 固定池95%CI | Tier 3 面板重选池95%CI | 宽比 T3/T2 |
|---|---|---|---:|---:|---:|---|---|---:|
| KF49_VW | compound | L-MOM | -0.02% | 26.5% | -1.36 (0.173) | [-0.05%, +0.01%] | [-0.07%, +0.06%] | 2.07× |
| KF49_VW | compound | LO-MOM | -0.20% | 38.8% | -0.41 (0.681) | [-1.22%, +0.81%] | [-1.94%, +1.26%] | 1.58× |
| KF49_VW | compound | LO-REV | +0.14% | 56.8% | +0.29 (0.775) | [-0.87%, +1.12%] | [-1.06%, +2.16%] | 1.62× |
| KF49_VW | compound | IVOL | -0.81% | 0.9% | -2.76 (0.006) | [-1.39%, -0.24%] | [-1.34%, +0.51%] | 1.61× |
| KF49_VW | sum | LO-MOM | +1.03% | 94.3% | +1.93 (0.053) | [+0.04%, +2.02%] | [-1.41%, +1.51%] | 1.47× |
| KF49_EW | compound | LO-MOM | -1.14% | 2.2% | -1.87 (0.062) | [-2.37%, +0.15%] | [-2.02%, +1.16%] | 1.26× |
| KF49_EW | compound | IVOL | -0.60% | 3.5% | -1.99 (0.047) | [-1.16%, -0.04%] | [-1.34%, +0.41%] | 1.55× |
| KF49_EW | sum | IVOL | +0.17% | 69.0% | +0.46 (0.646) | [-0.54%, +0.87%] | [-1.10%, +0.77%] | 1.32× |

跨全部 80 组 `(panel, sel_mode, K, strategy)`（$b=12$）：Tier 2 有 **6/80** 组 95% 区间不跨零（含原旗舰 `KF49_VW compound K=15 IVOL` 的 `[-1.39%, -0.24%]`），但计入 Top-$K$ 重选池不确定性的 Tier 3 将 95% 区间宽度中位放大 **`1.45×`**（最高 **`2.23×`**），**全部 80/80 组 95% 区间均跨零（0/80 显著）**，且在块长 $b \in \{6, 12, 24\}$ 下稳健一致（`IVOL` Tier 3 区间分别为 `[-1.36%, +0.57%]`、`[-1.34%, +0.51%]`、`[-1.48%, +0.47%]`）。

为检验非光滑 Top-$K$ 排名映射下 Tier 2 与 Tier 3 的真实覆盖性质，表 5 报告了在匹配 49 行业尺寸与波动率的已知真值合成面板（$N=49, T=688, \sigma=0.055$）上的覆盖率校准结果：

**表 5：已知真值合成面板（$N=49, T=688, L=3$）上的 95% 置信区间覆盖率校准（`R_cal=100`）**（源自 `results-v2/tables/d3_bootstrap_coverage_calibration.csv`）

| 合成DGP (N=49, T=688) | K | 策略 | 无条件真值 (%/年) | Tier 2 NW 覆盖率 | Tier 2 块自助覆盖率 | Tier 3 重选池覆盖率 | Tier 3 中心偏误 | 宽比 T3/T2 |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| M0_zero_drift | 15 | L-MOM | -0.004% | 95.0% | 94.0% | 100.0% | -0.004% | 1.35× |
| M0_zero_drift | 15 | LO-MOM | -0.103% | 93.0% | 94.0% | 100.0% | -0.090% | 1.33× |
| M1_kf49_drift | 15 | L-MOM | -0.017% | 94.0% | 92.0% | 100.0% | -0.003% | 1.31× |
| M1_kf49_drift | 15 | LO-MOM | -0.448% | 92.0% | 91.0% | 100.0% | -0.070% | 1.31× |
| M1_kf49_drift | 25 | L-MOM | -0.015% | 93.0% | 92.0% | 100.0% | -0.002% | 1.31× |
| M1_kf49_drift | 25 | LO-MOM | -0.395% | 91.0% | 92.0% | 100.0% | -0.037% | 1.28× |

表 5 揭示了精确的计量边界：在存在漂移异质性时，Tier 2（固定 $U_{EP}$）轻微**欠覆盖**（91%–94%），而 Tier 3 因在已有实现噪声的样本上叠加二次非光滑重选噪声而呈现**保守过覆盖**（100%，中心略负偏 `-0.037%` 至 `-0.090%`，宽比 `1.28×–1.35×`）。因此 Tier 2 与 Tier 3 分别界定了统计不确定性的乐观下界与保守敏感性包络，两者必须并行披露。

### 5.3 四选池模式共同日历配对对照与合法有界对数正态复利扩展（命题 7）

在完全相同的评估窗（`1997-01` 至 `2026-10`，358 月）、相同的 12 个月预热期与相同的换手/费率口径（0/10/30 bps）下，表 6 对比了全样本加总、全样本复利、固定形成期历史切分（`1969–1996` 选池）与滚动 10 年形成期/5 年评估历史切分（均明确标注为**历史切分 / 伪样本外**，非全新样本外）：

**表 6：共同评估窗（`1997-01`–`2026-10`，358 月）四种选池模式配对对照（`KF49_VW`, $K=15, L=3, \text{tc}=0$）**（源自 `results-v2/tables/d4_kf49_paired_selection_modes.csv`）

| 选池模式 (共同评估窗 358月) | 证据属性 | L-MOM (%/年) | LO-MOM (%/年) | LO-REV (%/年) | IVOL (%/年) |
|---|---|---:|---:|---:|---:|
| `full_sum` | 事后全样本 | +0.07% (t=+1.59) | +1.53% (t=+1.91) | -1.29% (t=-1.48) | +0.07% (t=+0.24) |
| `full_compound` | 事后全样本 | -0.04% (t=-1.54) | -0.56% (t=-0.82) | +0.09% (t=+0.14) | -0.17% (t=-0.78) |
| `fixed_formation_pseudo_oos` | 历史切分/伪样本外 | -0.04% (t=-1.38) | -0.83% (t=-1.34) | +0.66% (t=+1.04) | -0.33% (t=-1.40) |
| `rolling_formation_pseudo_oos` | 滚动历史/伪样本外 | +0.02% (t=+0.69) | -0.03% (t=-0.03) | -0.41% (t=-0.46) | +0.05% (t=+0.16) |

交易成本（0/10/30 bps）因 $U_{EP}$ 与 $U_{\text{ctrl}}$ 月单边换手率几乎相等（`LO-MOM` 约 `0.30`，`IVOL` 约 `0.034`）而对 $D_s$ 影响不足 `0.04%/年`。更值得注意的是 `full_compound` 与 `full_sum` 的系统性分化。我们用**合法有界对数正态复利收益模型**（$R_{i,t} = e^{\mu_i + \sigma_i\varepsilon_{i,t}} - 1 > -1$，彻底消除高斯简单收益跌破 $-100\%$ 的理论瑕疵，**命题 7**）在 $N=49, K=15, T=240$ 月上给出清晰机理解释（图 4(b)，`d5_bounded_compounding_extension.csv`）：
- 在同方差 M0/M1 下，`compound` 与 `sum` 选池均严格保持显著负偏（`LO-MOM` 约 `-0.61%/年`, $t \approx -20$），定理 2A 边界稳健；
- 在异方差（$\sigma_i \in \{0.03, 0.10\}$）下，长周期复利净值承受 $-\frac{T}{2}\sigma_i^2$ 的 **Jensen 波动率拖累**（等算术均值下复利选池对波动率呈现**负选择** $\Delta\bar{\sigma} = -0.0102$，而加总选池呈现**正选择** $\Delta\bar{\sigma} = +0.0107$）；在等对数均值下，`IVOL` 在复利选池下为 **`-1.10%/年` ($t=-35.1$)**，在加总选池下却直接翻正为 **`+0.69%/年` ($t=+18.0$)**，从而完整解释了 49 行业长样本中 `compound` 与 `sum` 选池的方向分歧。

![图4：49行业三层不确定性对比与合法有界对数正态复利模型分化](../results-v2/figures/fig4_kf49_three_tier_and_modes.png)
<div class="fig-caption">图 4：(a) KF49_VW (K=15, L=3, compound) 上 Tier 1、Tier 2 与 Tier 3 的 95% 置信区间对比，展示计入重选池不确定性后 IVOL 区间跨零；(b) 合法有界对数正态模型 (T=240 月) 下复利与加总选池的对比，揭示异方差 Jensen 拖累驱动的 IVOL 符号翻转。</div>

---

## 6. 结论、方法论启示与同行评审视角

### 6.1 核心结论与量化研究启示

本文通过重建数学证明、建立 50 位高精度有限样本基准及全面审计公开行业实证，得出以下稳健结论：
1. **同池等权基准不能消除动态策略的事后选池偏差**；但在有限资产池 $N$ 下，连续极限的稀疏明星双穿零相变存在严格的有限样本消失边界（定理 5B），$N\to\infty$ 与 $\theta\to\infty$ 极限不可交换。
2. **线性 `L-MOM` 与可实施纯多头 `LO-MOM`/`LO-TOPQ` 必须严格分列**：一方面，对数凹恒负性在 $T=2$ 下已严格推广至任意 $K$ 与任意持仓数 $m$（定理 6A-General）；另一方面，在强超级明星混合下，权重封顶使半池 `LO-MOM` 在宽池区的第二次变号远比 `L-MOM` 与 `LO-TOPQ` 更顽强。
3. **单条真实市场历史路径上的实证检验必须采用三层不确定性并行报告**，并区分复利与加总选池在异方差下的 Jensen 拖累分化；49 行业组合仅能提供事后选池的描述性与机制对照证据，不能外推为真实股票/基金退市幸存者偏差。

### 6.2 同行评审视角：五条最有力的反对意见与系统答复

1. **审稿人意见 1（模型设定质疑）**：*定理 1–5B 均依赖条件高斯冲击与算术加总选池，真实股票收益呈厚尾、有限下界（$>-100\%$）且按复利累计，核心结论在现实中是否脆弱？*  
   **答复**：完全同意该边界必须显式检验。本轮已新增合法有界对数正态复利模型（命题 7 与 `d5`），验证了在月度实际波动率水平下，同方差恒负性对复利与有界简单收益高度稳健；同时我们也坦诚揭示了异方差长周期下复利与加总选池会因 Jensen 拖累发生系统性分化，并据此将“复利非高斯行业数据不直接证明加总高斯定理”写入结论边界。
2. **审稿人意见 2（多头定理局限）**：*定理 6A-General 仅在 $T=2, L=1$ 证毕一般 $K$ 与 $m$ 的 `LO-m` 严格恒负，对现实中更常用的多期 $T \ge 3$ 与 $L \ge 3$ 仍无解析证明。*  
   **答复**：这是本轮明确保留的**开放问题 OP-1**。我们在正文中严格限定定理 6A-General 的适用条件为 $T=2, L=1$，绝不将 $T=2$ 证明或线性定理 2A 混充为 $T \ge 3$ 已证定理；多期 $T \ge 3$ 的一般 $K$ 恒负性目前定级为“仅数值支持”（获 E4 与 S1–S4 大规模模拟支持），待后续高维多元正态排序积分理论攻关。
3. **审稿人意见 3（Tier 3 面板自助法的保守性与统计功效）**：*表 5 显示 Tier 3 面板重选池自助法在已知真值模拟中覆盖率为 $100\%$（过覆盖且存在小幅中心负偏），以此否定 49 行业上的显著性是否过于严苛？*  
   **答复**：审稿人一针见血。正因为 Top-$K$ 排名映射在边界不可微，常规时间块重抽叠加了“二次选择噪声”，因此我们不在表 4 中单独用 Tier 3 代替一切，而是将轻微欠覆盖的 Tier 2（91%–94%）与保守过覆盖的 Tier 3（100%）**并行报告**，并以表 5 透明披露各自的校准覆盖率与偏差。在单条 57 年历史路径上，即便按 Tier 2 也有 74/80 组不显著，且 `sum` 选池下方向吻合率仅 52%，故降低行业实证的证据等级是稳健审慎的科学判断。发展非光滑选池的高阶平滑自助法或 $m$-out-of-$n$ 子抽样留作**开放问题 OP-3**。
4. **审稿人意见 4（缺少真实个股/基金退市数据）**：*49 个行业组合在 1969–2026 年间无一退市，本文并未真正检验现实中的基金清算或股票退市幸存者偏差。*  
   **答复**：完全同意。本文严守外部有效性红线，明确界定行业实证仅检验**事后池筛选偏差**；在缺乏机构 WRDS/CRSP 点时退市收益（`DLRET`）权限前，拒绝使用 Yahoo Finance 等有偏现存列表充数，将真实股票/基金退市检验保留为暂缓的 **RQ4（开放问题 OP-4）**。
5. **审稿人意见 5（文献查重与付费墙残余风险）**：*`L032`（2009 *JPM* 期刊版）与 `L011`（2001 *JEF*）仍未读到出版商印刷版全文，能否排除其附录已讨论类似命题？*  
   **答复**：我们已删除此前所有“首次”及“2% 撞车概率”等无依据表述，精读了 `L032` 公开预印本（arXiv:0810.1922v1）全文并确认其外生假设有偏库方差放大（与本文内生收缩结论相反），同时在 `audit/dedup-v2.md` 与 `review/evidence-v3.csv` 中诚实保留 `L032` 期刊版、`L011`、`N003`、`L034` 与 CNKI 付费库的 `待核` 标记，待获得机构库访问权限后做最终定稿前核验。

---

## 附录 A：定理证明索引、反例清单与未解决开放问题

- **完整独立证明**：见 [`theory-v2/rebuilt-proofs.md`](../theory-v2/rebuilt-proofs.md)，涵盖引理 1–3、定理 1、定理 2A-i/2A-ii、定理 2B、定理 3、定理 4A/4B（含 $N=3$ 精确手算例）、定理 5-V2、定理 5B、定理 6A-General、命题 6B-V2（两资产交换耦合）、命题 6C 与命题 7。
- **反例目录与保留开放问题**：见 [`theory-v2/counterexamples-and-open-v2.md`](../theory-v2/counterexamples-and-open-v2.md)，记录 8 项核心反例（含新增反例 1B 指数漂移、反例 3B 有限 $N$ 消失、反例 3C 线性 vs 多头分化）与 5 项显式未解决开放问题（OP-1 至 OP-5）。

## 附录 B：独立复现审计与 15 项核心主张处置摘要

- **PR #2 基线逐表复现**（`audit/replication-diff.csv`）：14 张原表中 **12 张实现 $0.00 \times 10^0$ 逐比特完全一致**（含全部 3 张 KF49 表与 E1/E1b/E1c/E4/E5/Stress）；`mc_e2_heteroskedastic.csv` 与 `mc_e3_superstar_phase.csv` 检出 312/338 处 `TO_ep`/`TO_ctrl` `NaN` 掩码漂移（因原表生成于 `compute_turnover=False` 提交前），其余数值列最大绝对误差 $\le 1.67 \times 10^{-11}$。
- **独立慢速参考实现与全量枚举**（`src/reference_slow.py`, `tests/test_audit_reference.py`）：零共享生产代码，在 $N \in \{6, 7\}$ 上对全部 $\binom{N}{K}$ 子集精确枚举并验证四格收益、权重时序、并列、换手、费率与翻转率（10/10 通过；全部 29 项单元测试 100% 通过）。
- **15 项核心主张审计统计**（`audit/claims.csv`）：`已证明` 3 项（CLM-01, 03, 04）、`部分修订-收窄条件` 10 项（CLM-02, 05, 06, 07, 08, 09, 11, 12, 13, 14）、`事实错误已更正` 1 项（CLM-10：KF49 Holm 35 行显著误判）、`证据不足` 1 项（CLM-15：RQ4 真实退市市场暂缓），合计 15 项。

## 附录 C：可复现工程与核心参考文献

- **一键复现命令**：详见 [`README-REPRODUCE.md`](../README-REPRODUCE.md)；执行 `bash scripts/reproduce_v2.sh --smoke` 可在 30 秒内完成干净环境全套测试、烟雾模拟、一致性校验与 PDF 重建。
- **核心参考文献**（核查状态详见 `review/evidence-v3.csv` 与 `audit/dedup-v2.md`）：
  1. Andrews, I., Kitagawa, T., & McCloskey, A. (2024). Inference on Winners. *Quarterly Journal of Economics*, 139(1), 305–358. (`N029`, 公开版本核实)
  2. Bagnoli, M., & Bergstrom, T. (2005). Log-Concave Probability and Its Applications. *Economic Theory*, 26(2), 445–469. (`N026`, 全文核实)
  3. Berk, R., Brown, L., Buja, A., Zhang, K., & Zhao, L. (2013). Valid Post-Selection Inference. *Annals of Statistics*, 41(2), 802–837. (`N031`, arXiv 核实)
  4. Brown, S. J., Goetzmann, W., Ibbotson, R. G., & Ross, S. A. (1992). Survivorship Bias in Performance Studies. *Review of Financial Studies*, 5(4), 553–580. (`L001`, 摘要与二引核实，期刊原版待核)
  5. Brown, S. J., Goetzmann, W. N., & Ross, S. A. (1995). Survival. *Journal of Finance*, 50(3), 853–873. (`L003`, 摘要与二引核实，期刊原版待核)
  6. Burdett, K. (1996). Truncated Means and Variances. *Economics Letters*, 52(3), 263–267. (`N025`, 全文核实)
  7. Carpenter, J. N., & Lynch, A. W. (1999). Survivorship Bias and Attrition Effects in Measures of Performance Persistence. *Journal of Financial Economics*, 54(3), 337–374. (`L006`, 全文核实)
  8. Conrad, J., & Kaul, G. (1998). An Anatomy of Trading Strategies. *Review of Financial Studies*, 11(3), 489–519. (`N022`, 全文核实)
  9. Daniel, G., Sornette, D., & Woehrmann, P. (2008/2009). Look-Ahead Benchmark Bias in Portfolio Performance Evaluation. arXiv:0810.1922v1 / *Journal of Portfolio Management*. (`L032`, 预印本全文核实，期刊印刷版待核)
  10. David, H. A., & Nagaraja, H. N. (2003). *Order Statistics* (3rd ed.). Wiley. (`N027`, Theorem 2.4 核实)
  11. Jorion, P., & Schwarz, C. (2019). The Fix is In: Properly Backing out Backfill Bias. *Review of Financial Studies*, 32(12), 5048–5099. (`N033`, 工作论文片段核实)
  12. Lee, J. D., Sun, D. L., Sun, Y., & Taylor, J. E. (2016). Exact Post-Selection Inference, with Application to the Lasso. *Annals of Statistics*, 44(3), 907–927. (`N030`, arXiv 核实)
  13. Lo, A. W., & MacKinlay, A. C. (1990). When Are Contrarian Profits Due to Stock Market Overreaction? *Review of Financial Studies*, 3(2), 175–205. (`N021`, 全文核实)
  14. Prékopa, A. (1973). On Logarithmic Concave Measures and Functions. *Acta Scientiarum Mathematicarum*, 34, 335–343. (`N028`, 定理核实)
  15. ter Horst, J. R., Nijman, T. E., & Verbeek, M. (2001). Eliminating Look-Ahead Bias in Evaluating Persistence in Mutual Fund Performance. *Journal of Empirical Finance*, 8(4), 345–373. (`L011`, 摘要与二引核实，全文待核)
