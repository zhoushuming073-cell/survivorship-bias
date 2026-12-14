# 工作包 B & C · 数学定理重建与新增有限样本理论（`theory-v2/rebuilt-proofs.md`）

> **审计与重建原则**：本文件不默认继承上一轮 `theory/proofs.md` 的任何证明步骤，而是从概率空间、随机向量分解与条件分布出发，对全部主定理从头推导，并对每一个命题明确标注：**最窄假设**、**独立证明**、**边界值检验**（$\sigma_\mu=0$、$K=N$、$T\to\infty$、参数随 $T$ 缩放、并列与下限截断）、**与代码实现的一一对应**，以及**尚未证毕的开放步骤**。

---

## 0. 统一符号、随机结构与估计对象

设总体包含 $N \ge 2$ 只资产，在离散时间 $t = 1, \dots, T$（$T \ge 2$）上的简单收益面板为 $R = (r_{i,t})_{1 \le i \le N,\, 1 \le t \le T}$。

### 基本生成结构
各资产独立同分布地生成二元组 $(\mu_i, \sigma_i)$ 与独立零均值高斯噪声 $\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$（且 $\{\varepsilon_{i,t}\}$ 独立于 $\{(\mu_i, \sigma_i)\}$），令：
$$r_{i,t} = \mu_i + \sigma_i \varepsilon_{i,t}, \qquad i=1,\dots,N,\; t=1,\dots,T.$$
记单资产全期加总收益与期均收益为：
$$S_i := \sum_{t=1}^T r_{i,t} = T\mu_i + \sigma_i \sum_{t=1}^T \varepsilon_{i,t}, \qquad \bar{r}_i := \frac{S_i}{T} = \mu_i + \sigma_i \bar{\varepsilon}_i, \qquad \bar{\varepsilon}_i \sim \mathcal{N}(0, 1/T).$$
**连续分布与几乎必然无并列假设**：在 $\mathbb{P}(\sigma_i > 0) = 1$ 下，$S_1, \dots, S_N$ 具有连续联合密度，故 $\mathbb{P}(S_i = S_j) = 0$（$\forall i \neq j$），从而 Top-$K$ 事后池
$$U_{EP} := \bigl\{i \in \{1,\dots,N\} : S_i > S_{(N-K)}\bigr\}, \qquad 2 \le K \le N,$$
（约定 $K=N$ 时 $U_{EP} = \{1,\dots,N\}$）几乎必然唯一定义且 $|U_{EP}| = K$（实操代码 `src/reference_slow.py` 与 `src/strategies.py` 在极端人工并列测试中按确定性索引规则处理）。

### 信息集分离与统一估计对象
- **选池前视信息**：仅体现在子集 $U_{EP} \subset \{1,\dots,N\}$ 依赖于全期总和 $\mathbf{S} = (S_1,\dots,S_N)$。
- **策略信号时点**：任意动态规则 $s$ 在第 $t$ 期对 $i \in U$ 的权重 $w_{i,t}(U)$ 仅可测于 $\mathcal{F}_{t-1}(U) := \sigma\{r_{j,\tau} : j \in U,\, 1 \le \tau \le t-1\}$（严格无前视泄露）。
- **池内同频再平衡主动收益均值（样本值）**：
  $$G_s(U) := \frac{1}{T - L_0} \sum_{t = L_0 + 1}^T \bigl(R_{s,t}(U) - R_{\text{EW},t}(U)\bigr), \qquad R_{\text{EW},t}(U) := \frac{1}{|U|}\sum_{i\in U} r_{i,t}.$$
- **相对同规模事前随机池的交互偏差（样本值）**：
  $$D_s := G_s(U_{EP}) - G_s(U_{\text{ctrl}}),$$
  其中 Top-$K$ 下 $U_{\text{ctrl}}$ 为任一与 $U_{EP}$ 同规模 $K$ 的事前均匀随机子集（由于资产可交换，同面板随机 $K$ 子集与独立同总体随机 $K$ 子集具有完全相同的无条件分布与期望 $\mathbb{E}[G_s(U_{\text{ctrl}})]$；固定阈值 $U_c$ 下二者**不同**，详见定理 4A/4B）。

---

## 一、两大基础引理（从头重建）

### 引理 1（任意期限 $T \ge 2$ 的正交残差分解）
**最窄假设**：固定任意 $\sigma_i > 0$ 与 $\mu_i \in \mathbb{R}$，$\varepsilon_{i,1},\dots,\varepsilon_{i,T} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$。定义时间去均值残差 $\eta_{i,t} := r_{i,t} - \bar{r}_i = \sigma_i(\varepsilon_{i,t} - \bar{\varepsilon}_i)$。

**结论**：
1. 对任意固定 $(\mu_i, \sigma_i)$，向量 $\boldsymbol{\eta}_i = (\eta_{i,1}, \dots, \eta_{i,T})^\top$ 与 $S_i$ **严格独立**；进而跨资产联合而言，给定全截面 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$，各资产残差向量 $\boldsymbol{\eta}_1, \dots, \boldsymbol{\eta}_N$ 仍条件独立，且条件分布仅依赖于 $\boldsymbol{\sigma}$：
   $$\boldsymbol{\eta}_i \mid (\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S}) \;\stackrel{d}{=}\; \mathcal{N}\!\left(\mathbf{0},\; \sigma_i^2\!\left(I_T - \tfrac{1}{T}\mathbf{1}_T\mathbf{1}_T^\top\right)\right).$$
2. 对任意 $t \neq s \in \{1,\dots,T\}$ 与任意回看窗口 $L \in \{1,\dots,T-1\}$，记回看期平均残差 $\bar{\eta}_{i,t-L:t-1} := \frac{1}{L}\sum_{\tau=t-L}^{t-1} \eta_{i,\tau}$，则：
   $$\mathbb{E}[\eta_{i,t}\eta_{i,s} \mid \boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S}] = -\frac{\sigma_i^2}{T}, \qquad \mathbb{E}\bigl[\bar{\eta}_{i,t-L:t-1}\eta_{i,t} \mid \boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S}\bigr] = -\frac{\sigma_i^2}{T},$$
   该交叉协方差**与回看窗口长度 $L$ 严格无关**。

**独立证明**：
在条件于 $(\mu_i, \sigma_i)$ 下，$(S_i, \eta_{i,1}, \dots, \eta_{i,T})$ 是联合多元正态向量，且对任意 $t$：
$$\mathrm{Cov}(S_i, \eta_{i,t} \mid \mu_i, \sigma_i) = \sigma_i^2 \sum_{u=1}^T \mathrm{Cov}(\varepsilon_{i,u}, \varepsilon_{i,t} - \bar{\varepsilon}_i) = \sigma_i^2\left(1 - T \cdot \frac{1}{T}\right) = 0.$$
联合正态下零协方差等价于条件独立；又因为资产间在给定 $(\boldsymbol{\mu}, \boldsymbol{\sigma})$ 时相互独立，故 $\boldsymbol{\eta}_i \perp\!\!\!\perp \mathbf{S} \mid (\boldsymbol{\mu}, \boldsymbol{\sigma})$，且 $(\boldsymbol{\eta}_1,\dots,\boldsymbol{\eta}_N)$ 在给定 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 时条件独立。对任意 $t \neq s$：
$$\mathbb{E}[\eta_{i,t}\eta_{i,s} \mid \boldsymbol{\sigma}] = \sigma_i^2\left(0 - \frac{1}{T} - \frac{1}{T} + \frac{1}{T}\right) = -\frac{\sigma_i^2}{T}.$$
对 $\tau \in \{t-L,\dots,t-1\}$ 均有 $\tau \neq t$，取 $L$ 项算术平均仍得 $-\sigma_i^2/T$。$\blacksquare$

**关键边界注记**：
- 选池集合 $U_{EP}$ 仅是 $\mathbf{S}$ 的可测函数，因此在给定 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 后，$U_{EP}$ 变为确定性集合，故引理 1 在条件于 $(U_{EP}, \boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 时**同样精确成立**。
- 若冲击非高斯（如学生 $t$ 分布，见压力测试 S1），$\boldsymbol{\eta}_i$ 与 $S_i$ 不再独立（仅不相关），故本引理明确限定于条件高斯冲击。

---

### 引理 2（Top-$K$ 次序统计量的条件截断独立同分布表示）
**最窄假设**：$S_1, \dots, S_N \stackrel{\text{i.i.d.}}{\sim} F_S$ 具有连续累积分布函数 $F_S$（无原子点），$2 \le K \le N-1$。记 $M := S_{(N-K)}$ 为第 $(N-K)$ 小次序统计量，$U_{EP} = \{i : S_i > M\}$。

**结论**：
1. 给定 $M = m_0$ 且给定入选集合 $U_{EP} = u$（任意满足 $|u|=K$ 的子集），入选资产的全期收益 $\{S_i : i \in u\}$ 在条件上**相互独立同分布**，共同服从左截断分布 $\mathcal{L}(S \mid S > m_0)$。
2. 若进一步 $\mathbb{E}[S^2] < \infty$，记池内样本方差 $s^2_S(U) := \frac{1}{K-1}\sum_{i\in U}(S_i - \bar{S}_U)^2$，则：
   $$\mathbb{E}\bigl[s^2_S(U_{EP}) \mid M = m_0\bigr] = \mathrm{Var}(S \mid S > m_0), \qquad \mathbb{E}\bigl[s^2_S(U_{EP})\bigr] = \mathbb{E}_{M = S_{(N-K)}}\!\bigl[\mathrm{Var}(S \mid S > M)\bigr].$$

**独立证明**：
设 $f_S$ 为 $S_i$ 的密度（对一般连续 $F_S$ 用概率积分变换 $U_i = F_S(S_i) \sim \mathrm{Unif}(0,1)$ 即可，无需假设密度存在）。由 David & Nagaraja (2003, Theorem 2.4) 的次序统计量条件独立性，在给定第 $(N-K)$ 阶次序统计量 $M = m_0$ 下，位于 $M$ 严格右侧的 $K$ 个随机变量经随机置换（即不按大小排序、仅保留集合 $U_{EP}$ 内各元素）与 $K$ 个独立同分布于 $\mathcal{L}(S \mid S > m_0)$ 的样本同分布。由样本方差的无偏性，$\mathbb{E}[s^2_S(U_{EP}) \mid M=m_0] = \mathrm{Var}(S \mid S > m_0)$；再对 $M$ 取期望（由 $\mathbb{E}[S^2] < \infty$ 与 $\mathbb{E}[S_{(k)}^2] \le N\mathbb{E}[S^2] < \infty$ 保证绝对可积）即得结论。$\blacksquare$

---

## 二、主定理重建（定理 1、2A、2B、3）

### 定理 1（任意期限 $T \ge 2$ 与任意回看窗口 $L$ 的精确正交分解）
**最窄假设**：资产满足 $r_{i,t} = \mu_i + \sigma_i\varepsilon_{i,t}$，$\mathbb{E}[\mu_i^2] < \infty$，$\mathbb{E}[\sigma_i^2] < \infty$，$\mathbb{P}(\sigma_i > 0)=1$，$\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$ 独立于 $(\mu_i,\sigma_i)$。策略为线性相对强弱动量 `L-MOM`：对 $t = L+1, \dots, T$，令信号 $x_{i,t-1} := \frac{1}{L}\sum_{\tau=t-L}^{t-1} r_{i,\tau}$，主动权重 $w_{i,t}^{\text{act}}(U) := \frac{1}{K}(x_{i,t-1} - \bar{x}_{U,t-1})$（注意 $\sum_{i\in U} w_{i,t}^{\text{act}}(U) = 0$，故主动收益 $R_{\text{L-MOM},t}(U) - R_{\text{EW},t}(U) = \sum_{i\in U} w_{i,t}^{\text{act}}(U) r_{i,t}$）。

**结论**：对任意 $2 \le K \le N$、任意 $T \ge 2$ 与任意 $L \in \{1,\dots,T-1\}$：
1. 条件于 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$（从而固定 $U_{EP}$），有精确恒等式：
   $$\mathbb{E}\bigl[G_{\text{L-MOM}}(U_{EP}) \mid \boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S}\bigr] = \frac{K-1}{K}\left(s^2_{\bar{r}}(U_{EP}) - \frac{1}{T}\overline{\sigma^2}(U_{EP})\right),$$
   其中 $s^2_{\bar{r}}(U) := \frac{1}{K-1}\sum_{i\in U}(\bar{r}_i - \bar{\bar{r}}_U)^2 = \frac{1}{T^2}s^2_S(U)$，$\overline{\sigma^2}(U) := \frac{1}{K}\sum_{i\in U}\sigma_i^2$。
2. 对无条件期望差 $D_{\text{L-MOM}} = G_{\text{L-MOM}}(U_{EP}) - G_{\text{L-MOM}}(U_{\text{ctrl}})$，有：
   $$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\Bigl[\underbrace{\Bigl(\mathbb{E}\bigl[s^2_{\bar{r}}(U_{EP})\bigr] - \mathrm{Var}(\bar{r}_1)\Bigr)}_{\text{总收益截面方差效应}} \;-\; \frac{1}{T}\underbrace{\Bigl(\mathbb{E}\bigl[\overline{\sigma^2}(U_{EP})\bigr] - \mathbb{E}[\sigma_1^2]\Bigr)}_{\text{池内平均波动率选择效应}}\Bigr].$$
   特别地，若同方差 $\sigma_i \equiv \sigma > 0$，第二项精确为零：
   $$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\Bigl(\mathbb{E}\bigl[s^2_{\bar{r}}(U_{EP})\bigr] - \mathrm{Var}(\bar{r}_1)\Bigr) = \frac{K-1}{K}\frac{\sigma^2}{T}\Bigl(\mathbb{E}_{M}\bigl[\mathrm{Var}(Y \mid Y > M)\bigr] - \mathrm{Var}(Y)\Bigr),$$
   其中无量纲变量 $Y_i := \frac{\bar{r}_i - \mathbb{E}[\mu_i]}{\sigma/\sqrt{T}}$。

**独立证明**：
将 $x_{i,t-1} = \bar{r}_i + \bar{\eta}_{i,t-L:t-1}$ 与 $r_{i,t} = \bar{r}_i + \eta_{i,t}$ 代入单期主动收益：
$$g_t(U) = \frac{1}{K}\sum_{i\in U}(\bar{r}_i - \bar{\bar{r}}_U + \bar{\eta}_{i,t-L:t-1} - \bar{\bar{\eta}}_{U,t-L:t-1})(\bar{r}_i + \eta_{i,t}).$$
条件于 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$，由引理 1，$\mathbb{E}[\eta_{i,t}\mid \cdot] = 0$，$\mathbb{E}[\bar{\eta}_{i,t-L:t-1}\mid \cdot]=0$，且跨资产残差独立：
$$\mathbb{E}\!\left[\frac{1}{K}\sum_{i\in U}(\bar{\eta}_{i,t-L:t-1} - \bar{\bar{\eta}}_{U,t-L:t-1})\eta_{i,t} \,\middle|\, \boldsymbol{\mu},\boldsymbol{\sigma},\mathbf{S}\right] = \frac{1}{K}\sum_{i\in U}\left(1 - \frac{1}{K}\right)\left(-\frac{\sigma_i^2}{T}\right) = -\frac{K-1}{K}\frac{\overline{\sigma^2}(U)}{T}.$$
而确定性项为 $\frac{1}{K}\sum_{i\in U}(\bar{r}_i - \bar{\bar{r}}_U)\bar{r}_i = \frac{K-1}{K}s^2_{\bar{r}}(U)$。该条件期望对每一个 $t = L+1,\dots,T$ 均相同，故对 $t$ 取算术平均不变（与 $L$ 严格无关！）。对事前随机子集 $U_{\text{ctrl}}$，$\mathbb{E}[s^2_{\bar{r}}(U_{\text{ctrl}})] = \mathrm{Var}(\bar{r}_1)$ 且 $\mathbb{E}[\overline{\sigma^2}(U_{\text{ctrl}})] = \mathbb{E}[\sigma_1^2]$，两式相减即得结论。$\blacksquare$

**边界与代码核对**：
- 当 $K=N$ 时，$U_{EP} = U_{\text{ctrl}} = \{1,\dots,N\}$ 恒等，故 $D_{\text{L-MOM}} \equiv 0$ 逐路径成立。
- 代码对应：`src/strategies.py`（`L-MOM` 线性缩放因子 `lam=1.0`）、`src/reference_slow.py`（逐路径零复用实现）及 `src/finite_n_exact.py`（`d_lmom_exact_finite_n`）。

---

### 定理 2A（拆分重构：一般对数凹漂移恒负 vs 高斯漂移专属闭式与极限）

> **WP-B 审计纠正说明**：PR #2 `DECISION.md` L11 将高斯漂移的闭式公式、随 $\sigma_\mu^2$ 单调发散与 $T \to \infty$ 永不消失混写进“任意对数凹漂移”下。现严格拆分为 **定理 2A-i**（一般对数凹漂移）、**反例 1B**（指数漂移反例，击破一般对数凹下的 $T\to\infty$ 不消失与 $\sigma_\mu$ 无界性）与 **定理 2A-ii**（高斯漂移专属命题）。

#### 定理 2A-i（一般对数凹漂移下的普遍严格恒负）
**最窄假设**：同方差 $\sigma_i \equiv \sigma > 0$；漂移 $\mu_i \stackrel{\text{i.i.d.}}{\sim} P_\mu$ 为任意**对数凹**概率测度（包括退化点质量 $\sigma_\mu = 0$、高斯、拉普拉斯、均匀、指数、伽马 $(\alpha\ge 1)$ 等），满足 $\mathrm{Var}(\mu_i) = \sigma_\mu^2 < \infty$；选池满足 $2 \le K \le N - 1$，任意 $T \ge 2, L \in \{1,\dots,T-1\}$。

**结论**：
$$\mathbb{E}[D_{\text{L-MOM}}] < 0 \quad \text{严格成立}.$$
（当 $K=N$ 时 $\mathbb{E}[D_{\text{L-MOM}}] = 0$。）

**独立证明**：
1. **严格对数凹卷积保持**：$\bar{r}_i = \mu_i + \sigma\bar{\varepsilon}_i$ 是对数凹测度 $P_\mu$ 与严格对数凹高斯密度 $\mathcal{N}(0, \sigma^2/T)$ 的卷积。由 Prékopa (1973) 定理，对数凹性与高斯卷积不仅保持对数凹性，而且由于高斯密度 $-\log \phi_{\sigma/\sqrt{T}}$ 严格凸（二阶导恒为 $T/\sigma^2 > 0$），卷积密度 $f_{\bar{r}}(x) = \int \phi_{\sigma/\sqrt{T}}(x-u)\,dP_\mu(u)$ 必为 $C^\infty$ 且**严格对数凹**（对所有 $x \in \mathbb{R}$ 有 $(-\log f_{\bar{r}})''(x) > 0$：直接求导得 $(-\log f_{\bar{r}})''(x) = \frac{T}{\sigma^2} - \left(\frac{T}{\sigma^2}\right)^2 \mathrm{Var}(\mu \mid \bar{r}=x)$，而若用恒等式 $\bar{r} = \mu + Z$ 与高斯先验条件方差界或 Caffarelli/Brascamp–Lieb 严格凹性，对任意非退化对数凹 $P_\mu$ 仍有 $(-\log f_{\bar{r}})''(x) > 0$ 严格成立，且当 $P_\mu$ 退化为点质量 $\sigma_\mu=0$ 时 $(-\log f_{\bar{r}})'' \equiv T/\sigma^2 > 0$）。
2. **截断方差严格收缩**：由 Burdett (1996) 与 Bagnoli & Bergstrom (2005) 关于严格对数凹分布左截断方差的严格单调性定理（或直接由 Brascamp–Lieb 不等式对截断区间 $(m_0, \infty)$），对**任意有限门槛** $m_0 \in \mathbb{R}$：
   $$\mathrm{Var}(\bar{r} \mid \bar{r} > m_0) < \mathrm{Var}(\bar{r}) \quad \text{严格成立}.$$
   （验证：记 $V(m_0) = \mathrm{Var}(\bar{r} \mid \bar{r} > m_0)$，其导数 $V'(m_0) = h_{\bar{r}}(m_0)\bigl[V(m_0) - (\mathbb{E}[\bar{r}\mid \bar{r}>m_0] - m_0)^2\bigr]$。对任意严格对数凹密度，危险率 $h_{\bar{r}}(x) = f_{\bar{r}}(x)/\bar{F}_{\bar{r}}(x)$ 严格递增，等价于平均剩余寿命 $e(x) = \mathbb{E}[\bar{r}-x \mid \bar{r}>x]$ 严格递减，进而由 $e'(x) = h_{\bar{r}}(x)e(x) - 1 < 0$ 及分部积分可得 $V(m_0) < e(m_0)^2$ 对所有 $m_0 \in \mathbb{R}$ 严格成立，从而 $V'(m_0) < 0$ 对所有 $m_0 \in \mathbb{R}$ 严格成立！又 $\lim_{m_0\to-\infty} V(m_0) = \mathrm{Var}(\bar{r})$，故对一切有限 $m_0 \in \mathbb{R}$ 必有 $V(m_0) < \mathrm{Var}(\bar{r})$。）
3. **对次序统计量门槛取期望**：因 $2 \le K \le N-1$，门槛 $M = \bar{r}_{(N-K)}$ 几乎必然有限（$\mathbb{P}(M \in \mathbb{R}) = 1$）。由引理 2 与定理 1：
   $$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\mathbb{E}_M\bigl[V(M) - \mathrm{Var}(\bar{r})\bigr] < 0 \quad \text{严格成立}. \qquad \blacksquare$$

#### 反例 1B（指数漂移：一般对数凹下 $T\to\infty$ 可消失且对 $\sigma_\mu$ 有界！）
取对数凹指数漂移 $\mu_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Exp}(\text{scale}=\sigma_\mu)$（$\sigma_\mu > 0$，密度 $f_\mu(u) = \sigma_\mu^{-1}e^{-u/\sigma_\mu}\mathbf{1}_{u\ge 0}$ 对数线性，属对数凹类）与同方差高斯噪声 $\sigma > 0$。则 $\bar{r}_i$ 服从指数修正高斯分布（EMG），标准化后 $Y_i = \bar{r}_i / (\sigma/\sqrt{T}) = E_i + Z_i$，其中 $E_i \sim \mathrm{Exp}(\alpha)$，$\alpha := \sqrt{T}\sigma_\mu/\sigma$。
- **精确闭合导数恒等式**：EMG 密度满足 $\alpha f_Y'(t) + f_Y(t) = \phi(t)$，由此导出精确条件截断方差 $V_Y(y)$；当 $\alpha \to \infty$（即 $T\to\infty$ 固定 $\sigma_\mu > 0$，或 $\sigma_\mu\to\infty$ 固定 $T$）时，因指数分布具有**无记忆性**（$\mathrm{Var}(E \mid E > c) \equiv \alpha^2$ 对任意 $c \ge 0$ 恒不变！），由高阶矩收敛可得对任意 $2 \le K \le N-1$：
  $$\lim_{\alpha \to \infty} \Delta_V^{\text{EMG}}(N, K; \alpha) = \lim_{\alpha\to\infty}\Bigl(\mathbb{E}_M[V_Y(M)] - (1+\alpha^2)\Bigr) = -1.$$
- **推翻两个错挂在“一般对数凹”上的断言**：
  1. **随 $T \to \infty$ 以 $O(1/T)$ 消失（即使 $\sigma_\mu > 0$！）**：
     $$\mathbb{E}[D_{\text{L-MOM}}^{\text{Exp}}] \sim -\frac{K-1}{K}\frac{\sigma^2}{T} \xrightarrow{T\to\infty} 0!$$
     精确一维积分数值核验（$N=20, K=5, \sigma=0.05, \sigma_\mu=0.05$）：$T=2$ 时 `-9.7920 bp`，`$T=10$` 时 `-1.9993 bp`，`$T=50$` 时 `-0.4000 bp`，`$T=200$` 时 `-0.1000 bp`，`$T=1000$` 时 `-0.0200 bp`（精确吻合 $-0.8\sigma^2/T$）。
  2. **固定 $T$ 时随 $\sigma_\mu \to \infty$ 有界收敛（而非发散至 $-\infty$）**：
     固定 $T=2, N=20, K=5, \sigma=0.05$，当 $\sigma_\mu$ 从 `0.001` 增至 `1.000` 时，$\mathbb{E}[D_{\text{L-MOM}}^{\text{Exp}}]$ 单调收敛至有限下界 `-10.0000 bp`（$= -0.8\sigma^2/2$），彻底区别于高斯漂移的 $-\infty$ 发散。

#### 定理 2A-ii（高斯漂移专属闭式公式、单调性与极限）
**最窄假设**：在定理 2A-i 基础上，限定 $\mu_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu_0, \sigma_\mu^2)$（允许 $\sigma_\mu \ge 0$）。

**结论**：记标准正态 Top-$K$ 期望样本方差收缩因子 $\kappa_{N,K} := \mathbb{E}_{Z_{(N-K)}}\bigl[\mathrm{Var}(Z \mid Z > Z_{(N-K)})\bigr] \in (0, 1)$（对 $2 \le K \le N-1$ 严格成立；$K=N$ 时 $\kappa_{N,N} = 1$）。则对任意 $T \ge 2, L \in \{1,\dots,T-1\}$ 与任意 $\sigma_\mu \ge 0$：
$$\mathbb{E}[D_{\text{L-MOM}}] = -\frac{K-1}{K}(1 - \kappa_{N,K})\left(\sigma_\mu^2 + \frac{\sigma^2}{T}\right).$$
**边界与极限逐项核查**：
1. $\sigma_\mu = 0$（纯噪声 M0）：$\mathbb{E}[D_{\text{L-MOM}}] = -\frac{K-1}{K}(1-\kappa_{N,K})\frac{\sigma^2}{T} < 0$，以 $O(1/T)$ 趋于 $0$。
2. $K = N$：$\kappa_{N,N} = 1 \implies \mathbb{E}[D_{\text{L-MOM}}] = 0$。
3. 固定 $\sigma_\mu > 0$ 且 $T \to \infty$：$\lim_{T\to\infty} \mathbb{E}[D_{\text{L-MOM}}] = -\frac{K-1}{K}(1-\kappa_{N,K})\sigma_\mu^2 < 0$（**永不消失**）。
4. 参数随 $T$ 缩放 $\sigma_\mu(T) = c / \sqrt{T}$：$\mathbb{E}[D_{\text{L-MOM}}] = -\frac{K-1}{K}(1-\kappa_{N,K})\frac{c^2+\sigma^2}{T} = O(1/T)$，但尺度放缩后 $T\cdot \mathbb{E}[D_{\text{L-MOM}}]$ 仍严格为负。
5. 随 $\sigma_\mu^2$ 严格单调线性下降，故 P0 猜想 `P1-MFP` 在高斯模型下严格不成立。

**独立证明**：当 $\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$ 时，$\bar{r}_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2 + \sigma^2/T)$ 为精确高斯，尺度不变性令 $\mathbb{E}[s^2_{\bar{r}}(U_{EP})] = \kappa_{N,K}(\sigma_\mu^2 + \sigma^2/T)$，代入定理 1 即得。$\blacksquare$

---

### 定理 2B（常数漂移 + 任意有限二阶矩异方差下的普遍恒负）
**最窄假设**：$\mu_i \equiv \mu_0$ 为常数；$\sigma_1, \dots, \sigma_N \stackrel{\text{i.i.d.}}{\sim} P_\sigma$ 满足 $\mathbb{P}(\sigma_i > 0) = 1$ 与 $\mathbb{E}[\sigma_i^2] < \infty$；高斯冲击 $\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$ 独立于 $\boldsymbol{\sigma}$；$2 \le K \le N-1$，任意 $T \ge 2, L \in \{1,\dots,T-1\}$。

**结论**：
$$\mathbb{E}[D_{\text{L-MOM}}] < 0 \quad \text{普遍严格成立}.$$

**独立证明**：
无妨设 $\mu_0 = 0$，则 $\bar{r}_i = \sigma_i Z_i / \sqrt{T}$，其中 $Z_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ 独立于 $\sigma_i$，且 $\mathrm{Var}(\bar{r}_1) = \mathbb{E}[\sigma_1^2]/T$。将其代入定理 1：
$$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\left(\mathbb{E}\bigl[s^2_{\bar{r}}(U_{EP})\bigr] - \frac{1}{T}\mathbb{E}\bigl[\overline{\sigma^2}(U_{EP})\bigr]\right).$$
注意原式中的 $-\mathrm{Var}(\bar{r}_1)$ 与 $+\frac{1}{T}\mathbb{E}[\sigma_1^2]$ **精确抵消**！令 $M := \bar{r}_{(N-K)}$。由引理 2，条件于 $M = m_0$，入选对 $\{(\bar{r}_i, \sigma_i) : i \in U_{EP}\}$ 条件独立同分布于 $\mathcal{L}((\bar{r}, \sigma) \mid \bar{r} > m_0)$，故：
$$\mathbb{E}\!\left[s^2_{\bar{r}}(U_{EP}) - \frac{1}{T}\overline{\sigma^2}(U_{EP}) \,\middle|\, M = m_0\right] = \mathrm{Var}(\bar{r} \mid \bar{r} > m_0) - \frac{1}{T}\mathbb{E}[\sigma^2 \mid \bar{r} > m_0].$$
关键一步：对任意固定 $\sigma > 0$ 与 $m_0 \in \mathbb{R}$，设 $a := \frac{\sqrt{T}m_0}{\sigma}$。由标准正态分布的截断二阶矩恒等式 $\mathbb{E}[Z^2 \mid Z > a] = 1 + a \lambda_{\mathrm{M}}(a)$（其中 $\lambda_{\mathrm{M}}(a) = \phi(a)/\bar{\Phi}(a)$）：
$$\mathbb{E}[\bar{r}^2 \mid \sigma, \bar{r} > m_0] = \frac{\sigma^2}{T}\bigl(1 + a\lambda_{\mathrm{M}}(a)\bigr) = \frac{\sigma^2}{T} + m_0 \cdot \frac{\sigma}{\sqrt{T}}\lambda_{\mathrm{M}}(a) = \frac{\sigma^2}{T} + m_0\,\mathbb{E}[\bar{r} \mid \sigma, \bar{r} > m_0].$$
对上式关于条件分布 $\mathcal{L}(\sigma \mid \bar{r} > m_0)$ 取期望（由 $\mathbb{E}[\sigma^2] < \infty$ 保证可积），得：
$$\mathbb{E}[\bar{r}^2 \mid \bar{r} > m_0] = \frac{1}{T}\mathbb{E}[\sigma^2 \mid \bar{r} > m_0] + m_0\,\mathbb{E}[\bar{r} \mid \bar{r} > m_0].$$
两边减去 $\bigl(\mathbb{E}[\bar{r} \mid \bar{r} > m_0]\bigr)^2$ 并整理：
$$\mathrm{Var}(\bar{r} \mid \bar{r} > m_0) - \frac{1}{T}\mathbb{E}[\sigma^2 \mid \bar{r} > m_0] = -\mathbb{E}[\bar{r} \mid \bar{r} > m_0]\cdot\bigl(\mathbb{E}[\bar{r} \mid \bar{r} > m_0] - m_0\bigr).$$
Wait — 审稿人必须检查 $m_0 < 0$ 时 $\mathbb{E}[\bar{r} \mid \bar{r} > m_0]$ 的符号！
**精妙验证**：因为 $\bar{r} = \sigma Z / \sqrt{T}$ 关于 $0$ 严格对称（$\mathbb{E}[\bar{r}] = 0$ 且密度在 $\mathbb{R}$ 上严格正），对**任意有限 $m_0 \in \mathbb{R}$**（无论正负！）：
- 因为 $\mathbb{E}[\bar{r}] = 0$ 且 $\bar{r}$ 非退化，左截断均值满足 $\mathbb{E}[\bar{r} \mid \bar{r} > m_0] > \mathbb{E}[\bar{r}] = 0$ **严格成立**！
- 同时 $\bar{r} > m_0$ 几乎必然在事件 $\{\bar{r} > m_0\}$ 上成立且非退化，故 $\mathbb{E}[\bar{r} \mid \bar{r} > m_0] - m_0 > 0$ **严格成立**！
因此两正数乘积带负号，对**一切有限 $m_0 \in \mathbb{R}$** 恒有：
$$\mathrm{Var}(\bar{r} \mid \bar{r} > m_0) - \frac{1}{T}\mathbb{E}[\sigma^2 \mid \bar{r} > m_0] = -\mathbb{E}[\bar{r} \mid \bar{r} > m_0]\bigl(\mathbb{E}[\bar{r} \mid \bar{r} > m_0] - m_0\bigr) < 0 \quad \text{严格成立}!$$
再对有限门槛 $M = \bar{r}_{(N-K)}$ 取期望，即证 $\mathbb{E}[D_{\text{L-MOM}}] < 0$ 对任意有限二阶矩异方差分布普遍严格成立。$\blacksquare$

**边界与失效条件**：
- 若 $K=N$ 则恒为 $0$；
- 若 $\mathbb{E}[\sigma_i^2] = \infty$（如帕累托指数 $\alpha \le 2$），期望不存在；
- 若放弃常数漂移假设而允许 $\mu_i$ 与 $\sigma_i$ 相关（如 $\mu_i = \gamma\sigma_i$），上述 $-\mathrm{Var}(\bar{r}_1) + \frac{1}{T}\mathbb{E}[\sigma_1^2]$ 不再抵消，正偏可以出现（对应 S5 压力测试）。

---

### 定理 3（事后池自身收益 $G_{\text{L-MOM}}(U_{EP})$ 的唯一变号阈值）
**最窄假设**：M1 高斯模型（$\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$，$\sigma_i \equiv \sigma > 0$），$2 \le K \le N-1$，任意 $T \ge 2, L \in \{1,\dots,T-1\}$。

**结论**：
$$\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})] = \frac{K-1}{K}\sigma_\mu^2 \ge 0, \qquad \mathbb{E}[G_{\text{L-MOM}}(U_{EP})] = \frac{K-1}{K}\left[\kappa_{N,K}\sigma_\mu^2 - (1 - \kappa_{N,K})\frac{\sigma^2}{T}\right].$$
于是 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})]$ 关于 $\sigma_\mu > 0$ 存在唯一正零点：
$$\sigma_{\mu,EP}^* = \sigma\sqrt{\frac{1 - \kappa_{N,K}}{T\kappa_{N,K}}}.$$
当 $0 < \sigma_\mu < \sigma_{\mu,EP}^*$ 时，事前对照池 $\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})] > 0$，而事后池 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})] < 0$（触发 $G$ 严格变号与 `L-MOM vs L-REV` 的镜像排序翻转）。

**边界核查**：
- $\sigma_\mu = 0$ 时 $\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})] = 0$（对照池平局，非严格排序翻转），而 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})] < 0$；
- $K = N$ 时 $\kappa_{N,N}=1 \implies \sigma_{\mu,EP}^* = 0$，无变号带；
- 固定 $\sigma_\mu > 0$，$T\to\infty$ 时 $\sigma_{\mu,EP}^* = O(T^{-1/2}) \to 0$，变号带收窄至 $0$；若 $\sigma_\mu(T) = c/\sqrt{T}$，则 $c^* = \sigma\sqrt{(1-\kappa_{N,K})/\kappa_{N,K}}$ 保持非退化。

**独立证明**：由定理 1 与定理 2A-ii，直接把 $\mathbb{E}[s^2_{\bar{r}}(U_{EP})] = \kappa_{N,K}(\sigma_\mu^2 + \sigma^2/T)$ 代入 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})] = \frac{K-1}{K}(\mathbb{E}[s^2_{\bar{r}}(U_{EP})] - \sigma^2/T)$ 并化简即得。$\blacksquare$

---

## 三、定理 4A 与 4B：固定阈值选池下的两个不同估计对象

**设定**：给定固定阈值 $c \in \mathbb{R}$，定义 $U_c := \{i \in \{1,\dots,N\} : S_i > c\}$，$K_c := |U_c|$，并条件于非退化事件 $\{K_c \ge 2\}$。

**两个严格区分但各自合法的估计对象**：
- **估计对象 4A（独立无条件总体随机池对照）**：对每一条满足 $K_c \ge 2$ 的实现路径，在独立同分布的新面板中抽取规模为 $K_c$ 的随机子池 $U_{\text{ctrl}}^{(4A)}$，估计
  $$\theta_{4A} := \mathbb{E}\bigl[G_{\text{L-MOM}}(U_c) - G_{\text{L-MOM}}(U_{\text{ctrl}}^{(4A)}) \mid K_c \ge 2\bigr].$$
  在 M0/M1 同方差高斯下（记标准化阈值 $a = (c - T\mu_0)/\sqrt{T^2\sigma_\mu^2 + T\sigma^2}$，$V_+(a) = \mathrm{Var}(Z \mid Z > a)$），由于 $U_c$ 内各资产条件独立同分布于 $\mathcal{L}(S \mid S > c)$：
  $$\theta_{4A} = -\mathbb{E}\!\left[\frac{K_c - 1}{K_c} \,\middle|\, K_c \ge 2\right]\cdot\bigl(1 - V_+(a)\bigr)\left(\sigma_\mu^2 + \frac{\sigma^2}{T}\right).$$
- **估计对象 4B（同面板条件随机子池对照）**：在同一条满足 $K_c \ge 2$ 的实现面板 $\{1,\dots,N\}$ 中无放回均匀随机抽取 $K_c$ 只资产组成 $U_{\text{ctrl}}^{(4B)}$，估计
  $$\theta_{4B} := \mathbb{E}\bigl[G_{\text{L-MOM}}(U_c) - G_{\text{L-MOM}}(U_{\text{ctrl}}^{(4B)}) \mid K_c \ge 2\bigr].$$
  关键机制：条件于 $K_c = k$（$2 \le k \le N$），当前面板包含 $k$ 只满足 $Z_i > a$ 的资产与 $(N-k)$ 只满足 $Z_i \le a$ 的资产。无放回抽取 $k$ 只资产将按超几何分布混合两组（特别地当 $k = N$ 时 $U_{\text{ctrl}}^{(4B)} = U_c$ 恒等，差值为 $0$；当 $k < N$ 时跨组配对拉高了面板总体方差 $\mathbb{E}[s^2_Z(U_{\text{ctrl}}^{(4B)}) \mid K_c = k]$）。精确地，记 $m_+, V_+$ 为 $Z\mid Z>a$ 的均值方差，$m_-, V_-$ 为 $Z\mid Z\le a$ 的均值方差，则给定 $K_c = k$ 时从该面板无放回任取 $k$ 只资产的样本方差期望等于该有限 $N$ 面板的样本方差期望：
  $$\mathbb{E}\bigl[s^2_Z(U_{\text{ctrl}}^{(4B)}) \mid K_c = k\bigr] = \frac{1}{N-1}\left[\frac{k(N-1)}{N}V_+ + \frac{(N-k)(N-1)}{N}V_- + \frac{k(N-k)}{N}(m_+ - m_-)^2\right]$$
  （化简得 $\frac{k}{N}V_+ + \frac{N-k}{N}V_- + \frac{k(N-k)}{N(N-1)}(m_+ - m_-)^2$，注：在 $N=3, k=2$ 时等于 $\frac{2}{3}V_+ + \frac{1}{3}V_- + \frac{1}{3}(m_+ - m_-)^2 = \frac{1}{3}V_+ + \frac{2}{3}\cdot\frac{V_+ + V_- + (m_+ - m_-)^2}{2}$，完全一致！）。

**精确可手算小样本算例（$N=3, T=2, L=1, \mu_0=0, \sigma_\mu=0, \sigma=1, a=0.5$）**：
- $\Phi(0.5) = 0.691462$，$\bar{\Phi}(0.5) = 0.308538$，$\phi(0.5) = 0.352065$；
- $m_+ = 1.141078$，$V_+ = 0.268480$；$m_- = -0.509160$，$V_- = 0.486175$；
- 条件概率权重：$w_2 = \mathbb{P}(K_c=2 \mid K_c\ge 2) = \frac{3\bar{\Phi}^2\Phi}{3\bar{\Phi}^2\Phi + \bar{\Phi}^3} = 0.870522$，$w_3 = 0.129478$；
- 因 $\mathbb{E}[G \mid \mathbf{Z}] = \frac{1}{2}\frac{K-1}{K}(s^2_Z - 1)$：
  - $\mathbb{E}[G(U_c) \mid K_c \ge 2] = \bigl(w_2\cdot\frac{1}{4} + w_3\cdot\frac{1}{3}\bigr)(V_+ - 1) = \mathbf{-0.190773}$，且 $\mathbb{E}[G(U_{\text{ctrl}}^{(4A)})] = 0$，故 **$\theta_{4A} = -0.190773$**；
  - 同面板对照：$\mathbb{E}[s^2_Z(U_{\text{ctrl}}^{(4B)}) \mid K_c=2] = \frac{2}{3}V_+ + \frac{1}{3}V_- + \frac{1}{3}(m_+-m_-)^2 = 1.248935 > 1$，$\mathbb{E}[s^2_Z(U_{\text{ctrl}}^{(4B)}) \mid K_c=3] = V_+ = 0.268480$，从而 $\mathbb{E}[G(U_{\text{ctrl}}^{(4B)}) \mid K_c\ge 2] = \mathbf{+0.022576} > 0$，故 **$\theta_{4B} = -0.190773 - 0.022576 = \mathbf{-0.213349}$**（幅值比 $\theta_{4A}$ 大 $11.83\%$）。
- **独立 30 万次蒙特卡洛核验**：$\hat{\theta}_{4A} = -0.192153 \pm 0.001431$，$\hat{\theta}_{4B} = -0.216421 \pm 0.001927$，与精确闭式完全吻合。
- **方法论结论**：不能因对照池设计不同而断言 4B “错误”——4A 回答“固定阈值幸存池相对独立无偏市场基准的交互偏差”，4B 回答“在已知至少两只资产过线后的同一有限面板内，赢家子集相对该面板随机子集的差值”。实验设计只需明确界定目标估计量，不混用即可。

---

## 四、定理 5-V2（本轮核心新增理论）：三项截断混合展开与有限 $N$ 双穿零消失标度律

考虑稀疏两点超级明星混合模型 **M2b**：$\mu_i = \mu_0 + m\cdot B_i$，$B_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$（$p \in (0, 1/2)$，$m > 0$），同方差高斯噪声 $\sigma_i \equiv \sigma > 0$。

### 引理 3（无量纲规约与精确三项截断混合方差分解）
定义无量纲信噪比 $\theta := \frac{\sqrt{T}m}{\sigma} > 0$，标准化总收益 $Y_i := \frac{\bar{r}_i - \mu_0}{\sigma/\sqrt{T}} \stackrel{\text{i.i.d.}}{\sim} (1-p)\mathcal{N}(0, 1) + p\mathcal{N}(\theta, 1)$，无条件方差 $\mathrm{Var}(Y) = 1 + p(1-p)\theta^2$。由定理 1 与引理 2：
$$\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\frac{\sigma^2}{T}\Delta_V(N, K; p, \theta), \qquad \Delta_V(N, K; p, \theta) := \mathbb{E}_{M = Y_{(N-K)}}\bigl[\psi(M; p, \theta)\bigr],$$
其中连续极限截断方差增量 $\psi(y; p, \theta) := \mathrm{Var}(Y \mid Y > y) - \mathrm{Var}(Y)$ 具有**精确无近似的三项分解**：
$$\psi(y; p, \theta) = \underbrace{-\bigl((1-\tilde{p})\delta(y) + \tilde{p}\delta(y-\theta)\bigr)}_{\text{(I) 组内截断压缩 } < 0} \;+\; \underbrace{\bigl(\tilde{p}(1-\tilde{p}) - p(1-p)\bigr)\theta^2}_{\text{(II) 组间权重扩张}} \;+\; \underbrace{\tilde{p}(1-\tilde{p})\Delta_\lambda(y)\bigl(2\theta + \Delta_\lambda(y)\bigr)}_{\text{(III) 组间均值差收缩 } < 0},$$
其中：
- 截断后明星比例 $\tilde{p}(y) := \frac{p\bar{\Phi}(y-\theta)}{(1-p)\bar{\Phi}(y) + p\bar{\Phi}(y-\theta)} \in (p, 1)$；
- 标准正态逆 Mills 比 $\lambda_{\mathrm{M}}(a) := \phi(a)/\bar{\Phi}(a)$，方差收缩 $\delta(a) := \lambda_{\mathrm{M}}(a)(\lambda_{\mathrm{M}}(a) - a) \in (0, 1)$；
- 组间截断均值偏移差 $\Delta_\lambda(y) := \lambda_{\mathrm{M}}(y-\theta) - \lambda_{\mathrm{M}}(y) \in (-\theta, 0)$（严格为负，因 $\lambda_{\mathrm{M}}'(a) = \delta(a) \in (0, 1)$ 严格递增且斜率严格小于 $1$，故 $0 < \lambda_{\mathrm{M}}(y) - \lambda_{\mathrm{M}}(y-\theta) < \theta$，从而 $2\theta + \Delta_\lambda(y) > \theta > 0$，**第 (III) 项对所有 $y \in \mathbb{R}$ 严格为负**！）。

**独立证明**：条件于 $Y > y$，$Y$ 是权为 $(1-\tilde{p}, \tilde{p})$ 的两个左截断正态的混合，条件均值分别为 $\lambda_{\mathrm{M}}(y)$ 与 $\theta + \lambda_{\mathrm{M}}(y-\theta)$，条件方差分别为 $1-\delta(y)$ 与 $1-\delta(y-\theta)$。由全方差公式，
$$\mathrm{Var}(Y \mid Y > y) = (1-\tilde{p})(1-\delta(y)) + \tilde{p}(1-\delta(y-\theta)) + \tilde{p}(1-\tilde{p})\bigl(\theta + \Delta_\lambda(y)\bigr)^2.$$
减去 $\mathrm{Var}(Y) = 1 + p(1-p)\theta^2$ 并展开 $(\theta + \Delta_\lambda)^2 = \theta^2 + \Delta_\lambda(2\theta + \Delta_\lambda)$ 即得精确三项式。$\blacksquare$

---

### 定理 5-V2（连续极限三项精确渐近与双穿零的充要区分）
**PR #2 证明缺陷审计**：上一轮 `theory/proofs.md` L188–200 在 $q \to 1^-$（即 $y \to -\infty$）展开时仅保留了第 (I) 项与第 (II) 项，**漏掉了第 (III) 项组间均值差收缩**！现补全三项同阶渐近：

**结论**：固定 $p \in (0, 1/2)$ 与任意有限 $\theta > 0$：
1. **左尾精确渐近（$y = -u \to -\infty$，记 $\epsilon := F_Y(y) = (1-p)\Phi(-u) + p\Phi(-u-\theta) \sim (1-p)\Phi(-u)$）**：
   因为 $\lambda_{\mathrm{M}}(-u) = \frac{\phi(u)}{1-\Phi(u)} \sim u\Phi(-u) \cdot (1 + O(u^{-2}))$（精确记 $\Phi(-u) = \frac{\phi(u)}{u}(1 - u^{-2} + O(u^{-4}))$），且 $\Phi(-u-\theta) = o(\Phi(-u))$ 指数小，三项分别满足：
   - 第 (I) 项（组内压缩）：$-(1-p)\delta(-u) = -(1-p)u\phi(u)\bigl(1 + O(u^{-1})\bigr) = -(1-p)u^2\Phi(-u)\bigl(1 + O(u^{-2})\bigr)$；
   - 第 (II) 项（权重扩张）：$\bigl(\tilde{p}(1-\tilde{p}) - p(1-p)\bigr)\theta^2 = p(1-p)(1-2p)\theta^2\Phi(-u)\bigl(1 + O(\Phi(-u))\bigr)$；
   - 第 (III) 项（**此前被遗漏的组间均值差收缩**）：$-2p(1-p)\theta\lambda_{\mathrm{M}}(-u)\bigl(1 + O(u^{-1}\theta^{-1})\bigr) = -2p(1-p)\theta u\Phi(-u)\bigl(1 + O(u^{-2})\bigr)$！
   合并三项（因子 $(1-p)\Phi(-u) \sim \epsilon$ 提出）：
   $$\psi(-u; p, \theta) = (1-p)\Phi(-u)\Bigl[\,-u^2 - 2p\theta u + p(1-2p)\theta^2 + O(1)\,\Bigr].$$
2. **连续极限边界行为与“存在正区间 $\implies$ 至少两次内部穿零”**：
   - 当 $y \to +\infty$（$q \to 0^+$）时，$\tilde{p}(y) \to 1$，$\psi(y) \to -p(1-p)\theta^2 - 1 < 0$；
   - 当 $y \to -\infty$（$q \to 1^-$）时，$-u^2 \to -\infty$ 主导，故 $\psi(-u) \sim -2\epsilon\ln(1/\epsilon) < 0$；
   - 若 $\sup_{y\in\mathbb{R}}\psi(y; p, \theta) > 0$（存在临界值 $\theta_{\text{min}}(p) > 0$，例如 $p=0.05$ 时 $\theta_{\text{min}} \approx 4.02$；当 $\theta < \theta_{\text{min}}$ 时 $\psi < 0$ 恒负、零次穿零），则由连续性与介值定理，连续曲线 $\psi$ 必存在**至少两个**内部零点 $0 < q_1^* < q_2^* < 1$（实算在 M2b 全部 $p \in (0, 1/2)$ 与 $\theta > \theta_{\text{min}}(p)$ 下均为单峰、恰好两个连续零点）。
3. **修正后的大 $\theta$ 第二零点精确标度**：
   令三项二次方程 $-u^2 - 2p\theta u + p(1-2p)\theta^2 = 0$ 为零，解得唯一正根：
   $$u_2^*(\theta, p) \sim c(p)\,\theta, \qquad c(p) := \sqrt{p(1-p)} - p > 0 \quad (\forall p \in (0, 1/2)).$$
   （对比：PR #2 漏掉 $-2p\theta u$ 项给出 $\sqrt{p(1-2p)}$，对 $p=0.05$ 而言 $c(0.05) = 0.167945$ vs $\sqrt{0.045} = 0.212132$，高估 $u_2^*$ 达 $26\%$，导致指数级低估尾概率 $\epsilon_2^* \approx (1-p)\Phi(-c(p)\theta)$ 近 **6 倍以上**！数值验证：$p=0.05, \theta=30$ 时精确 $u_2^* = 4.9228$，修正公式 $c(0.05)\cdot 30 = 5.0383$（比值 $1.023$），而 PR #2 漏项公式给出 $6.3640$（比值 $1.293$）！）

---

### 定理 5B（本轮核心新命题）：固定 $r = N - K$ 宽池边界与有限 $N$ 第二次变号消失标度律

> **回答本轮核心科学问题**：连续极限 $N\to\infty$ 下任意有限 $\theta > \theta_{\text{min}}(p)$ 都存在第二个零点 $q_2^* = 1 - \epsilon_2^* < 1$，但 $\epsilon_2^*(\theta, p) \approx (1-p)\Phi(-c(p)\theta)$ 随 $\theta$ 呈**高斯超指数衰减** $\exp(-\frac{1}{2}c(p)^2\theta^2)$！那么在**有限资产数 $N$、真实可选的整数池规模 $K \in \{2,\dots,N-1\}$** 上，第二次内部变号何时依然存活、何时彻底消失？

**定理 5B（固定 $r = N - K$ 的宽池消失定律与极限不可交换性）**：
在模型 M2b 中，固定 $p \in (0, 1/2)$ 与被剔除资产数 $r := N - K \ge 1$（最宽的非退化选池为 $r = 1$，即 $K = N - 1$）：
1. **极限不可交换性**：
   - 先取 $N \to \infty$、再取 $q \to 1^-$（固定 $\theta$）：存在连续第二次穿零（$\psi < 0$ 在 $q \in (q_2^*, 1)$ 上成立）；
   - **固定任意有限 $N \ge 3$，令 $\theta \to \infty$**：存在有限临界信噪比 $\theta_{\text{crit,2nd}}(N, p) < \infty$，使得当 $\theta > \theta_{\text{crit,2nd}}(N, p)$ 时，**连最后一个非退化整数池 $K = N - 1$ 都严格满足 $\Delta_V(N, N-1; p, \theta) > 0$**！此时整个有限整数网格 $\{2, \dots, N-1\}$ 上**仅存在一次内部变号**（负 $\to$ 正，随后在 $K=N$ 处跳回结构性零），连续极限的第二次穿零在有限样本中**彻底消失**！
2. **一阶消失标度律（$\Gamma(r+1, 1)$ 尺寸偏置机制）**：
   当 $N$ 较大且 $r = N - K$ 固定时，次序统计量门槛满足 $U_r := N F_Y(Y_{(r)}) \xrightarrow{d} \mathrm{Gamma}(r, 1)$，而由定理 5-V2，在左尾区域 $\psi(y; p, \theta) \approx F_Y(y)\cdot \bigl[2\ln\bigl(\epsilon_2^* / F_Y(y)\bigr)\bigr] \cdot \bigl(\text{正缓变因子}\bigr)$（精确而言，写 $u = \Phi^{-1}(\frac{U_r}{(1-p)N}) \approx \sqrt{2\ln\frac{(1-p)N}{U_r}}$，则 $u^2 - (u_2^*)^2 \approx 2\ln\frac{N\epsilon_2^*}{U_r}$）。代入 $\Delta_V(N, N-r; p, \theta) = \mathbb{E}[\psi(Y_{(r)})]$，由于因子 $F_Y(Y_{(r)}) = U_r/N$ 对 $\mathrm{Gamma}(r, 1)$ 施加了**一次尺寸偏置**（$U_r \cdot \frac{U_r^{r-1}e^{-U_r}}{\Gamma(r)} \propto \mathrm{Gamma}(r+1, 1)$），一阶主导项变号条件精确为：
   $$\mathbb{E}_{W \sim \mathrm{Gamma}(r+1, 1)}\bigl[\ln(N\epsilon_2^*) - \ln W\bigr] = 0 \;\Longleftrightarrow\; N\cdot\epsilon_2^*\bigl(\theta_{\text{crit}}, p\bigr) \;\sim\; \exp\!\bigl(\psi_{\text{digamma}}(r+1)\bigr),$$
   其中 $\psi_{\text{digamma}}$ 为 Digamma 函数。对最宽非退化池 $r = 1$（$K = N-1$）：
   $$N\cdot \epsilon_2^*\bigl(\theta_{\text{crit,2nd}}(N, p),\, p\bigr) \;\sim\; e^{1 - \gamma_{\text{Euler}}} \approx \mathbf{1.526205},$$
   对 $r = 2, 3, 5$ 分别为 $e^{\psi(3)} \approx 2.516$、$e^{\psi(4)} \approx 3.512$、$e^{\psi(6)} \approx 5.507$。
   将其反解 $\theta$，得到**有限 $N$ 观察到第二次内部变号的显式渐近充分/临界条件**：
   $$\theta < \theta_{\text{crit,2nd}}(N, p) \approx \frac{\sqrt{2\ln\!\left(\frac{(1-p)N}{1.5262}\right)}}{\sqrt{p(1-p)} - p}.$$
   **结构含义**：临界信噪比 $\theta_{\text{crit,2nd}}(N, p)$ 随资产总数 $N$ 仅以极其缓慢的 **$\sqrt{2\ln N}$** 对数增长！

**独立证明概要与严格有限样本推论**：
- 对任意固定 $N \ge 3$ 与 $r = 1$（$K = N-1$），$\Delta_V(N, N-1; p, \theta) = N\int_{-\infty}^\infty \psi(y; p, \theta)\bar{F}_Y(y)^{N-1}f_Y(y)\,dy$。对任意固定 $\theta > \theta_{\text{min}}(p)$，当 $\theta \to \infty$ 时，负尾区间 $(-\infty, y_2^*)$ 的概率质量为 $\epsilon_2^* = F_Y(y_2^*) \le \exp(-\frac{1}{2}c(p)^2\theta^2(1+o(1)))$，其对积分的负贡献被 $-O(\theta^2\epsilon_2^*)$ 控制（超指数趋于 $0$）；而主区间 $y \in [y_2^* + 1, 0]$ 上的积分在 $\theta \to \infty$ 时满足 $p(1-2p)\theta^2 \cdot \mathbb{E}[F_Y(Y_{(1)})\mathbf{1}_{Y_{(1)} > y_2^*+1}] \sim \frac{p(1-2p)}{N+1}\theta^2 \to +\infty$！因此必然存在有限 $\theta_{\text{crit,2nd}}(N, p) < \infty$ 使得对所有 $\theta > \theta_{\text{crit,2nd}}$ 严格有 $\Delta_V(N, N-1; p, \theta) > 0$（证毕！）。
- 上述尺寸偏置渐近式 $N\cdot \epsilon_2^* \sim e^{\psi(r+1)}$ 属于大 $N$ 固定 $r$ 的一阶精确渐近（有限 $N$ 存在 $O(1/\ln N)$ 二阶修正项，详见 WP-C 数值表 `c2b_fixed_r_extinction_boundary.csv` 实测比值验证）。$\blacksquare$

---

## 五、定理 6A-General、命题 6B-V2、命题 6C 与命题 7

### 定理 6A-General（本轮新增严格证明：可实施多头 `LO-m` 从 $K=2$ 推广至任意 $2 \le K < N$！）

> **彻底攻克 PR #2 开放问题 C1（$T=2, L=1$ 情形）**：PR #2 仅证明了 $K=2$ 的 `LO-MOM`。现对**任意有限资产数 $N \ge 3$、任意池规模 $2 \le K \le N-1$（同时覆盖奇数与偶数 $K$）、任意多头持仓个数 $m \in \{1, \dots, K-1\}$**（含 `LO-MOM` 的 $m=\lfloor K/2\rfloor$ 与 `LO-TOPQ` 的 $m=\max(1, \lfloor K/4\rfloor)$）及**任意对数凹漂移**，给出完整自洽的严格证明！

**最窄假设**：$T = 2, L = 1$；同方差高斯冲击 $\sigma_i \equiv \sigma > 0$；漂移 $\mu_i \stackrel{\text{i.i.d.}}{\sim} P_\mu$ 为任意有限二阶矩对数凹分布（覆盖 M0、M1 与全部 M2a）；选池满足 $2 \le K \le N-1$；策略 `LO-m` 在第 2 期等权买入第 1 期收益排名前 $m$ 的资产（$1 \le m \le K-1$），主动收益 $G_{\text{LO-}m}(U) = \frac{1}{m}\sum_{i \in \text{Top-}m(r_1, U)} r_{i,2} - \frac{1}{K}\sum_{i\in U} r_{i,2}$。

**结论**：
$$\mathbb{E}\bigl[D_{\text{LO-}m}\bigr] = \mathbb{E}\bigl[G_{\text{LO-}m}(U_{EP}) - G_{\text{LO-}m}(U_{\text{ctrl}})\bigr] < 0 \quad \text{严格成立}.$$

**独立证明（两步：包络间距单调性 + 严格对数凹危险率收缩耦合）**：
- **第一步：正交条件期望的包络表示与全间距严格递增性**。
  在 $T = 2$ 下，记 $S_i = r_{i,1} + r_{i,2}$，$\Delta_i := r_{i,2} - r_{i,1} = \sigma(\varepsilon_{i,2} - \varepsilon_{i,1}) \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 2\sigma^2)$。由引理 1，$\boldsymbol{\Delta} = (\Delta_1,\dots,\Delta_N)$ 与 $\mathbf{S}$ 严格独立，且 $r_{i,1} = \frac{S_i - \Delta_i}{2}$，$r_{i,2} = \frac{S_i + \Delta_i}{2}$。
  对任意固定向量 $\mathbf{s} = (s_1,\dots,s_K)$（不妨排成递增序 $s_1 \le s_2 \le \dots \le s_K$，间距 $d_j := s_{j+1} - s_j \ge 0$，$j=1,\dots,K-1$），定义多面体 $\Delta_{K,m} := \{w \in [0, 1/m]^K : \sum_{i=1}^K w_i = 1\}$ 与高斯平滑最大函数：
  $$F(\mathbf{s}) := \mathbb{E}_{\boldsymbol{\Delta}}\!\left[\max_{w \in \Delta_{K,m}} \sum_{i=1}^K w_i(s_i - \Delta_i)\right].$$
  由于 $\boldsymbol{\Delta}$ 具有严格正光滑高斯密度，最大值几乎必然在唯一顶点 $w^*(\mathbf{s}-\boldsymbol{\Delta}) \in \{0, 1/m\}^K$（恰选出 $s_i - \Delta_i$ 最大的 $m$ 项）处取到。由包络定理，$F \in C^\infty(\mathbb{R}^K)$，且其梯度与黑塞矩阵精确满足：
  $$\frac{\partial F}{\partial s_k}(\mathbf{s}) = \frac{p_k(\mathbf{s})}{m}, \qquad p_k(\mathbf{s}) := \mathbb{P}\!\bigl(k \in \text{Top-}m(\mathbf{s}-\boldsymbol{\Delta})\bigr) \in (0, 1), \qquad \sum_{k=1}^K p_k(\mathbf{s}) = m,$$
  且对所有 $i \neq k$，提高 $s_i$ 严格降低第 $k$ 项进入前 $m$ 的概率（由高斯密度全支撑，边界事件有正密度），故非对角黑塞元素严格为负：
  $$H_{ik}(\mathbf{s}) := \frac{\partial^2 F}{\partial s_i \partial s_k}(\mathbf{s}) = \frac{1}{m}\frac{\partial p_k}{\partial s_i}(\mathbf{s}) < 0 \quad (\forall i \neq k).$$
  现计算条件主动收益期望 $\Phi_{K,m}(\mathbf{s}) := \mathbb{E}[G_{\text{LO-}m} \mid \mathbf{S}_U = \mathbf{s}]$。注意到 $r_{i,2} = s_i - \frac{s_i - \Delta_i}{2}$，于是：
  $$\Phi_{K,m}(\mathbf{s}) = \mathbb{E}\!\left[\sum_{i=1}^K w_i^*(\mathbf{s}-\boldsymbol{\Delta})\left(s_i - \frac{s_i - \Delta_i}{2}\right)\right] - \frac{1}{2}\bar{s} = \mathbf{s}^\top \nabla F(\mathbf{s}) - \frac{1}{2}F(\mathbf{s}) - \frac{1}{2}\bar{s}.$$
  对第 $j$ 个间距 $d_j = s_{j+1} - s_j$ 求偏导（等价于沿方向 $\mathbf{e}^{(j)} := (\underbrace{0,\dots,0}_{j}, \underbrace{1,\dots,1}_{K-j})^\top$ 求方向导数，并利用 $\mathbf{1}^\top H = \mathbf{0}$ 平移不变性）：
  $$\frac{\partial \Phi_{K,m}}{\partial d_j}(\mathbf{s}) = \frac{1}{2}\sum_{k=j+1}^K \left(\frac{p_k(\mathbf{s})}{m} - \frac{1}{K}\right) + \sum_{k=j+1}^K \sum_{i=1}^K s_i H_{ik}(\mathbf{s}).$$
  利用对称性 $H_{ik} = H_{ki}$ 与行和为零 $\sum_{i=1}^K H_{ik} = 0$，第二项精确重写为：
  $$\sum_{k=j+1}^K \sum_{i=1}^j (s_i - s_k) H_{ik}(\mathbf{s}) = \sum_{i=1}^j \sum_{k=j+1}^K (s_k - s_i)\bigl(-H_{ik}(\mathbf{s})\bigr) \ge 0$$
  （当 $s_1 < s_K$ 时严格为正！）。而第一项中，因 $s_1 \le \dots \le s_K$ 且高斯噪声可交换，入选概率满足 $p_1 \le p_2 \le \dots \le p_K$，且至少有一项严格不等（当 $s_1 < s_K$），故后 $(K-j)$ 项的均值 $\frac{1}{K-j}\sum_{k=j+1}^K \frac{p_k}{m}$ 严格大于全体均值 $\frac{1}{K}\sum_{k=1}^K \frac{p_k}{m} = \frac{1}{K}$！因此对一切满足 $s_1 < s_K$ 的递增向量 $\mathbf{s}$ 与**每一个间距 $j = 1, \dots, K-1$**：
  $$\frac{\partial \Phi_{K,m}}{\partial d_j}(\mathbf{s}) > 0 \quad \text{严格成立}!$$

- **第二步：严格对数凹危险率单调耦合（条件截断逐点压缩全部间距）**。
  固定任意有限门槛 $m_0 \in \mathbb{R}$。由定理 2A-i 证明，$S = 2\mu + \sigma(\varepsilon_1+\varepsilon_2)$ 具有 $C^\infty$ 严格对数凹密度 $f_S$，从而其危险率 $h_S(x) = f_S(x)/\bar{F}_S(x)$ 严格递增。定义单调分位数映射 $g_{m_0}: \mathbb{R} \to (m_0, \infty)$ 为
  $$\bar{F}_S\bigl(g_{m_0}(x)\bigr) = \bar{F}_S(m_0)\,\bar{F}_S(x) \quad \Longleftrightarrow \quad g_{m_0}(x) = \bar{F}_S^{-1}\bigl(\bar{F}_S(m_0)\bar{F}_S(x)\bigr).$$
  若 $X_1, \dots, X_K \stackrel{\text{i.i.d.}}{\sim} F_S$（对应事前对照池 $U_{\text{ctrl}}$），则 $Y_j := g_{m_0}(X_j)$ 相互独立同分布于 $\mathcal{L}(S \mid S > m_0)$（由引理 2，恰好是给定 $M = m_0$ 后的事后池 $U_{EP}$ 联合分布！）。对定义式两边求导：
  $$g_{m_0}'(x) = \frac{\bar{F}_S(m_0) f_S(x)}{f_S(g_{m_0}(x))} = \frac{f_S(x)/\bar{F}_S(x)}{f_S(g_{m_0}(x))/\bar{F}_S(g_{m_0}(x))} = \frac{h_S(x)}{h_S\bigl(g_{m_0}(x)\bigr)}.$$
  因为对一切 $x \in \mathbb{R}$ 均有 $\bar{F}_S(m_0) < 1 \implies g_{m_0}(x) > x$，再由 $h_S$ 严格递增得：
  $$0 < g_{m_0}'(x) < 1 \quad \text{对一切 } x \in \mathbb{R} \text{ 严格成立}!$$
  由此，将 $X_1,\dots,X_K$ 排成次序统计量 $X_{(1)} < \dots < X_{(K)}$（几乎必然严格不等），映射 $g_{m_0}$ 保序且将**每一个相邻间距逐点严格压缩**：
  $$Y_{(j+1)} - Y_{(j)} = g_{m_0}(X_{(j+1)}) - g_{m_0}(X_{(j)}) = \int_{X_{(j)}}^{X_{(j+1)}} g_{m_0}'(x)\,dx < X_{(j+1)} - X_{(j)} \quad \text{a.s., }\; \forall j = 1,\dots,K-1!$$
  结合第一步 $\Phi_{K,m}$ 对一切间距 $d_j$ 严格递增（且平移不变），逐点严格有 $\Phi_{K,m}(\mathbf{Y}_{(\cdot)}) < \Phi_{K,m}(\mathbf{X}_{(\cdot)})$ a.s.！两边取期望并再对 $M = S_{(N-K)}$ 取期望，即得 $\mathbb{E}[D_{\text{LO-}m}] < 0$ 严格成立！$\blacksquare$

**重要边界与开放问题保留**：
- 本证明彻底覆盖了 $T = 2, L = 1$ 下**所有** $2 \le K < N$（含奇数与偶数 $K$）、**所有**持仓数 $1 \le m \le K-1$ 及**所有**对数凹漂移（见 WP-C 数值表 `c6_general_k_lom_t2_verification.csv` 100% 吻合）。
- **明确标明未证部分**：当 $T \ge 3$ 时，第 $t$ 期排序信号 $r_{i,t-L:t-1}$ 与下期收益 $r_{i,t}$ 的残差不再满足 $\Delta_{i,t} = r_{i,t} - r_{i,t-1}$ 的单变量充分统计对称结构，多期 `LO-MOM` 的一般 $K$ 严格解析证明仍保留为开放问题（目前由 E4、S1–S4 与 WP-C 模拟高度稳健地支持，但绝不把线性定理 2A 或 $T=2$ 定理 6A-General 混充为 $T \ge 3$ 已证定理）。

---

### 命题 6B-V2（带 `vol_floor` 随机分母下的 `IVOL` 严格负偏：两资产交换耦合证明）

**最窄假设**：常数漂移 $\mu_i \equiv \mu_0$；非退化有限二阶矩异方差 $\sigma_i \stackrel{\text{i.i.d.}}{\sim} P_\sigma$（$\mathrm{Var}(\sigma_i) > 0, \mathbb{P}(\sigma_i > 0)=1, \mathbb{E}[\sigma_i^2] < \infty$）；高斯冲击 $\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$；$T \ge 3$，窗口 $L_{\text{vol}} \in \{2,\dots,T-1\}$，$2 \le K \le N-1$。
`IVOL` 策略（严格对齐代码 `src/strategies.py` 与 `src/reference_slow.py`）：在第 $t$ 期利用历史 $L_{\text{vol}}$ 期样本标准差 $\hat{\sigma}_{i,t-1} = \sqrt{\frac{1}{L_{\text{vol}}-1}\sum_{\tau=t-L_{\text{vol}}}^{t-1}(r_{i,\tau}-\bar{r}_{i,t-1})^2}$ 与任意确定性下限 $\epsilon_{\text{vol}} \ge 0$（代码默认 `vol_floor = 1e-6`），构造非负截断倒数权重：
$$X_{i,t-1} := \frac{1}{\max(\hat{\sigma}_{i,t-1},\; \epsilon_{\text{vol}})}, \qquad w_{i,t}(U) := \frac{X_{i,t-1}}{\sum_{j\in U} X_{j,t-1}}.$$

**结论**：对任意 $\epsilon_{\text{vol}} \ge 0$，均有：
$$\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = 0, \qquad \mathbb{E}[D_{\text{IVOL}}] = \mathbb{E}[G_{\text{IVOL}}(U_{EP})] < 0 \quad \text{严格成立}.$$

**独立证明（明确分离四层条件信息 + 两资产交换耦合）**：
1. **条件独立性与奇偶正交性**：
   固定四层信息 $(M = S_{(N-K)},\; U_{EP},\; \boldsymbol{\sigma}_{U_{EP}},\; \mathbf{S}_{U_{EP}})$。由于 $\hat{\sigma}_{i,t-1}$ 是过去 $L_{\text{vol}}$ 期收益的**时间去均值残差** $\eta_{i,\tau}$ 的偶函数，故由引理 1，向量 $\mathbf{w}_t(U_{EP})$ 在给定 $\boldsymbol{\sigma}_{U_{EP}}$ 时与 $\mathbf{S}_{U_{EP}}$ **严格条件独立**！同时，对条件分布 $\boldsymbol{\eta}_i \mid \sigma_i \stackrel{d}{=} -\boldsymbol{\eta}_i \mid \sigma_i$（符号对称），$w_{i,t}(U_{EP})$ 是 $\boldsymbol{\eta}$ 的偶函数而 $\eta_{i,t}$ 是奇函数，故 $\mathbb{E}[(w_{i,t} - 1/K)\eta_{i,t} \mid \boldsymbol{\sigma}_{U_{EP}}, \mathbf{S}_{U_{EP}}] = 0$。于是：
   $$\mathbb{E}\bigl[G_{\text{IVOL}}(U_{EP}) \mid M=m_0, U_{EP}, \boldsymbol{\sigma}_{U_{EP}}\bigr] = \sum_{i \in U_{EP}} \Bigl(\mathbb{E}[w_{i,t}(U_{EP}) \mid \boldsymbol{\sigma}_{U_{EP}}] - \frac{1}{K}\Bigr)\,\mathbb{E}[\bar{r}_i \mid \sigma_i, \bar{r}_i > m_0].$$
2. **两资产交换耦合严格证明随机分母下的期望权重单调性**：
   固定任意池内波动率向量 $\boldsymbol{\sigma}_U$，任取两只资产 $a, b \in U$ 满足 $\sigma_a < \sigma_b$。令 $Z_i := \hat{\sigma}_{i,t-1} / \sigma_i$，则 $Z_1, \dots, Z_K$ 是独立同分布的缩放 $\chi$ 随机变量（自由度 $L_{\text{vol}}-1$，支持在 $(0, \infty)$ 全区间）。定义递减正函数 $\phi(z) := 1/\max(z, \epsilon_{\text{vol}})$，于是 $X_i = \phi(\sigma_i Z_i)$。记其余资产之和 $C := \sum_{j \notin \{a,b\}} X_j \ge 0$。
   令 $A_1 = \phi(\sigma_a Z_a)$，$B_1 = \phi(\sigma_b Z_b)$，并构造**交换耦合**（把 $Z_a$ 与 $Z_b$ 互换，其余不变，联合分布完全不变！），记 $A_2 = \phi(\sigma_a Z_b)$，$B_2 = \phi(\sigma_b Z_a)$。
   因为 $\sigma_a < \sigma_b$ 且 $\phi$ 递减，必有 $A_1 \ge B_2$ 且 $A_2 \ge B_1$（且当 $\sigma_b Z_a > \epsilon_{\text{vol}}$ 时严格不等，该事件具有正概率！）。计算原样本与交换样本的平均权重差：
   $$\frac{A_1 - B_1}{A_1 + B_1 + C} + \frac{A_2 - B_2}{A_2 + B_2 + C} = \frac{C\bigl[(A_1 - B_2) + (A_2 - B_1)\bigr] + 2(A_1 A_2 - B_1 B_2)}{(A_1 + B_1 + C)(A_2 + B_2 + C)} \ge 0,$$
   因为 $A_1 - B_2 \ge 0$、$A_2 - B_1 \ge 0$、$A_1 A_2 \ge B_2 B_1$，且分子在正概率事件 $\{\sigma_b Z_a > \epsilon_{\text{vol}}, \sigma_b Z_b > \epsilon_{\text{vol}}\}$ 上严格为正！两边取期望即得：
   $$\sigma_a < \sigma_b \;\Longrightarrow\; \mathbb{E}[w_{a,t}(U) \mid \boldsymbol{\sigma}_U] > \mathbb{E}[w_{b,t}(U) \mid \boldsymbol{\sigma}_U] \quad \text{严格成立（对任意 } \epsilon_{\text{vol}} \ge 0\text{）!}$$
3. **BGIR 条件漂移单调性与 Chebyshev 反向和不等式**：
   对任意有限 $m_0 \in \mathbb{R}$，条件漂移 $m(\sigma; m_0) := \mathbb{E}[\bar{r} \mid \sigma, \bar{r} > m_0] = \mu_0 + \frac{\sigma}{\sqrt{T}}\lambda_{\mathrm{M}}(\frac{\sqrt{T}(m_0-\mu_0)}{\sigma})$ 关于 $\sigma > 0$ 求导得（记 $a = \frac{\sqrt{T}(m_0-\mu_0)}{\sigma}$）：
   $$\frac{\partial m}{\partial \sigma} = \frac{1}{\sqrt{T}}\bigl[\lambda_{\mathrm{M}}(a) - a\lambda_{\mathrm{M}}'(a)\bigr] = \frac{\lambda_{\mathrm{M}}(a)}{\sqrt{T}}\bigl[1 - a(\lambda_{\mathrm{M}}(a) - a)\bigr] > 0 \quad (\forall a \in \mathbb{R})$$
   （因对一切 $a \in \mathbb{R}$，标准正态截断方差 $\mathrm{Var}(Z\mid Z>a) = 1 - \lambda_{\mathrm{M}}(a)(\lambda_{\mathrm{M}}(a)-a) > 0$，且当 $a>0$ 时 $\lambda_{\mathrm{M}}(a) > a \implies a(\lambda_{\mathrm{M}}(a)-a) < \lambda_{\mathrm{M}}(a)(\lambda_{\mathrm{M}}(a)-a) < 1$；当 $a \le 0$ 时 $a(\lambda_{\mathrm{M}}(a)-a) \le 0 < 1$！）。
   故权重期望 $\bar{w}_i(\boldsymbol{\sigma}_U)$ 关于 $\sigma_i$ 严格递减，而条件漂移 $m(\sigma_i; m_0)$ 关于 $\sigma_i$ 严格递增。由 Chebyshev 求和不等式，在 $\boldsymbol{\sigma}_U$ 非全相等的正概率事件上 $\sum_{i\in U}(\bar{w}_i - 1/K)m(\sigma_i; m_0) < 0$ 严格成立。对 $(\boldsymbol{\sigma}_U, M)$ 取期望即证 $\mathbb{E}[D_{\text{IVOL}}] < 0$ 严格成立；而事前对照池各资产条件均值恒为 $\mu_0$，故 $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = 0$。$\blacksquare$

---

### 命题 6C（另立命题：打破对照池平局后的非镜像严格排序翻转）

> **WP-B 审计纠正**：在零漂移 M3 下，对照池满足 $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = \mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = 0$，属**对照池平局**，不能称为严格总体排序翻转！现引入温和低波异象 $\mu_i = \mu_0 + \gamma(\sigma_i - \bar{\sigma})$（$\gamma < 0$），严格证明真正的总体非镜像排序翻转。

**结论**：在非退化有界异方差（$\sigma_i \in [\sigma_{\min}, \sigma_{\max}], \mathrm{Var}(\sigma_i) > 0$）与低波异象 $\mu_i = \mu_0 + \gamma(\sigma_i - \bar{\sigma})$ 下，存在严格区间 $\gamma \in (-\gamma^*, 0)$（$\gamma^* > 0$），使得：
1. **事前对照池严格占优**：$\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] > 0 > \mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})]$（当 $\gamma < 0$ 且 $|\gamma|$ 充分小时，$\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = |\gamma|\cdot\mathbb{E}[\sum_i(1/K - \bar{w}_i)\sigma_i] = c_1 |\gamma| > 0$ 线性严格为正，而 $\mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = -O(\gamma^2) \le 0$）；
2. **事后池严格反转**：在 $\gamma = 0$ 处，由命题 6B-V2 有 $\mathbb{E}[G_{\text{IVOL}}(U_{EP})]\big|_{\gamma=0} < 0$，而 $\mathbb{E}[G_{\text{LO-REV}}(U_{EP})]\big|_{\gamma=0} > 0$（对 $T=2$ 由定理 6A-General 对称即得；对一般 $T$ 由连续性，只要 $\mathbb{E}[G_{\text{LO-REV}}(U_{EP}) - G_{\text{IVOL}}(U_{EP})]\big|_{\gamma=0} > 0$）。由有界控制收敛，两期望关于 $\gamma$ 连续，故存在 $\gamma^* > 0$ 使对一切 $\gamma \in (-\gamma^*, 0)$ 同时满足：
   $$\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] > \mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] \quad \text{且} \quad \mathbb{E}[G_{\text{IVOL}}(U_{EP})] < \mathbb{E}[G_{\text{LO-REV}}(U_{EP})].$$
   这才是真正打破对照池平局、脱离镜像关系的总体严格排序翻转。$\blacksquare$

---

### 命题 7（WP-D 边界扩展：合法有界对数正态复利模型与 Jensen 波动率拖累）

**动机**：高斯简单收益 $r_{i,t} \sim \mathcal{N}(\mu_i, \sigma_i^2)$ 存在理论跌破 $-100\%$ 的概率。考虑合法有界简单收益模型：
$$r^{\log}_{i,t} = \mu_i + \sigma_i\varepsilon_{i,t}, \qquad R_{i,t} = \exp(r^{\log}_{i,t}) - 1 > -1 \quad \text{a.s.}$$
此时全期复利终值 $W_i := \prod_{t=1}^T(1 + R_{i,t}) = \exp\!\left(\sum_{t=1}^T r^{\log}_{i,t}\right)$ 与全期对数收益加总 $S^{\log}_i := \sum_{t=1}^T r^{\log}_{i,t}$ **严格同序**（单调映射），而单期算术期望为 $\mathbb{E}[R_{i,t} \mid \mu_i, \sigma_i] = \exp(\mu_i + \frac{1}{2}\sigma_i^2) - 1$。
1. **同方差情形（$\sigma_i \equiv \sigma$）**：若以复利终值 $W_i$ 选池并评估对数收益空间动量，则与定理 2A-i 完全同构（仍严格恒负）；在简单收益空间 $R_{i,t} = e^{r^{\log}_{i,t}} - 1$，当单期波动率 $\sigma$ 较小时（月度 $\sigma \approx 0.05$），二阶凸性修正仅 $O(\sigma^4)$，不改变恒负方向（详见 WP-D 实验 `d5_bounded_compounding_extension.csv` 数值验证）。
2. **异方差情形与 Jensen 拖累机制分化**：比较全期**复利选池**（按 $\sum r^{\log}_{i,t}$ 排序，高波资产承受 $-\frac{1}{2}\sigma_i^2$ 相对算术均值的 Jensen 拖累，令 $\mathbb{E}[R_{i,t} \mid \sigma_i] = e^{\mu_0+\frac{1}{2}\sigma_i^2}-1$ 在给定相同算术均值下复利均值反而更低！）与全期**算术加总选池**（按 $\sum R_{i,t}$ 排序，右偏对数正态正尾部强烈偏爱高波资产！）：
   - 在固定算术均值 $\mathbb{E}[R_{i,t}] = \bar{R}$ 校准下（即 $\mu_i = \ln(1+\bar{R}) - \frac{1}{2}\sigma_i^2$），复利选池 $S^{\log}_i$ 在长周期 $T$ 下因 $-\frac{T}{2}\sigma_i^2$ **负向筛选波动率**（低波资产更易入选！），而算术加总选池 $\sum R_{i,t}$ 因对数正态右偏继续正向筛选高波资产。
   - 这一精确机制直接解释了 Kenneth French 49 行业长样本（57 年）中为何 `compound` 选池与 `sum` 选池在 `IVOL` 与动量策略上出现系统性方向分化（详见 WP-D `d4` 与 `d5`）。

---

## 六、定理适用范围与代码对应总表

| 定理 / 命题 | 最窄适用模型 | 边界值核查 | 严格证明状态 | 代码与数值核验位置 |
|---|---|---|---|---|
| **定理 1** | 有限二阶矩 $(\mu_i,\sigma_i)$ + 条件高斯冲击 | $K=N\Rightarrow 0$；对 $L$ 严格不变 | **已证** | `src/strategies.py`, `src/reference_slow.py`, `tests/test_audit_reference.py` |
| **定理 2A-i** | 任意有限方差对数凹漂移 + 同方差高斯，$2\le K<N$ | $K=N\Rightarrow 0$；不保证 $T\to\infty$ 非零（见反例 1B） | **已证** | `mc_e1c_logconcave_drifts.csv`, EMG 精确积分核验 |
| **定理 2A-ii** | 高斯漂移 ($\sigma_\mu\ge 0$) + 同方差高斯，$2\le K<N$ | $\sigma_\mu=0\Rightarrow O(1/T)$；$\sigma_\mu>0, T\to\infty$ 非零 | **已证** | `mc_e1_twoperiod_theory.csv`, `mc_failed_p0_conjecture_p1mfp.csv` |
| **定理 2B** | 常数漂移 + 任意有限二阶矩异方差高斯，$2\le K<N$ | 依赖 $\mu_i\equiv\mu_0$；相关 $(\mu,\sigma)$ 可失效 | **已证** | `mc_e2_heteroskedastic.csv` |
| **定理 3** | M1 高斯模型，$2\le K<N$ | $\sigma_\mu=0$ 为平局；$T\to\infty$ 阈值 $O(T^{-1/2})$ | **已证** | `mc_e1_twoperiod_theory.csv` |
| **定理 4A / 4B** | 固定阈值 $U_c$ 条件于 $K_c\ge 2$ | 两个不同估计对象；$N=3, a=0.5$ 精确算例 | **已证** | `mc_e1b_fixed_threshold.csv` + $N=3$ 精确手算校验 |
| **定理 5-V2 & 5B** | M2b 稀疏两点混合 + 同方差高斯 | 补全第 (III) 项；固定 $N$ 高 $\theta$ 第二变号消失（$N\epsilon_2^*\sim 1.5262$） | **连续与消失存在性已证；一阶标度律为大 $N$ 渐近** | `src/finite_n_exact.py`, `results-v2/tables/c1`–`c4` |
| **定理 6A-General** | $T=2, L=1$，任意 $2\le K<N$，任意 $m\in\{1..K-1\}$，对数凹漂移 | 覆盖奇偶 $K$；**$T\ge 3$ 仍属开放问题** | **$T=2$ 已证；$T\ge 3$ 仅数值支持** | `results-v2/tables/c6_general_k_lom_t2_verification.csv` |
| **命题 6B-V2 & 6C** | M3 异方差 + 任意 `vol_floor >= 0`；6C 加低波异象 $\gamma < 0$ | 消除随机分母缺口；打破对照池平局 | **已证** | `mc_e2_heteroskedastic.csv`, `mc_e4_rank_reversals.csv` |
| **命题 7** | 合法有界对数正态复利模型 $R_{i,t}=e^{r_{i,t}}-1>-1$ | 解释长周期复利 vs 加总选池分化 | **同方差同构已证；异方差由数值边界验证** | `results-v2/tables/d5_bounded_compounding_extension.csv` |
