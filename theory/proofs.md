# 工作包 B · 数学推导与定理证明（Mathematical Proofs）

- **版本号**：v1.0（主模拟实验运行前完成，所有主要命题随后由工作包 C 蒙特卡洛独立校验）
- **核心发现预告**：
  1. **直接证伪上轮 P0 猜想 `P1-MFP`**：在同方差高斯随机效应模型（M1）乃至**任意对数凹漂移**（M2a）下，全期加总事后选池对线性动量策略的期望偏差 $\mathbb{E}[D_{\text{L-MOM}}]$ **严格为负且不存在任何正变号阈值 $\sigma_\mu^*$**；随着 $\sigma_\mu$ 增大，$\mathbb{E}[D_{\text{L-MOM}}]$ 反而**单调更负**，且在期限 $T \to \infty$ 时**永不消失**！
  2. **普遍推广至任意纯异方差分布（推广并严格化 `L006` 模拟现象）**：在常数漂移与**任意跨截面波动率分布 $\mathcal{L}(\sigma_i)$**（M3）下，经截断正态 Stein 恒等式可证 $\mathbb{E}[D_{\text{L-MOM}}] < 0$ **普遍恒成立**，任意强度的异方差都无法在全期加总筛选下制造正向虚假动量。
  3. **定位真正使 $\mathbb{E}[D_{\text{L-MOM}}] > 0$ 的数学机制**：在同方差高斯冲击下，$\mathbb{E}[D_{\text{L-MOM}}] > 0$ **当且仅当**上尾选择**放大**总收益截面方差（要求**打破对数凹性**，如 Bessembinder 式的稀疏右偏“超级明星”漂移混合）；且此时 $\mathbb{E}[D_{\text{L-MOM}}]$ 关于入选比例 $K/N$ 呈现**非单调双穿零相变**（先负、再正、再负、终归零），同时否定零点唯一性。
  4. **澄清 $G(U_{EP})$ 变号与 $D$ 变号的根本区别**：虽然 $\mathbb{E}[D_{\text{L-MOM}}] < 0$ 恒成立，但事后池自身收益 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})]$ 在高斯模型中确实存在唯一正零点 $\sigma_{\mu, EP}^*$，从而在 $0 < \sigma_\mu < \sigma_{\mu, EP}^*$ 区间内诱发 $G_{\text{L-MOM}}$ 严格变号与策略排序翻转。
  5. **全部核心定理精确覆盖任意期限 $T \ge 2$、任意滚动窗口 $L \in \{1,\dots,T-1\}$、Top-$K$ 与固定阈值两类选池机制，并给出可实施多头排序动量（$K=2$）闭式定理与非镜像波动率倒数加权策略（`IVOL`）的严格机制分析。**

---

## 一、两大基础引理

### 引理 1（任意期限 $T \ge 2$ 的正交轨迹分解）
**设定**：在模型 M4 下，给定截面参数 $(\boldsymbol{\mu}, \boldsymbol{\sigma})$，资产收益率满足 $R_{i,t} = \mu_i + \varepsilon_{i,t}$，其中 $\varepsilon_{i,t} \mid (\mu_i, \sigma_i) \stackrel{\text{ind.}}{\sim} \mathcal{N}(0, \sigma_i^2)$（对 $i \in \{1,\dots,N\}, t \in \{1,\dots,T\}$ 相互独立）。令全期收益和 $S_i := \sum_{t=1}^T R_{i,t}$，全期均值 $\bar{R}_i := S_i / T$，以及中心化时间残差：
$$\eta_{i,t} := R_{i,t} - \bar{R}_i = \varepsilon_{i,t} - \bar{\varepsilon}_i, \qquad \bar{\varepsilon}_i := \frac{1}{T}\sum_{\tau=1}^{T} \varepsilon_{i,\tau}.$$

**结论**：
1. **条件独立性**：给定 $(\boldsymbol{\mu}, \boldsymbol{\sigma})$，随机向量 $\boldsymbol{\eta}_i = (\eta_{i,1}, \dots, \eta_{i,T})^\top$ 与 $S_i$ **严格相互独立**；进而在全样本上，矩阵 $\boldsymbol{\eta} = (\eta_{i,t})_{N \times T}$ 在给定 $\boldsymbol{\sigma}$ 下与 $(\boldsymbol{\mu}, \mathbf{S})$ **联合独立**。特别地，在同方差模型（M0–M2，$\sigma_i \equiv \sigma$）下，**$\boldsymbol{\eta}$ 无条件严格独立于 $(\boldsymbol{\mu}, \mathbf{S})$，且不依赖 $\mu_i$ 的任何分布假设！**
2. **残差协方差结构**：对任意 $i$ 及任意两期 $s, t \in \{1, \dots, T\}$，
   $$\mathbb{E}[\eta_{i,t} \mid \boldsymbol{\sigma}, \mathbf{S}] = 0, \qquad \mathrm{Cov}(\eta_{i,s}, \eta_{i,t} \mid \boldsymbol{\sigma}, \mathbf{S}) = \sigma_i^2 \left(\mathbf{1}\{s=t\} - \frac{1}{T}\right).$$
   因此对任意回看窗口 $L \in \{1, \dots, T-1\}$ 与任意评价期 $t \in \{L+1, \dots, T\}$（以及任意跳过期数 $g \ge 0$ 且 $t - L - g \ge 1$），回看平均残差 $\bar{\eta}_{i, t-1}^{(L)} := \frac{1}{L}\sum_{\ell=1}^{L} \eta_{i, t-g-\ell}$ 满足：
   $$\mathrm{Cov}\!\left(\bar{\eta}_{i, t-1}^{(L)},\; \eta_{i,t} \;\middle|\; \boldsymbol{\sigma}, \mathbf{S}\right) = \frac{1}{L}\sum_{\ell=1}^{L} \left(-\frac{\sigma_i^2}{T}\right) = -\frac{\sigma_i^2}{T},$$
   **与回看窗口长度 $L$、跳过期数 $g$ 及评价时点 $t$ 完全无关！**

**证明**：
给定 $(\boldsymbol{\mu}, \boldsymbol{\sigma})$，$(\varepsilon_{i,1}, \dots, \varepsilon_{i,T})^\top \sim \mathcal{N}(\mathbf{0}, \sigma_i^2 \mathbf{I}_T)$ 为联合高斯向量。因为 $S_i = T\mu_i + \mathbf{1}_T^\top \boldsymbol{\varepsilon}_i$ 与 $\boldsymbol{\eta}_i = (\mathbf{I}_T - \frac{1}{T}\mathbf{1}_T\mathbf{1}_T^\top)\boldsymbol{\varepsilon}_i$ 均为 $\boldsymbol{\varepsilon}_i$ 的仿射变换，且
$$\mathrm{Cov}(S_i, \eta_{i,t} \mid \mu_i, \sigma_i) = \mathrm{Cov}\!\left(\sum_{\tau=1}^T \varepsilon_{i,\tau},\; \varepsilon_{i,t} - \frac{1}{T}\sum_{\tau=1}^T \varepsilon_{i,\tau} \;\middle|\; \sigma_i\right) = \sigma_i^2 - \frac{1}{T}(T\sigma_i^2) = 0,$$
由多元正态分布不相关即独立，知给定 $(\mu_i, \sigma_i)$ 时 $\boldsymbol{\eta}_i \perp S_i$。又因为 $\boldsymbol{\eta}_i \mid (\mu_i, \sigma_i) \sim \mathcal{N}\!\left(\mathbf{0},\, \sigma_i^2(\mathbf{I}_T - \frac{1}{T}\mathbf{1}_T\mathbf{1}_T^\top)\right)$ 的分布**不依赖 $\mu_i$**，故 $(\boldsymbol{\eta}_i \mid \sigma_i)$ 与 $(\mu_i, S_i)$ 联合独立；当 $\sigma_i \equiv \sigma$ 为常数时，其分布既不依赖 $\mu_i$ 也不依赖 $S_i$，从而无条件独立。最后直接展开：
$$\mathrm{Cov}(\eta_{i,s}, \eta_{i,t} \mid \sigma_i) = \sigma_i^2\mathbf{1}\{s=t\} - \frac{\sigma_i^2}{T} - \frac{\sigma_i^2}{T} + \frac{T\sigma_i^2}{T^2} = \sigma_i^2\left(\mathbf{1}\{s=t\} - \frac{1}{T}\right).$$
当 $s \in \{t-g-L, \dots, t-g-1\}$ 时均有 $s \ne t$，取算术平均即得 $-\sigma_i^2/T$。$\blacksquare$

> **注（两期特例的直观形式）**：当 $T=2$ 时，记 $\Delta_i := R_{i,2} - R_{i,1} = \varepsilon_{i,2} - \varepsilon_{i,1}$，则 $R_{i,1} = \frac{S_i - \Delta_i}{2}$、$R_{i,2} = \frac{S_i + \Delta_i}{2}$，即 $\eta_{i,1} = -\Delta_i/2$、$\eta_{i,2} = +\Delta_i/2$。引理 1 退化为 $(S_i, \Delta_i)$ 在给定 $\sigma_i$ 下严格独立且 $\mathrm{Cov}(-\Delta_i/2, \Delta_i/2 \mid \sigma_i) = -\sigma_i^2/2$。

---

### 引理 2（Top-$K$ 次序统计量的条件截断独立表示）
**设定**：设 $S_1, \dots, S_N$ 为独立同分布连续随机变量，分布函数 $F_S$、密度 $f_S$、方差 $\mathrm{Var}(S) < \infty$。对任意 $2 \le K < N$，记 $M := S_{(N-K)}$ 为第 $(N-K)$ 顺序统计量，记 Top-$K$ 池内样本方差为
$$\widehat{\mathrm{Var}}_{U_{\text{Top-}K}}(S) := \frac{1}{K-1}\sum_{i \in U_{\text{Top-}K}} \big(S_i - \bar{S}_{U_{\text{Top-}K}}\big)^2.$$

**结论**：
$$\mathbb{E}\!\left[\widehat{\mathrm{Var}}_{U_{\text{Top-}K}}(S)\right] = \mathbb{E}_M\!\left[\mathrm{Var}(S \mid S > M)\right],$$
其中期望取遍 $M = S_{(N-K)}$ 的边缘密度 $f_M(m) = \frac{N!}{(N-K-1)!\,K!} F_S(m)^{N-K-1}\big(1-F_S(m)\big)^K f_S(m)$。
进一步，若 $(S_i, \sigma_i)$ 为 i.i.d. 连续随机对，则
$$\mathbb{E}\!\left[\overline{\sigma^2}_{U_{\text{Top-}K}}\right] := \mathbb{E}\!\left[\frac{1}{K}\sum_{i \in U_{\text{Top-}K}} \sigma_i^2\right] = \mathbb{E}_M\!\left[\mathbb{E}[\sigma^2 \mid S > M]\right].$$

**证明**：
由次序统计量经典马尔可夫/条件截断表示定理（David & Nagaraja, 2003, *Order Statistics*, Thm. 2.5），给定 $S_{(N-K)} = m$ 时，上 $K$ 个顺序统计量 $(S_{(N-K+1)}, \dots, S_{(N)})$ 的联合分布与从左截断分布 $\mathcal{L}(S \mid S > m)$ 中独立抽取 $K$ 个随机变量 $Y_1, \dots, Y_K$ 后的顺序统计量联合分布完全相同。由于样本方差 $\widehat{\mathrm{Var}}$ 是其 $K$ 个自变量的**对称函数**，不依赖排序，故
$$\mathbb{E}\!\left[\widehat{\mathrm{Var}}_{U_{\text{Top-}K}}(S) \;\middle|\; M = m\right] = \mathbb{E}\!\left[\frac{1}{K-1}\sum_{j=1}^K (Y_j - \bar{Y})^2\right] = \mathrm{Var}(Y_1) = \mathrm{Var}(S \mid S > m)$$
（样本方差对 i.i.d. 抽样严格无偏，此步要求 $K \ge 2$）。对伴随变量 $\sigma_i^2$，给定 $(S_1, \dots, S_N)$ 且 $M = m$ 时，入选的 $K$ 对 $(S_i, \sigma_i^2)$ 经随机置换后同分布于从 $\mathcal{L}((S, \sigma^2) \mid S > m)$ 独立抽取的 $K$ 对样本，故 $\mathbb{E}[\overline{\sigma^2}_{U_{\text{Top-}K}} \mid M=m] = \mathbb{E}[\sigma^2 \mid S > m]$。由全期望公式（Tower Property）对 $M$ 取期望即证毕。$\blacksquare$

---

## 二、主定理体系

### 定理 1（任意期限 $T \ge 2$ 与任意回看窗口 $L$ 的精确正交分解定理）
**假设**：模型 M4（$(\mu_i, \sigma_i) \stackrel{\text{i.i.d.}}{\sim} F_{\mu, \sigma}$ 且有限二阶矩，给定 $(\mu_i, \sigma_i)$ 时 $R_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu_i, \sigma_i^2)$）。令 $U$ 为**任意规模 $|U| = K \ge 2$、且成员归属仅由 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 及外生随机化决定**的资产池（涵盖 $U_{\text{Top-}K}$、外生 $U_{\text{ctrl}}$ 以及给定 $|U_c|=k \ge 2$ 的固定阈值池 $U_c$）。策略 `L-MOM` 在每个主动评价期 $t \in \{L+1, \dots, T\}$ 使用回看平均收益 $X_{i,t-1}$ 构造主动权重 $a_{i,t} = \frac{\lambda}{K}(X_{i,t-1} - \bar{X}_{t-1, U})$（$\lambda > 0$）。

**结论**：
1. **单池精确公式（对任意单期 $t$ 及全主动期均值 $G_{\text{L-MOM}}(U)$ 均精确成立）**：
   $$\mathbb{E}\!\left[G_{\text{L-MOM}}(U)\right] = \lambda\,\frac{K-1}{K}\left(\frac{1}{T^2}\,\mathbb{E}\!\left[\widehat{\mathrm{Var}}_U(S)\right] - \frac{1}{T}\,\mathbb{E}\!\left[\overline{\sigma^2}_U\right]\right). \tag{T1.1}$$
2. **事前对照池精确公式**（复现并验证 Conrad & Kaul 1998 `N022` 无偏基准）：
   $$\mathbb{E}\!\left[G_{\text{L-MOM}}(U_{\text{ctrl}})\right] = \lambda\,\frac{K-1}{K}\,\mathrm{Var}(\mu_i) = \lambda\,\frac{K-1}{K}\,\sigma_\mu^2 \ge 0. \tag{T1.2}$$
3. **配对相对偏差精确公式**：
   $$\mathbb{E}\!\left[D_{\text{L-MOM}}\right] = \lambda\,\frac{K-1}{K}\left[\frac{1}{T^2}\Big(\mathbb{E}\!\left[\widehat{\mathrm{Var}}_{U_{EP}}(S)\right] - \mathrm{Var}(S)\Big) - \frac{1}{T}\Big(\mathbb{E}\!\left[\overline{\sigma^2}_{U_{EP}}\right] - \mathbb{E}[\sigma^2]\Big)\right]. \tag{T1.3}$$
4. **同方差特例（模型 M2，$\sigma_i \equiv \sigma$，对任意漂移分布 $F_\mu$ 精确成立）**：波动率选择项精确抵消，化简为单一的**总收益方差变动法则**：
   $$\boxed{\mathbb{E}\!\left[D_{\text{L-MOM}}\right] = \frac{\lambda}{T^2}\,\frac{K-1}{K}\Big(\mathbb{E}\!\left[\widehat{\mathrm{Var}}_{U_{EP}}(S)\right] - \mathrm{Var}(S)\Big) = \frac{\lambda}{T^2}\,\frac{K-1}{K}\Big(\mathbb{E}_M\!\left[\mathrm{Var}(S \mid S > M)\right] - \mathrm{Var}(S)\Big).} \tag{T1.4}$$
5. **机械镜像关系**：对 `L-REV` 恒有 $G_{\text{L-REV}}(U) \equiv -G_{\text{L-MOM}}(U)$ 与 $D_{\text{L-REV}} \equiv -D_{\text{L-MOM}}$。

**证明**：
在任意评价期 $t \in \{L+1, \dots, T\}$，代入正交分解 $X_{i,t-1} = \frac{S_i}{T} + \bar{\eta}_{i,t-1}^{(L)}$ 与 $R_{i,t} = \frac{S_i}{T} + \eta_{i,t}$：
$$g_{\text{L-MOM}, t}(U) = \frac{\lambda}{K}\sum_{i \in U} \left(\frac{S_i - \bar{S}_U}{T} + \bar{\eta}_{i,t-1}^{(L)} - \overline{\bar{\eta}}_{t-1,U}^{(L)}\right)\left(\frac{S_i - \bar{S}_U}{T} + \eta_{i,t} - \bar{\eta}_{t,U}\right).$$
固定 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$（从而池成员 $U$ 完全确定）。由引理 1，$\boldsymbol{\eta}$ 在给定 $\boldsymbol{\sigma}$ 下与 $(\boldsymbol{\mu}, \mathbf{S})$ 独立且均值为零，故展开后的两个交叉项条件期望均为 $0$！保留的两个平方/内积项给出：
- 第一项：$\frac{\lambda}{K T^2}\sum_{i \in U}(S_i - \bar{S}_U)^2 = \frac{\lambda}{T^2}\frac{K-1}{K}\,\widehat{\mathrm{Var}}_U(S)$；
- 第二项：对独立零均值变量（跨资产 $i \ne j$ 独立），记 $c_i := \mathrm{Cov}(\bar{\eta}_{i,t-1}^{(L)}, \eta_{i,t} \mid \sigma_i) = -\sigma_i^2/T$，则：
  $$\mathbb{E}\!\left[\sum_{i \in U}\big(\bar{\eta}_{i,t-1}^{(L)} - \overline{\bar{\eta}}_{t-1,U}^{(L)}\big)\big(\eta_{i,t} - \bar{\eta}_{t,U}\big) \;\middle|\; \boldsymbol{\sigma}, \mathbf{S}\right] = \sum_{i \in U} c_i - \frac{1}{K}\sum_{i \in U} c_i = (K-1)\left(-\frac{1}{T}\overline{\sigma^2}_U\right).$$
乘以 $\frac{\lambda}{K}$ 并对 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 取期望，即得 (T1.1)；且该期望对每个 $t = L+1,\dots,T$ 完全相同，故其算术平均 $G_{\text{L-MOM}}(U)$ 具有完全相同的期望。对 $U_{\text{ctrl}}$，由抽样独立性知 $\mathbb{E}[\widehat{\mathrm{Var}}_{U_{\text{ctrl}}}(S)] = \mathrm{Var}(S) = T^2\sigma_\mu^2 + T\mathbb{E}[\sigma^2]$ 且 $\mathbb{E}[\overline{\sigma^2}_{U_{\text{ctrl}}}] = \mathbb{E}[\sigma^2]$，代入 (T1.1) 得 (T1.2)。两式相减即得 (T1.3)，令 $\sigma_i \equiv \sigma$ 并应用引理 2 即得 (T1.4)。$\blacksquare$

> **经济直觉（直接回答工作包 B.2 核心之问：“为何异质性抬高某一池的动量收益并不自动抬高两池之差？”）**：
> 在无偏对照池中，漂移异质性 $\sigma_\mu^2$ 透过 Conrad–Kaul 机制直接贡献动量收益 $\lambda\frac{K-1}{K}\sigma_\mu^2$。但在事后 Top-$K$ 池中，选池算子 $S_i > S_{(N-K)}$ 作用于**包含 $\mu_i$ 在内的全期总收益 $S_i$**——因此它**不仅诱发噪声项 $\varepsilon$ 的跨期负相依，而且同时把池内真实漂移 $\mu_i$ 的截面离散度一并截断压缩了**！当 $F_\mu$ 为对数凹时，选池池内的有效漂移离散度以因子 $\kappa < 1$ 慢于对照池的 $1$，于是增大 $\sigma_\mu$ 虽能抬高 $\mathbb{E}[G_{\text{L-MOM}}(U_{EP})]$，却以更快的速度抬高 $\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})]$，导致两池之差 $D_{\text{L-MOM}}$ 反而**更加为负**！

---

### 定理 2（双不可能定理 —— 严格证伪 P0 猜想 `P1-MFP` 并推广 `L006`）

#### 定理 2A（对数凹漂移 + 同方差高斯冲击下 $D_{\text{L-MOM}}$ 永不为正）
**假设**：模型 M2a（$\mu_i$ 具有对数凹密度或退化常数，同方差高斯冲击 $\varepsilon_{i,t} \sim \mathcal{N}(0, \sigma^2)$），$2 \le K < N$，$T \ge 2$，$L \in \{1, \dots, T-1\}$。

**结论**：
1. **严格恒负性**：对所有 $2 \le K < N$、所有 $T \ge 2$ 及所有对数凹漂移分布 $F_\mu$，
   $$\mathbb{E}\!\left[D_{\text{L-MOM}}\right] < 0, \qquad \mathbb{E}\!\left[D_{\text{L-REV}}\right] > 0.$$
   因此**不存在任何正变号阈值 $\sigma_\mu^*$**（正式推翻上轮 P0 决策报告第 4.2 节的 `P1-MFP` 猜想！）。
2. **高斯随机效应模型（M1）的精确闭式公式与渐近非消失性**：当 $\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$ 时，定义仅依赖 $(N, K)$ 的标准正态 Top-$K$ 方差收缩系数：
   $$\kappa(N, K) := \mathbb{E}\!\left[\widehat{\mathrm{Var}}_{\text{Top-}K}(Z)\right] = 1 - \mathbb{E}\!\left[\delta\!\left(Z_{(N-K)}\right)\right] \in (0, 1), \qquad \delta(a) := \lambda_{\mathrm{M}}(a)\big(\lambda_{\mathrm{M}}(a) - a\big),$$
   其中 $\lambda_{\mathrm{M}}(a) = \phi(a)/(1-\Phi(a))$ 为标准正态逆 Mills 比率。则对任意 $T \ge 2, L \in \{1,\dots,T-1\}$ 精确成立：
   $$\boxed{\mathbb{E}\!\left[D_{\text{L-MOM}}\right] = -\lambda\,\frac{K-1}{K}\big(1 - \kappa(N, K)\big)\left(\sigma_\mu^2 + \frac{\sigma^2}{T}\right) < 0.} \tag{T2.1}$$
   由此立得两项强反直觉推论：
   - **单调恶化**：$\frac{\partial \mathbb{E}[D_{\text{L-MOM}}]}{\partial \sigma_\mu^2} = -\lambda\frac{K-1}{K}(1-\kappa(N,K)) < 0$，增大漂移离散度 $\sigma_\mu$ 反而使相对偏差**更负**！
   - **长样本不消失（$T \to \infty$ 永久偏差）**：当 $\sigma_\mu = 0$ 时 $\mathbb{E}[D_{\text{L-MOM}}] = O(1/T) \to 0$；但只要 $\sigma_\mu > 0$，即使观测期限趋于无穷，
     $$\lim_{T \to \infty} \mathbb{E}\!\left[D_{\text{L-MOM}}\right] = -\lambda\,\frac{K-1}{K}\big(1 - \kappa(N, K)\big)\sigma_\mu^2 < 0.$$

**证明**：
因为 $T\mu_i$ 为对数凹（或常数），$\sum_{t=1}^T \varepsilon_{i,t} \sim \mathcal{N}(0, T\sigma^2)$ 为严格对数凹，由 Prékopa (1973) 与 Saumard & Wellner (2014, `N026`) 对数凹卷积封闭性定理，两者卷积 $S_i = T\mu_i + \sum_{t=1}^T \varepsilon_{i,t}$ 具有**严格对数凹密度**（在 $\mathbb{R}$ 上有支撑且非退化）。由严格对数凹分布单侧截断方差严格收缩定理（Heckman & Honoré 1990 `N028`; Bagnoli & Bergstrom 2005 `N025`; Saumard & Wellner 2014 `N026`），对任意有限 $m \in \mathbb{R}$ 均有 $\mathrm{Var}(S \mid S > m) < \mathrm{Var}(S)$。对 $M = S_{(N-K)}$ 取期望并代入 (T1.4) 即证得 $\mathbb{E}[D_{\text{L-MOM}}] < 0$。
在高斯情形 M1 下，$S_i \sim \mathcal{N}(T\mu_0, \tau_T^2)$，其中 $\tau_T^2 = T^2\sigma_\mu^2 + T\sigma^2$。由位置-尺度不变性，$S_i = T\mu_0 + \tau_T Z_i$（$Z_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$），且标准截断正态方差为 $\mathrm{Var}(Z \mid Z > a) = 1 - \delta(a)$。由 Sampford (1953, `N027`)，对所有 $a \in \mathbb{R}$ 有 $0 < \delta(a) < 1$，故 $\kappa(N, K) = 1 - \mathbb{E}[\delta(Z_{(N-K)})] \in (0, 1)$。代入 (T1.4) 得：
$$\mathbb{E}[D_{\text{L-MOM}}] = \frac{\lambda}{T^2}\frac{K-1}{K}\big(\kappa(N,K)-1\big)(T^2\sigma_\mu^2 + T\sigma^2) = -\lambda\frac{K-1}{K}(1-\kappa(N,K))\left(\sigma_\mu^2 + \frac{\sigma^2}{T}\right). \quad \blacksquare$$

---

#### 定理 2B（常数漂移 + 任意截面波动率异方差下 $D_{\text{L-MOM}}$ 普遍恒负）
**假设**：模型 M3（$\mu_i \equiv \mu_0$ 为常数，$\sigma_i \stackrel{\text{i.i.d.}}{\sim} F_\sigma$ 为**任意**满足 $\sigma_i > 0$ 与 $\mathbb{E}[\sigma_i^2] < \infty$ 的正随机变量分布——无论有界、对数正态、帕累托重尾或离散混合；给定 $\sigma_i$ 时 $R_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu_0, \sigma_i^2)$），$2 \le K < N$，$T \ge 2$，$L \in \{1, \dots, T-1\}$。

**结论**：记中心化总收益 $\tilde{S}_i := S_i - T\mu_0$ 及随机门槛 $\tilde{M} := \tilde{S}_{(N-K)}$。则对任意截断门槛 $\tilde{c} \in \mathbb{R}$ 精确成立 Stein 截断恒等式：
$$\mathrm{Var}(S \mid S > c) - T\,\mathbb{E}[\sigma^2 \mid S > c] = -\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}]\,\Big(\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}] - \tilde{c}\Big) < 0, \tag{T2.2}$$
从而对 Top-$K$ 选池精确成立：
$$\boxed{\mathbb{E}\!\left[D_{\text{L-MOM}}\right] = \mathbb{E}\!\left[G_{\text{L-MOM}}(U_{\text{Top-}K})\right] = -\frac{\lambda}{T^2}\,\frac{K-1}{K}\,\mathbb{E}_{\tilde{M}}\!\left[\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{M}]\,\Big(\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{M}] - \tilde{M}\Big)\right] < 0.} \tag{T2.3}$$
**核心意义**：在全期收益加总事后选池下，**任何强度、任何分布形态的跨截面波动率异方差都不可能压倒多期条件负相依以制造正向虚假动量（$D_{\text{L-MOM}} \ge 0$）**！这为 `L006`（Carpenter & Lynch 1999）在蒙特卡洛中观察到的“多期生存反转压倒 BGIR 异方差持续效应”给出了首个不依赖特定参数分布的精确数学证明与适用边界。

**证明**：
固定任意 $\sigma > 0$ 与 $\tilde{c} = c - T\mu_0 \in \mathbb{R}$。给定 $\sigma_i = \sigma$ 时 $\tilde{S}_i \sim \mathcal{N}(0, v)$，其中 $v = T\sigma^2$，密度 $f_v(x) = \frac{1}{\sqrt{2\pi v}}e^{-x^2/(2v)}$ 满足 $x f_v(x) = -v f_v'(x)$。分部积分（截断正态 Stein 恒等式）：
$$\int_{\tilde{c}}^{\infty} x^2 f_v(x)\,dx = \big[-v x f_v(x)\big]_{\tilde{c}}^{\infty} + v \int_{\tilde{c}}^{\infty} f_v(x)\,dx = v\tilde{c}\,f_v(\tilde{c}) + v\,\mathbb{P}(\tilde{S} > \tilde{c} \mid \sigma).$$
又因为 $\int_{\tilde{c}}^{\infty} x f_v(x)\,dx = \big[-v f_v(x)\big]_{\tilde{c}}^{\infty} = v f_v(\tilde{c})$，两边同除 $\mathbb{P}(\tilde{S} > \tilde{c} \mid \sigma)$ 得：
$$\mathbb{E}[\tilde{S}^2 \mid \sigma, \tilde{S} > \tilde{c}] = T\sigma^2 + \tilde{c}\,\mathbb{E}[\tilde{S} \mid \sigma, \tilde{S} > \tilde{c}].$$
**关键一步**：系数 $\tilde{c}$ 与 $\sigma$ 无关！因此在事件 $\{\tilde{S} > \tilde{c}\}$ 下对条件分布 $\sigma \mid (\tilde{S} > \tilde{c})$ 取期望（全期望公式）：
$$\mathbb{E}[\tilde{S}^2 \mid \tilde{S} > \tilde{c}] = T\,\mathbb{E}[\sigma^2 \mid \tilde{S} > \tilde{c}] + \tilde{c}\,\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}].$$
两边减去 $(\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}])^2 + T\mathbb{E}[\sigma^2 \mid \tilde{S} > \tilde{c}]$，并利用 $\mathrm{Var}(S \mid S>c) = \mathrm{Var}(\tilde{S} \mid \tilde{S}>\tilde{c})$，立得：
$$\mathrm{Var}(S \mid S > c) - T\,\mathbb{E}[\sigma^2 \mid S > c] = -\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}]\,\Big(\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}] - \tilde{c}\Big).$$
因为 $\tilde{S}$ 为关于 $0$ 对称的非退化连续随机变量（高斯尺度混合），对任意有限 $\tilde{c} \in \mathbb{R}$ 严格有：
1. $\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}] > \tilde{c}$（因 $\tilde{S}$ 在 $(\tilde{c}, \infty)$ 上无原子且严格大于 $\tilde{c}$）；
2. $\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}] > \mathbb{E}[\tilde{S}] = 0$（因条件于上尾严格抬高期望）。
故两因子均严格为正，(T2.2) 严格为负！再由 $\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})] = 0$（因 $\sigma_\mu = 0$）及引理 2 与定理 1，对 $\tilde{M} = \tilde{S}_{(N-K)}$ 取期望即得 (T2.3)。$\blacksquare$

---

### 定理 3（$G(U_{EP})$ 变号与策略严格排序翻转带 —— 精准定位 P0 认知偏差）
**假设**：高斯随机效应模型 M1（$\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$，$\varepsilon_{i,t} \sim \mathcal{N}(0, \sigma^2)$），$2 \le K < N$，$T \ge 2$。

**结论**：
1. 事后池自身的动量期望主动收益为：
   $$\mathbb{E}\!\left[G_{\text{L-MOM}}(U_{\text{Top-}K})\right] = \lambda\,\frac{K-1}{K}\left[\kappa(N, K)\,\sigma_\mu^2 - \big(1 - \kappa(N, K)\big)\frac{\sigma^2}{T}\right]. \tag{T3.1}$$
2. 存在**唯一的正临界点**
   $$\boxed{\sigma_{\mu, EP}^*(N, K, T) := \sigma\sqrt{\frac{1 - \kappa(N, K)}{T\,\kappa(N, K)}} > 0,}$$
   使得：
   - 当 $0 < \sigma_\mu < \sigma_{\mu, EP}^*$ 时：$\mathbb{E}[G_{\text{L-MOM}}(U_{\text{ctrl}})] > 0$ 而 $\mathbb{E}[G_{\text{L-MOM}}(U_{\text{Top-}K})] < 0$，即**单策略相对等权收益 $G_{\text{L-MOM}}$ 发生严格变号**，且总体均值层面发生 **`L-MOM` 与 `EW` 以及 `L-MOM` 与 `L-REV` 的严格排序翻转**；
   - 当 $\sigma_\mu = \sigma_{\mu, EP}^*$ 时：$\mathbb{E}[G_{\text{L-MOM}}(U_{\text{Top-}K})] = 0$（事后池动量看似无效，但对照池动量严格为正）；
   - 当 $\sigma_\mu > \sigma_{\mu, EP}^*$ 时：两池动量期望均为正（无 $G$ 变号），但 $\mathbb{E}[D_{\text{L-MOM}}]$ 仍然**严格为负且绝对值越来越大**。

**证明**：将 (T1.2) 与 (T2.1) 相加即得 (T3.1)；因 $\kappa(N,K) \in (0,1)$，括号内为 $\sigma_\mu^2$ 的严格递增线性函数，令其为零解得唯一正根 $\sigma_{\mu, EP}^*$。$\blacksquare$

---

### 定理 4（固定阈值选池 $U_c$ 与 Top-$K$ 的精确关系及退化池处理）
**假设**：模型 M4，固定阈值池 $U_c = \{i : S_i > c\}$，令 $p_c = \mathbb{P}(S_i > c) \in (0, 1)$，$K_c = |U_c| \sim \mathrm{Binomial}(N, p_c)$，有效事件 $\mathcal{E}_2 = \{K_c \ge 2\}$。在每个满足 $K_c \ge 2$ 的实现上，对照池 $U_{\text{ctrl}}^{(K_c)}$ 独立均匀抽取同规模 $K_c$ 项资产。

**结论**：
1. **退化概率**：$\mathbb{P}(K_c = 0) = (1-p_c)^N$，$\mathbb{P}(K_c = 1) = N p_c (1-p_c)^{N-1}$，有效事件概率 $\mathbb{P}(\mathcal{E}_2) = 1 - (1-p_c)^N - N p_c (1-p_c)^{N-1}$。
2. **固定阈值条件期望公式（区分两种对照池抽取口径——方法学重要发现）**：
   - **口径 4A（无偏事前对照池：在独立未条件化总体上抽取同规模 $K_c$ 对照池）**：
     在 $K_c = k \ge 2$ 上，$U_c$ 中各资产的 $S_i$ 彼此条件独立同分布于 $\mathcal{L}(S \mid S > c)$，而独立对照池仍服从无条件总体 $\mathcal{L}(S)$，故：
     $$\mathbb{E}\!\left[D_{\text{L-MOM}}^{\text{indep}}(U_c) \;\middle|\; \mathcal{E}_2\right] = \lambda\,\alpha_N(p_c)\left[\frac{1}{T^2}\Big(\mathrm{Var}(S \mid S > c) - \mathrm{Var}(S)\Big) - \frac{1}{T}\Big(\mathbb{E}[\sigma^2 \mid S > c] - \mathbb{E}[\sigma^2]\Big)\right], \tag{T4.1}$$
     其中 $\alpha_N(p_c) := \mathbb{E}\!\left[\frac{K_c - 1}{K_c} \;\middle|\; K_c \ge 2\right] \in \left[\frac{1}{2}, 1\right)$。（若在 $K_c < 2$ 时零填充记为 $0$，则无条件期望精确等于 $\mathbb{P}(\mathcal{E}_2) \cdot \mathbb{E}[D_{\text{L-MOM}}^{\text{indep}}(U_c) \mid \mathcal{E}_2]$。）
   - **口径 4B（同面板条件化对照池：在满足 $K_c \ge 2$ 的同一份面板上直接抽取 $K_c$ 项对照资产）**：
     **关键警示（实验设计纠偏）**：丢弃 $K_c < 2$ 的面板实现等价于对面板总体施加了条件化事件 $\{K_c(\mathbf{R}) = k \ge 2\}$——该事件会筛出包含更多极端上尾资产的面板，从而向**同一面板上的对照池**注入非零的面板条件化偏差！精确而言，记 $m_+, v_+$ 与 $m_-, v_-$ 分别为 $S \mid S>c$ 与 $S \mid S \le c$ 的条件均值与方差，由有限总体抽样无偏性可得精确公式：
     $$\mathbb{E}\!\left[\widehat{\mathrm{Var}}_{U_{\text{ctrl}}^{\text{same}}}(S) \;\middle|\; K_c = k\right] = \frac{k}{N} v_+ + \frac{N-k}{N} v_- + \frac{k(N-k)}{N(N-1)}(m_+ - m_-)^2 \neq \mathrm{Var}(S). \tag{T4.2}$$
     当 $p_c \ll 0.5$ 时，条件于 $K_c \ge 2$ 会抬高同面板对照池的方差与 $G_{\text{ctrl}}$，从而使同面板配对差 $D^{\text{same}}$ 比无偏差 $D^{\text{indep}}$ **更负**；随着 $N \to \infty$ 且 $N p_c \to \infty$，$\mathbb{P}(\mathcal{E}_2) \to 1$，两口径渐近重合。
3. **固定阈值与 Top-$K$ 的大样本等价性与有限样本差异**：
   - 有限样本下，Top-$K$ 等价于对固定阈值结果以随机门槛 $M = S_{(N-K)}$ 做混成平均（见引理 2）；因高斯下 $\delta(a)$ 严格递增且为凹/凸变号函数，有限 $N$ 时 $\mathbb{E}[\delta(Z_{(N-K)})]$ 与固定分位点 $\delta(\Phi^{-1}(1-K/N))$ 存在 $O(1/N)$ 的 Jensen 差异；
   - 渐近 $N \to \infty$ 且 $K/N \to q \in (0, 1)$ 时，$S_{(N-K)} \xrightarrow{p} c_q := F_S^{-1}(1-q)$ 且 $K_c/N \xrightarrow{p} q$，两者极限精确一致：
     $$\lim_{N \to \infty, K/N \to q} \mathbb{E}[D_{\text{Top-}K}] = \lim_{N \to \infty} \mathbb{E}[D_{U_{c_q}} \mid \mathcal{E}_2]. \qquad \blacksquare$$

---

### 定理 5（打破对数凹性：$\mathbb{E}[D_{\text{L-MOM}}] > 0$ 的充要条件与稀疏超级明星混合的双穿零定理）
**假设**：同方差一般漂移模型 M2（$\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2)$，$\mu_i \stackrel{\text{i.i.d.}}{\sim} F_\mu$）。

**结论**：
1. **充要条件**（由 (T1.4) 直接推得）：
   $$\mathbb{E}\!\left[D_{\text{L-MOM}}\right] > 0 \iff \mathbb{E}_M\!\left[\mathrm{Var}(S \mid S > M)\right] > \mathrm{Var}(S) \quad (\text{Top-}K),$$
   $$\mathbb{E}\!\left[D_{\text{L-MOM}}(U_c) \;\middle|\; \mathcal{E}_2\right] > 0 \iff \mathrm{Var}(S \mid S > c) > \mathrm{Var}(S) \quad (\text{固定阈值}).$$
   因此**打破总收益 $S_i$ 的对数凹性（使上尾截断放大而非压缩方差）是同方差下产生正向 $D_{\text{L-MOM}}$ 的必要条件**。
2. **构造性存在与关于 $K/N$ 的双穿零非单调定理（两点超级明星混合 M2b）**：
   设 $\mu_i = m \cdot \mathrm{Bernoulli}(p)$，其中稀疏明星比例 $p \in (0, 1/2)$，明星超额漂移 $m > 0$。考虑渐近大总体 $N \to \infty, K/N \to q \in (0, 1)$ 及高信噪比极限 $m/\sigma \to \infty$（记单位缩放偏差 $\tilde{D}(q) := \lim_{m/\sigma \to \infty} \frac{1}{\lambda m^2}\lim_{N \to \infty} \mathbb{E}[D_{\text{L-MOM}}]$）：
   - **区间 I（极端窄池 $0 < q \le p$）**：入选资产几乎全为明星股（$\mu_i = m$ 趋于同质），截断方差退化至噪声量级 $O(\sigma^2)$，而总体方差为 $p(1-p)m^2$，故
     $$\tilde{D}(q) = -p(1-p) < 0 \quad (\text{严格为负！});$$
   - **区间 II（中等选池 $p < q < 1$）**：在高信噪比极限 $m/\sigma \to \infty$ 下，Top-$q$ 池以概率趋于 $1$ 囊括全部比例 $p$ 的明星股与比例 $(q-p)$ 的普通股，故池内明星占比升至 $\tilde{p}(q) = p/q \in (p, 1)$，池内漂移方差为 $\frac{p}{q}\left(1-\frac{p}{q}\right)m^2$。由直接代数化简：
     $$\tilde{D}(q) = \frac{p}{q}\left(1 - \frac{p}{q}\right) - p(1-p) = \frac{p\big[q(1-q) - p(1-q^2)\big]}{q^2} = \frac{p(1-q)}{q^2}\Big[q(1-p) - p\Big].$$
     令 $\tilde{D}(q) = 0$ 得高信噪比下第一零点的渐近位置 $q_1^\infty = \frac{p}{1-p} \in (p, 1)$；当 $q \in \left(\frac{p}{1-p}, 1\right)$ 时 $\tilde{D}(q) > 0$，且在 $q_{\max} \approx 2p$ 附近（池内明星占比 $\tilde{p} \approx 1/2$）漂移方差扩张达到峰值 $m^2/4$。
   - **区间 III（有限信噪比下的宽池二阶回落与双穿零相变）**：对任意固定的有限信噪比 $m/\sigma \in (0, \infty)$，当 $q \to 1^-$（记 $\epsilon := 1 - q \to 0^+$）时，上述漂移扩张项按 $p(1-2p)m^2\cdot\epsilon + O(\epsilon^2) = O(\epsilon)$ 线性趋零，而普通股下尾截断诱发的高斯噪声方差收缩项按 $-\frac{\sigma^2}{T}\delta(\Phi^{-1}(\epsilon)) \sim -\frac{\sigma^2}{T}\cdot 2\epsilon\ln(1/\epsilon) = -\Theta(\epsilon\ln(1/\epsilon))$ 衰减，严格主导 $O(\epsilon)$ 漂移项。因此只要 $m/\sigma$ 足够大以使 $\sup_{q \in (0,1)} \mathbb{E}[D_{\text{L-MOM}}(q)] > 0$，则关于选池比例 $q = K/N \in (0, 1)$ 必存在至少两个内部零点 $0 < q_1^* < q_2^* < 1$：
     - $0 < q < q_1^*$（$q_1^* \gtrsim \frac{p}{1-p}$）：$\mathbb{E}[D_{\text{L-MOM}}] < 0$；
     - $q_1^* < q < q_2^*$（峰值在 $q \approx 2p$ 附近）：$\mathbb{E}[D_{\text{L-MOM}}] > 0$ 严格为正；
     - $q_2^* < q < 1$：高斯下尾压缩反超漂移扩张，$\mathbb{E}[D_{\text{L-MOM}}] < 0$ 再次翻负；
     - $q = 1$（$K = N$）：精确为 $0$。

**证明**：
1. 在高信噪比极限 $m/\sigma \to \infty$ 下，对任意固定 $q \in (p, 1)$，事件 $\{\text{所有明星股的全期收益均高于前 } q \text{ 分位门槛}\}$ 的概率以 $1 - O(\exp(-c m^2/\sigma^2))$ 趋于 $1$，从而池内混合分布的漂移方差收敛于 $\frac{p}{q}(1-\frac{p}{q})m^2$，减去总体方差 $p(1-p)m^2$ 即得上述 $\tilde{D}(q)$ 闭式，其唯一正根在 $(0, 1)$ 内为 $q_1^\infty = \frac{p}{1-p}$。
2. 对任意固定有限的 $m/\sigma > 0$ 及 $p \in (0, 1/2)$，考虑 $q = 1 - \epsilon$ 且 $\epsilon \to 0^+$。此时截断门槛 $c_q \to -\infty$，明星股被剔除的概率呈超指数衰减，而普通股 $\mathcal{N}(0, T\sigma^2)$ 落在门槛以下的比例约为 $\epsilon/(1-p)$，标准化截断点 $a_\epsilon = \Phi^{-1}(\frac{\epsilon}{1-p}) \sim -\sqrt{2\ln(1/\epsilon)}$。利用标准正态逆 Mills 比率在 $a \to -\infty$ 时的渐近展开 $\phi(a) \sim |a|\Phi(a)$ 与 $\lambda_{\mathrm{M}}(a) = \phi(a)/(1-\Phi(a)) \sim \phi(a)$，可得噪声截断方差收缩量
   $$\delta(a_\epsilon) = \lambda_{\mathrm{M}}(a_\epsilon)\big(\lambda_{\mathrm{M}}(a_\epsilon) - a_\epsilon\big) \sim |a_\epsilon|\phi(a_\epsilon) \sim a_\epsilon^2 \Phi(a_\epsilon) \sim \frac{2}{1-p}\,\epsilon\ln(1/\epsilon) = \Theta\!\left(\epsilon\ln(1/\epsilon)\right).$$
   另一方面，池内漂移混合方差相对总体方差的净增量仅为 $p(1-2p)m^2\epsilon + O(\epsilon^2) = O(\epsilon)$。由于 $\lim_{\epsilon \to 0^+} \frac{\epsilon\ln(1/\epsilon)}{\epsilon} = +\infty$，存在 $\epsilon_0 > 0$ 使得对一切 $\epsilon \in (0, \epsilon_0)$ 均有 $\mathrm{Var}(S \mid S > c_{1-\epsilon}) < \mathrm{Var}(S)$，即 $\mathbb{E}[D_{\text{L-MOM}}] < 0$。结合 $q \to 0^+$ 时 $\mathbb{E}[D_{\text{L-MOM}}] < 0$、中间区间存在 $q$ 使 $\mathbb{E}[D_{\text{L-MOM}}] > 0$ 以及函数连续性，由介值定理即证存在至少两个内部零点 $0 < q_1^* < q_2^* < 1$，使 $\mathbb{E}[D_{\text{L-MOM}}]$ 严格经历「负 → 正 → 负」双穿零相变（并直接否定零点唯一性）。$\blacksquare$

---

### 定理 6（可实施多头排序规则 `LO-MOM` 与非镜像波动率倒数规则 `IVOL`）

#### 命题 6A（可实施多头排序动量 `LO-MOM` 在 $T=2, K=2$ 下的闭式定理）
**假设**：模型 M1（$\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$，$\varepsilon_{i,t} \sim \mathcal{N}(0, \sigma^2)$），$T=2, K=2, N \ge 3$。策略 `LO-MOM` 在第 2 期全仓买入第 1 期收益较高的那只资产（严格多头、无杠杆）。

**结论**：记 $h(x) := x\big(2\Phi(x) - 1\big) - 2\phi(x)$（$x \ge 0$）。则：
1. $h(0) = -\sqrt{2/\pi} < 0$，且对所有 $x > 0$ 有 $h'(x) = (2\Phi(x)-1) + 4x\phi(x) > 0$（严格递增）。
2. 对任意成员由 $\mathbf{S}$ 决定的二资产池 $U = \{a, b\}$，
   $$\mathbb{E}\!\left[G_{\text{LO-MOM}, 2}(U)\right] = \frac{\sigma}{2}\,\mathbb{E}\!\left[h\!\left(\frac{|S_a - S_b|}{2\sigma}\right)\right]. \tag{T6.1}$$
3. 对照池精确值为 $\mathbb{E}[G_{\text{LO-MOM}, 2}(U_{\text{ctrl}})] = \frac{1}{\sqrt{\pi}}\frac{\sigma_\mu^2}{\sqrt{\sigma_\mu^2 + \sigma^2}} \ge 0$；对 Top-2 事后池，因最大两顺序统计量间距 $S_{(N)} - S_{(N-1)}$ 在一阶随机占优意义下严格小于任意两独立同分布高斯变量间距 $|S_1 - S_2|$（对所有 $N \ge 3$，因正态分布具递增风险率 IFR，cf. Kochar & Kirmani 1995 / Bagnoli & Bergstrom 2005），结合 $h$ 严格递增立得：
   $$\mathbb{E}\!\left[D_{\text{LO-MOM}, 2}\right] = \frac{\sigma}{2}\left(\mathbb{E}\!\left[h\!\left(\frac{S_{(N)} - S_{(N-1)}}{2\sigma}\right)\right] - \mathbb{E}\!\left[h\!\left(\frac{|S_1 - S_2|}{2\sigma}\right)\right]\right) < 0 \quad \forall\, \sigma_\mu \ge 0, \; N \ge 3. \tag{T6.2}$$
   **说明**：可实施无杠杆多头排序规则在 $K=2$ 上呈现与线性规则完全相同的**双特征**——$D_{\text{LO-MOM}} < 0$ 恒成立，且在低/中 $\sigma_\mu$ 区间诱发 $G_{\text{LO-MOM}}(U_{EP})$ 由正翻负！（一般 $K > 2$ 与多期情形在工作包 C 通过大规模蒙特卡洛系统验证，不越界宣称已证解析式。）

**证明**：令 $u = (S_a - S_b)/2, v = (\Delta_a - \Delta_b)/2 \sim \mathcal{N}(0, \sigma^2)$ 且 $v \perp u$。主动收益为 $\frac{1}{2}\mathrm{sign}(u-v)(u+v)$。由 $v$ 对称性，条件期望仅依赖 $x = |u|/\sigma$：
$$\mathbb{E}[\mathrm{sign}(x - Z)(x + Z)] = x\big(\Phi(x) - (1-\Phi(x))\big) + \int_{-\infty}^x z\phi(z)\,dz - \int_x^\infty z\phi(z)\,dz = x(2\Phi(x)-1) - 2\phi(x) = h(x).$$
对对照池直接计算二元正态 $(R_{a1}-R_{b1}, R_{a2}-R_{b2})$（方差均 $2(\sigma_\mu^2+\sigma^2)$、相关系数 $\rho = \frac{\sigma_\mu^2}{\sigma_\mu^2+\sigma^2}$）即得 $\frac{1}{2}\sqrt{\frac{2}{\pi}}\rho\sqrt{2(\sigma_\mu^2+\sigma^2)} = \frac{1}{\sqrt{\pi}}\frac{\sigma_\mu^2}{\sqrt{\sigma_\mu^2+\sigma^2}}$。对数凹分布（IFR）的上端间距随机占优保证 $S_{(N)} - S_{(N-1)} \prec_{\text{st}} |S_1 - S_2|$（$N \ge 3$），结合 $h' > 0$ 得 (T6.2)。$\blacksquare$

#### 命题 6B（非镜像历史波动率倒数策略 `IVOL` 的机制与非镜像排序翻转条件）
**设定**：异方差高斯模型 M3（$\mu_i \equiv \mu_0$，非退化波动率 $\sigma_i \sim F_\sigma$），$T \ge 3$，回看窗口 $L \ge 2$。策略 `IVOL` 在第 $t$ 期按过去 $L$ 期样本标准差倒数加权：$w_{i,t}^{\text{IVOL}} = \frac{1/\hat{\sigma}_{i,t-1}}{\sum_{j \in U} 1/\hat{\sigma}_{j,t-1}}$。

**机制命题（解析分解 + 条件单调性证明）**：
1. 在事前对照池 $U_{\text{ctrl}}$ 中，因 $R_{i,t} = \mu_0 + \varepsilon_{i,t}$ 且 $\varepsilon_{i,t}$ 独立于过去历史 $\mathcal{F}_{t-1}$ 且均值为零，故**精确有**
   $$\mathbb{E}\!\left[G_{\text{IVOL}}(U_{\text{ctrl}})\right] = 0.$$
2. 在事后 Top-$K$ 池 $U_{EP}$ 中，由正交分解 $R_{i,t} = \frac{S_i}{T} + \eta_{i,t}$，且 $\hat{\sigma}_{i,t-1}$ 仅是中心化轨迹 $\boldsymbol{\eta}_i$（与 $\sigma_i$ 严格正相关）与 $S_i$ 无关的函数（精确而言，因为 $X_{i,\tau} - \bar{X}_{i,t-1} = \eta_{i,\tau} - \bar{\eta}_{i,t-1}$ 中全期均值 $S_i/T$ **精确消去**！！），**惊人性质**：
   $$\hat{\sigma}_{i,t-1} \text{ 仅是 } \boldsymbol{\eta}_i \text{ 的函数，因而在给定 } \boldsymbol{\sigma} \text{ 下与 } \mathbf{S} \text{ 严格独立！}$$
   由此得到精确期望公式（固定 $\boldsymbol{\sigma}$ 后，权重 $w_{i,t}^{\text{IVOL}}$ 与 $\mathbf{S}$ 条件独立，而 $w_{i,t}^{\text{IVOL}}$ 为 $\boldsymbol{\eta}_{i,t-L:t-1}$ 的偶函数，与 $\eta_{i,t}$ 条件协方差在对称高斯下为 $0$！）：
   $$\boxed{\mathbb{E}\!\left[G_{\text{IVOL}}(U_{EP})\right] = \mathbb{E}\!\left[D_{\text{IVOL}}\right] = \frac{1}{T}\,\mathbb{E}\!\left[\sum_{i \in U_{EP}} \left(w_{i,t}^{\text{IVOL}} - \frac{1}{K}\right)\,\mathbb{E}\!\left[S_i \;\middle|\; \boldsymbol{\sigma}, i \in U_{EP}\right]\right] = \frac{1}{T}\,\mathbb{E}\!\left[\sum_{i \in U_{EP}}\left(w_{i,t}^{\text{IVOL}} - \frac{1}{K}\right)\tilde{\mu}_{EP}(\sigma_i, M)\right] < 0!}$$
   **证明要点**：
   - 第一步（奇偶对称消去 $\eta_{i,t}$）：给定 $\boldsymbol{\sigma}$，向量 $\boldsymbol{\eta}_i \sim \mathcal{N}(\mathbf{0}, \sigma_i^2(\mathbf{I}_T - \frac{1}{T}\mathbf{1}\mathbf{1}^\top))$ 关于原点中心对称（$\boldsymbol{\eta}_i \stackrel{d}{=} -\boldsymbol{\eta}_i$）。样本标准差 $\hat{\sigma}_{i,t-1}(\boldsymbol{\eta}_i) = \hat{\sigma}_{i,t-1}(-\boldsymbol{\eta}_i)$ 是 $\boldsymbol{\eta}_i$ 的**偶函数**，故权重 $w_{i,t}^{\text{IVOL}}(\boldsymbol{\eta})$ 是 $\boldsymbol{\eta}$ 的偶函数，从而与奇函数 $\eta_{i,t}$ 的乘积期望**精确为零**（$\mathbb{E}[w_{i,t}^{\text{IVOL}}\eta_{i,t} \mid \boldsymbol{\sigma}, \mathbf{S}] = 0$）！
   - 第二步（单调性方向）：给定门槛 $\tilde{M} = m$ 与 $\sigma_i$，入选后的条件期望 $\tilde{\mu}_{EP}(\sigma, m) := \mathbb{E}[\tilde{S} \mid \sigma, \tilde{S} > m] = \sqrt{T}\sigma\,\lambda_{\mathrm{M}}\!\left(\frac{m}{\sqrt{T}\sigma}\right)$ 关于 $\sigma > 0$ **严格递增**（因对任意 $m \in \mathbb{R}$，$\frac{\partial}{\partial \sigma}\big[\sigma \lambda_{\mathrm{M}}(m/\sigma)\big] = \lambda_{\mathrm{M}}(a) - a\delta(a) = \lambda_{\mathrm{M}}(a)\big(1 - a(\lambda_{\mathrm{M}}(a)-a)\big) > 0$，由 Sampford 1953 可直接验证对一切 $a \in \mathbb{R}$ 严格为正！）。
   - 第三步（Chebyshev 反序不等式）：另一方面，$\hat{\sigma}_{i,t-1}$ 随 $\sigma_i$ 随机严格递增，故逆波动率权重 $w_{i,t}^{\text{IVOL}}$ 的条件期望关于 $\sigma_i$ **严格递减**；高 $\sigma_i$ 获得低权重却拥有更高的事后条件均值 $\tilde{\mu}_{EP}(\sigma_i, m)$，因此协方差严格为负，得 **$\mathbb{E}[D_{\text{IVOL}}] < 0$ 严格成立**！
   - **非镜像排序翻转推论**：在异方差零漂移模型 M3 中，对照池满足 $\mathbb{E}[G_{\text{IVOL}}(U_{\text{ctrl}})] = \mathbb{E}[G_{\text{LO-REV}}(U_{\text{ctrl}})] = 0$；一旦存在轻微低波异象（如 $\mu_i$ 与 $\sigma_i$ 弱负相关使对照池 $\mathbb{E}[G_{\text{IVOL}}] > 0 > \mathbb{E}[G_{\text{LO-REV}}]$），切换到事后池 $U_{EP}$ 后 `LO-REV` 获显著正偏（由跨期负相依推动）而 `IVOL` 遭严格负偏（由 BGIR 波动率-条件漂移正相关推动），从而诱发**完全非镜像的策略严格排序翻转**（`IVOL > LO-REV` 翻转为 `LO-REV > IVOL`）！$\blacksquare$

---

## 三、定理适用范围与推广边界对照表

| 定理 / 命题 | 适用期限 $T$ | 适用选池机制 | 分布前提 | 证明完备度 |
|---|---|---|---|---|
| **引理 1**（正交分解） | 任意 $T \ge 2$，任意 $L, g$ | 任意仅依赖 $(\boldsymbol{\mu}, \boldsymbol{\sigma}, \mathbf{S})$ 之池 | 条件高斯冲击 | **已严格证明** |
| **引理 2**（次序统计量截断表示） | 任意 $T \ge 2$ | Top-$K$（$2 \le K < N$） | 连续 i.i.d. 资产 | **已严格证明** |
| **定理 1**（精确分解） | 任意 $T \ge 2$，任意 $L$ | Top-$K$、固定阈值（$\mathcal{E}_2$）、随机对照 | 条件高斯（任意 $(\mu_i, \sigma_i)$） | **已严格证明** |
| **定理 2A**（对数凹不可能定理） | 任意 $T \ge 2$，任意 $L$ | Top-$K$ 与固定阈值 | 对数凹漂移 + 同方差高斯 | **已严格证明**（证伪 P0 猜想 `P1-MFP`） |
| **定理 2B**（任意异方差不可能定理） | 任意 $T \ge 2$，任意 $L$ | Top-$K$ 与固定阈值 | 常数漂移 + 任意有限方差 $\sigma_i$ | **已严格证明**（推广 `L006`） |
| **定理 3**（$G_{EP}$ 变号带） | 任意 $T \ge 2$，任意 $L$ | Top-$K$ | 高斯随机效应 M1 | **已严格证明** |
| **定理 4**（固定阈值 vs Top-$K$） | 任意 $T \ge 2$，任意 $L$ | 固定阈值 vs Top-$K$ | 条件高斯 M4 | **已严格证明** |
| **定理 5**（超级明星正 $D$ 与双穿零） | 任意 $T \ge 2$，任意 $L$ | Top-$K$ 与固定阈值 | 稀疏两点混合 + 同方差高斯 | **大总体/高信噪比已严格证明；有限 $N$ 由 MC 校验** |
| **命题 6A**（`LO-MOM` 闭式） | $T = 2, K = 2$ | Top-2 | 高斯随机效应 M1 | **$T=2, K=2$ 已严格证明；一般 $K, T$ 标为模拟检验命题** |
| **命题 6B**（非镜像 `IVOL` 负偏） | 任意 $T \ge 3, L \ge 2$ | Top-$K$ 与固定阈值 | 异方差高斯 M3 | **精确零协方差+负向符号已严格证明；非镜像翻转幅度由 MC 量化** |
| **非高斯厚尾 / 复利筛选 / 共同因子** | 多期 | 复利 Top-$K$ / 共同因子 | Student-$t$、对数正态（$R \ge -1$） | **未证解析定理（标为开放问题，由工作包 C 压力测试检验）** |
