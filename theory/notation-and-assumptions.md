# 工作包 B · 符号体系、假设与估计对象界定（Notation & Assumptions）

- **版本号**：v1.0（主模拟实验运行前固化）
- **日期**：2026-12-13
- **核心原则**：在运行任何主模拟前，先彻底界定随机变量、信息集、选池算子、权重约束与期望算子；严格区分**两期模型精确结论**、**多期推广结论**与**仅凭数值/模拟探索的边界**。

---

## 1. 基础面板与信息结构

考虑 $N \ge 3$ 项资产（索引 $i \in \mathcal{I} = \{1, \dots, N\}$）在离散评价期 $t \in \{1, \dots, T\}$（$T \ge 2$）上的简单收益率矩阵 $\mathbf{R} = (R_{i,t})_{N \times T}$。

### 1.1 数据生成过程（DGP）层级

为逐层隔离机制、禁止为制造翻转随意改换模型，建立如下嵌套层级：

1. **基准模型 M0（同质同方差高斯，Constant Drift）**：
   $$R_{i,t} = \mu_0 + \varepsilon_{i,t}, \qquad \varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2), \quad \sigma > 0.$$
2. **高斯随机效应模型 M1（Homoskedastic Gaussian Random Effects）**：
   $$R_{i,t} = \mu_i + \varepsilon_{i,t}, \qquad \mu_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu_0, \sigma_\mu^2), \quad \varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2), \quad \boldsymbol{\mu} \perp \boldsymbol{\varepsilon}.$$
3. **一般截面漂移模型 M2（General Drift + Homoskedastic Gaussian Shocks）**：
   $$R_{i,t} = \mu_i + \varepsilon_{i,t}, \qquad \mu_i \stackrel{\text{i.i.d.}}{\sim} F_\mu \;(\mathrm{Var}(\mu_i) = \sigma_\mu^2 < \infty), \quad \varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2),$$
   包含两个核心子类：
   - **M2a（对数凹漂移）**：$F_\mu$ 具有对数凹密度（如正态、均匀、Laplace、Logistic、形状 $\ge 1$ 的 Gamma）；
   - **M2b（非对数凹右偏/超级明星混合）**：如两点混合 $\mu_i = m \cdot \mathrm{Bernoulli}(p)$（$p \in (0, 1), m > 0$）或对数正态/帕累托右偏分布。
4. **纯异方差高斯模型 M3（Constant Drift + Arbitrary Heteroskedasticity）**：
   $$R_{i,t} = \mu_0 + \sigma_i Z_{i,t}, \qquad \sigma_i \stackrel{\text{i.i.d.}}{\sim} F_\sigma \;(\sigma_i > 0, \; \mathbb{E}[\sigma_i^2] < \infty), \quad Z_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1).$$
5. **联合异质性模型 M4（General $(\mu_i, \sigma_i)$）**：
   $(\mu_i, \sigma_i) \stackrel{\text{i.i.d.}}{\sim} F_{\mu, \sigma}$，允许 $\mu_i$ 与 $\sigma_i$ 存在任意相关（如正/负风险-收益斜率），给定 $(\mu_i, \sigma_i)$ 时 $R_{i,t} \mid (\mu_i, \sigma_i) \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu_i, \sigma_i^2)$。
6. **探索性现实偏离模型 M5（仅在压力测试分表报告）**：
   - **M5a 共同市场因子**：$R_{i,t} = \mu_i + \beta_i F_t + \varepsilon_{i,t}$；
   - **M5b 厚尾/偏态与有界简单收益**：Student-$t$（重尾非高斯）及对数正态有界简单收益 $R_{i,t} = \exp(\tilde\mu_i + \tilde\sigma_i Z_{i,t}) - 1 > -1$。

> **关于无界高斯增量与真实简单收益下界（$R_{i,t} \ge -1$）的严格区隔**：
> 理论主定理（M0–M4）建立在无界高斯冲击 $\varepsilon_{i,t} \in (-\infty, +\infty)$ 与**加总筛选** $S_i = \sum_{t=1}^T R_{i,t}$ 之上，其精确正交分解依赖于高斯分布的 Bernstein 独立性（总和与中心化残差严格独立）。真实股市中有限责任要求简单收益满足 $R_{i,t} \ge -1$，且财富按**复利** $W_i = \prod_{t=1}^T (1+R_{i,t}) - 1$ 累积。对数收益 $r_{i,t} = \ln(1+R_{i,t})$ 满足复利单调等价于对数收益加总（$\arg\max_i W_i = \arg\max_i \sum_t r_{i,t}$），但由简单收益计算的组合等权平均 $\frac{1}{K}\sum_{i\in U} R_{i,t}$ 并不等于 $\exp(\frac{1}{K}\sum r_{i,t})-1$。因此本文在工作包 B/C 中**将加总筛选与复利筛选、无界高斯与下界有界对数正态严格分开处理**。

---

## 2. 事后资产池与对照池定义

给定同一次随机实现（同一份 $N \times T$ 收益面板 $\mathbf{R}$），配对构造两类资产池：

1. **全期加总 Top-$K$ 事后池 $U_{\text{Top-}K}$**（固定规模 $2 \le K < N$）：
   记每项资产全期简单收益之和为 $S_i := \sum_{t=1}^T R_{i,t}$，其升序次序统计量为 $S_{(1)} < S_{(2)} < \dots < S_{(N)}$（连续分布下几乎必然无并列；若数值出现并列按确定性随机打散规则处理）。定义：
   $$U_{EP} := U_{\text{Top-}K} = \left\{i \in \mathcal{I} : S_i > S_{(N-K)}\right\}, \qquad |U_{EP}| = K.$$
   记随机隐含门槛为 $M := S_{(N-K)}$（最高被淘汰资产的全期收益和）。
2. **全期复利 Top-$K$ 事后池 $U_{\text{Comp-}K}$**（压力测试独立报告）：
   以 $W_i := \prod_{t=1}^T (1 + R_{i,t}) - 1$ 替代 $S_i$ 选取前 $K$ 名（要求 $R_{i,t} > -1$）。
3. **固定阈值事后池 $U_c$**（随机规模）：
   给定预先固定的常数阈值 $c \in \mathbb{R}$，定义：
   $$U_c := \{i \in \mathcal{I} : S_i > c\}, \qquad K_c := |U_c| \sim \mathrm{Binomial}(N, p_c), \quad p_c = \mathbb{P}(S_i > c).$$
   - **空池与单资产池（退化事件 $\{K_c < 2\}$）的显式处理**：当 $K_c = 0$ 时组合未定义；当 $K_c = 1$ 时池内仅 1 项资产，任何满足 $\sum_{i \in U} w_{i,t}^{\text{act}} = 0$ 的策略主动收益恒为 $0$（退化无截面离散度）。因此理论与模拟中均在**有效非退化事件 $\mathcal{E}_2 := \{K_c \ge 2\}$** 上条件化，并单独报告退化概率 $\mathbb{P}(K_c = 0)$ 与 $\mathbb{P}(K_c = 1)$；同时汇报无条件零填充口径（令 $K_c < 2$ 时 $G_s = 0$）作为敏感性核对。
4. **事前随机对照池 $U_{\text{ctrl}}$**：
   从同一总体 $\mathcal{I}$ 中**独立于收益矩阵 $\mathbf{R}$**（即仅利用事前信息）均匀无放回抽取规模与 $U_{EP}$ 严格相同的 $K$（或配对的 $K_c$）项资产。在资产可交换（i.i.d.）的理论模型中，任意固定子集 $\{1, \dots, K\}$ 与均匀随机抽样 $U_{\text{ctrl}}$ 同分布；在配对模拟中显式独立均匀抽取 $U_{\text{ctrl}}$ 并配对计算差值以消除路径方差。

---

## 3. 策略集合、信息集与权重约束

记 $\mathcal{F}_{t-1}(U) := \sigma\big(\{R_{i,\tau} : i \in U, \; 1 \le \tau \le t-1\}\big)$ 为调仓日 $t$ 执行前**仅基于已入选池 $U$ 历史收益**的信息集（不含任何未来收益 $R_{i,\tau}, \tau \ge t$，但需注意**成员列表 $U$ 本身在事后池中携带了全期信息**）。

记池内第 $t$ 期等权收益为 $\bar{R}_{t,U} := \frac{1}{|U|}\sum_{i \in U} R_{i,t}$。任意策略 $s$ 在第 $t$ 期分配总权重 $w_{i,t}^{(s)}(U)$，满足 $\sum_{i \in U} w_{i,t}^{(s)}(U) = 1$，其相对同池等权基准 $1/|U|$ 的**主动权重**为：
$$a_{i,t}^{(s)}(U) := w_{i,t}^{(s)}(U) - \frac{1}{|U|}, \qquad \sum_{i \in U} a_{i,t}^{(s)}(U) = 0.$$
第 $t$ 期策略相对同池等权的简单主动收益为：
$$g_{s,t}(U) := \sum_{i \in U} w_{i,t}^{(s)}(U) R_{i,t} - \bar{R}_{t,U} = \sum_{i \in U} a_{i,t}^{(s)}(U) R_{i,t} = \sum_{i \in U} a_{i,t}^{(s)}(U) \big(R_{i,t} - \bar{R}_{t,U}\big).$$

设滚动信号回看窗口为 $L \in \{1, \dots, T-1\}$（两期基准模型中 $T=2, L=1$），记资产 $i$ 在 $t$ 期前的回看平均收益为 $X_{i,t-1} := \frac{1}{L}\sum_{\ell=1}^{L} R_{i,t-\ell}$，池内截面均值为 $\bar{X}_{t-1,U} := \frac{1}{|U|}\sum_{j \in U} X_{j,t-1}$。本文定义以下 **6 条规则**，明确区隔**机械镜像对**与**非镜像规则**：

| 策略代号 | 策略名称 | 权重 / 主动权重定义 | 约束与经济含义 | 是否机械镜像 |
|---|---|---|---|---|
| **`EW`** | 同池等权基准 | $w_{i,t} = 1/K$, $a_{i,t} \equiv 0$ | 零主动权重基准，多头无杠杆 | 基准 |
| **`L-MOM`** | 线性动量（WRSS） | $a_{i,t} = +\frac{\lambda}{K}(X_{i,t-1} - \bar{X}_{t-1,U})$（$\lambda > 0$ 固定） | **允许做空且杠杆无上界**：总权重 $w_{i,t} = \frac{1}{K} + a_{i,t}$ 可为负，总杠杆 $\sum |w_{i,t}| \ge 1$ 随 $\lambda$ 与信号离散度线性缩放；便于精确解析 | 与 `L-REV` 精确机械镜像（$g_{\text{L-REV}} \equiv -g_{\text{L-MOM}}$） |
| **`L-REV`** | 线性反转 | $a_{i,t} = -\frac{\lambda}{K}(X_{i,t-1} - \bar{X}_{t-1,U})$ | 同上，允许做空且杠杆无上界 | 与 `L-MOM` 精确机械镜像 |
| **`LO-MOM`** | 可实施多头排序动量 | 买入 $X_{i,t-1}$ 排名前 $m = \lfloor q_s K \rfloor$（默认 $q_s=0.5$，保证 $1 \le m \le K-1$）的资产等权持有：$w_{i,t} = \frac{1}{m}\mathbf{1}\{i \in \text{Top-}m\}$ | **严格多头、无做空、无杠杆**（$w_{i,t} \ge 0, \sum w_{i,t} = 1$） | 仅当 $K$ 为偶数且 $q_s=0.5$ 时与 `LO-REV` 机械镜像；当 $q_s < 0.5$（如前 20%/30%）时**非镜像** |
| **`LO-REV`** | 可实施多头排序反转 | 买入 $X_{i,t-1}$ 排名后 $m = \lfloor q_s K \rfloor$ 的资产等权持有 | 严格多头、无做空、无杠杆 | 同上 |
| **`LO-TOPQ`** | 非镜像集中多头动量 | 买入 $X_{i,t-1}$ 排名前 $m = \max(1, \lfloor 0.25 K \rfloor)$ 资产等权（$q_s = 0.25$） | 严格多头、无杠杆；仅聚焦右尾高分位，与全池对称反转不构成镜像 | **非镜像** |
| **`IVOL`** | 非镜像历史波动率倒数加权（Risk Parity） | 需 $L \ge 2$：设 $\hat{\sigma}_{i,t-1}$ 为过去 $L$ 期样本标准差（下截断 $\epsilon_{\text{vol}} = 10^{-6}$ 防除零），$w_{i,t} = \frac{1/\hat{\sigma}_{i,t-1}}{\sum_{j \in U} 1/\hat{\sigma}_{j,t-1}}$ | **严格多头、无杠杆、二阶矩信号**（完全不依赖过去收益正负号！） | **完全非镜像**（用于严格检验独立于镜像机制的策略排序翻转） |
| **`POS-MOM`** | 非镜像绝对正动量（单边阈值多头） | 仅买入过去收益严格为正（$X_{i,t-1} > 0$）的资产等权持有；若全池无正收益资产则退回同池等权 $1/K$ | 严格多头、无杠杆；信号依赖绝对水平而非仅截面排名，对事后池均值上移高度敏感 | **完全非镜像** |

---

## 4. 统一评价口径与期望算子

### 4.1 主动收益均值 $G_s(U)$ 与配对偏差 $D_s$

在有效主动调仓区间 $t \in \mathcal{T}_{\text{eval}} = \{L+1, \dots, T\}$（共 $T_{\text{eff}} = T - L$ 期）上，定义策略 $s$ 在资产池 $U$ 上的平均主动收益：
$$G_s(U) := \frac{1}{T - L}\sum_{t = L+1}^{T} g_{s,t}(U).$$
> **口径说明（含预热期 vs 仅主动评价期）**：在 $T=2, L=1$ 中，若将第 1 期（无历史信号，主动权重 $a_{i,1}=0$）也计入分母，则 $G_s^{(1:T)}(U) = \frac{T-L}{T} G_s(U)$（两期下恰好为 $\frac{1}{2} G_{s,2}(U)$）。由于系数 $\frac{T-L}{T} > 0$ 对两池完全相同，所有符号、比例、变号点与排序翻转结论在两种口径下严格等价。本文统一以有效主动期均值 $G_s(U)$ 为主口径，并在两期结果中注明乘以 $1/2$ 即可折算至全期含预热期口径。

对于同一随机面板上的配对两池 $(U_{EP}, U_{\text{ctrl}})$，定义配对相对偏差：
$$D_s := G_s(U_{EP}) - G_s(U_{\text{ctrl}}) = \big(\bar{R}_{s}(U_{EP}) - \bar{R}_{\text{EW}}(U_{EP})\big) - \big(\bar{R}_{s}(U_{\text{ctrl}}) - \bar{R}_{\text{EW}}(U_{\text{ctrl}})\big).$$

### 4.2 期望算子 $\mathbb{E}[\cdot]$ 的积分范围

- 理论主对象为**无条件总体期望 $\mathbb{E}[D_s]$**：对所有模型随机量（截面参数 $\boldsymbol{\mu}, \boldsymbol{\sigma}$、冲击矩阵 $\boldsymbol{\varepsilon}$ 以及事前随机对照池抽取 $U_{\text{ctrl}}$）联合求期望；当特别考察给定某一固定截面参数实现 $\boldsymbol{\mu}$ 时的期望，明确记作 $\mathbb{E}[\cdot \mid \boldsymbol{\mu}]$。
- 对于固定阈值池 $U_c$，主估计对象明确记为条件期望 $\mathbb{E}[D_s \mid K_c \ge 2]$（同时单列退化概率 $\mathbb{P}(K_c < 2)$ 与零填充无条件期望）。

### 4.3 三类核心事件与严格排序翻转定义

每次实验必须分别保存并报告两池的**四格表**（策略均值 $A, C$、同池等权均值 $B, D$、行内差 $G_s(U_{EP})=A-B$ 与 $G_s(U_{\text{ctrl}})=C-D$、配对差 $D_s = (A-B)-(C-D)$），并严格区分以下三类现象：

1. **相对偏差方向**：$\mathrm{sign}(\mathbb{E}[D_s]) \in \{-1, 0, +1\}$（分别表示压低、抵消、抬高）。
2. **单策略相对等权变号（$G_s$ Sign Flip）**：
   - 总体均值层面：$\mathbb{E}[G_s(U_{EP})] \cdot \mathbb{E}[G_s(U_{\text{ctrl}})] < 0$；
   - 样本实现层面：$\hat{p}_{\text{flip}, G} := \mathbb{P}\big(G_s(U_{EP}) \cdot G_s(U_{\text{ctrl}}) < 0\big)$（打平 $G_s=0$ 单独计数）。
3. **两策略严格排序翻转（Strict Rank Reversal between $s_1$ and $s_2$）**：
   记 $\Delta_{12}(U) := G_{s_1}(U) - G_{s_2}(U) = \bar{R}_{s_1}(U) - \bar{R}_{s_2}(U)$。
   - **总体均值严格翻转**：$\mathbb{E}[\Delta_{12}(U_{EP})] \cdot \mathbb{E}[\Delta_{12}(U_{\text{ctrl}})] < 0$；
   - **样本路径严格翻转频率**：$\hat{p}_{\text{rev}}(s_1, s_2) := \mathbb{P}\big(\Delta_{12}(U_{EP}) \cdot \Delta_{12}(U_{\text{ctrl}}) < 0\big)$；
   - **打平事件**：$\hat{p}_{\text{tie}}(s_1, s_2) := \mathbb{P}\big(\Delta_{12}(U_{EP}) = 0 \text{ or } \Delta_{12}(U_{\text{ctrl}}) = 0\big)$ 单独列示，不计入严格翻转。
   - **严格区隔**：对镜像对（`L-MOM` vs `L-REV`），其排序翻转机械等价于 $G_{\text{L-MOM}}$ 变号；论文主结论中的“非平凡排序翻转”必须由**非镜像策略对**（如 `LO-MOM` vs `IVOL`、`LO-TOPQ` vs `IVOL`、`POS-MOM` vs `IVOL`、`LO-MOM` vs `EW`）单独验证。
