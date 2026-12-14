# 事后赢家筛选、有限样本相界与量化策略失真：精确理论与实证评估

**摘要**：本文系统研究量化回测中“事后赢家筛选”（ex-post winner-pool screening，即按样本期总收益或复利收益从 $N$ 个资产中选取表现最好的前 $K$ 个构成回测资产池）对多类横截面量化策略绩效与策略排名的结构性扭曲。在理论层面，本文建立三组精确结果与明确边界：（1）针对对数凹漂移与任意有限样本 $N \ge 3$、任意多期长度 $T \ge 2$、任意回看窗口 $L \in \{1,\dots,T-1\}$ 以及任意纯多头持仓宽度 $m \in \{1,\dots,K-1\}$，通过条件高斯正交投影（投影系数 $\beta_{T,L} = -L/(T-L)$）、显式余维一边界密度曲面积分（证明非对角 Hessian 严格为负 $H_{ik} < 0$）以及对数凹风险率压缩耦合，严格证明了纯多头动量策略（`LO-m`）在事后赢家池中的期望失真严格为负（通用多期定理 6A），突破了仅限于两期单步的理论局限；（2）针对两成分高斯混合漂移，推导了有限 $N$ 高信噪比极限判别系数 $C(N,K;p)$ 的精确有理闭式表达（定理 5-V3），证明 $K=N-1$ 存在唯一精确稀疏相界 $p_N^* \in [1/3, 1/2)$（且在临界点 $C=0$ 处次阶项 $C_1(N,N-1;p_N^*) < 0$），同时给出 $K=2$ 的闭式分界 $\frac{N}{2}(1-p)^{N-2}=1$，从而解析解释有限整数网格上已观测到的五种符号序列类别（全负、负→正→负、负→正、正→负、全正），并将固定剔除数 $r=N-K$ 的 Gamma 尺寸偏置规律审慎定位为待证联合极限猜想（猜想 5C），严格区分标准化边界比值误差与显式临界信噪比反演误差（$N=100,p=0.05$ 处后者误差达 $+20.3\%$）；（3）在异方差设定下修正逆波动率策略（`IVOL`）的门槛尺度并给出共同可交易日（$T \ge 3, L_{\mathrm{vol}} \ge 2$）上 `IVOL` 对 `EW` 与 `L-REV` 的无条件非镜像策略排名翻转证明（依托尺度混合正态精确恒等式），同时揭示奇数 $K$（如 $K=3,m=1$）下纯多头反转的 `arcsin` 一阶项与偶数 $K=2m$ 精确零一阶对称性的结构差异，并将异方差下 `IVOL` 对 `LO-REV` 的翻转界定为附加起点差距条件下的连续性推论。在数值与实证层面，本文穷举计算了 180 组参数网格的全部整数 $K=2,\dots,N-1$（31,320 个点，50 位高精度复核最大误差 $1.78 \times 10^{-14}$），并用固定样本量 $B=200,000$ 独立蒙特卡洛核验边界（如 $N=100, K=99, T=12$ 处精确值为 $-0.0078\text{ bp/期}$，明确指出其属于数学可检测但经济量级微小的边界效应）。在 Kenneth French 49 个行业组合（1969–2026 年，688 个月）的实证检验中（需明确该数据为行业组合而非真实退市个股样本），本文通过线性策略的 $O(N)$ 精确解析全子集平均与配对共同随机数（CRN）面板自举，将内层对照池抽样噪声（小规模 $M_{\mathrm{sub}}=10$ 时占方差 $3.9\%\text{–}14.0\%$）与真实重选池不确定性分离（净展宽中位数为 $1.39\times$），补齐了复利选池与 `IVOL` 的合成覆盖率校准，并构建统一 49 行业坐标的跨窗滚动交易成本核算引擎，发现 30 bp 费率下 192 组配置中有 29 组净差异超过 $0.04\text{ pp/年}$（最大 $0.1258\text{ pp/年}$），跨窗换池边界本身对策略与等权两腿产生非对称拖累（净影响最高达 $-0.0258\text{ pp/年}$）。

**关键词**：事后赢家筛选；幸存者偏差；纯多头动量；有限样本相界；条件高斯投影；配对面板自举；跨窗交易成本

---

# Ex-Post Winner-Pool Screening, Finite-Sample Phase Boundaries, and Quantitative Strategy Distortion: Exact Theory and Empirical Assessment

**Abstract**: This paper investigates how *ex-post winner-pool screening*—selecting the top-$K$ out of $N$ assets ranked by sample total or compounded returns—distorts cross-sectional quantitative strategies and strategy rankings. Theoretically, we establish three exact results with explicit epistemic boundaries. First, for homoskedastic Gaussian returns with log-concave cross-sectional drifts, we prove via exact conditional Gaussian projection ($\beta_{T,L} = -L/(T-L)$), an explicit codimension-1 tie-boundary surface integral showing strict negativity of off-diagonal Hessians ($H_{ik} < 0$), and log-concave hazard-rate contraction coupling that long-only momentum (`LO-m`) suffers strictly negative expected selection distortion for *all* horizons $T \ge 2$, *all* lookback windows $L \in \{1,\dots,T-1\}$, *all* pool sizes $2 \le K \le N-1$, and *all* holding breadths $1 \le m \le K-1$ (Universal Theorem 6A). Second, under two-component Gaussian-mixture drifts, we derive the exact rational high-SNR discriminant $C(N,K;p)$ (Theorem 5-V3), establishing a unique exact sparsity phase boundary $p_N^* \in [1/3, 1/2)$ at $K=N-1$ with a strictly negative $O(\theta)$ tie-breaker $C_1(N,N-1;p_N^*) < 0$, alongside the closed-form $K=2$ boundary $\frac{N}{2}(1-p)^{N-2}=1$. These boundaries analytically explain all five discrete sign-sequence regimes observed across an exhaustive 180-point integer-grid census ($31,320$ evaluations; 50-digit `mpmath` max discrepancy $1.78 \times 10^{-14}$), while the joint $(N,\theta)$ Gamma size-biased scaling is explicitly classified as a numerical scaling law and open conjecture (Conjecture 5C) with strictly separated standardized-ratio vs. explicit-$\theta$ inversion errors ($+20.3\%$ at $N=100, p=0.05$). Third, under heteroskedastic returns on common tradable dates ($T \ge 3, L_{\mathrm{vol}} \ge 2$), we prove unconditional non-mirrored rank reversal for `IVOL` versus `EW` and `L-REV` via an exact scale-mixture identity, contrast the odd-$K$ first-order `arcsin` term in `LO-REV` against exact zero-slope even-$K$ symmetry, and state heteroskedastic `IVOL` versus `LO-REV` reversal as an explicit conditional continuity corollary. Empirically, on the Kenneth French 49 Industry Portfolios (1969–2026; a surviving-industry testbed rather than delisted-stock survivorship data), an exact $O(N)$ analytical random-subset identity for linear strategies and paired common-random-number (CRN) panel bootstraps isolate inner pool-sampling noise ($3.9\%\text{–}14.0\%$ variance share at $M_{\mathrm{sub}}=10$) from genuine Top-$K$ re-selection uncertainty (median true widening $1.39\times$), complemented by matched compound-selection and `IVOL` coverage calibrations. Finally, unified 49-industry cross-window holdings tracking shows asymmetric boundary turnover across rolling windows (up to $-0.0258\text{ pp/yr}$ net active impact at 30 bp) and $29/192$ configurations exceeding $|D_{30}-D_0| > 0.04\text{ pp/yr}$ (max $0.1258\text{ pp/yr}$).

**Keywords**: Ex-post winner screening; Survivorship bias; Long-only momentum; Finite-sample phase boundaries; Conditional Gaussian projection; Paired panel bootstrap; Cross-window transaction costs

---

## 1. 引言与文献增量定位

在实证资产定价与量化投资研究中，研究者与实务人员常在有限资产集合上评估截面策略。当资产池并非在样本起始日事前锁定，而是直接或间接包含“事后表现优异”的筛选条件——例如使用事后指数成分股、长期存续行业头部或以全样本收益排名的 Top-$K$ 资产池——回测中隐含的**事后赢家筛选**（ex-post winner-pool screening）会系统性改变截面收益分布的离散度、时间序列的样本内均值回归结构以及资产间波动率构成。

早期经典文献已证明幸存者偏差与事后筛选会抬升绝对收益均值、扭曲因子定价与基金业绩评价（Brown 等, 1992, 1995；Breen & Korajczyk, 1993；Kothari 等, 1995；Elton 等, 1996；Shumway, 1997；Shumway & Warther, 1999；Linnainmaa, 2013）。在数理统计与概率论领域，次序统计量截断方差缩减、对数凹分布与递增风险率（IFR）下的分散序（dispersive order）收缩性质亦已有深厚积累（Prékopa, 1973；Shaked & Shanthikumar, 2007；Bagnoli & Bergstrom, 2005；David & Nagaraja, 2003）。然而，现有金融文献大多聚焦于**绝对收益或单一多空组合的均值抬升**，较少在严格数学框架下同时刻画：（i）对数凹漂移下**非线性纯多头排名策略**（`LO-m`）在任意多期 $T \ge 2$ 与任意回看期 $L$ 下的符号确定性；（ii）非对数凹混合漂移在**有限样本 $N$ 离散整数网格**上的精确高信噪比相界与多机制符号序列；以及（iii）异方差背景下非镜像策略（如逆波动率 `IVOL` 与反转策略）在共同可交易日上的**相对排名翻转**，以及实证行业面板中重选池抽样噪声与滚动换池跨窗交易成本的精细分解。

为避免夸大原创性并清晰界定学术边界，表 0 逐项列出本文各核心工具与结论相对于既有文献的继承关系、直接推论与本文新增证明，同时保留未取得全文之文献的不确定性标注。

### 表 0：核心数学工具与金融研究增量对照矩阵

| 研究模块 | 最接近的既有文献 | 沿用结果 / 既有工具 | 直接推论 | 本文新增证明或精细化发现 | 核验状态 / 不确定性说明 |
|---|---|---|---|---|---|
| 截断分布与分散序 | Prékopa (1973); Bagnoli & Bergstrom (2005); Shaked & Shanthikumar (2007) | 对数凹卷积封闭性；对数凹 $\Rightarrow$ 严格递增风险率（IFR）；左截断分位映射导数 $g'_{m_0}(x) \in (0,1)$ | 左截断严格压缩任意对数凹变量的样本方差与次序间距 | 将分散序压缩与多期条件高斯投影结合，证明任意 $T,L,K,m$ 纯多头动量失真严格为负（定理 6A） | 原始定理均已核验；方法工具属经典概率论沿用 |
| 线性截面动量/反转与均值回归 | Lo & MacKinlay (1990); Lewellen (2002); Brown 等 (1995) | 线性权重 $w_i \propto (s_i - \bar{s})$ 的期望收益可分解为截面方差与自协方差项 | 事后固定总和诱导样本内负自相关，压低线性动量、抬升线性反转 | 推导全 $\binom{N}{K}$ 等概率对照子集均值的 $O(N)$ 精确解析恒等式（式 4.1），零抽样噪声 | 已独立推导并经穷举枚举验证至 $10^{-15}$ |
| 纯多头排名策略 (`LO-m`) 事后失真 | David & Nagaraja (2003); 凸函数包络定理 | 凸顺序统计量期望梯度 $\nabla F = \mathbf{p}/m$ | 两期单步下对数凹漂移可给出间距单调性 | **通用多期定理 6A**：证明对任意 $T \ge 2, 1 \le L \le T-1, 2 \le K < N, 1 \le m < K$，通过 $\beta_{T,L} = -L/(T-L)$ 与显式余维一边界积分 $H_{ik} < 0$，间距导数线性项系数恒消为 $1$ | 完整零缺口证明见附录与 `theory-v3/`；独立 MC 全项通过 |
| 混合漂移有限样本相界 | 非对数凹高斯混合截断文献；次序统计量极限理论 | 连续极限条件方差差 $\psi(y;p,\theta)$ 可呈正峰；极值次序统计量收敛至 Gamma 分布 | 充分低信噪比 $\theta \le \theta_{\min}(p)$ 下任意有限 $N$ 全区间恒负 | **定理 5-V3**：精确有理高信噪比判别系数 $C(N,K;p)$、$K=N-1$ 唯一精确相界 $p_N^* \in [1/3,1/2)$、$C=0$ 处 $C_1 < 0$ 严格破平与 $K=2$ 闭式分界；穷举 180 组全 $K$ 揭示五类离散相态 | 联合 $(N,\theta)$ Gamma 标度律明确降级为数值规律与待证猜想（猜想 5C） |
| 异方差、低波异象与排名翻转 | Ang 等 (2006); Bali 等 (2011); 逆波动率加权组合文献 | 负波动率风险溢价下 `IVOL` 具有事前正超额收益；二元正态象限 `arcsin` 公式 | 同方差对称性在异方差下破坏 | **命题 6B-V3 & 6C-V3**：利用 Basu/Cochran 独立性与奇偶对称性证明 `IVOL` 条件主动收益精确式；利用尺度混合正态精确恒等式无条件证明共同可交易日 `IVOL` 对 `EW` 与 `L-REV` 的严格排名翻转；揭示奇偶 $K$ 下 `LO-REV` 的 `arcsin` 一阶项差异 | 异方差下 `IVOL` 对 `LO-REV` 显式列为条件连续性推论（依赖假设 H0） |
| 实证行业检验与交易成本 | Kenneth French 数据库；Novy-Marx & Velikov (2016) | 行业组合面板与比例交易成本核算框架 | 静态资产池与滚动换池存在换手差异 | 配对 CRN 面板自举剥离内层抽池噪声；统一 49 行业坐标跨窗持仓分解出池/入池/再平衡换手 | KF49 为存续行业组合，明确**不作为**真实个股退市幸存者偏差直接实证 |

> **研究边界声明**：本文理论框架与实证数据严格限定于**事后赢家筛选**（ex-post winner-pool screening）机制。实证部分采用的 Kenneth French 49 个行业组合属于持续存续的行业指数，不含真实个股退市记录，因此仅作为真实金融收益时间序列上的机制对照试验床，而不应被解读为个股退市型幸存者偏差的直接度量。此外，对于微弱边界效应（例如 $N=100, K=99, T=12$ 处的 $-0.0078\text{ bp/期}$），本文严格区分**数学符号的可检测性**与**金融实务中的经济可交易性**。

---

## 2. 理论框架与主要定理

### 2.1 基准设定与核心定义

考虑由 $N \ge 3$ 个独立资产、$T \ge 2$ 期构成的面板收益矩阵 $\{r_{i,t}\}_{i=1,\dots,N;\,t=1,\dots,T}$。记每只资产的样本总收益为 $S_i := \sum_{t=1}^T r_{i,t}$，样本均值为 $\bar{r}_i := S_i / T$。对于给定池规模 $K \in \{2, \dots, N-1\}$：
- **事后赢家池** $U_{EP}$ 为按 $S_i$（或复利总收益 $\prod_{t=1}^T (1+r_{i,t})$）排序选取的前 $K$ 只资产集合；
- **事前随机对照池** $U_{\mathrm{ctrl}}$ 为从 $\{1,\dots,N\}$ 中独立等概率抽取的 $K$ 元子集。

对于任意截面量化策略 $s$，记 $g_{s,t}(U)$ 为第 $t$ 个可交易日在资产池 $U$ 上相对该池等权基准（`EW`）的主动收益，$G_s(U) := \frac{1}{|\mathcal{T}|}\sum_{t \in \mathcal{T}} g_{s,t}(U)$ 为样本期平均主动收益，定义**事后赢家筛选失真**为：
$$
D_s := G_s(U_{EP}) - G_s(U_{\mathrm{ctrl}}).
$$
本文考察四类代表性策略：线性动量 `L-MOM`（权重 $w_{i,t} = \frac{1}{K} + \frac{M_{i,t} - \bar{M}_t}{K}$）、线性反转 `L-REV`（`L-MOM` 镜像反转）、纯多头动量 `LO-m`（等权持有回看信号 $M_{i,t} = \frac{1}{L}\sum_{s=t-L}^{t-1} r_{i,s}$ 排名前 $m$ 只资产，默认 $m = \lfloor K/2 \rfloor$）、纯多头反转 `LO-REV`（等权持有排名后 $m$ 只资产）以及逆波动率加权策略 `IVOL`（权重 $w_{i,t} \propto \hat{\sigma}_{i,t}^{-1}$，其中 $\hat{\sigma}_{i,t} = \max(\epsilon_v, s_{i,t}^{(L_{\mathrm{vol}})})$ 为带下限 $\epsilon_v > 0$ 的历史 $L_{\mathrm{vol}} \ge 2$ 期样本标准差）。

---

### 2.2 通用多期定理 6A：对数凹漂移下纯多头动量的严格负失真

**定理 6A（通用多期纯多头动量严格负失真定理）**：设资产收益满足同方差高斯模型 $r_{i,t} = \mu_i + \varepsilon_{i,t}$，其中 $\varepsilon_{i,t} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma^2)$（$\sigma > 0$），跨资产漂移 $\mu_1,\dots,\mu_N$ 独立同分布于任意有限方差对数凹分布 $P_\mu$（包含退化点质量 $\mu_i \equiv \mu_0$、高斯分布及拉普拉斯分布等）且独立于噪声。则对**任意**样本期数 $T \ge 2$、**任意**回看窗口 $L \in \{1,\dots,T-1\}$、**任意**池规模 $K \in \{2,\dots,N-1\}$（无论奇偶）以及**任意**纯多头持仓宽度 $m \in \{1,\dots,K-1\}$，恒有：
$$
\mathbb{E}\bigl[D_{\text{LO-}m}\bigr] < 0 \quad \text{（严格不等式）}.
$$

**证明核心机制（完整零缺口证明见附录 A.3）**：
1. **条件高斯正交投影**：对每个资产 $i$ 分解 $r_{i,s} = \bar{r}_i + \eta_{i,s}$，残差向量 $\boldsymbol{\eta}_i$ 严格独立于充分统计量 $\bar{r}_i$。对任意可交易日 $t \in \{L+1,\dots,T\}$，回看均值残差 $\bar{\eta}_{i,t} = \frac{1}{L}\sum_{s=t-L}^{t-1}\eta_{i,s}$ 满足 $\mathrm{Var}(\bar{\eta}_{i,t}) = \frac{T-L}{TL}\sigma^2 =: \tau_{T,L}^2$ 且 $\mathrm{Cov}(\eta_{i,t}, \bar{\eta}_{i,t}) = -\frac{1}{T}\sigma^2$。因此精确高斯投影为：
   $$
   \eta_{i,t} = \beta_{T,L}\,\bar{\eta}_{i,t} + \xi_{i,t}, \qquad \beta_{T,L} = -\frac{L}{T - L}, \qquad \xi_{i,t} \perp\!\!\!\perp (\bar{\eta}_{i,t}, \bar{\mathbf{r}}).
   $$
   代入 $M_{i,t} = \bar{r}_i + \bar{\eta}_{i,t}$ 得 $r_{i,t} = \frac{T}{T-L}\bar{r}_i - \frac{L}{T-L}M_{i,t} + \xi_{i,t}$。
2. **余维一边界密度曲面积分**：由于选股示性函数仅依赖 $\mathbf{M}_t$ 且独立于零均值残差 $\boldsymbol{\xi}_t$，条件主动收益可精确表为 $\Phi_{K,m,T,L}(\mathbf{x}) = \frac{T}{T-L}\sum_{i=1}^K x_i \frac{p_i(\mathbf{x})}{m} - \frac{L}{T-L}F_{T,L}(\mathbf{x}) - \frac{1}{K}\sum_{i=1}^K x_i$，其中 $F_{T,L}(\mathbf{x}) = \mathbb{E}[\frac{1}{m}\sum_{r=K-m+1}^K M_{(r:K)} \mid \mathbf{x}]$ 为光滑凸函数且 $\frac{\partial F_{T,L}}{\partial x_i} = \frac{p_i(\mathbf{x})}{m}$。对 $k \neq i$ 沿积分号下求导，得到精确余维一平局边界曲面积分：
   $$
   H_{ik}(\mathbf{x}) := \frac{\partial^2 F_{T,L}}{\partial x_i \partial x_k}(\mathbf{x})
   = -\frac{1}{m}\int_{-\infty}^{\infty} \phi_{\tau}(u - x_i)\,\phi_{\tau}(u - x_k)\,\mathbb{P}\!\left(\#\{j \notin \{i,k\} : M_j > u\} = m - 1\right) du < 0.
   $$
3. **间距导数的精确系数抵消与风险率压缩耦合**：按 $x_1 \le \dots \le x_K$ 引入相邻间距 $d_j = x_{j+1} - x_j \ge 0$。对 $d_j$ 求偏导时，线性项系数精确满足 $\frac{T}{T-L} - \frac{L}{T-L} \equiv 1$，从而：
   $$
   \frac{\partial \Phi_{K,m,T,L}}{\partial d_j}(\mathbf{x})
   = \left[\sum_{k=j+1}^K \frac{p_k(\mathbf{x})}{m} - \frac{K-j}{K}\right]
   + \frac{T}{T-L}\sum_{i=1}^j \sum_{k=j+1}^K (x_k - x_i)\bigl(-H_{ik}(\mathbf{x})\bigr) > 0.
   $$
   结合对数凹卷积 $\bar{r}_i = \mu_i + \bar{\varepsilon}_i$ 的严格递增风险率，左截断分位耦合映射满足 $0 < g'_{m_0}(x) = h_{\bar{r}}(x)/h_{\bar{r}}(g_{m_0}(x)) < 1$，严格压缩全部间距 $d_j^{\mathrm{ep}} < d_j^{\mathrm{ctrl}}$ a.s.，从而保证 $\mathbb{E}[D_{\text{LO-}m}] < 0$ 在全部 $(T, L, K, m)$ 下无例外成立。$\square$

---

### 2.3 定理 5-V3：两成分高斯混合下的有限 $N$ 高信噪比精确相界

当跨资产漂移偏离对数凹假设、服从双峰两成分高斯混合模型时（$Y_i = Z_i + \theta B_i$，$B_i \stackrel{\text{i.i.d.}}{\sim}\mathrm{Bernoulli}(p)$，$Z_i \stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$，无量纲信噪比 $\theta = \sqrt{T}m/\sigma > 0$），线性动量失真由标准化截断样本方差差决定：
$$
\mathbb{E}[D_{\text{L-MOM}}] = \frac{K-1}{K}\cdot\frac{\sigma^2}{T}\,\Delta_V(N, K; p, \theta),
\qquad \Delta_V(N, K; p, \theta) := \mathbb{E}[s_K^2] - \mathrm{Var}(Y_1).
$$
连续极限（$N \to \infty$）下 $\psi(y;p,\theta) := \mathrm{Var}(Y \mid Y > y) - \mathrm{Var}(Y)$ 在足够高 $\theta$ 时呈现中间正峰与双侧负尾，但**有限样本 $N$ 下的符号结构不能由连续极限单凭 $K=N-1$ 推断**。为此，我们严格区分五个不同命题并给出精确有限样本判别理论。

**定理 5-V3（有限 $N$ 高信噪比精确判别与相界定理）**：固定有限整数 $N \ge 3$、$K \in \{2,\dots,N-1\}$ 与 $p \in (0, 1)$。
1. **一般 $K$ 的精确有理高信噪比极限系数**：通过有限 $N$ 下的控制收敛定理（$s_K^2 / \theta^2 \le \frac{2K}{K-1}(1 + \max_{m \le N} Z_m^2) \in L^1$），有
   $$
   C(N, K; p) := \lim_{\theta \to \infty} \frac{\Delta_V(N, K; p, \theta)}{\theta^2}
   = \sum_{j=0}^{K-1} \binom{N}{j} p^j (1-p)^{N-j} \frac{j(K-j)}{K(K-1)} - p(1-p).
   $$
2. **$K = N - 1$ 的精确闭式与唯一稀疏相界 $p_N^*$**：
   $$
   C(N, N-1; p) = \frac{p(1-p)}{(N-1)(N-2)}\left[(N-2) - N\sum_{k=1}^{N-2} p^k\right].
   $$
   由于 $g_N(p) := (N-2) - N\sum_{k=1}^{N-2} p^k$ 在 $(0,1)$ 严格递减且 $g_N(1/3) \ge 0$、$g_N(1/2) = -2 + N/2^{N-2} < 0$，对每个 $N \ge 3$ 存在唯一精确相界 $p_N^* \in [1/3, 1/2)$（如 $p_3^* = 1/3$，$p_4^* = (\sqrt{3}-1)/2 \approx 0.3660$，$p_{10}^* \approx 0.4448$，$p_{100}^* \approx 0.4949$），满足 $p < p_N^* \Rightarrow C > 0$，$p > p_N^* \Rightarrow C < 0$。例如在 $p = 0.4 \in (0, 1/2)$ 处，$C(3, 2; 0.4) = -\frac{3}{125} = -0.024 < 0$ 且 $C(4, 3; 0.4) = -\frac{6}{625} = -0.0096 < 0$，直接否定了“任意有限 $N \ge 3$ 与 $p \in (0,1/2)$ 下高 $\theta$ 末点必趋于正无穷”的错误全称断言。
3. **零判别边界 $p = p_N^*$ 处的严格负次阶破平项**：当 $\theta \to \infty$ 时，
   $$
   \Delta_V(N, N-1; p, \theta) = C(N, N-1; p)\,\theta^2 + C_1(N, N-1; p)\,\theta + O(1),
   $$
   其中 $C_1(N, N-1; p) = -\frac{2}{(N-1)(N-2)}\sum_{j=1}^{N-2}\binom{N}{j}p^j(1-p)^{N-j}\,j\,\mathbb{E}[Z_{(N-j:N-j)}] < 0$ 严格为负（例如 $N=3, p=1/3$ 处精确等于 $-\frac{4}{9\sqrt{\pi}} \approx -0.25075$）。故 $\lim_{\theta\to\infty}\Delta_V(N,N-1;p,\theta) = +\infty \iff p < p_N^*$（严格不等式）。
4. **$K = 2$ 的精确闭式分界**：
   $$
   C(N, 2; p) = p(1-p)\left[\frac{N}{2}(1-p)^{N-2} - 1\right].
   $$
   在 $p = 0.05$ 处，对所有 $N \in \{3, 4, \dots, 66\}$ 均有 $C(N, 2; 0.05) > 0$（例如 $N=4$ 时 $C(4,2) = \frac{3059}{80000} > 0$ 且 $C(4,3) = \frac{17005}{1200000} > 0$）。这从理论上解释了为何在中小总体 $N \le 66$ 且 $p=0.05$ 下，高信噪比网格呈现**全正（`ALL_POSITIVE`）**或**正→负（`SINGLE_POS_TO_NEG`）**，而非仅存一次“负→正”内部变号。
5. **连续切点下方的全局严格负性**：记 $\theta_{\min}(p) := \inf\{\theta > 0 : \sup_{y \in \mathbb{R}}\psi(y;p,\theta) > 0\}$。凡 $0 < \theta \le \theta_{\min}(p)$，由次序统计量密度处处严格为正及 $\psi \le 0$ 非恒零，必有 $\Delta_V(N, K; p, \theta) < 0$ 对所有 $N \ge 3$ 与全部 $K \in \{2,\dots,N-1\}$ 严格成立。数值求解局部切点 $(\psi = 0, \psi' = 0)$ 并核验全局负性得 $\theta_{\min}(0.05) = 4.24147$（切点 $y_{\mathrm{tan}} = 1.33676$）。

**表 1：定理 5-V3 有限 $N$ 精确高信噪比相界 $p_N^*$、次阶破平项与边界判别系数**

| $N$ | 精确相界 $p_N^*$ | 临界破平项 $C_1(N,N-1;p_N^*)$ | $C(N,N-1; 0.05)$ | $C(N,2; 0.05)$ | $C(N,N-1; 0.40)$ | $p=0.40$ 高 $\theta$ 末点符号 |
|---:|---:|---:|---:|---:|---:|:---:|
| 3 | 0.333333 | $-0.25075$ | $+0.020188$ | $+0.020188$ | $-0.024000$ | $-$ |
| 4 | 0.366025 | $-0.22676$ | $+0.014171$ | $+0.038238$ | $-0.009600$ | $-$ |
| 5 | 0.389365 | $-0.20591$ | $+0.010833$ | $+0.054313$ | $-0.002400$ | $-$ |
| 10 | 0.444823 | $-0.13873$ | $+0.004931$ | $+0.110062$ | $+0.004459$ | $+$ |
| 30 | 0.482759 | $-0.06159$ | $+0.001546$ | $+0.121952$ | $+0.002365$ | $+$ |
| 50 | 0.489796 | $-0.04082$ | $+0.000916$ | $+0.053743$ | $+0.001497$ | $+$ |
| 100 | 0.494949 | $-0.02292$ | $+0.000454$ | $-0.031920$ | $+0.000775$ | $+$ |
| 200 | 0.497487 | $-0.01266$ | $+0.000226$ | $-0.047316$ | $+0.000394$ | $+$ |
| 500 | 0.498998 | $-0.00566$ | $+0.000090$ | $-0.047500$ | $+0.000159$ | $+$ |

---

### 2.4 猜想 5C（数值标度律）：固定剔除数 $r=N-K$ 的 Gamma 尺寸偏置与双口径误差分离

对于固定 $p < p_N^*$ 与固定剔除数 $r = N - K \ge 1$，记 $\theta_{\mathrm{crit}}(N, r; p)$ 为方程 $\Delta_V(N, N-r; p, \theta) = 0$ 的有限样本转折点（其存在性由连续性与定理 5-V3(b) 保证；关于 $\theta$ 的全局唯一性目前经数值穷举支持，仍作为待证猜想）。在固定 $\theta$ 的左尾近似中（严格区分负分位数 $y < 0$ 与其绝对值 $|y| = -y > 0$），当 $\varepsilon := F_Y(y) \ll 1$ 时有正确符号的局部展开：
$$
\psi(y; p, \theta) \approx A(p, \theta)\,\varepsilon\,\ln\!\left(\frac{\varepsilon}{\varepsilon_2^*(\theta)}\right), \qquad A(p, \theta) > 0,
$$
可见当 $\varepsilon < \varepsilon_2^*$ 时左尾严格为负、当 $\varepsilon > \varepsilon_2^*$ 时为正。将 $U = N F_Y(Y_{(r:N)}) \xrightarrow{d} \mathrm{Gamma}(r, 1)$ 形式代入，得到尺寸偏置 $\mathrm{Gamma}(r+1, 1)$ 平衡关系：
$$
N\cdot\varepsilon_2^*\bigl(\theta_{\mathrm{crit}}(N, r; p)\bigr) \approx \exp\bigl(\psi_{\mathrm{digamma}}(r + 1)\bigr).
$$
**审慎降级声明**：将固定 $\theta$ 展开推广至 $N \to \infty$ 与 $\theta(N) \to \infty$ 联合极限，尚缺三项严格分析步骤（联合区域 $N\varepsilon_2^* = \Theta(1)$ 内的一致余项控制、极端次序统计量对数矩的一致可积性、以及沿 $r$ 支路根的唯一稳定性证明）。因此本文将其明确界定为**数值标度律与待证猜想（猜想 5C）**，并严格分开报告两项截然不同的误差口径（表 2）：（1）标准化边界比值 $N\varepsilon_2^*(\theta_{\mathrm{crit}})/e^{\psi(r+1)}$ 在 $N=500, p=0.05, r=1$ 处已收拢至 $0.9972$（相对误差 $-0.28\%$）；（2）直接由一阶渐近反演得到的显式 $\theta_{\mathrm{crit}}$ 近似公式在 $N=100, p=0.05, r=1$ 处给出 $17.115$，相对精确值 $14.2291$ 的误差高达 **$+20.28\%$**（$N=500$ 时仍为 $+16.20\%$）。两项指标绝不可混用。

**表 2：猜想 5C 双口径误差严格分离表（$p = 0.05$）**

| $r$ | $N$ | $K$ | 精确数值根 $\theta_{\mathrm{crit}}$ | $N\varepsilon_2^*$ | $e^{\psi(r+1)}$ | 标准化比值 | 标准化比值误差 | 显式 $\theta$ 反演近似 | 显式 $\theta$ 相对误差 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 30 | 29 | 11.6408 | 1.4589 | 1.5262 | 0.9559 | $-4.41\%$ | 14.407 | $+23.76\%$ |
| 1 | 50 | 49 | 12.7628 | 1.4810 | 1.5262 | 0.9704 | $-2.96\%$ | 15.613 | $+22.34\%$ |
| 1 | 100 | 99 | 14.2291 | 1.5008 | 1.5262 | 0.9834 | $-1.66\%$ | 17.115 | $+20.28\%$ |
| 1 | 200 | 199 | 15.6254 | 1.5130 | 1.5262 | 0.9913 | $-0.87\%$ | 18.495 | $+18.37\%$ |
| 1 | 500 | 499 | 17.3634 | 1.5219 | 1.5262 | 0.9972 | $-0.28\%$ | 20.175 | $+16.20\%$ |
| 2 | 30 | 28 | 10.4545 | 2.4146 | 2.5163 | 0.9596 | $-4.04\%$ | 13.119 | $+25.49\%$ |
| 2 | 100 | 98 | 13.1570 | 2.4763 | 2.5163 | 0.9841 | $-1.59\%$ | 16.046 | $+21.96\%$ |
| 2 | 500 | 498 | 16.4259 | 2.5076 | 2.5163 | 0.9966 | $-0.34\%$ | 19.277 | $+17.36\%$ |
| 5 | 100 | 95 | 11.3845 | 5.4312 | 5.5075 | 0.9861 | $-1.39\%$ | 14.210 | $+24.82\%$ |
| 5 | 500 | 495 | 14.8769 | 5.4876 | 5.5075 | 0.9964 | $-0.36\%$ | 17.778 | $+19.50\%$ |

---

### 2.5 命题 6B-V3 与 6C-V3：异方差 `IVOL`、奇偶 $K$ 的 `arcsin` 效应与非镜像排名翻转

在异方差高斯模型 $r_{i,t} = \mu_i + \sigma_i z_{i,t}$ 中，设 $\sigma_i \in [\sigma_{\min}, \sigma_{\max}]$ 为非退化有界正波动率（$\sigma_{\min} > \epsilon_v > 0$），$\mu_i = \mu_0 + \gamma \sigma_i$，且共同可交易历史满足 $T \ge 3$、$L_{\mathrm{vol}} \in \{2,\dots,T-1\}$、$L \in \{1,\dots,T-1\}$。

**命题 6B-V3（修正门槛尺度与 `IVOL` 精确条件失真）**：若事后 Top-$K$ 筛选按总收益门槛 $S_i > m_0$ 截断，则样本均值口径的截断门槛为 $\bar{r}_i > m_0 / T$。由于任意正态样本的均值 $\bar{r}_i$ 与全部去均值残差 $\boldsymbol{\eta}_i$ 严格独立，且历史样本方差 $\hat{\sigma}_{i,t}^2$ 是 $\boldsymbol{\eta}_i$ 的偶函数而 $\eta_{i,t}$ 是奇函数，故 $\mathbb{E}[w_{i,t}^{\mathrm{IVOL}}\eta_{i,t} \mid \boldsymbol{\sigma}_U, \bar{\mathbf{r}}_U] \equiv 0$ 精确成立。由此：
1. 在对照池上 $\mathbb{E}[G_{\mathrm{IVOL}}(U_{\mathrm{ctrl}})] = -\gamma \kappa_{\mathrm{ctrl}}$（$\kappa_{\mathrm{ctrl}} > 0$），故 $\gamma < 0$ 时事前严格为正；
2. 在 $\gamma = 0$ 的事后池上，$\mathbb{E}[\bar{r}_i \mid \sigma_i, S_i > m_0] = \mu_0 + \frac{\sigma_i}{\sqrt{T}}\lambda(z)$（$z = \frac{m_0/T - \mu_0}{\sigma_i/\sqrt{T}}$）对 $\sigma_i$ 的导数满足恒等式
   $$
   \frac{\partial}{\partial \sigma_i}\!\left[\frac{\sigma_i}{\sqrt{T}}\lambda(z)\right]
   = \frac{\lambda(z)}{\sqrt{T}}\Bigl[\mathrm{Var}(Z \mid Z > z) + \bigl(\lambda(z) - z\bigr)^2\Bigr] > 0 \qquad \forall z \in \mathbb{R}.
   $$
   由切比雪夫协方差不等式得 $\mathbb{E}[G_{\mathrm{IVOL}}(U_{EP})]\big|_{\gamma=0} < 0 = \mathbb{E}[G_{\mathrm{IVOL}}(U_{\mathrm{ctrl}})]\big|_{\gamma=0}$，即对所有 $T \ge 3, L_{\mathrm{vol}} \ge 2$ 均有 $\mathbb{E}[D_{\mathrm{IVOL}}]\big|_{\gamma=0} < 0$。

**命题 6C-V3（奇偶 $K$ 的 `arcsin` 一阶效应与共同可交易日非镜像排名翻转）**：
1. **奇数 $K$ 的一阶 `arcsin` 效应与偶数 $K$ 的精确对称性**：当 $K = 3, m = 1$（纯多头反转仅持有信号最低的 1 只资产）且 $\gamma = 0$ 时，第 $i$ 只资产排在最低位的精确象限概率为
   $$
   P_i(\boldsymbol{\sigma}) = \frac{1}{4} + \frac{1}{2\pi}\arcsin\!\left(\frac{\sigma_i^2}{\sqrt{(\sigma_i^2 + \sigma_j^2)(\sigma_i^2 + \sigma_k^2)}}\right),
   $$
   严格随 $\sigma_i$ 递增，从而对照池 `LO-REV` 主动收益在 $\gamma = 0$ 处的一阶导数为 $\mathbb{E}\sum_{i=1}^3(P_i - 1/3)\sigma_i > 0$（非零一阶项！例如 $\boldsymbol{\sigma}=(0.02, 0.06, 0.10)$ 时该导数精确为 $+59.64\text{ bp/单位 }\gamma$）。相反，当 $K = 2m$ 为偶数时，零斜率下的符号翻转对称性 $\mathbf{M} \stackrel{d}{=} -\mathbf{M}$ 强制 $P_i(\text{Bottom-}m \mid \boldsymbol{\sigma}, \gamma=0) \equiv 1/2$，故一阶导数恒为零。
2. **共同可交易日上的无条件严格非镜像排名翻转（`IVOL` vs `EW` 与 `IVOL` vs `L-REV`）**：对任意非退化有界 $\sigma_i > \epsilon_v$、任意 $2 \le K \le N-1$（无论奇偶）以及共同可交易窗口 $T \ge 3, L_{\mathrm{vol}}, L \in \{2,\dots,T-1\}$，存在 $\gamma_0 > 0$ 使对所有 $\gamma \in (-\gamma_0, 0)$，事前对照池有 $\mathbb{E}[G_{\mathrm{IVOL}}(U_{\mathrm{ctrl}})] > 0 > \mathbb{E}[G_{\mathrm{L-REV}}(U_{\mathrm{ctrl}})]$，而事后赢家池有 $\mathbb{E}[G_{\mathrm{IVOL}}(U_{EP})] < 0 < \mathbb{E}[G_{\mathrm{L-REV}}(U_{EP})]$。后者无条件成立的关键在于尺度混合正态 $X \mid \sigma \sim \mathcal{N}(0, \sigma^2/T)$ 满足精确分部积分恒等式：
   $$
   \mathbb{E}\!\left[\frac{\sigma^2}{T} \,\Big|\, X > c_0\right] - \mathrm{Var}(X \mid X > c_0)
   = \mathbb{E}[X \mid X > c_0]\cdot\mathbb{E}[X - c_0 \mid X > c_0] > 0 \qquad \forall c_0 \in \mathbb{R}.
   $$
3. **条件连续性推论（`IVOL` vs `LO-REV`）**：在异方差设定下，无论奇偶 $K$，充分小的 $\gamma < 0$ 均保证事前对照池 `IVOL` 严格优于 `LO-REV`；若进一步满足零斜率事后起点差距条件 **(H0)**：$\mathbb{E}[G_{\mathrm{LO-REV}}(U_{EP}) - G_{\mathrm{IVOL}}(U_{EP})]\big|_{\gamma=0} > 0$，则由连续性可知存在 $\gamma_0 > 0$ 使两者在 $\gamma \in (-\gamma_0, 0)$ 上亦发生严格排名翻转。由于 (H0) 在极端任意异方差分布下尚未获解析证明，此处明确表述为**附加条件 (H0) 下的连续性推论**。

---

## 3. 穷举离散相图、高精度复核与多期数值验证

### 3.1 180 组参数全整数 $K=2,\dots,N-1$ 穷举相图

为彻底消除对大 $N$ 仅局部抽样 $K$ 所带来的漏根隐患，本文采用与既有实现完全独立的两条数值路径（路径一：按明星数 $J \sim \mathrm{Binomial}(N,p)$ 与入选明星数 $H$ 显式条件化；路径二：全 $K$ 向量化次序统计量分片 64/96 阶高斯-勒让德积分），对全部 180 组 $(N, p, \theta)$ 参数（$N \in \{30,50,100,200,500\}$，$p \in \{0.02,0.05,0.15,0.30\}$，9 档 $\theta \in [2.5, 28.284]$）穷举计算了**全部整数 $K = 2, \dots, N-1$**（共 **31,320 个 $(N,K)$ 网格点**，$K=N$ 仅作结构性零校验）。

全网格最大积分误差为 $5.20 \times 10^{-12}$，且 15 个关键/近零点经 50 位精度 `mpmath` 独立复核的最大绝对偏差仅为 **$1.78 \times 10^{-14}$**（两条独立路径间最大偏差 $5.33 \times 10^{-14}$）。通用符号序列分类器（不预设变号次数上限）在全部 180 组参数中精确识别出五类符号序列、0 个未分辨点、0 个超过 2 次变号的振荡点（表 3）。

**表 3：180 组全整数网格（31,320 点）离散符号序列穷举分布与连续切点**

| $p$ | 精确连续切点 $\theta_{\min}(p)$ | 切点位置 $y_{\mathrm{tan}}(p)$ | 全负 (`-`) | 负→正→负 (`-+-`) | 负→正 (`-+`) | 正→负 (`+-`) | 全正 (`+`) | 合计 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 4.16535 | $+1.87299$ | 10 | 8 | 1 | 18 | 8 | 45 |
| 0.05 | 4.24147 | $+1.33676$ | 10 | 13 | 9 | 3 | 10 | 45 |
| 0.15 | 5.37304 | $+0.46962$ | 10 | 10 | 25 | 0 | 0 | 45 |
| 0.30 | 10.10321 | $-0.39598$ | 20 | 7 | 18 | 0 | 0 | 45 |
| **总计** | — | — | **50** | **38** | **53** | **21** | **18** | **180** |

图 1(a) 展示定理 5-V3 推导的两条精确高信噪比相界（$p_N^*$ 与 $K=2$ 分界）及反例位置；图 1(b) 聚焦宽池边界 $r = N - K \in \{0,\dots,5\}$ 并叠加**固定样本量 $B = 200,000$**（无自适应停止偏差）独立蒙特卡洛核验。结果显示，在 $N=100, T=12, m=0.20, \sigma=0.05, p=0.05$（$\theta = 13.8564$）下，$K=99$（$r=1$）处的精确值为 **$-0.007833\text{ bp/期}$**，固定样本量 MC 估计为 **$-0.007906 \pm 0.000159\text{ bp/期}$**（$z = -0.46$，偏离零达 $-49.7\text{ SE}$）；而在 $N=50, K=49$ 处精确值转为 **$+0.043899\text{ bp/期}$**（MC：$+0.043753 \pm 0.000377\text{ bp/期}$，$z = -0.39$）。需着重强调：**$-0.0078\text{ bp/期}$ 折合年化不足 $0.001$ 个百分点，在实务回测中完全被交易成本与抽样噪声淹没；其科学价值在于验证有限样本相变机制的数学精确性，而非构成可交易的策略优势。**

![图 1：有限 N 高信噪比精确符号相界与宽池边界固定样本量 MC 复核](../results-v3/figures/fig1_high_snr_discriminant_and_finite_n.png)

图 2(a) 直接按 45 个实算离散节点（$p=0.05$）的真实符号序列着色（经自动化回归测试确认 **0/180 节点冲突**），仅在经数学严格证明必为全负的 $\theta \le \theta_{\min}(0.05) = 4.2415$ 区域保留浅色底纹，而将 $K=N-1$ 变号曲线清晰标示为末点曲线，直观呈现中小 $N$ 下 `SINGLE_POS_TO_NEG`（如 $N=30, \theta=5.66$）与 `ALL_POSITIVE`（如 $N=50, \theta=13.86$）机制。图 2(b) 将猜想 5C 的标准化比值误差（$-0.28\%$）与显式 $\theta$ 反演近似误差（$+16.2\%\text{–}+25.5\%$）严格分列对比。

![图 2：有限 N 穷举离散相图与猜想 5C 双口径误差分离](../results-v3/figures/fig2_exhaustive_phase_diagram_v3.png)

### 3.2 通用多期定理 6A 与共同可交易日非镜像排名翻转验证

图 3 汇总独立蒙特卡洛（$B = 40,000$）对通用多期定理 6A 与命题 6C-V3 的核验结果。在涵盖 $T \in \{2, 3, 6, 12\}$、$L \in \{1, 3, 6\}$、奇偶 $K \in \{5, 6\}$、多种持仓宽度 $m \in \{1, 2, 3\}$ 以及高斯/拉普拉斯/零漂移的全部 8 组设定下，$\mathbb{E}[D_{\text{LO-}m}]$ 全部严格为负（$-43.7$ 至 $-169.0\text{ bp/期}$，$t$ 统计量 $-76.9$ 至 $-110.0$）。在共同可交易日设定（$N=20, K=6, T=12, L=L_{\mathrm{vol}}=3, \sigma_i \in \{0.03, 0.12\}, \gamma = -0.04$）下，事前对照池主动收益排序为 `IVOL`（$+9.31 \pm 0.41\text{ bp}$）$>$ `EW`（$0$）$\approx$ `L-REV`（$+0.01 \pm 0.04\text{ bp}$，理论值 $-0.027\text{ bp}$）$\approx$ `LO-REV`（$-0.29 \pm 0.60\text{ bp}$），而在事后 Top-$K$ 池中排序完全反转为 `LO-REV`（$+54.56\text{ bp}$）$>$ `L-REV`（$+3.84\text{ bp}$）$>$ `EW`（$0$）$>$ `IVOL`（$-44.30\text{ bp}$），`IVOL - L-REV` 价差由 $+9.30\text{ bp}$（$t = +22.4$）反转为 $-48.14\text{ bp}$（$t = -123.3$）。

![图 3：通用多期定理 6A 与共同可交易日非镜像排名翻转验证](../results-v3/figures/fig3_universal_6a_and_6c_verification.png)

---

## 4. Kenneth French 49 行业实证：配对自举分解、覆盖率校准与跨窗交易成本

实证分析采用 Kenneth French 49 个行业月度收益面板（平衡样本 1969-07 至 2026-10，$T = 688$ 个月，$N = 49$，包含市值加权 `KF49_VW` 与等权 `KF49_EW`；原始压缩包 SHA-256 为 `13935b0f6e099f8c...`）。需明确区分两处实证口径：第 4.1–4.2 节全样本配对自举与合成覆盖率校准沿用 $L = 3, L_{\mathrm{vol}} = 3$；第 4.3 节 1997-01 至 2026-10（358 个月）的滚动形成与交易成本分析固定 $L_{\mathrm{vol}} = 12$（前接 12 个月预热期）。

### 4.1 线性策略精确全子集解析恒等式与配对 CRN 面板自举分解

对于线性策略 `L-MOM`（及 `L-REV = -L-MOM`），第 $t$ 期活性收益在全部 $\binom{N}{K}$ 个等概率 $K$ 元对照子集上的精确期望存在 $O(N)$ 闭式恒等式：
$$
\frac{1}{\binom{N}{K}}\sum_{|U|=K} g_{\text{L-MOM},t}(U)
= \frac{K - 1}{K}\cdot\frac{N}{N - 1}\,g_{\text{L-MOM},t}\bigl(\{1,\dots,N\}\bigr).
\tag{4.1}
$$
该恒等式在无任何蒙特卡洛误差的情况下直接求得至多 $\binom{49}{25} \approx 6.32 \times 10^{13}$ 个对照子集的精确平均。对于非线性策略（`LO-MOM`, `LO-REV`, `IVOL`），若在面板块自举（block length = 12）内层仅抽取过少对照池（如 $M_{\mathrm{sub}} = 10$），抽池噪声会混入重选池区间宽度。

为此，本文在同一组重抽样面板上采用**共同随机数（CRN）配对设计**，同时估计**固定原池**（$U_{EP}$ 固定不变）与**重选资产池**（$U_{EP}^*$ 在每个重抽面板上重新按 Top-$K$ 选取）两个序列，并在 `KF49_VW`（$K=15$）上对内层池规模执行 $M_{\mathrm{sub}} \in \{10, 50, 200\}$ 及精确解析收敛扫描（表 4，图 4(a)）。结果显示：
- $M_{\mathrm{sub}} = 10$ 确实引入了不可忽视的内层抽池方差噪声：在复利选池 `L-MOM` 中占总方差的 **$14.0\%$**，在 `IVOL` 中占 **$7.0\%\text{–}7.5\%$**，在 `LO-MOM`/`LO-REV` 中占 **$3.9\%\text{–}5.8\%$**；
- 增大至 $M_{\mathrm{sub}} = 50$ 后内层噪声已降至 $0.9\%\text{–}2.7\%$，至 $M_{\mathrm{sub}} = 200$ 或精确解析公式后完全收敛；
- **剥离抽池噪声之后，真实 Top-$K$ 重选不确定性依然显著存在**：在全部 80 个（面板 $\times$ 选池方式 $\times$ $K$ $\times$ 策略）配对单元格中，重选池相对固定池的 95% 分位区间宽度净展宽中位数为 **$1.39\times$**（`KF49_VW` 复利 $K=15$ 处：`L-MOM` 精确解析净展宽 $1.94\times$、`LO-MOM` $1.51\times$、`LO-REV` $1.64\times$、`IVOL` $1.34\times$）。

本文严格区分三类统计量：跨池分位数（固定历史路径下描述 $U_{EP}$ 在对照池分布中的位置，**并非**估计量置信区间）、固定池时间序列块自举（衡量固定资产池下的时间抽样敏感性）、以及重选池面板自举（衡量联合时间与选池敏感性）。鉴于未中心化自举尾部比例不能自动等价于零假设校准的 $p$ 值，本文仅将重选池分位区间作为**不确定性敏感性区间**报告，不作普遍覆盖保证或虚高显著性声明。

**表 4：配对 CRN 面板自举内层对照池规模 $M_{\mathrm{sub}}$ 收敛与方差分解（KF49 VW, $K=15, L=3, L_{\mathrm{vol}}=3$）**

| 选池方式 | 策略 | 内层 $M_{\mathrm{sub}}$ | 固定池自举 SD | 重选池自举 SD | 净展宽比（重选/固定） | 估计内层抽池噪声方差占比 |
|:---|:---|:---|---:|---:|---:|---:|
| 复利 (`compound`) | `L-MOM` | 10 | 0.019 | 0.033 | 1.59x | 14.0% |
| 复利 (`compound`) | `L-MOM` | 50 | 0.016 | 0.031 | 1.93x | 0.9% |
| 复利 (`compound`) | `L-MOM` | **精确解析** | **0.016** | **0.030** | **1.96x** | **0.0%** |
| 复利 (`compound`) | `LO-MOM` | 10 / 50 / 200 | 0.554 / 0.523 / 0.525 | 0.764 / 0.755 / 0.747 | 1.37x / 1.38x / 1.32x | 4.4% / 2.2% / 0.0% |
| 复利 (`compound`) | `LO-REV` | 10 / 50 / 200 | 0.550 / 0.516 / 0.514 | 0.798 / 0.783 / 0.774 | 1.41x / 1.47x / 1.45x | 5.8% / 2.3% / 0.0% |
| 复利 (`compound`) | `IVOL` | 10 / 50 / 200 | 0.374 / 0.347 / 0.339 | 0.489 / 0.475 / 0.472 | 1.33x / 1.38x / 1.47x | 7.0% / 1.3% / 0.0% |
| 加总 (`sum`) | `L-MOM` | 10 / **精确解析** | 0.027 / **0.025** | 0.036 / **0.035** | 1.26x / **1.24x** | 9.3% / **0.0%** |
| 加总 (`sum`) | `IVOL` | 10 / 50 / 200 | 0.422 / 0.413 / 0.406 | 0.557 / 0.539 / 0.535 | 1.33x / 1.37x / 1.32x | 7.5% / 1.3% / 0.0% |

### 4.2 与主张匹配的合成覆盖率校准（含复利选池与 `IVOL`）

为检验不同区间口径在已知真值合成面板（$N=49, T=688, K=15, L=L_{\mathrm{vol}}=3$）上的有限样本表现，表 5 将覆盖率校准扩展至四个匹配 DGP——包含同方差加总（`M0_Homo_Sum`、`M1_Homo_Sum`）、异方差加总（`M2_Hetero_Sum`）以及**异方差下界 $-1$ 对数正态复利选池**（`M3_Hetero_Compound`），覆盖 `L-MOM`（精确解析对照）、`LO-MOM` 与 **`IVOL`**。真值由 $B_{\mathrm{truth}}=10,000$ 独立面板锚定（附真值 MC SE），每组运行 $R_{\mathrm{cal}}=100$ 条独立路径并报告精确 Clopper–Pearson 二项 95% 置信区间（100/100 对应的二项下界为 $96.4\%$，且真值本身含模拟误差）。

**表 5：已知真值合成面板覆盖率校准（$N=49, T=688, K=15, R_{\mathrm{cal}}=100, B_{\mathrm{truth}}=10,000$）**

| DGP | 选池 | 策略 | 真值 $D$（pp/年） | 真值 MC SE | NW 覆盖率 [CP 95% CI] | 配对固定池覆盖率 [CP 95% CI] | 配对重选池覆盖率 [CP 95% CI] | 重选/固定宽比 |
|:---|:---|:---|---:|---:|:---:|:---:|:---:|---:|
| `M0_Homo_Sum` | sum | `L-MOM` | $-0.003$ | 0.0002 | 94.0% [87.4, 97.8] | 96.0% [90.1, 98.9] | 100.0% [96.4, 100.0] | 1.23x |
| `M0_Homo_Sum` | sum | `LO-MOM` | $-0.091$ | 0.0086 | 94.0% [87.4, 97.8] | 97.0% [91.5, 99.4] | 100.0% [96.4, 100.0] | 1.17x |
| `M1_Homo_Sum` | sum | `L-MOM` | $-0.016$ | 0.0003 | 92.0% [84.8, 96.5] | 96.0% [90.1, 98.9] | 100.0% [96.4, 100.0] | 1.11x |
| `M1_Homo_Sum` | sum | `LO-MOM` | $-0.442$ | 0.0089 | 97.0% [91.5, 99.4] | 98.0% [93.0, 99.8] | 100.0% [96.4, 100.0] | 1.13x |
| `M2_Hetero_Sum` | sum | `L-MOM` | $-0.005$ | 0.0003 | 95.0% [88.7, 98.4] | 97.0% [91.5, 99.4] | 100.0% [96.4, 100.0] | 1.23x |
| `M2_Hetero_Sum` | sum | `LO-MOM` | $-0.088$ | 0.0096 | 96.0% [90.1, 98.9] | 98.0% [93.0, 99.8] | 100.0% [96.4, 100.0] | 1.21x |
| `M2_Hetero_Sum` | sum | `IVOL` | $-0.293$ | 0.0072 | 97.0% [91.5, 99.4] | 98.0% [93.0, 99.8] | 100.0% [96.4, 100.0] | 1.18x |
| `M3_Hetero_Compound` | compound | `L-MOM` | $-0.002$ | 0.0003 | 95.0% [88.7, 98.4] | 96.0% [90.1, 98.9] | 100.0% [96.4, 100.0] | 1.28x |
| `M3_Hetero_Compound` | compound | `LO-MOM` | $-0.061$ | 0.0093 | 93.0% [86.1, 97.1] | 97.0% [91.5, 99.4] | 100.0% [96.4, 100.0] | 1.23x |
| `M3_Hetero_Compound` | compound | `IVOL` | $-0.442$ | 0.0070 | 95.0% [88.7, 98.4] | 99.0% [94.6, 100.0] | 100.0% [96.4, 100.0] | 1.18x |

校准结果表明：在所测试的四个 i.i.d. 高斯/对数正态 DGP 下，Newey-West 与固定池自举覆盖率均接近名义 $95\%$（$92\%\text{–}99\%$），而配对重选池自举表现偏保守（覆盖率 $100\%$，真净展宽 $1.11\times\text{–}1.28\times$）。需强调该结果仅反映上述参数化 DGP 下的保守敏感性特征，不能外推为一般非平稳金融时间序列上的普遍上下界。

### 4.3 统一 49 行业坐标跨窗滚动交易成本核算

在 1997-01 至 2026-10（358 个月，12 个月预热，$L_{\mathrm{vol}} = 12$）的配对评估期上，本文比较四种选池模式：全样本加总（`full_sum`）、全样本复利（`full_compound`）、1969–1996 固定历史形成期伪样本外（`fixed_formation_pseudo_oos`）以及每 60 个月依前 120 个月复利重选的滚动伪样本外（`rolling_formation_pseudo_oos`，含 5 个跨窗换池边界）。

为避免窗口独立初始化遗漏换池交易量，本文在**统一全 49 行业资产坐标**上连续传递策略腿与等权基准腿的月末漂移后持仓 $w_{t-1}^{\mathrm{drift}}$，在全部 5 个跨窗边界将出池卖出、入池买入与保留资产再平衡分别计量（首期建仓按稳态口径记零并在协议中明示）。表 6 列出 `KF49_VW`（$K=15, L=3$）切片结果，图 4(b) 直观对比统一坐标跨窗持仓与窗口独立重置的差异。核心发现如下：
1. **跨窗边界成本对两腿存在非对称拖累**：在 30 bp 单边 L1 费率下，5 个滚动换池边界对高换手策略腿（`LO-MOM`、`LO-REV`）产生的年化拖累达 **$0.047\text{–}0.077\text{ pp/年}$**，对等权基准腿的拖累为 **$0.037\text{–}0.059\text{ pp/年}$**，净差额（等权拖累减策略拖累）并非相互抵消，最大可达 **$-0.0258\text{ pp/年}$**（`KF49_EW, K=10, L=3, LO-REV`）；
2. **全 192 组配置超限披露**：在全部 192 组（2 面板 $\times$ 4 模式 $\times$ 3 池规模 $K \in \{10,15,25\}$ $\times$ 2 回看期 $L \in \{3,12\}$ $\times$ 4 策略）配对配置中，共有 **29 / 192 组**的 30 bp 相对 0 bp 净差异 $|D(30\text{bp}) - D(0\text{bp})|$ 超过 $0.04\text{ pp/年}$（最大为 **$+0.1258\text{ pp/年}$**，出现于 `KF49_VW` 滚动 $K=10, L=12$ 的 `LO-REV`；其次为同组 `LO-MOM` 的 $+0.1188\text{ pp/年}$）。即使在表 6 展示的 `KF49_VW, K=15, L=3` 切片内，`full_compound LO-MOM`（$-0.0410\text{ pp/年}$）与 `fixed_formation LO-REV`（$-0.0422\text{ pp/年}$）亦微幅超过 $0.04\text{ pp/年}$。不过，上述成本修正均未改变任何主要策略的定性符号方向。

**表 6：统一 49 行业坐标跨窗交易成本对比（KF49 VW, $K=15, L=3, L_{\mathrm{vol}}=12$，1997-01 至 2026-10）**

| 选池模式 | 策略 | $D(0\text{bp})$ | $D(30\text{bp})$ | $D_{30}-D_0$ | 跨窗边界策略拖累 | 跨窗边界等权拖累 | 跨窗净影响 | 策略月单边换手 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| `full_sum` | `L-MOM` | $+0.069$ | $+0.074$ | $+0.0050$ | 0.0000 | 0.0000 | $+0.0000$ | 1.50% |
| `full_sum` | `LO-MOM` | $+1.540$ | $+1.550$ | $+0.0101$ | 0.0000 | 0.0000 | $+0.0000$ | 29.81% |
| `full_sum` | `LO-REV` | $-1.271$ | $-1.249$ | $+0.0227$ | 0.0000 | 0.0000 | $+0.0000$ | 30.61% |
| `full_sum` | `IVOL` | $+0.070$ | $+0.078$ | $+0.0075$ | 0.0000 | 0.0000 | $+0.0000$ | 3.50% |
| `full_compound` | `L-MOM` | $-0.039$ | $-0.039$ | $-0.0004$ | 0.0000 | 0.0000 | $+0.0000$ | 1.29% |
| `full_compound` | `LO-MOM` | $-0.556$ | $-0.597$ | $-0.0410$ | 0.0000 | 0.0000 | $+0.0000$ | 30.24% |
| `full_compound` | `LO-REV` | $+0.143$ | $+0.151$ | $+0.0081$ | 0.0000 | 0.0000 | $+0.0000$ | 30.52% |
| `full_compound` | `IVOL` | $-0.172$ | $-0.178$ | $-0.0057$ | 0.0000 | 0.0000 | $+0.0000$ | 3.40% |
| `fixed_formation` | `L-MOM` | $-0.039$ | $-0.042$ | $-0.0035$ | 0.0000 | 0.0000 | $+0.0000$ | 1.18% |
| `fixed_formation` | `LO-MOM` | $-0.827$ | $-0.843$ | $-0.0162$ | 0.0000 | 0.0000 | $+0.0000$ | 29.74% |
| `fixed_formation` | `LO-REV` | $+0.709$ | $+0.667$ | $-0.0422$ | 0.0000 | 0.0000 | $+0.0000$ | 31.07% |
| `fixed_formation` | `IVOL` | $-0.334$ | $-0.338$ | $-0.0038$ | 0.0000 | 0.0000 | $+0.0000$ | 3.22% |
| `rolling_formation` | `L-MOM` | $+0.022$ | $+0.025$ | $+0.0030$ | 0.0584 | 0.0585 | $+0.0001$ | 2.24% |
| `rolling_formation` | `LO-MOM` | $+0.054$ | $+0.038$ | $-0.0162$ | 0.0664 | 0.0585 | $-0.0079$ | 30.89% |
| `rolling_formation` | `LO-REV` | $-0.386$ | $-0.375$ | $+0.0105$ | 0.0755 | 0.0585 | $-0.0171$ | 31.48% |
| `rolling_formation` | `IVOL` | $+0.055$ | $+0.063$ | $+0.0077$ | 0.0600 | 0.0585 | $-0.0016$ | 4.21% |

![图 4：配对自举内层对照池收敛检验与滚动换池跨窗交易成本对比](../results-v3/figures/fig4_paired_boot_decomp_and_rolling_tc.png)

### 4.4 下界为 $-1$、上方无界的对数正态简单收益扩展

为连接理论加总收益与实证复利选池，表 7 考察**下界为 $-1$、上方无界的对数正态简单收益模型** $R_{i,t} = \exp(x_{i,t}) - 1$（$x_{i,t} \sim \mathcal{N}(\nu_i, \sigma_i^2)$），严格分列两种不同参数化设定：
- **等算术均值（Jensen 拖累）**：令 $\nu_i = 0.008 - \frac{1}{2}\sigma_i^2$，使所有资产期望简单收益相同。随样本期 $T$ 由 18 增至 360 个月，复利选池的波动率选择量 $\Delta \mathrm{Vol}$ 由 $+0.77\text{ pp/年}$ 翻转为 **$-3.23\text{ pp/年}$**（长期复利偏好低波动资产）；然而在全部 $T$ 下 $D_{\mathrm{IVOL}}$ 仍保持为负（$-2.17$ 至 $-0.92\text{ pp/年}$），`LO-MOM` 失真为负、`LO-REV` 为正。
- **等对数均值（凸性抬升）**：令 $\nu_i \equiv 0.005$，高波动资产兼具更高算术期望与更大右尾，波动率选择量在全周期保持正值（$+1.78$ 至 $+1.91\text{ pp/年}$），且 $D_{\mathrm{IVOL}}$ 亦为负（$-1.50$ 至 $-0.33\text{ pp/年}$）。

可见，模型内可构造的波动率选择变号与 `IVOL` 收益差变化发生在特定参数设定下；KF49 实证表（`full_compound` 下 `IVOL` 的 $D = -0.172\text{ pp/年}$、`full_sum` 下为 $+0.070\text{ pp/年}$）仅能作为现象对照，不足以在单条历史路径上识别唯一因果机制。

**表 7：下界为 $-1$、上方无界的对数正态简单收益扩展（$N=49, K=15, L=3, L_{\mathrm{vol}}=12, B=4,000$）**

| 模型设定 | 样本期 $T$ | 波动率选择 $\Delta\mathrm{Vol}$（pp/年） | $D_{\text{L-MOM}}$ | $D_{\text{LO-MOM}}$ | $D_{\text{LO-REV}}$ | $D_{\text{IVOL}}$ |
|:---|---:|---:|---:|---:|---:|---:|
| 等算术均值（Jensen 拖累） | 18 | $+0.77$ | $-0.277$ | $-4.805$ | $+5.114$ | $-2.173$ |
| 等算术均值（Jensen 拖累） | 60 | $-0.20$ | $-0.066$ | $-1.080$ | $+1.310$ | $-1.577$ |
| 等算术均值（Jensen 拖累） | 120 | $-1.11$ | $-0.026$ | $-0.388$ | $+0.603$ | $-1.319$ |
| 等算术均值（Jensen 拖累） | 360 | $-3.23$ | $-0.007$ | $-0.072$ | $+0.200$ | $-0.917$ |
| 等对数均值（凸性抬升） | 18 | $+1.80$ | $-0.288$ | $-4.898$ | $+5.107$ | $-1.500$ |
| 等对数均值（凸性抬升） | 60 | $+1.91$ | $-0.084$ | $-1.326$ | $+1.511$ | $-0.875$ |
| 等对数均值（凸性抬升） | 120 | $+1.78$ | $-0.032$ | $-0.475$ | $+0.588$ | $-0.625$ |
| 等对数均值（凸性抬升） | 360 | $+1.88$ | $-0.011$ | $-0.141$ | $+0.215$ | $-0.332$ |

---

## 5. 结论、局限与未决开放问题

本文围绕事后赢家筛选对量化策略失真的影响，构建了涵盖严格数学定理、精确反例与边界相图以及可复核实证评估的统一体系：（1）通用多期定理 6A 证明了对数凹漂移下纯多头动量失真在任意 $T \ge 2, L, K, m$ 下的严格负性；（2）定理 5-V3 给出了高斯混合下有限 $N$ 高信噪比精确相界 $p_N^*$ 与 $K=2$ 分界，并以 31,320 点穷举网格厘清了五类离散相态；（3）命题 6B-V3 与 6C-V3 建立了共同可交易日上 `IVOL` 对 `EW` 与 `L-REV` 的无条件非镜像排名翻转，并精确刻画了奇偶 $K$ 的 `arcsin` 一阶项差异；（4）实证分析利用精确解析控制、配对 CRN 自举与统一 49 行业跨窗持仓，准确剥离了抽池噪声并修正了滚动换池边界成本。

**主要局限与公开未决问题**：
1. 固定剔除数 $r$ 的联合 $(N, \theta(N))$ Gamma 尺寸偏置标度律（猜想 5C）以及 $\theta_{\mathrm{crit}}(N,r;p)$ 关于 $\theta$ 的全局唯一性尚缺一致余项分析证明；
2. 异方差设定下 `IVOL` 对 `LO-REV` 的零斜率事后起点差距（条件 H0）在极端任意波动率分布下仍为条件连续性推论；
3. 实证数据局限于 Kenneth French 49 个存续行业组合，未来需在包含真实退市收益的公开个股面板（如含退市调整的 CRSP 或公开历史成分股数据库）上独立检验外部有效性；
4. 面板重选池块自举在一般非平稳序列下缺乏普遍有限样本覆盖保证，仅应作为敏感性区间而非精确置信区间使用。

---

## 参考文献

- Ang, A., Hodrick, R. J., Xing, Y., & Zhang, X. (2006). The cross-section of volatility and expected returns. *Journal of Finance*, 61(1), 259–299.
- Bagnoli, M., & Bergstrom, T. (2005). Log-concave probability and its applications. *Economic Theory*, 26(2), 445–469.
- Bali, T. G., Cakici, N., & Whitelaw, R. F. (2011). Maxing out: Stocks as lotteries and the cross-section of expected returns. *Journal of Financial Economics*, 99(2), 427–446.
- Breen, W. J., & Korajczyk, R. A. (1993). On selection biases in book-to-market based tests of asset pricing models. Northwestern University Working Paper.
- Brown, S. J., Goetzmann, W., Ibbotson, R. G., & Ross, S. A. (1992). Survivorship bias in performance studies. *Review of Financial Studies*, 5(4), 553–580.
- Brown, S. J., Goetzmann, W. N., & Ross, S. A. (1995). Survival. *Journal of Finance*, 50(3), 853–873.
- David, H. A., & Nagaraja, H. N. (2003). *Order Statistics* (3rd ed.). John Wiley & Sons.
- Elton, E. J., Gruber, M. J., & Blake, C. R. (1996). Survivor bias and mutual fund performance. *Review of Financial Studies*, 9(4), 1097–1120.
- Kothari, S. P., Shanken, J., & Sloan, R. G. (1995). Another look at the cross-section of expected stock returns. *Journal of Finance*, 50(1), 185–224.
- Lewellen, J. (2002). Momentum and autocorrelation in stock returns. *Review of Financial Studies*, 15(2), 533–563.
- Linnainmaa, J. T. (2013). Reverse survivorship bias. *Journal of Finance*, 68(3), 789–813.
- Lo, A. W., & MacKinlay, A. C. (1990). When are contrarian profits due to stock market overreaction? *Review of Financial Studies*, 3(2), 175–205.
- Novy-Marx, R., & Velikov, M. (2016). A taxonomy of anomalies and their trading costs. *Review of Financial Studies*, 29(1), 104–147.
- Prékopa, A. (1973). On logarithmic concave measures and functions. *Acta Scientiarum Mathematicarum*, 34, 335–343.
- Shaked, M., & Shanthikumar, J. G. (2007). *Stochastic Orders*. Springer.
- Shumway, T. (1997). The delisting bias in CRSP data. *Journal of Finance*, 52(1), 327–340.
- Shumway, T., & Warther, V. A. (1999). The delisting bias in CRSP's Nasdaq data and its implications for the size effect. *Journal of Finance*, 54(6), 2361–2379.

---

## 数学附录（核心证明摘要）

> 完整逐行推导、控制收敛验证、边界曲面积分细节及反例清单同步归档于仓库文档 `theory-v3/rebuilt-proofs-v3.md` 与 `theory-v3/counterexamples-and-open-v3.md`。

### 附录 A.1：定理 5-V3 闭式推导与 $O(\theta)$ 破平项

对固定 $N \ge 3$、$K \in \{2,\dots,N-1\}$，令 $J = \sum_{i=1}^N B_i \sim \mathrm{Binomial}(N, p)$，$H_0 = \min(J, K)$。因 $\max_{i \le N} |Z_i| < \infty$ a.s.，当 $\theta \to \infty$ 时标准化前 $K$ 大样本几乎必然收敛至 $H_0$ 个 $1$ 与 $K - H_0$ 个 $0$，其无偏样本方差（分母 $K-1$）收敛至 $\frac{H_0(K-H_0)}{K(K-1)}$。对 $\theta \ge 1$，控制函数 $\frac{2K}{K-1}(1 + \max_i Z_i^2)$ 具期望上界 $\frac{2K}{K-1}(1+N) < \infty$，由控制收敛定理得 $C(N,K;p) = \sum_{j=0}^{K-1}\binom{N}{j}p^j(1-p)^{N-j}\frac{j(K-j)}{K(K-1)} - p(1-p)$。

取 $K = N-1$，$q = 1-p$。利用 $\sum_{j=0}^N \binom{N}{j}p^j q^{N-j} j(N-j) = N(N-1)pq$ 与 $\sum_{j=0}^N \binom{N}{j}p^j q^{N-j} j = Np$，两式 $j=N-1$ 项均为 $N(N-1)p^{N-1}q$ 并精确相消，故：
$$
\sum_{j=0}^{N-2}\binom{N}{j}p^j q^{N-j} j(N-1-j) = N(N-1)pq - Np(1 - p^{N-1}) = pq\left[N(N-2) - N\sum_{k=1}^{N-2}p^k\right].
$$
除以 $(N-1)(N-2)$ 并减去 $pq$ 即得 $C(N,N-1;p) = \frac{pq}{(N-1)(N-2)}[(N-2) - N\sum_{k=1}^{N-2}p^k]$。在分离事件 $E_\theta = \{\min_{B_i=1}Y_i > \max_{B_i=0}Y_i\}$（余事件概率 $O(e^{-\theta^2/4})$）上，给定 $J = j \in \{1,\dots,N-2\}$，唯一被剔除资产为非明星极小值 $Z_{(1:N-j)}$，故保留非明星之和的期望为 $-\mathbb{E}[Z_{(1:N-j)}] = +\mathbb{E}[Z_{(N-j:N-j)}] > 0$。展开 $(N-2)s_{N-1}^2$ 的 $O(\theta)$ 交叉项并取期望即得 $C_1(N, N-1; p) = -\frac{2}{(N-1)(N-2)}\sum_{j=1}^{N-2}\binom{N}{j}p^j q^{N-j} j\,\mathbb{E}[Z_{(N-j:N-j)}] < 0$。

### 附录 A.2：线性策略精确 $O(N)$ 全子集平均恒等式（式 4.1）

对任意固定期 $t$ 与规模 $K$ 的子集 $U$，展开 $g_{\text{L-MOM},t}(U) = \frac{1}{K}\sum_{i\in U}(s_i - \bar{s}_U)r_i = \frac{K-1}{K^2}\sum_{i\in U}s_i r_i - \frac{1}{K^2}\sum_{i\neq j \in U} s_i r_j$。在全部 $\binom{N}{K}$ 个等概率 $K$ 元子集上取均匀平均，$\mathbb{P}(i \in U) = \frac{K}{N}$ 且 $\mathbb{P}(i,j \in U) = \frac{K(K-1)}{N(N-1)}$（$i \neq j$），代入即得：
$$
\frac{1}{\binom{N}{K}}\sum_{|U|=K} g_{\text{L-MOM},t}(U)
= \frac{K-1}{K}\cdot\frac{1}{N}\left(\sum_{i=1}^N s_i r_i - \frac{1}{N-1}\sum_{i\neq j} s_i r_j\right)
= \frac{K-1}{K}\cdot\frac{N}{N-1}\cdot g_{\text{L-MOM},t}\bigl(\{1,\dots,N\}\bigr). \qquad \square
$$

### 附录 A.3：通用多期定理 6A 的边界积分与间距单调性核验

给定样本均值向量 $\mathbf{x} = \bar{\mathbf{r}}_U$，令 $M_i \sim \mathcal{N}(x_i, \tau^2)$ 独立，$\tau^2 = \frac{T-L}{TL}\sigma^2$。对 $k \neq i$，将入选前 $m$ 名事件按 $M_k \gtrless u$ 拆分：
$$
p_i(\mathbf{x}) = \int_{-\infty}^{\infty} \phi_\tau(u - x_i)\Bigl[\mathbb{P}\bigl(N_{-ik}(u) \le m - 2\bigr) + \bigl(1 - \bar{\Phi}_\tau(u - x_k)\bigr)\mathbb{P}\bigl(N_{-ik}(u) = m - 1\bigr)\Bigr] du.
$$
因 $\frac{\partial}{\partial x_k}(1 - \bar{\Phi}_\tau(u - x_k)) = -\phi_\tau(u - x_k)$ 且被积函数在紧集上受可积函数控制，直接微分得 $H_{ik}(\mathbf{x}) = \frac{1}{m}\frac{\partial p_i}{\partial x_k} = -\frac{1}{m}\int_{-\infty}^\infty \phi_\tau(u-x_i)\phi_\tau(u-x_k)\mathbb{P}(N_{-ik}(u)=m-1)\,du < 0$。结合行和为零 $\sum_{k=1}^K H_{ik} = 0$ 与线性项精确抵消 $\frac{T}{T-L} - \frac{L}{T-L} \equiv 1$，按有序间距 $d_j = x_{j+1} - x_j$ 求导得 $\frac{\partial \Phi_{K,m,T,L}}{\partial d_j} > 0$，配以对数凹风险率压缩映射 $0 < g'_{m_0}(x) < 1$ 完成证明。$\square$
