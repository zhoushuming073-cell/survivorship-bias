# 工作包 A · P0 文献审查更正清单（Corrections & Audit Log）

- **审查基线**：Git commit `574fbb0c82272611f4e8fac5359f8b3f6168e476`（分支 `p0/literature-review`，PR #1）之 `docs/p0/01-neighbors.md`、`02-search-log.csv`、`03-evidence.csv`、`04-decision.md`
- **复核基线**：Git commit `d8353e4`（`origin/main`）之 `docs/GEMINI-P0-P3.md`
- **核查日期**：2026-12-13
- **审查原则**：严格区分**原文陈述**、**可严格证明的代数等价转换**与**研究者自身的推断/猜想**；对上轮 P0 交付物中任何口径混淆、过度引申或事实疏漏予以公开更正，并在 `evidence-v2.csv` 中同步降级或修订。

---

## 一、六项核心更正（对应任务书工作包 A.2 & A.3）

### 更正 1 · `L029` Shumway (1997, *JF*) Table VII：撤销“原表精确重算全池等权 $D_s$”断言

- **上轮 P0 表述（需更正）**：在 `01-neighbors.md` 第 5 节与 `03-evidence.csv`（`L029`）中称“十组等人数、组内等权，可直接精确还原全池等权均值 $B$ 与 $D$ 及各策略的 $G_s$ 与 $D_s$”，并将 `D_recovery_status` 标为 `原表精确重算`。
- **原文核查事实**（`Shumway1997.pdf`, p. 339, Table VII 表注 verbatim）：
  > *"The ten market size portfolios are formed by sorting stocks into size categories based on the **yearly NYSE size decile limits**. Each size portfolio is sorted into ten more portfolios based on book-to-market equity. Then the average monthly return for each of the 100 resulting portfolios in the calendar year after the sort year is calculated and annualized. All portfolio returns reported are equally-weighted returns."*
- **为何上轮推断不成立**：
  1. **各组股票数极不相等**：采用 **NYSE 市值十分位断点**对 **NYSE + AMEX + Nasdaq 全部股票**分组，由于 AMEX 与 Nasdaq 大量小盘股集中于 NYSE 最小十分位之下，Size 1 组所含股票数远超总样本的 10%（历史典型占比常达 40%–50%），而 Size 10 组远少于 10%。因此，将表 VII 中 10 个规模组收益率取简单算术均值（如上轮计算的 `15.109%` 与 `14.939%`），得到的是**十个规模组合的等权平均（decile-of-portfolios EW）**，而**不是**全市场个股逐期再平衡等权组合（all-stocks EW）。
  2. **B/M 组系条件二次排序结果**：B/M 十分位是在每个 NYSE 规模组内部再分十组（共 100 组）后跨规模取平均，同样不等于全市场无条件 B/M 十分位，也无法由其 10 行均值反推全股票池等权基准。
  3. **再平衡频率**：组合按年度排序形成，次年日历月内计算月均等权收益再年化（非月度重新排序再平衡）。
- **修订后口径**：将 `L029` 的 `D_recovery_status` 降级为**`依赖附加假设（仅可重算十个规模/B-M组合均权差，不可当作全股票池等权 D_s）`**。原表直接可核实的事实保留为：引入 OTC/NQB 退市收益使 Size 1 组合年化降 `-1.45pp`（`-100%` 时降 `-5.21pp`）、Size 10 降 `0.00pp`、高 B/M 降 `-0.22pp`（`-100%` 时 `-1.00pp`）、低 B/M 降 `-0.30pp`（`-100%` 时 `-1.07pp`），从而 Size 1−Size 10 规模价差被遗漏退市抬高 `+1.45pp`（`-100%` 时 `+5.21pp`），而高−低 B/M 价差仅变 `-0.08pp`（`-100%` 时 `+0.07pp`）。

---

### 更正 2 · `L006` Carpenter & Lynch (1999, *JFE*) Table 1 & Table 3：区分“年化 Alpha 十分位多空差 `DIF`”与“本项目简单收益主动差 $D_s$”

- **上轮 P0 表述（需更正）**：在 `01-neighbors.md` 第 3 节与 `03-evidence.csv` 中将 `DIF = AV10 − AV1` 写成“精确等于两策略在同一资产池内的逐期算术平均收益差 $G_{\text{mom}}(U) - G_{\text{rev}}(U)$”，并将 `metric_type` 简写为“逐期简单收益算术均值”。
- **原文核查事实**（`CarpenterLynch.pdf`, pp. 340, 345–349, Sec. 2.1 & 3.1）：
  1. `L006` 的蒙特卡洛 DGP 直接模拟的是基金的**超额风险调整收益（alphas）**，其评价期指标定义（p. 349 verbatim）为：*"AV10 and AV1 are the average **alphas** of the portfolios of top and bottom past performers, respectively. DIF is AV10 minus AV1."*
  2. 因此，Table 1 与 Table 3 的 `DIF` 严格而言是**最高十分位与最低十分位组合的年化 alpha 之差**（在模拟 DGP 中，基金收益等价于单因子 $\beta=1$ 且无风险利率/市场基准项已扣除的纯 alpha，但与真实市场按原始简单收益计算的 $G_s$ 不同）。
  3. **可证的等价关系 vs 不可推导出项**：
     - **可证等价（仅在模拟纯 alpha 框架下）**：若将 `AV10` 视为做多前 10% 过去赢家、将 `AV1` 视为做多后 10% 过去输家，则在两组合共享同一无风险/因子基准的前提下，`DIF = AV10 − AV1` 等价于**两极值策略（前 10% 动量 vs 后 10% 反转）的均值差**；因此 Table 3 `MA1 + MY` 中 `DIF` 由 `+1.07%`（无偏 `KU-IAA`）变为 `-0.03%`（`SB`）/ `-1.43%`（`FLA`）确属该两策略在模拟 alpha 口径下的**严格排序翻转**。
     - **不可直接等价于本项目单策略 $D_s$**：由于 Table 1/3 未报告第 2–9 十分位及全池等权均值，无法从 `DIF` 恢复单个多头动量策略相对同池全样本等权的 $G_{\text{mom}}(U)$ 或 $D_{\text{mom}}$（除非强制二分组 50%/50%，但 `L006` 是十分位 10%/10%）。
- **修订后口径**：在 `evidence-v2.csv` 中明确标注 `metric_type = 年化评价期Alpha及其十分位差(DIF=AV10-AV1)`，严禁将 `DIF` 直接等同于本项目 $D_s$。

---

### 更正 3 · `L032` Daniel, Sornette & Woehrmann (2008 arXiv / 2009 *JPM*) 第 5.2 节：避免把“受约束随机基准经验检验建议”夸大为“普遍抵消定理”

- **上轮 P0 表述（需修正措辞）**：在 `01-neighbors.md` 与 `04-decision.md` 中部分段落将 `L032` 第 5.2 节概括为“声称同池随机/等权基准可以完全消除前视选池偏差”。
- **原文核查事实**（`arXiv:0810.1922`, Sec. 5.2 verbatim）：
  > *"Because in practice one may never be in a position to completely exclude the presence of a look-ahead bias, we propose the use of constrained random portfolios on the same database as benchmarks against which to test the value of proposed investment strategies, so as to assess the probability that the performance of a given strategy can be attributed to chance. Because the same look-ahead biases will impact both the random portfolios and the proposed strategies, one should thus be able to detect the presence of anomalously large gains that could result from a large amplitude of the look-ahead bias and quantify the real value, if any, of the proposed strategy over the random portfolios... In order for this methodology to work, the constrained random portfolios should imitate as closely as possible the properties of the trading strategy about to be tested, such as its leverage, mean invested time and the turn-over."*
- **区分原文、推论与本项目靶点**：
  1. **原文定位**：`L032` 第 5.2 节提出的是一个**实务检验流程/启发式基准建议**（利用匹配杠杆、持仓期、换手率的受约束随机组合构造经验零分布），作者**并未宣称也未证明**“所有同池等权基准对任意动态信号规则都能精确抵消偏差的数学定理”。
  2. **隐含前提（可严谨检验的靶点）**：该建议在直觉上依赖 *"the same look-ahead biases will impact both the random portfolios and the proposed strategies"* 这一**可加/同幅冲击假定**。本项目工作包 B 严格证明：只要策略权重是历史收益的函数（如动量/反转），事后选池对动态策略与同池随机/等权基准的冲击**并非同幅**（差值 $D_s \neq 0$），因此“随机组合基准”虽能有效吸收**水平漂移偏差（level bias）**，但**不能吸收动态信号策略的交互扭曲（interaction bias $D_s$）**。
- **期刊版复核状态**：经复核 `PM Research` 期刊元数据、RePEc 与 ETH/SFI 记录，JPM 2009（36(1):121–130, DOI `10.3905/jpm.2009.36.1.121`）摘要与 2008 arXiv 预印本高度一致（仅将 CRSP 区间起算年表述由 `1926` 规范为 `1927` 并规范作者拼写 `Woehrmann`），仍受出版商付费墙限制，期刊版是否微调第 4 节解析细节继续标为**待核**。

---

### 更正 4 · `N010` Joag-Dev & Proschan (1983, *Ann. Statist.*) Theorem 2.8：严格区分三种条件、非正与严格负、独立同分布与混合分布

- **上轮 P0 表述（存在明显跳跃，必须更正）**：在 `01-neighbors.md` 第 9 节将 `N010` 简写为“独立对数凹随机变量在给定其和（或和的截断）条件下具有负相依性，即 $\mathrm{Cov}(R_t, R_u \mid \sum_{\tau=1}^T R_\tau > c) < 0$”。
- **严格数学核查（逐项更正）**：
  1. **原文 Theorem 2.8 的精确范围**：Joag-Dev & Proschan (1983, *Ann. Statist.* 11(1):286–295, DOI `10.1214/aos/1176346079`) Theorem 2.8 证明的是：若 $Z_1, \dots, Z_T$ **相互独立**且均具有 $\mathrm{PF}_2$（即**对数凹**）密度，则联合条件分布 $(Z_1, \dots, Z_T) \mid \sum_{t=1}^T Z_t = s$ 几乎处处是**负相依（Negatively Associated, NA）**的。
  2. **非正（$\le 0$）vs 严格负（$< 0$）**：NA 的定义仅保证对任意不交子集和任意单调不减函数 $f, g$ 有 $\mathrm{Cov}(f(Z_A), g(Z_B) \mid S = s) \le 0$（**非正**），**并不自动给出严格小于零**（对常值函数或退化分布取等号）；严格负协方差需要额外非退化条件（在本文高斯正交分解中由显式闭式公式 $-\sigma^2/T < 0$ 直接证得）。
  3. **给定精确总和 $S = s$ vs 超过固定阈值 $S > c$ vs 固定人数 Top-$K$（本质差异！）**：
     - **精确总和 $S_i = s$**：`N010` Theorem 2.8 直接适用，条件协方差严格为负（两期高斯下 $\mathrm{Cov}(R_1, R_2 \mid S=s) = -\sigma^2/2$，相关系数 $-1$）。
     - **固定阈值 $S_i > c$**：Theorem 2.8 **不能直接套用**！因为不等式条件化会对 $S_i$ 在 $(c, \infty)$ 上求混合，全协方差公式给出 $\mathrm{Cov}(R_1, R_2 \mid S > c) = \mathbb{E}[\mathrm{Cov}(R_1, R_2 \mid S) \mid S > c] + \mathrm{Cov}(\mathbb{E}[R_1 \mid S], \mathbb{E}[R_2 \mid S] \mid S > c)$。第一项为负，第二项为正（因对数凹条件下 $\mathbb{E}[R_t \mid S]$ 关于 $S$ 递增，Efron 1965 单调性）！两期同方差高斯下净效应恰好等于 $\frac{1}{4}[\mathrm{Var}(S \mid S>c) - 2\sigma^2]$：当 $\mu_i \equiv \mu_0$（同分布独立）时为 $-\frac{\sigma^2}{2}\delta(a) < 0$；但一旦进入**混合分布（随机效应 $\mu_i \sim \mathcal{N}(\mu_0, \sigma_\mu^2)$）**，条件于 $S_i > c$ 的跨期协方差变为 $\sigma_\mu^2(1-\delta(a)) - \frac{\sigma^2}{2}\delta(a)$，**当 $\sigma_\mu$ 足够大时反而严格为正**！
     - **固定人数 Top-$K$**：不仅资产内部各期条件于截断和，而且**入选的 $K$ 只资产在截面上也不再独立**（而是上 $K$ 个次序统计量对应的伴随变量，通过随机门槛 $M = S_{(N-K)}$ 产生截面耦合）。必须在给定 $M = S_{(N-K)}$ 后利用次序统计量条件独立表示（David & Nagaraja 2003）严格计算，绝不可直接把 `N010` 的精确和定理套用于 Top-$K$。
  4. **独立同分布 vs 混合分布**：对数凹性在卷积下封闭，但**在混合（mixture）下不封闭**（如高/低均值混合或不同波动率的高斯尺度混合均非对数凹）。因此 `N010` 不能用于混合分布的边际收益。

---

### 更正 5 · `N005` Gilbert & Strugnell (2008 ERSA wp109 / 2010 *IAJ*)：明确区分“外部指数超额几何收益之顶底 35 股多空价差”与“同池等权主动收益差 $D_s$”

- **上轮 P0 表述（需补充限定）**：`01-neighbors.md` 第 8 节虽标注了采用几何复利超额收益，但未明确指出其基准是外部市值指数 ALSI、且组合仅覆盖顶/底各 35 只股票。
- **原文核查事实**（`GilbertStrugnell_wp109.pdf`, pp. 6–8, Sec. 3 & Tables 1–2）：
  1. 每个高 P/E 和低 P/E 组合仅由 **35 只等权股票**构成（全市场最多包含 1,631 只股票），并非全池 50%/50% 二分。
  2. Table 1 汇报的数值（完整池高 P/E `-1.05%`、低 P/E `+7.08%`；幸存池高 P/E `+2.32%`、低 P/E `+10.47%`）是**5 年持有期相对外部南非 ALSI 市值加权指数的年化几何超额收益**，而非相对**同池再平衡等权基准**的逐期简单收益算术均值 $G_s$。
  3. 仅当高、低两组合等人数且完整分割全池、组内等权、算术简单收益且无费用时，多空价差 $\text{Low} - \text{High}$ 才等于 $2 G_{\text{Low}}(U)$。`N005` 不满足“完整分割全池”和“算术简单收益”两项前提，因此其 `+0.02pp`（`8.15%` vs `8.13%`）属于**两极值多头策略之间的几何多空价差近似不变的实证反例**，而非精确的 $D_s = 0$。

---

### 更正 6 · `N001` Charkhestani & Esfahanipour (2026, *Sci Rep*)：严格分列同窗与异窗重算，并强调复利口径限制

- **核查确认**（`PMC12909882.xml`, Tables 13, 14, 16 及正文 *Impact of survivorship bias*）：
  - **同窗重算（2008–2019：Table 16 SB vs Table 13 UNB）**：`BBAPT − EW` 由 `+3.9pp`（`11.2% − 7.3%`）变为 `+3.4pp`（`10.8% − 7.4%`），**$\Delta_{\text{AR}} = -0.5\text{pp}$**；`MV − EW` 由 `+1.2pp` 变为 `+1.3pp`（`+0.1pp`）。
  - **异窗直接读数（Table 16 SB [正文称 2008–2019 / 表题称 2008–2024] vs Table 14/16 UNB [2008–2024]）**：`BBAPT − EW` 为 `+3.4pp` vs `+3.3pp`（`10.2% − 6.9%`），**$\Delta_{\text{AR}} = +0.1\text{pp}$**（落入表内 1 位小数带来的最大 $\pm 0.20\text{pp}$ 舍入误差区间内）；`MV − EW` 为 `+1.3pp` vs `+1.1pp`（`+0.2pp`）。
  - **严格口径声明**：两口径均系年化复合收益率（CAGR）之差，不可当作本项目逐期简单收益算术均值 $D_s$，且 SB 组是否重训 TimesNet/DRL 及换手扣费差异均未披露。

---

## 二、优先补核 4 篇文献与定向查重结果汇总

| 文献编号 | 本轮补核尝试路径 | 实际获取结果 | 状态更新与对原创性的影响 |
|---|---|---|---|
| **`L032` (2009 JPM)** | Google Search、PM Research、RePEc、ar5iv、ResearchGate | 已核实 JPM 36(1):121–130 出版摘要及 arXiv 0810.1922 全文 5.2 节逐字文本；JPM PDF 仍受付费墙限制 | 保留 `arXiv全文精读 / JPM期刊版待核`；修正对第 5.2 节的过度解读（见更正 3） |
| **`L011` (ter Horst et al. 2001)** | Tilburg Univ. 机构库直达链接（`a8998d6f...`） | 成功访问机构库封面（确认卷期 *JEF* 8(4):345–374），但第 2–30 页为扫描图像无文本层；摘要与引文再次核实 | 保留 `待核（扫描PDF无文本层）`；聚焦基金多期前视 probit 校正，未涉全期赢家选股与同池 EW 分解 |
| **`N003` (Eisdorfer 2008)** | RePEc、ResearchGate、后续综述引文（`N011`、`N024`、Fidanza 2022） | Elsevier 全文仍受付费墙限制；经多篇开放后续论文核实核心机制（40% 动量来自破产退市输家，并购退市影响微弱） | 保留 `待核（付费墙/摘要与多源二引核实）` |
| **`L034` (Chen 2025, SSRN 5719682)** | 多组变换关键词检索（标题、作者、SSRN ID） | 依然零外部索引且 SSRN 拦截自动抓取 | 严格维持 `待核（完全无法访问）`，不作任何臆断 |
| **`N010` (Joag-Dev & Proschan 1983)** | Project Euclid 页面浏览 + MathOverflow / 2024–2025 概率期刊引文核验 | 确认 DOI `10.1214/aos/1176346079` 及 Theorem 2.8 精确表述（独立 $\mathrm{PF}_2$ 给定精确和 $\implies$ NA）；明确补正三类条件差异（见更正 4） | 更新为 `核心定理精核（Theorem 2.8 精确核验，非全文逐页）` |

---

## 三、本轮新增关键等价与基础文献（`N021`–`N029`）对研究定位的直接冲击

本轮围绕“线性动量/反转利润分解、截断正态方差收缩、次序统计量条件表示、幸存者偏差与动量”补检并新增 **9 篇关键文献（`N021`–`N029`）**，其中三支直接锚定工作包 B 的数学结构：

1. **线性动量/反转利润分解经典脉络（`N021` Lo & MacKinlay 1990a *RFS* 3(2):175–205；`N022` Conrad & Kaul 1998 *RFS* 11(3):489–519；`N023` Jegadeesh & Titman 2002 *RFS* 15(1):143–157；`N029` Bhootra 2011 *JFM*）**：
   - `N021` 与 `N022` 已使用完全相同的零成本线性主动权重 $w_{i,t}^{\text{act}} = \pm\frac{1}{N}(R_{i,t-1} - \bar R_{t-1})$（即 WRSS），并将无偏总体下的期望主动收益分解为时间序列自协方差项与**截面期望收益方差 $\sigma_\mu^2$**；`N023` 揭露了 `N022` 自助法中“同一观测同时进入形成期与持有期”的小样本偏差。
   - **但上述文献均未研究“将资产池由全期总收益事后选为 Top-$K$ 或截断池时，WRSS 相对同池 $1/N$ 的差值 $D_s$ 如何随 $\sigma_\mu^2$、$\sigma_i^2$ 与截面偏态而变号”**——这恰恰成为本项目最核心的理论切口！
2. **截断方差收缩与次序统计量数学基础（`N025` Bagnoli & Bergstrom 2005 *ET*；`N026` Saumard & Wellner 2014 *Stat. Surv.*；`N027` Sampford 1953 *AMS*；`N028` Heckman & Honoré 1990 *Econometrica*）**：
   - 严格建立对数凹分布单侧截断必然导致方差严格收缩（$\mathrm{Var}(S \mid S > m) < \mathrm{Var}(S)$），而混合分布（非对数凹）可破坏方差收缩。将此定理与正交投影 $R_{it} = S_i/T + \eta_{it}$ 及次序统计量条件截断表示相结合，即可在工作包 B 中**彻底推翻上轮 P0 的“唯一正变号阈值猜想 `P1-MFP`”**并建立精确替代理论。
3. **跨市场动量幸存者偏差全文新增实证（`N024` Henker, Henker & Huynh 2011, FMA / Bond Univ. Repository — 已读全文）**：
   - 在澳大利亚 ASX300（1977–2008）上直接对比假设“完美前视剔除退市/并购股”的传统抽样法与将退市月收益记为 `-100%` 的实务无前视法，发现去除前视偏差后澳股动量完全消失（过去输家反超赢家 `0.4%–1.0%/月`），与美股 `N003`（Eisdorfer 2008）形成方向差异鲜明的跨市场对照（因 `N024` 对比的是全剔除 vs `-100%` 惩罚含并购股）。
