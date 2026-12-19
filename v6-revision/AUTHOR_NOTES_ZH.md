# 中文作者说明与最终审阅记录（`v6-revision/`）

本说明面向论文作者，记录本次独立修订的事实依据、核心改动、主张核查台账、未决问题、AI 使用披露草稿以及最终 8 项审阅核查结果。英文主稿 [main.tex](manuscript/main.tex)（已编译为 30 页零告警 [main.pdf](manuscript/main.pdf)）已完全剥离项目历史版本与内部评审过程，可直接作为独立稿件交统计学专家审阅。

---

## 一、仓库读取记录与版本核对

- **实际读取仓库与提交号**：
  - 当前 `HEAD`：`3656f1156d966359bbbb95db11139303ca62f74b`（`docs: unify repository navigation across the preserved V4–V6 research line`）。
  - 可追溯的 V6 论文提交：`59a89cd2064e9d354a7fb5b783fbb8b2bfda9d5f`。
  - 差异核对：`git diff 59a89cd..3656f11` 仅修改根目录 `README.md` 与 `docs/RESEARCH-MAP.md`，`v6/` 下所有论文、理论、代码、复核与输出文件完全未变。
- **原归档核查**：
  - `v6/PAPER.md` 与 `v6/PAPER.pdf`（10 页，由 `v6/build_paper.py` 合并 `PAPER.md` 与 `theory/FRONTIER.md` 生成）公式一致。
  - `v6/out/endpoint.csv`（SHA-256 `ae270940bfd4ec6b30a9647f8e128d98a711fc911f8e955fb18aee9e3c137270`）与 `v6/review/rank_quadrature.csv`（SHA-256 `53c13711236bad99cb8cc3a0be2d173dabfc66d152d3855ee62bfd44af47dfbb`）完整可读。
  - 实测运行原验证脚本：`v6/test_v6.py -v` 全部 5/5 通过（0.635 秒）；`v6/review/pathwise.py` 全部 400 条路径通过，最大绝对误差 `1.39e-17`。
  - 查阅 V5（`v5/PAPER.md`、`RESULTS.md`、`UNKNOWN_VARIANCE.md`、`PRIOR_ART.md`、`COLLISIONS.md`）与 V4（`manuscript-v4.md` §§1–2）仅用于核明动机与特殊情形，未将历史叙事或行业组合数据混入英文主稿。

---

## 二、本轮关键实质改动

1. **问题定义与两个基准前置**（§§1–2，pp. 1–5）：定题为 *Exact Unbiased Evaluation of Nested Gaussian Rankings*；摘要 168 词（含行内公式记号共 192 token，在 150–200 词建议区间内），单句概括证明思路。在引言前两页显式写出三资产公式 $g_{\{i,j\}} = \Delta[\Phi(\sqrt{L}\,\Delta/\sqrt{d_{ij}}) - 1/2]$、总目标 $\Psi_\lambda(\mu,\Sigma)$ 及可复算教学算例（$T=120, L=20, \lambda_*=0.2, q=100, \mu=(0.014, 0.011, 0), \Sigma=0.05^2 I_3$，三池 $g_V$ 全正而 $\Psi_{0.2} = -19.63\text{ bp} < 0$），配图 1 区分内层等权基准与外层随机池对照，并在 §2.3 厘清其与条件选择后推断、同历史复用期望及总收益的差别。
2. **主定理量词清晰化与证明逐项加固**（§§3–5、Appendices A–B）：核验确认 V6 主定理在全部给定假设下严格成立（无阻断性漏洞）。重点补强并显式写入附录的关键环节包括：
   - 外层象限二次分部积分中边界射线的显式一致 $L^1$ 界 $(\pi\sqrt{\det\Gamma})^{-1}$（Appendix A.3）；
   - 未知 $\Sigma$ 两根旋转估计量通过 $y = R\cos\alpha$ 换元得到的一阶/二阶矩一致支配 $|M_\epsilon| \le R/(\pi c) \in L^2$，以及对 $(C_1, D, S_i - S_k)$ 取条件证明三重平局与外层干扰平局零测度（Appendix B.2）；
   - 任意 $T, N$（包括 $T < N$ 时样本散度矩阵奇异情形）下充分统计量 $(\sum X_t, \sum X_t X_t^\top)$ 完备性的自洽 Laplace/Fourier 证明（Appendix B.3），同时明确区分抽象 UMVUE 与算法 1 实现的单对估计量（§5.4）；
   - 严格内部三路拆分失效公式 $\mathrm{Cov}(P') = \Sigma/(n-L)$（§5.1），避免将其误写为“所有估计量方差必然发散”；
   - 将 $K=N$、$r=K$、纯共同噪声奇异 $\Sigma=\sigma^2\mathbf{1}\mathbf{1}^\top$ 与单层 $L=0$ 严格边界（需 $\lambda>0$）合并为 Proposition 3 与 Appendix B.4 证明。
3. **文献定位重写为学术论证**（§3.2、Table 2，p. 8）：逐篇核实 arXiv 预印本原文与已发表论文（见下表），显式归功已有组件（Shah & Li 式 (3) 与 Prop. 3、Chen et al. App. B.1、Dharamshi et al. Prop. 4、Mikkelsen & Hansen / Tibshirani 分段 Stein、Stefanski 复解析框架），删去所有“首创”宣称与审稿风格措辞。
4. **新增同目标估计风险审计与剔除两资产补验**（§6、Tables 3–5、Fig. 3，pp. 16–20）：
   - 复算原 12 行全部指标并按原种子重放配对平方误差（误差 $<10^{-15}$），证实**原四组中确有三组（Cells 1–3）修正后单次 RMSE 高于省略修正负对照**（高出 42%–45%，$z_{\Delta\mathrm{MSE}} \in [+166, +224]$），仅 Cell 0 降低 13.2%（$-27.38 \pm 0.50\text{ bp}$）；清晰区分单次估计 SD（如 Cell 3 为 $67.15\text{ bp}$）与 24 万次均值 MCSE（$0.137\text{ bp}$）。
   - 执行审阅后探索性补验 S1*（$\rho=+0.65$）与 S2*（$\rho=-0.35$），配置 $N=5, K=3, r=2, T=8, L=3, \lambda_*=0.6$（独立随机流 QMC + 48/96/144 阶求积 + 200 路径非三角与平移/置换不变性校验），均无偏通过（$z=+0.86, +0.17$）且再次出现 RMSE 代价（$+51.9\%$、$+65.3\%$）。
   - 补充直接枚举耗时测量与 Remark 2 超几何计数 $O(N^3)$ 化简（未夸大为大规模实测基准）。

---

## 三、主张—来源—适用条件—剩余风险台账

| 核心主张 | 证据来源类别 | 适用条件 | 剩余风险与边界 |
|---|---|---|---|
| **定理 1(a)(b) 充要边界 $q+L \le T \iff \lambda \ge L/(T-L)$** | 作者证明（本轮逐行复核并补强一致界与零测性） | i.i.d. $\mathcal{N}_N(\mu,\Sigma)$，$\mu\in\mathbb{R}^N$ 无限制，$\Sigma \succ 0$，$N\ge 3, 2\le K<N, 1\le r<K, 1\le L<T$；未知 $\Sigma$ 需 $T\ge 3$ | 未知 $\Sigma$ 且 $T=2$ 未决；非高斯、时序相关、重尾或一般半正定 $\Sigma$ 未覆盖 |
| **等号处有限方差可达（已知 $\Sigma$ 条件密度；未知 $\Sigma$ 两根同时旋转）** | 作者证明 + 模拟与路径数值校验（原 4 组 + S1*/S2*） | 同上；未知 $\Sigma$ 需 $T\ge 3$ | 显式单对估计量不等于 UMVUE，单次面板 SD 较大（2.5–16.8 倍于 $|\Psi_{\lambda_*}|$） |
| **UMVUE 存在且唯一（含 $T < N$ 情形）** | 作者证明（Appendix B.3）+ 已发表经典理论（Lehmann & Casella, 1998） | 全参数空间 $\mathbb{R}^N \times \mathbb{S}_{++}^N$ | 仅证明抽象存在性，未给出闭式或可计算数值积分形式 |
| **反例（$K=N, r=K, \Sigma=\sigma^2\mathbf{1}\mathbf{1}^\top$）与单层 $L=0$ 严格边界 $\lambda>0$** | 作者证明（Prop. 3，Appendix B.4） | 同高斯面板模型 | 仅排除了纯共同噪声与退化维数，未分类一般秩 $2 \le \operatorname{rank}(\Sigma) \le N-1$ |
| **与最近工作差别（Shah & Li, Chen et al., Chen & Gao 等）** | 预印本原文核查（arXiv HTML，2026-12）+ 已发表论文核查（*Biometrika*、*JASA*、*JMLR*、*AIHP*、*Stat. Sinica*、*Annals*、*Econometrica*、*QJE*） | 以 2026 年 12 月可检索版本为准 | `Stefanski (1989)` 与 `Vellaisamy (2009)` 仅核查摘要与二次引用；预印本后续可能更新版本或命题编号；未检出同结论不构成绝对首创证明 |
| **原 4 组校准与配对 RMSE 权衡（3/4 组修正后 RMSE 升高）** | 内部归档复算 + 原种子精确重放（$<10^{-15}$） | 仅限于固定同目标 $\Psi_{\lambda_*}$ 下本实现 vs 省略修正负对照 | 负对照并非硬筛选回测；不同 $\lambda$ 目标不同不可横向比误差 |
| **剔除两资产补验 S1*/S2* 校准与交替相关方差放大** | 新执行的审阅后探索性模拟（`SEED=20261218`, $M=240{,}000$，QMC + 144 阶求积双交叉） | 同上，明确区别于原冻结方案 | 仅检验 $N=5, K=3$ 两组 AR(1) 协方差，代表性有限 |
| **Remark 2 超几何计数 $O(N^3)$ 化简与部分 Rao–Blackwell 化** | 新建议/代数恒等式（小规模数值抽验恒等，大规模未做性能基准） | 精确代数恒等，无近似 | 大 $N$ 运行速度、浮点精度与部分 RB 的实测降方差幅度均未运行实验 |

---

## 四、未解决的数学问题、待补引文与作者待核实事项

1. **未解决数学问题**：
   - **未知 $\Sigma$ 下 $T=2, L=1$ 的可达性**：此时仅存在一个正交于 $S$ 的残差向量 $C_1 = (X_1 - X_2)/\sqrt{2}$，缺少第二个独立残差 $D$ 来估计 $d_{ik}$ 与驱动平面旋转。是确实不可达，还是存在基于非旋转结构的无偏估计量，目前开放（正文 §3.1 与 §7 已明确不外推）。
   - **一般奇异协方差 $\Sigma \succeq 0$**：在 $1 < \operatorname{rank}(\Sigma) < N$ 时，若存在非退化资产对差，必要性与可达性如何刻画尚未展开。
   - **精确无偏 vs 正则化/收缩的风险边界**：在 $q+L \le T$ 内，何时值得为严格无偏支付 RMSE 代价，以及部分 Rao–Blackwell 化能在多大程度上缩小该代价，已作为 §7 首要开放问题提出。
2. **待补原文核查的引文**：
   - `Stefanski (1989)`（*Comm. Stat. Theory Methods* 18(12):4335–4358）与 `Vellaisamy (2009)`（*Stat. Methodol.* 6(4):389–396）：本轮无法直接下载全文，仅核实了期刊卷期页码、DOI、已发表摘要与二次引用（Chen et al., 2026）。请作者通过机构图书馆查阅全文后确认是否需细化引用表述。
   - 三篇 2026 年预印本（`arXiv:2610.08719v1`、`arXiv:2511.11862v2`、`arXiv:2610.17458v1`）：投稿前请再次核对其是否已正式录用或更新版本号/命题编号。
3. **投稿前需作者亲自确认的事项**：
   - 补全作者姓名、所属单位、通讯邮箱、致谢、资助基金与利益冲突声明（当前 `main.tex` 第 56 行仅写作 `Working Manuscript`）。
   - 决定是否保留标题 *Exact Unbiased Evaluation of Nested Gaussian Rankings*，以及是否在提交前把 `v6-revision/` 整理至独立发布分支（本轮未触碰任何历史归档，也未执行 `git push`）。

---

## 五、AI 使用披露草稿（供作者按真实记录核实修改）

> **Draft AI-Use Disclosure (for author verification):** During manuscript revision, an AI coding and mathematical-editing assistant (Antigravity) was used to audit the proofs in the existing research codebase, draft and edit the standalone LaTeX manuscript, verify bibliography metadata against publicly accessible arXiv/journal sources, write Python scripts to recompute paired risk metrics from the archived simulation outputs and execute the post-review exploratory $N=5, K=3$ simulations, and generate vector PDF figures. All theoretical claims, mathematical proofs, numerical outputs, and bibliographic entries remain the sole responsibility of the author(s), who must independently verify the final manuscript prior to dissemination or submission.

---

## 六、最后一次审阅（8 项逐项核查）

| # | 审阅核查项 | 状态 | 英文主稿对应位置（`v6-revision/manuscript/main.pdf`） | 说明 |
|---|---|---|---|---|
| 1 | 只读摘要和第一节，能否复述外层随机池与内层等权两个基准？ | **已解决** | Abstract (p. 1)；§1 三资产推导与教学算例 (pp. 1–2，式 (1)–(2)) | 两基准均在摘要和引言首两页明确定义并量化区分 |
| 2 | 已知与未知协方差的量词、$T\ge 3$ 的范围、正定性和独立日期假设是否前后一致？ | **已解决** | §2.1 式 (4) (p. 4)；§3.1 Theorem 1 & Explicit scope boundaries (pp. 6–8)；§5 (pp. 12–15)；§7 (p. 20) | 全部量词同步，未知 $\Sigma$ 于 $T=2$ 明确标注未决不外推 |
| 3 | 能否指出为什么单层严格边界与本文可达等号不冲突？ | **已解决** | §1 (p. 2)；§3.2 Table 2 (p. 8)；§4 结语 (p. 11)；§5.5 Prop. 3(iii) (p. 15) 与 App. B.4 (p. 28) | 外层角点 $t^{-2}$ 衰减允许 $q+L=T$ 满足 Fourier 衰减；单层 $L=0$ 缺失外层角点衰减，极限为非零负常数故必须 $\lambda>0$ |
| 4 | 证明是否排除了跨子集主项抵消？等号估计器是否只用可观测量和允许的随机性？ | **已解决** | §4 Props. 1–2 & Necessity Proof (pp. 10–11)；App. A.3–A.4 (pp. 23–25)；§5.2–5.3 & Algorithm 1 (pp. 13–15)；App. B.1–B.2 (pp. 25–28) | $\binom{N-2}{K-2}\ge 1$ 个含 $\{1,2\}$ 的池同负号相加，其余池与随机池指数阶严格更低；未知 $\Sigma$ 估计量仅用 $(X_1,\dots,X_T)$ 无任何真实参数或额外假设随机性 |
| 5 | 每项理论贡献是否有与最近工作的具体比较，以及可核验的引文？ | **部分解决** | §1 贡献清单 (p. 3)；§3.2 Table 2 及归功段落 (pp. 8–9)；References (p. 21) | 14 篇已核查全文/HTML/元数据并列出精确命题号与版本；`Stefanski (1989)` 与 `Vellaisamy (2009)` 仅核查摘要与二次引用，已在 §3.2 如实注明，待作者补充全文核对 |
| 6 | 所有估计精度比较是否在同一目标下进行？是否分清 SD、MCSE 与 RMSE？ | **已解决** | §6.1–6.3、Tables 3–5、Fig. 3 (pp. 16–19) | 所有配对风险比较均固定同一 $\lambda_*$、同目标 $\Psi_{\lambda_*}$、同 24 万批面板；明确区分单次 SD、RMSE、MSE 与均值 MCSE、Ref SE，且未混比不同 $\lambda$ 目标 |
| 7 | 所有图表数字是否能追溯到结果文件或推导？未运行的实验是否留在研究计划中？ | **已解决** | §6、App. C.3 (pp. 16–20, 29–30)；`reproduction/out/*.csv,*.json`；`reproduction/README.md` §A–C | Tables 3–5、Figs. 1–3 与正文每个数值均经逐位核对一致；部分 RB、大 $N$ 计速基准与非高斯稳健性均归入 `README.md` §C 未运行设计计划 |
| 8 | 删除整个 GitHub 仓库的版本史后，论文仍能独立审读吗？ | **已解决** | `v6-revision/manuscript/main.pdf` 全文 (pp. 1–30) | 全文零 V4/V5/V6 版本号、零内部评审记录、零自评打分、零虚构署名/审稿/页码，附录完整自洽 |
