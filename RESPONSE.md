# 逐条同行评审回复（RESPONSE.md — 对应 PR #3 正式评审 R1–R6 及全部次要意见）

**基线与参照版本锁定**：
- **评审意见只读参照**：`origin/main` 提交 `9b28d631cdf221faeef79218b9bb76ce4c0d4533`（`docs/reviews/pr3/REVIEW.md`、`check_pr3.py`、`checks.txt`、`docs/GEMINI-PR3-REVISION.md`）。
- **被审研究版本（保留未改动）**：PR #3 提交 `b445a6c2f42afc687ad469952bead053b88e1be0`（分支 `research/finite-sample-audit`）。已在建分支前独立运行原 29 项 pytest（29/29 通过，15.38s）及审稿脚本 `git show origin/main:docs/reviews/pr3/check_pr3.py | python3 -`（rc=0，全部核验数值精确复现至 14 位有效数字）。
- **本次大修交付分支**：`research/pr3-major-revision`（所有新版成果隔离存放于 `results-v3/`、`theory-v3/`、`protocol-v3/`、`paper-v3/`、`RESPONSE.md`、`DECISION-V3.md`、`STATUS-V3.md`、`audit/claims-v3.csv`，原版结果零覆盖）。

---

## 总览表：R1–R6 及次要意见处理结论

| 意见编号 | 审稿核心质疑 | 独立核验结果 | 接受 / 反驳 | 关键实质修改与替代成果 | 主要证据文件 |
|---|---|---|---|---|---|
| **R1** | PR #3 定理 5B 宣称对所有有限 $N\ge 3, p\in(0,1/2)$ 末点高 $\theta$ 恒正，存在 $N=3,4, p=0.4$ 负极限反例及 $N=4, p=0.05$ 全正反例 | **完全证实审稿人反例**（精确分数 `-3/125=-0.024`、`-6/625=-0.0096`、`+3059/80000`、`+17005/1200000`） | **完全接受，立即撤回原全称断言** | 独立双路径重建**定理 5-V3**：推导任意 $K$ 精确高信噪比系数 $C(N,K;p)$、$K=N-1$ 唯一精确相界 $p_N^*\in[1/3,1/2)$、$C=0$ 处严格负次阶破平项 $C_1<0$、以及 $K=2$ 闭式分界；严格切分五个子命题 | `theory-v3/rebuilt-proofs-v3.md` (L15–L142), `src/finite_n_theory_v3.py` (L24–L270), `tests/test_pr3_revision_regressions.py` (L29–L114), `results-v3/tables/a1_high_snr_discriminant_table.csv` |
| **R2** | PR #3 图 2(a) 以 `4.02` 与 `r=1` 曲线填色，40 个可见节点中 11 个与 C2 表冲突；$N>100$ 未穷举全 $K$ | **完全证实**（复现 11/40 冲突；精确连续切点为 `4.24147`，非 `4.02`；39 个 `+-`/`+` 点被掩盖为 `OTHER`） | **完全接受** | 对全部 180 组参数穷举**所有整数 $K=2\dots N-1$**（31,320 点，max err `5.20e-12`，50 位 `mpmath` 最大偏差 `1.78e-14`）；重建节点直接着色图 2（0/180 冲突，纳入 pytest 回归守卫）；用固定样本量 $B=200,000$ MC 复核边界 | `src/run_phase_diagram_v3.py` (L217–L475), `src/plots_v3.py` (L58–L266), `results-v3/tables/b1_exhaustive_180_phase_diagram.csv`, `results-v3/tables/b2_continuous_tangencies_and_hp_check.csv`, `results-v3/tables/b3_fixed_B_mc_critical_check.csv` |
| **R3** | 尺寸偏置 Gamma 标度律缺联合 $(N,\theta)$ 极限证明、证明第 272 行符号反向、混用标准化比值误差与显式 $\theta$ 20.3% 误差 | **完全证实**（L272 确实反向；$N=100,p=0.05,r=1$ 显式近似 `17.115` vs 精确 `14.2291`，误差 `+20.28%`） | **完全接受** | 修正左尾展开符号并显式区分 $y<0$ 与 $|y|$；正式降级为**猜想 / 数值标度律 5C** 并列出三项缺失一致余项步骤；按 $(r,p,N)$ 分列标准化比值误差与显式 $\theta$ 误差（图 2(b) 与表 2） | `theory-v3/rebuilt-proofs-v3.md` (L145–L185), `results-v3/tables/a2_scaling_vs_theta_error_table.csv`, `paper-v3/manuscript-v3.md` (§2.4, 表 2) |
| **R4** | 命题 6C 跨用同方差 $T=2$ 的 6A；$T=2$ 无共同可交易日；奇数 $K=3,m=1$ 下 `LO-REV` 存在正 `arcsin` 一阶项；6B 门槛未除 $T$ | **完全证实审稿人反例**（精确 `arcsin` 一阶导数 `+59.64 bp/单位γ`；同时我们新证明偶数 $K=2m$ 一阶项恒为 0 且成功推广 6A 至任意 $T\ge 2, L$！） | **完全接受并实现理论突破** | （1）通过条件高斯投影 $\beta_{T,L}=-L/(T-L)$ 与显式余维一边界积分 $H_{ik}<0$ 完整证明**通用多期定理 6A**（全部 $T\ge 2, L, K, m$）；（2）修正 6B 门槛 $m_0/T$ 与 `vol_floor`；（3）依托尺度混合正态精确恒等式在共同可交易日 $T\ge 3, L_{\mathrm{vol}}\ge 2$ 上**无条件证明** `IVOL vs EW` 与 `IVOL vs L-REV` 排名翻转；（4）`IVOL vs LO-REV` 明确降为条件 (H0) 连续性推论 | `theory-v3/rebuilt-proofs-v3.md` (L188–L430), `src/finite_n_theory_v3.py` (L468–L555), `results-v3/tables/c1_universal_6a_and_6c_verification.csv`, `tests/test_pr3_revision_regressions.py` (L164–L214) |
| **R5** | D2/D3 内层 `M_sub=10/4` 混入抽池噪声；Tier 1 分位数不是 CI；未中心化尾部比例非 $p$ 值；缺复利与 `IVOL` 覆盖率校准；100/100 精确二项下界仅 96.38% | **完全证实**（`M_sub=10` 确实在 `L-MOM` 中注入 9.3%–14.0% 方差噪声、`IVOL` 7.0%–7.5%、`LO-MOM/REV` 3.9%–5.8%） | **完全接受** | （1）推导线性策略精确 $O(N)$ 全子集解析平均（零抽池噪声）；（2）在同一重抽面板上用 CRN 配对比较固定池 vs 重选池 + $M_{\mathrm{sub}}\in\{10,50,200\}$ 收敛分解（剥离噪声后真实重选净展宽中位数 `1.39x`）；（3）补齐 `M2_Hetero_Sum` 与 `M3_Hetero_Compound`（含 `IVOL`）覆盖率校准，附 Clopper–Pearson 95% CI 与真值 MC SE；（4）移除未中心化 $p$ 值及普遍覆盖界宣称，改作敏感性区间 | `src/rolling_tc_v3.py` (L18–L45), `src/run_empirical_kf49_v3.py` (L128–L551), `results-v3/tables/d1_kf49_paired_bootstrap_decomp.csv`, `d1b_kf49_inner_msub_convergence.csv`, `d2_coverage_calibration_v3.csv` |
| **R6** | D4 滚动窗口首月清零遗漏跨窗换池；28/192 组超 `0.04 pp/年`（最大 `0.132`），切片内最大 `0.04006`；D2 (`L_vol=3`) 与 D4 (`L_vol=12`) 口径混用 | **完全证实**（5 个换池边界造成策略腿拖累 `0.047–0.077 pp/yr`、等权腿 `0.037–0.059 pp/yr`，净差最高 `-0.0258 pp/yr`；修复后 29/192 组超 `0.04 pp/yr`，最大 `0.1258 pp/yr`） | **完全接受** | 构建全 49 行业统一坐标跨窗持仓引擎，分解出池/入池/再平衡换手，通过 6 组手算回归单测；重算全部 192 组配置并输出修复前后差异表，明示首月稳态口径、全部超 `0.04` 配置及 D1 (`L_vol=3`) 与 D3 (`L_vol=12`) 口径区分 | `src/rolling_tc_v3.py` (L48–L240), `tests/test_pr3_revision_regressions.py` (L228–L315), `results-v3/tables/d3_kf49_rolling_tc_unified_coords.csv`, `d3b_rolling_tc_before_after_diff.csv` |
| **次要意见 M1–M3** | 改“有界对数正态”为“下界 $-1$、上方无界”；分列 D5 等算术/等对数均值且不作 KF49 因果认定；正文移除 PR/工单/审稿人对话/“彻底攻克”；说明 `0.0078 bp/期` 经济量级；逐项文献查重表 | **全部证实并检查** | **完全接受** | 正文 V3 全面重写并通过自动化词法/一致性审计 (`scripts/verify_v3_consistency.py`)；新增表 0 文献沿用/推论/新增矩阵；表 7 明确分列两类对数正态机制；正文与图 1(b) 明确区分 `0.0078 bp/期` 的数学可检性与经济微弱性 | `paper-v3/manuscript-v3.md` (全文，表 0，§3.1，§4.4), `results-v3/tables/d4_lognormal_extension_v3.csv`, `scripts/verify_v3_consistency.py` |

---

## 逐条详尽核验与修改记录

### R1：有限样本高信噪比反例与定理 5B 重建

- **审稿原句摘录**：
  > “取 $N=3, K=2$，右侧等于 $p(1-p)(1-3p)/2$。取原声明范围内的 $p=0.4$ 得 **−0.024**。故最后一个非退化池在足够强的信号下仍然为负。$N=4, K=3, p=0.4$ 也给出 **−0.0096**……就算只保留论文常用的 $p=0.05$，$N=4$ 时 $K=2, 3$ 的极限系数分别为 +0.0382375、+0.01417083。因此高信号下全正，不能推出‘仅剩一次内部变号’……切分末点符号、整个网格变号数、是否存在临界值及其唯一性。”
- **独立核验结果**：
  不调用 PR #3 的 `src/finite_n_exact.py`，分别按**明星数条件化路径**（`delta_v_star_conditioned`）与**次序统计量积分路径**（`delta_v_order_stat_independent`）独立推导并编码，同时用 Python `fractions.Fraction` 精确验证：
  - $C(3, 2; 2/5) = -3/125 = -0.024$，$\Delta_V(3, 2; 0.4, 20) = -14.590377$（50 位 `mpmath` 差 $3.55 \times 10^{-15}$；固定 $B=200,000$ MC 为 $-91.24 \pm 1.12\text{ bp}$ vs 理论 $-91.19\text{ bp}$）；
  - $C(4, 3; 2/5) = -6/625 = -0.0096$，$\Delta_V(4, 3; 0.4, 20) = -8.510182$（50 位 `mpmath` 差 $1.78 \times 10^{-14}$）；
  - $C(4, 2; 1/20) = +3059/80000 = +0.0382375$，$C(4, 3; 1/20) = +17005/1200000 \approx +0.014170833$。
- **判断**：**完全接受**。原 PR #3 定理 5B 的普遍性陈述数学上错误，已立即撤回并登记于 `theory-v3/counterexamples-and-open-v3.md`（CE-1、CE-2）。
- **实质修改内容与替代理论**：
  建立**定理 5-V3**（`theory-v3/rebuilt-proofs-v3.md` L15–L142）：
  1. 严格证明一般 $K$ 的精确有理高信噪比系数 $C(N,K;p)$ 及有限 $N$ 控制收敛条件；
  2. 推导 $K=N-1$ 闭式 $C(N,N-1;p) = \frac{p(1-p)}{(N-1)(N-2)}[(N-2) - N\sum_{k=1}^{N-2}p^k]$，证明对每个 $N\ge 3$ 存在唯一精确相界 $p_N^*\in[1/3,1/2)$（$p_3^*=1/3, p_4^*=(\sqrt{3}-1)/2\approx 0.3660, p_{100}^*\approx 0.4949$），给出所有 $N\ge 3$ 的反例域 $p \ge p_N^*$；
  3. 单独处理 $C(N, N-1; p_N^*) = 0$ 边界，严格证明次阶 $O(\theta)$ 系数 $C_1(N, N-1; p_N^*) = -\frac{2}{(N-1)(N-2)}\sum_{j=1}^{N-2}\binom{N}{j}(p_N^*)^j(1-p_N^*)^{N-j}j\mathbb{E}[Z_{(N-j:N-j)}] < 0$ 严格为负（$N=3, p=1/3$ 精确值 $-\frac{4}{9\sqrt{\pi}} \approx -0.25075$）；
  4. 推导 $K=2$ 闭式分界 $C(N,2;p)=p(1-p)[\frac{N}{2}(1-p)^{N-2}-1]$，解析解释为何 $p=0.05$ 时 $N\le 66$ 在高 $\theta$ 下呈现全正或正→负；
  5. 在命题 5.2 中严格切分“连续切点下全负”“末点符号”“小池 $K=2$ 符号”“全网格变号数”与“临界值存在/唯一性”。
- **文件、行号与复现命令**：
  - `theory-v3/rebuilt-proofs-v3.md` (L15–L142), `src/finite_n_theory_v3.py` (L24–L365), `tests/test_pr3_revision_regressions.py` (L29–L114), `results-v3/tables/a1_high_snr_discriminant_table.csv`
  - 运行命令：`PYTHONPATH=. pytest tests/test_pr3_revision_regressions.py -k test_r1 -v`（2/2 通过）与 `PYTHONPATH=. python3 src/run_phase_diagram_v3.py --out-dir results-v3/tables`。
- **残余限制**：固定 $(N, K, p)$ 下 $\Delta_V(N, K; p, \theta)$ 关于 $\theta$ 的零点全局唯一性以及一般中间 $\theta$ 下全网格单峰/变号次数的解析封闭表征尚未获解析证明，已在 `theory-v3/counterexamples-and-open-v3.md` 列为开放猜想 5D。

---

### R2：图 2(a) 冲突、连续切点与 180 组全整数 $K$ 穷举

- **审稿原句摘录**：
  > “p=0.05、纵轴可见范围内的 40 个已算节点中，**11 个的变号次数与底色标签不符**……全部 180 组中另有 21 个正→负、18 个全正，被归入 OTHER。对 p=0.05 独立求解条件方差差为零且导数为零的局部切点，得到 y≈1.33676、θ≈4.24147……N>100 原程序采用部分 K 扫描，未穷举的区域不得标为已排除其他变号。将图例和表值的机器比对纳入测试。”
- **独立核验结果**：
  - 编写 `old_fig2_shading_mismatches()` 在旧版 `results-v2/tables/c2_finite_n_phase_diagram.csv` 上精确复现 `11 / 40` 冲突；
  - 独立求解局部切点得 $\theta_{\min}(0.05) = 4.241470, y_{\mathrm{tan}} = 1.336763$，并验证在 $\theta < \theta_{\min}(0.05) - 10^{-4}$ 时全局 $\sup_{y\in[-25,30]}\psi(y) < 0$；确认旧版 `4.02` 无依据。
- **判断**：**完全接受**。
- **实质修改内容**：
  1. 在 `src/run_phase_diagram_v3.py`（`build_b1_exhaustive_180_phase_diagram`，L217–L335）对旧 C2 的**精确 180 组参数**穷举计算**全部整数 $K = 2, \dots, N-1$**（共 **31,320 个 $(N,K)$ 点**，含 $N=200$ 全部 198 个与 $N=500$ 全部 498 个 $K$，无一跳过；$K=N$ 仅作结构性零校验；最大积分误差 $5.20 \times 10^{-12}$），全逐点结果压缩归档于 `results-v3/tables/b1c_all_180_pointwise.csv.gz`；
  2. 采用无变号数先验预设的通用分类器 `classify_sign_sequence`，精确统计五类机制（`ALL_NEGATIVE`: 50, `DOUBLE_NEG_POS_NEG`: 38, `SINGLE_NEG_TO_POS`: 53, `SINGLE_POS_TO_NEG`: 21, `ALL_POSITIVE`: 18，合计 180；0 未分辨、0 多于 2 次变号）；
  3. 对 15 个关键/近零点运行 50 位 `mpmath` 复核（最大绝对差 $1.78 \times 10^{-14}$），并对 $N=100, T\in\{2,12\}$ 与 $N=50, T=12$ 与 `scipy.integrate.quad` 交叉核验；
  4. 重绘 `results-v3/figures/fig2_exhaustive_phase_diagram_v3.png`：直接按实算节点分类着色，仅对数学证明必全负的 $\theta \le 4.2415$ 铺浅色底纹；在 `tests/test_pr3_revision_regressions.py`（L118–L163）中同时锁定“检测旧版 11/40 冲突”与“核验新版 0/180 冲突”；
  5. 以**固定样本量 $B = 200,000$**（无自适应停止偏差）独立模拟核验宽池临界点与 R1 反例（`results-v3/tables/b3_fixed_B_mc_critical_check.csv`），并在正文与图题中明确指出 $N=100, K=99, T=12$ 处的 $-0.007833\text{ bp/期}$ 属于数学可检但经济量级微小的边界现象。
- **残余限制**：穷举网格覆盖旧 C2 全部 180 组 $(N, p, \theta)$（$N \le 500$）；在网格点之间仍为离散采样而非连续解析曲面，图 2(a) 已明确仅标注实算节点而不对未算区域填充误导性机制底色。

---

### R3：尺寸偏置标度律证明缺口、L272 符号错误与双口径误差混用

- **审稿原句摘录**：
  > “固定 θ 的左尾展开不能直接代入随 N 增长的临界 θ。证明第 272 行附近，若 $F_Y(y) < \varepsilon_2^*$，左尾的方差差应为负，但所写正系数乘 $\log(\varepsilon_2^*/F_Y(y))$ 为正……N=100、p=0.05 时，正文第 91 行显式近似给出 17.115，表 2 的数值根是 14.2291，差约 **20.3%**。这与 N=500 时另一个标准化比值接近 1 可以同时成立。不得用后者表示临界信噪比预测精度。若证明仍不完整，作为数值规律和待证猜想报告。”
- **独立核验结果**：完全证实 PR #3 `theory-v2/rebuilt-proofs.md` 第 272 行存在符号反转，且显式 $\theta$ 近似在 $N=100, p=0.05, r=1$ 处相对精确值 `14.2291` 的误差为 **`+20.28%`**（`17.115`），而同期标准化比值误差为 `-1.66%`（$N=500$ 处 `-0.28%` vs `+16.20%`）。
- **判断**：**完全接受**。
- **实质修改内容**：
  1. 在 `theory-v3/rebuilt-proofs-v3.md`（L145–L185）修正左尾展开为 $\psi(y;p,\theta) \approx A(p,\theta)\varepsilon\ln(\varepsilon/\varepsilon_2^*)$（$A>0$，$\varepsilon < \varepsilon_2^*$ 时严格为负），并显式区分 $y < 0$ 与 $|y| = -y > 0$；
  2. 正式将联合 $(N, \theta(N))$ 的 $\mathrm{Gamma}(r+1,1)$ 尺寸偏置关系从“定理”降级为**猜想 / 数值标度律 5C**，逐项列出缺失的三项一致余项与可积性步骤；
  3. 生成 `results-v3/tables/a2_scaling_vs_theta_error_table.csv`（60 行，涵盖 $p\in\{0.02,0.05,0.10\}$、$r\in\{1,2,3,5\}$、$N\in\{30,50,100,200,500\}$），与正文表 2、图 2(b) 严格分列“标准化边界比值误差”与“显式 $\theta$ 反演相对误差”，彻底杜绝混用。
- **残余限制**：联合 $(N, \theta(N))$ 极限的严格分析证明仍为开放问题（猜想 5C）。

---

### R4：命题 6C 跨用 6A、6B 门槛尺度、奇数 $K$ `arcsin` 一阶项与通用多期 6A 突破

- **审稿原句摘录**：
  > “证明 361–371 行调用了同方差两期的 6A，而 6C 需要异方差。IVOL 的历史样本标准差还要求至少两期历史，T=2 不提供同口径可交易日……K=3、只买排序最低的一只时……零斜率下第 i 只为最低的概率为 $P_i = \frac{1}{4} + \frac{1}{2\pi}\arcsin\frac{\sigma_i^2}{\sqrt{(\sigma_i^2+\sigma_j^2)(\sigma_i^2+\sigma_k^2)}}$……于是事前池主动收益对 γ 在零处的导数为 $\mathbb{E}\sum_i(P_i-1/3)\sigma_i > 0$。故一般存在一阶项……6B 中门槛若按总和定义，与均值比较时应除以 T。”
- **独立核验结果**：
  - 精确验证审稿人给出的 $K=3, m=1$ `arcsin` 公式（见 `tests/test_pr3_revision_regressions.py` L164–L189，解析概率与 $300,000$ 次 MC 误差 $< 0.003$；$\boldsymbol{\sigma}=(0.02,0.06,0.10)$ 时一阶导数精确为 $+59.64\text{ bp/单位 }\gamma > 0$）；
  - 同时发现并证明：**偶数 $K = 2m$** 下零斜率符号翻转对称性强制 $P_i(\text{Bottom-}m) \equiv 1/2$，一阶导数精确为零！
  - 成功沿着高斯条件投影方向将 **定理 6A 完整推广至任意 $T \ge 2$ 与任意 $L \in \{1,\dots,T-1\}$**，并补充了显式余维一平局边界曲面积分（`H_ik` 与有限差分一致至 $1.77 \times 10^{-11}$）！
- **判断**：**完全接受审稿人全部四项批评**，并在不回避缺口的前提下完成了更强的重建。
- **实质修改内容**：
  1. **通用多期定理 6A**（`theory-v3/rebuilt-proofs-v3.md` L188–L325）：对任意 $T \ge 2, L \in \{1,\dots,T-1\}, 2 \le K < N, 1 \le m < K$ 及任意有限方差对数凹漂移完整证明 $\mathbb{E}[D_{\text{LO-}m}] < 0$；
  2. **命题 6B-V3**（L328–L373）：修正总收益门槛 $S_i > m_0$ 对应样本均值门槛 $m_0/T$，显式引入波动率下限 $\epsilon_v > 0$ 与 $T \ge 3, L_{\mathrm{vol}} \ge 2$，并利用 Basu/Cochran 独立性与奇偶对称性给出精确条件期望及一行恒等式 $\lambda(z) - z\lambda'(z) = \lambda(z)[\mathrm{Var}(Z\mid Z>z) + (\lambda(z)-z)^2] > 0$；
  3. **命题 6C-V3**（L377–L435）：（a）显式纳入审稿人的奇数 $K$ `arcsin` 定理并对比偶数 $K=2m$ 零一阶对称性；（b）依托尺度混合正态分部积分精确恒等式 $\mathbb{E}[\sigma^2/T \mid X>c_0] - \mathrm{Var}(X\mid X>c_0) = \mathbb{E}[X\mid X>c_0]\mathbb{E}[X-c_0\mid X>c_0] > 0$，在共同可交易日（$T \ge 3, L_{\mathrm{vol}}, L \in \{2,\dots,T-1\}$）上**无条件证明** `IVOL vs EW` 与 `IVOL vs L-REV` 的严格非镜像排名翻转；（c）将异方差下 `IVOL vs LO-REV` 明确表述为附加零斜率起点差距条件 (H0) 的**条件连续性推论**；
  4. 数值核验见 `results-v3/tables/c1_universal_6a_and_6c_verification.csv`（19/19 全部通过）与图 3。
- **残余限制**：极端任意异方差分布下 `IVOL vs LO-REV` 的零斜率事后起点差距 (H0) 尚未获无条件解析证明，已明确标注为条件推论。

---

### R5：重抽样宽度混淆、内层抽池噪声、覆盖率校准与显著性表述

- **审稿原句摘录**：
  > “行业点估计平均 2,000 个随机池，每次 Tier 3 仅取 10 个。合成校准分别为 60 和 4 个。额外的抽池噪声混入区间宽度，当前设计不能把放宽幅度全部归因于重新选池。Tier 1 的抽池分位数也不等于估计量置信区间。未中心化的重抽样尾部比例不能自动解释为经零假设校准的 p 值。合成校准只涉及加总选池的两种动量规则，不能为复利选池 IVOL 提供覆盖保证。100/100 次覆盖……双侧 95% 精确下限约为 96.38%……自适应停止后用均值±1.96 SE 也需说明固定样本近似的局限。”
- **独立核验结果**：
  - `d1b_kf49_inner_msub_convergence.csv` 直接量化证实：PR #3 的 $M_{\mathrm{sub}}=10$ 确实在总方差中混入了 **$14.0\%$**（`compound L-MOM`）、**$9.3\%$**（`sum L-MOM`）、**$7.0\%\text{–}7.5\%$**（`IVOL`）与 **$3.9\%\text{–}5.8\%$**（`LO-MOM/REV`）的内层抽池噪声！
  - 同时，剥离该噪声后（线性策略采用精确解析公式，非线性策略采用共享内层池 $M_{\mathrm{sub}}=60\text{–}200$ 并在同一重抽面板上 CRN 配对比较固定池与重选池），真实 Top-$K$ 重选仍使区间净展宽中位数达 **`1.39x`**（表 4，图 4(a)）。
- **判断**：**完全接受**。
- **实质修改内容**：
  1. 推导并测试通过线性策略全 $\binom{N}{K}$ 子集均值的 $O(N)$ 精确解析恒等式（`src/rolling_tc_v3.py` L18–L45，`test_r5_analytical_random_subset_lmom_matches_exact_enumeration` 与穷举 $\binom{8}{3}=56$ 误差 $< 10^{-15}$），彻底消除线性策略内层抽池噪声；
  2. 重写配对 CRN 面板自举与 $M_{\mathrm{sub}} \in \{10, 50, 200\}$ 收敛分解（`src/run_empirical_kf49_v3.py` L128–L342，`results-v3/tables/d1_kf49_paired_bootstrap_decomp.csv` 与 `d1b_kf49_inner_msub_convergence.csv`）；
  3. 扩展覆盖率校准至四个匹配 DGP，涵盖 `sum` 与 `compound` 选池及 `L-MOM`、`LO-MOM`、**`IVOL`**（`R_cal=100, B_truth=10,000`，`results-v3/tables/d2_coverage_calibration_v3.csv`，表 5），全部报告真值 MC SE 与精确 Clopper–Pearson 95% 二项置信区间（100/100 对应 `[96.4%, 100.0%]`）；
  4. 彻底移除“Tier 1 分位数=CI”、未中心化自举 $p$ 值及“普遍上下界”表述，明确将重选池自举区间定位为敏感性区间；在宽池 MC 复核（`b3_fixed_B_mc_critical_check.csv`）中改用**固定样本量 $B=200,000$** 消除自适应停止近似误差。
- **残余限制**：合成校准基于独立同分布高斯/对数正态 DGP，不能直接赋予一般时变相关真实金融面板以普遍有限样本覆盖保证；正文 §4.2 与 §5 已明示此边界。

---

### R6：滚动换池边界遗漏与 `< 0.04%/年` 过度泛化

- **审稿原句摘录**：
  > “对滚动窗口分别初始化持仓，首月交易量置零。每次更换资产池后，前一窗口的漂移权重没有传入下一窗口。策略与等权的成本未必同幅遗漏……从 D4 表直接配对 0 与 30 bp，192 组中有 28 组变化超过 0.04 个百分点/年，最大约 0.132……表 6 所述 VW、K=15、L=3 切片内最大值约 0.04006……D2 用三个月 IVOL，D4 固定十二个月，需分别标注。统一资产坐标、保留跨窗持仓后重算，另报换池对两腿的影响。”
- **独立核验结果**：完全证实审稿人关于窗口边界遗漏（影响策略与等权两腿非对称）、28/192 组超 0.04 及表 6 切片内 `0.04006` 的全部统计与代码审计结论。
- **判断**：**完全接受**。
- **实质修改内容**：
  1. 在 `src/rolling_tc_v3.py`（L48–L240）实现全 49 行业统一坐标跨窗持仓引擎 `compute_unified_coordinate_rolling_tc`，在全部 5 个 60 个月换池边界连续传递策略与等权两腿漂移后权重 $w_{t-1}^{\mathrm{drift}}$，并将换手拆解为出池卖出（`exit_L1`）、入池买入（`entry_L1`）与保留资产再平衡（`retain_L1`），明示首期建仓按稳态记零口径；
  2. 先写后修：在 `tests/test_pr3_revision_regressions.py`（L228–L315）写入 6 组手算回归样例（不换池、部分替换、完全不重叠、两腿相同、零费率及非零漂移非对称换手精确值 `-(6/7)*tc_rate`）全部通过；
  3. 重算与旧 D4 完全对齐的 192 组配置（576 行，`results-v3/tables/d3_kf49_rolling_tc_unified_coords.csv`）及逐组修复前后对比表（`d3b_rolling_tc_before_after_diff.csv`）：
     - 跨窗边界在 30 bp 下对高换手策略腿拖累 `0.047–0.077 pp/yr`，对等权腿拖累 `0.037–0.059 pp/yr`，净差额最高 `-0.0258 pp/yr`（`KF49_EW, K=10, L=3, LO-REV`）；
     - 全部 192 组中共有 **29/192 组**超 `0.04 pp/yr`（最大 **`+0.1258 pp/yr`**，出现于 `KF49_VW` 滚动 `K=10, L=12, LO-REV`）；表 6 切片（`KF49_VW, K=15, L=3`）内 2 组微超 `0.04`（`-0.0410` 与 `-0.0422 pp/yr`）；
     - 透明说明两点微小数值差异来源：稳定排序 `mergesort` 在 KF49 四位小数精确平局月（`LO-MOM/LO-REV`）的确定性破平（无平局的 `L-MOM/IVOL` 在静态模式下与旧版精确一致至 $10^{-14}$）以及新独立种子 `20261331` 抽取的 2,000 随机对照池；
  4. 正文 §4 开篇及表 4–6 标题显式标注 D1/D2 使用 `vol_window=3` 而 D3/表 6 使用 `vol_window=12`；
  5. 数据散列核验：本地 KF49 文件与 PR #2/#3 原始版本 SHA-256 完全一致（`49_Industry_Portfolios_CSV.zip`: `13935b0f6e099f8c...`），无需跨版本拼接，但明确标注行业组合不等同真实个股退市实证。
- **残余限制**：首期建仓成本默认按稳态口径（`initial_month_entry_tc=False`）记零，该参数已在引擎接口中显式开放并记入协议 V3；未建模非线性市场冲击与融券借券成本。

---

### 次要意见（表达、定位与文献增量）

1. **“有界对数正态简单收益”改名与 D5 机制区分**：正文与全部代码/表格均已改为“下界为 $-1$、上方无界的对数正态简单收益”（`lower_bounded_minus1_upper_unbounded_lognormal`）；表 7 严格分列“等算术均值（Jensen 拖累）”与“等对数均值（凸性抬升）”下的波动率选择量 $\Delta\mathrm{Vol}$ 与四策略 $D$ 值，明确声明 KF49 仅作现象对照而不作单一因果识别。
2. **正文学术化去噪与量级克制**：`paper-v3/manuscript-v3.md` 与全部图题已彻底移除 PR 编号、内部工单、模拟审稿人对话及“彻底攻克”“首次发现”等措辞（并由 `scripts/verify_v3_consistency.py` 自动化正则扫描把关）；摘要与 §3.1 显式讨论 `0.0078 bp/期` 的微小经济量级，严格限定对象为“事后赢家筛选”。
3. **逐项文献增量对照**：在正文 §1 新增**表 0**，逐模块明确列出沿用既有工具、直接推论、本文新增证明及外部有效性不确定性，不宣称未经同行复核的优先权。

---

## 全部验证命令实录

```bash
# 1. 基线快照核验（建分支前于 b445a6c2f42afc687ad469952bead053b88e1be0 运行）
PYTHONPATH=. pytest -v                                                # 29 passed in 15.38s
git show origin/main:docs/reviews/pr3/check_pr3.py | python3 -        # rc=0, 全部核验点精确复现

# 2. V3 完整测试套件（含 R1–R6 先写后修回归测试 + 图 2 零冲突守卫）
PYTHONPATH=. pytest -v                                                # 36 passed (29 original + 7 V3)

# 3. V3 全量实验、制图、表格、PDF 与一致性审计
PYTHONPATH=. python3 src/run_phase_diagram_v3.py --out-dir results-v3/tables
PYTHONPATH=. python3 -u src/run_empirical_kf49_v3.py --out-dir results-v3/tables --stages d1,d3,d4
PYTHONPATH=. python3 src/plots_v3.py --tables-dir results-v3/tables --fig-dir results-v3/figures
PYTHONPATH=. python3 paper-v3/generate_tables_v3.py
PYTHONPATH=. python3 paper-v3/build_paper_v3_pdf.py
PYTHONPATH=. python3 scripts/verify_v3_consistency.py
bash scripts/reproduce_v3.sh --smoke
```
