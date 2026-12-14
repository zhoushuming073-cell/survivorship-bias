# PR #4 逐条同行评审回复（RESPONSE-V4.md）

> **版本与审阅基线声明**
> - **复审意见只读参照**：`origin/main` 提交 `a3d0d9699c7a6caad637bccc356255449d98d4c9`（`docs/reviews/pr4/REVIEW.md`、`check_pr4.py`、`replay_parser.py`、`checks.txt`、`docs/GEMINI-PR4-REVISION.md`）。
> - **被审固定快照（零改动保留）**：PR #4 提交 `56b95758e3ac54b6c011bddc80c05cca8ec0ccde`（分支 `research/pr3-major-revision`）。
> - **本轮交付分支**：`research/pr4-reproducible-v4`（按分阶段提交结构交付：Commit 1 `03dae7c` 预实验冻结与 V3 溯源、Commit 2 `283b9fb` Part A & B 理论与相图重证、Commit 3 `59bf1fa` Part C & D 精确基点与解析对照实证、Commit 4 论文 V4 与完结审计；所有旧版目录相对 `56b9575` 零改动）。

---

## 总览表：PR #4 全部 6 项评审意见逐条判定与落地证据

| 编号 | 评审章节与核心指摘 | 基线独立核验 | 最终判定 | V4 核心修复与突破 | 核心代码/文档/表证路径 |
|---|---|---|---|---|---|
| **P4-1** | **一、6A 方向保留，同 $m$ 等幅镜像公式有反例**（`theory-v3` L199；$N=4,K=3,T=2,L=m=1$ 和 $+0.037720 \neq 0$；6A 严格性来源与 L314 异方差注释） | 在基线 `56b9575` 完整复现反例（`top=-0.15899430, bottom=+0.19671396, sum=+0.03771966`） | **完全接受** | 撤回 $K \neq 2m$ 时的同 $m$ 等幅式；证明逐池精确互补恒等式 $D_{\mathrm{bottom},m}=-\frac{K-m}{m}D_{\mathrm{top},K-m}$（仍推得全部 $1 \le m \le K-1$ 严格为正）；GL64/96 积分（误差 $3.33\times 10^{-16}$）+ 定 $B=2,000,000$ 配对 MC 双路径核验；补全高斯卷积整函数严格对数凹论证、修正 L314 注释，新增 6 组扩展验证。 | `theory-v4/rebuilt-proofs-v4.md` (§1)、`src/finite_n_theory_v4.py`、`results-v4/tables/a1_mirror_counterexample_v4.csv`、`results-v4/tables/a2_universal_6a_extended_v4.csv`、`tests/test_pr4_v4_regressions.py::test_a1_*` |
| **P4-2** | **二、6C(c) 适用范围缺一般奇数 $K$ 一阶项证明，且需区分随机尺度与固定尺度** | 核查 `theory-v3` L359–431 确认 6C(a) 仅证 $K=3,m=1$ 与 $K=2m$，6C(c) 外推缺步 | **完全接受并推进证明** | 在独立同分布随机正尺度下，通过 $P_m(s)=\mathbb{E}_Z[H(F(sZ/\sqrt{L}))]$ 与 $Z\leftrightarrow -Z$ 对称配对，严格证明**全部 $K \ge 3, 1 \le m \le K-1$** 的一阶导数符号律 $\mathrm{sgn}(K-2m)$（14/14 组合解析核验精确匹配）；显式区分随机尺度与固定异方差向量；拆分为 `IVOL vs EW`、`IVOL vs L-REV` 与条件 (H0) `IVOL vs LO-REV-m` 三项独立命题。 | `theory-v4/rebuilt-proofs-v4.md` (§2)、`src/finite_n_theory_v4.py`、`results-v4/tables/a3_prop_6c_general_km_v4.csv`、`tests/test_pr4_v4_regressions.py::test_a2_*` |
| **P4-3** | **三、定理 5 证明边界、数值笔误与相图精度**（L77 $p_5^*, p_{10}^*$ 笔误；$K=2$ 等号次阶项；`4.24147` 标为数值局域化；区分图 2 45 节点与 180 组总表） | 核实 `p*_5=0.38936508`、`p*_10=0.44482325` 为 V3 正文笔误；31,320 点积分全部通过 | **完全接受并完成一般 $K$ 推广** | 证明覆盖全部 $2 \le K \le N-1$ 的精确二项恒等式、全 $K$ 唯一相界 $p^*_{N,K} \in (0,1)$ 及精确无错排尾界下的全 $K$ 严格负 $O(\theta)$ 破平项 $C_1(N,K;p^*_{N,K})<0$（一次性闭合 $K=2$ 等号与任意 $K$ 等号）；修正数值笔误；将 `4.24147` 标为数值局域化估计；保持猜想 5C/5D 降级；重算全部 180 组/31,320 点（最大差 `0.00e+00`），图 2(a) 完整渲染 45 节点零截断并写入单测。 | `theory-v4/rebuilt-proofs-v4.md` (§3)、`theory-v4/counterexamples-and-open-v4.md`、`src/finite_n_theory_v4.py`、`results-v4/tables/b1_general_k_phase_boundaries_v4.csv`、`results-v4/tables/b2_180_phase_recheck_vs_v3_v4.csv`、`src/plots_v4.py`、`tests/test_pr4_v4_regressions.py::test_b1_*` & `test_c3_*` |
| **P4-4** | **四、1.39 倍可复算但解释过度**（共享 $e_b$ 不消分位宽度噪声；D1b 零截断非无噪声证明；80 格共享面板非独立；推荐超几何精确对照） | 复现 V3 中位数 `1.390069` 及 `check_pr4.py` 超几何权重精确匹配 | **完全接受** | 撤下“已剥离全部内层误差”与“真实净展宽 1.39 倍”表述，明确 80 格中位数 `1.356x`（IQR `1.198x–1.518x`）为共享历史面板上的描述性统计量；为 `LO-MOM`/`LO-REV` 全面启用零内层噪声的**精确超几何解析对照**（含平局组均分，小 $N$ 枚举误差 `<1e-14`）；对 `IVOL` 改用 5 独立种子分位区间宽度直接收敛检验（$M_{\mathrm{sub}}\in\{10,50,100,200,500\}$，废除方差相减零截断）。 | `src/exact_bp_signals_v4.py`、`src/run_empirical_kf49_v4.py`、`results-v4/tables/d1_kf49_exact_paired_boot_v4.csv`、`results-v4/tables/d1b_ivol_multiseed_quantile_conv_v4.csv`、`tests/test_pr4_v4_regressions.py::test_d1_*` |
| **P4-5** | **五、跨环境 CSV 解析 $10^{-17}$ 漂移、277 月并列与交易成本归因**（Env A `30/192` vs Env B `29/192`；`vol_floor` 不统一；近零翻转；旧归因混入种子/排序变化） | 复现 277/685 VW 月与 273/685 EW 月精确 3 月平局、近零翻转及 `-0.1089` 非边界残差 | **完全接受** | 引入 64 位精确整数基点信号引擎（$\times 10000$，注入 $\pm 5\times 10^{-16}$ 扰动零变化）；明确主规则 `tie_average` 与敏感性规则 `index_lexicographic`；统一 `vol_floor=1e-4`；精确复现并解释唯一跨 0.04 阈值格（`VW rolling K=25 L=3 LO-MOM`: `tie_avg = -0.039620` 给出 `29/192` vs `lex = -0.040161` 给出 `30/192`）；冻结输入纯净边界开关归因（最大净影响 `0.0258 pp/yr`，解析恒等误差 `1.38e-15`）+ 等频 60 月滚动随机池对照敏感性。 | `src/exact_bp_signals_v4.py`、`src/run_empirical_kf49_v4.py`、`results-v4/tables/d3_kf49_rolling_tc_v4.csv`、`results-v4/tables/d3b_clean_boundary_attribution_v4.csv`、`results-v4/tables/d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv`、`tests/test_pr4_v4_regressions.py::test_c1_*`, `test_c2_*`, `test_c3_*` |
| **P4-6** | **六、V3 协议偏离、数据哈希未断言及 D2 表 5 M2/M3 6 行未复现** | 溯源确认 V3 分批运行 `M0+M1` (`seed=20261321`) 与 `M2+M3` (`seed=20261322`) 导致顺序复跑不一致；核实协议偏离清单 | **完全接受** | 在 Commit 1 独立审计 `protocol-v4/protocol-v3-deviation-audit.md` 完整披露 V3 全部偏离与 D2 根因；在数据载入器加入强制 SHA-256/维度/日期/列序/1bp 网格断言；V4 `D2` 采用场景与角色独立 `SeedSequence([20261421, scenario_id, role_id])`（顺序/反序/单跑逐位一致 `max_diff=0.0`），扩展至 6 场景（补齐 `M1c_Homo_Compound` 与探索性 `M4_Exploratory_FactorAR1_Compound`，后者发现 NW/固定池对 `L-MOM` 覆盖率跌至 `0.67/0.71` 而重选池恢复至 `0.99`）；全程严格执行冻结 `protocol-v4.0.json`，**0 偏离**。 | `protocol-v4/protocol-v4.0.json`、`protocol-v4/data-manifest-v4.json`、`protocol-v4/protocol-v3-deviation-audit.md`、`results-v4/tables/d2_coverage_calibration_v4.csv`、`scripts/verify_v4_consistency.py`、`tests/test_pr4_v4_regressions.py::test_d2_*` |

---

## 逐条详述、实测数值、复现命令与残余限制

### P4-1（对应 REVIEW.md 第一节：定理 6A 镜像反例、严格对数凹来源与 L314 注释）
- **问题确认**：我们在基线 `56b9575` 上独立复核，完全认同评审方在 $N=4, K=3, T=2, L=m=1$ 下指出的反例：`theory-v3` L199 的同 $m$ 等幅式 $\mathbb{E}[D_{\mathrm{LO-REV}, m}] = -\mathbb{E}[D_{\mathrm{LO}, m}]$ 在 $K \neq 2m$ 时为假。
- **数学重建**：
  1. 撤回同 $m$ 等幅声明，证明无成本逐池精确互补恒等式 $D_{\mathrm{bottom}, m} = -\frac{K-m}{m} D_{\mathrm{top}, K-m}$（见 `theory-v4/rebuilt-proofs-v4.md` §1.2）。由此对任意 $1 \le m \le K-1$ 仍有 $\mathbb{E}[D_{\mathrm{bottom}, m}] = -\frac{K-m}{m}\mathbb{E}[D_{\mathrm{top}, K-m}] > 0$；等幅镜像仅在 $K = 2m$ 时成立。
  2. 补全严格性证明：由于高斯核为整函数且 $f_{\bar{r}} = f_\mu * \varphi_{\sigma/\sqrt{T}} \in L^1(\mathbb{R})$，$\ln f_{\bar{r}}$ 不可能在任何非空开区间上退化为仿射函数，故 $f_{\bar{r}}$ 严格对数凹，排除零差异退化（§1.1）。
  3. 修正 `theory-v3` L314 关于异方差斜率的注释：明确指出条件斜率 $\beta_{T,L} = -L/(T-L)$ 与各资产方差 $\sigma_i^2$ 无关，同方差假设的真正作用是保证共同信号噪声尺度 $\tau_{T,L}$ 与资产可交换性（§1.3）。
- **实测证据**：
  - `results-v4/tables/a1_mirror_counterexample_v4.csv`：分段 GL64/96 积分（误差 $3.33\times 10^{-16}$）给出 $\mathbb{E}[D_{\mathrm{top},1}] = -0.1589943$、$\mathbb{E}[D_{\mathrm{bottom},1}] = +0.1967144$、$\mathbb{E}[D_{\mathrm{top},2}] = -0.0983572$，镜像残差 $+0.0377201$（定 $B=2,000,000$ 配对 MC：$+0.0374612 \pm 0.0006342$，$z=-0.41$），精确互补核验项 $+0.0000000$（MC 误差 $< 10^{-18}$）。
  - `results-v4/tables/a2_universal_6a_extended_v4.csv`：6 组扩展场景（平移指数、Gamma(2)、退化零漂移、$L=T-1$、$m=K-1$）全部满足严格 $\mathbb{E}[D_{\mathrm{top},m}] < 0 < \mathbb{E}[D_{\mathrm{bottom},m}]$，互补恒等式最大误差 $1.36 \times 10^{-12}$。
- **验证命令**：`PYTHONPATH=. pytest tests/test_pr4_v4_regressions.py -k test_a1 -v`
- **残余限制**：定理 6A-V4 仍建立在加总筛选与高斯特质冲击下；对厚尾非高斯冲击（如极低自由度 $t$ 分布）及复利筛选的推广仍属开放问题。

### P4-2（对应 REVIEW.md 第二节：定理 6C 一般 $(K, m)$ 证明与随机/固定尺度边界）
- **问题确认**：`theory-v3` 的 6C(a) 仅证明了 $K=3, m=1$ 与偶数 $K=2m$，而 6C(c) 将其外推至一般奇数 $K$ 存在逻辑跳跃，且未严格区分独立随机尺度与固定异方差向量。
- **数学突破**：在独立同分布随机正尺度 $\sigma_1, \dots, \sigma_K \stackrel{\text{i.i.d.}}{\sim} P_\sigma$（$\mathrm{Var}(\sigma)>0$）下，我们利用 Beta 规则化函数 $H(u)$ 与偶密度 $f=F'$ 的 $Z \leftrightarrow -Z$ 对称配对，严格证明了对**全部 $K \ge 3$ 与全部 $1 \le m \le K-1$**：
  $$P'_m(s) = \frac{c_{K,m}}{\sqrt{L}}\mathbb{E}_{Z>0}\!\left[Z f(sZ/\sqrt{L})(u(1-u))^{m-1}(u^{K-2m}-(1-u)^{K-2m})\right],$$
  从而 $\mathrm{sgn}\bigl(\partial_\gamma \mathbb{E}[G_{\mathrm{LO-REV}, m}]|_{\gamma=0}\bigr) = \mathrm{sgn}(K - 2m)$（`theory-v4/rebuilt-proofs-v4.md` §2.1）。同时显式将随机尺度与固定异方差向量分离，并将策略比较拆分为无条件命题 `IVOL vs EW`、`IVOL vs L-REV` 与条件于 `(H0)` 的 `IVOL vs LO-REV-m`（§2.2）。
- **实测证据**：`results-v4/tables/a3_prop_6c_general_km_v4.csv` 在 $K \in \{3, 4, 5, 6\}$ 全部 14 组 $1 \le m \le K-1$ 上实现 `14/14` 精确符号与解析导数吻合（如 $K=5, m=2$ 为 $+45.1703$ bp/unit $\gamma$；$K=6, m=3$ 为 $+0.0000$；$K=6, m=4$ 为 $-45.1703$）。
- **验证命令**：`PYTHONPATH=. pytest tests/test_pr4_v4_regressions.py -k test_a2 -v`
- **残余限制**：该一阶符号律严格成立于独立同分布随机尺度且 $\gamma=0$ 局部邻域；任意固定非随机异方差向量以及大 $|\gamma|$ 远端区间的全局单调性尚未获得无条件解析定理。

### P4-3（对应 REVIEW.md 第三节：定理 5 一般 $K$ 推广、笔误修正与图 2 一致性）
- **问题确认**：确认 `theory-v3` L77 中 $p^*_5, p^*_{10}$ 为正文笔误、$K=2$ 等号处缺 $O(\theta)$ 次阶证明、无错排条件不能误用条件后独立正态、`4.24147` 应标为数值局域化估计、图 2 45 展示节点须与 180 组总表清晰区分。
- **数学突破**：
  1. 证明覆盖**全部 $2 \le K \le N-1$** 的精确二项恒等式 $\frac{C(N,K;p)}{p(1-p)} = \frac{N(N-1)}{K(K-1)}\mathbb{E}[\frac{(K-1-X)_+}{N-1-X}] - 1$ 与全 $K$ 唯一相界 $p^*_{N,K} \in (0, 1)$（`theory-v4/rebuilt-proofs-v4.md` §3.1–3.2）。
  2. 构造无条件分离统计量 $s^2_{K,\mathrm{sep}}$ 并通过 Cauchy–Schwarz 证明错排尾界 $O((1+\theta^2)e^{-\theta^2/8})$，严格确立**全部 $2 \le K \le N-1$** 的一次项系数 $C_1(N,K;p) < 0$，一次性闭合 $K=2$ 与所有中间 $K$ 及 $K=N-1$ 的等号边界（§3.3）。
  3. 修正全部笔误（$p^*_{5,4} = 0.38936508$、$p^*_{10,9} = 0.44482325$）；将 $\hat{\theta}_{\mathrm{tan}}(0.05) \approx 4.24147$ 明确标注为数值局域化估计；保持猜想 5C、5D 为开放猜想（`theory-v4/counterexamples-and-open-v4.md`）。
- **实测证据**：
  - `results-v4/tables/b1_general_k_phase_boundaries_v4.csv`：17 组跨 $(N, K)$ 精确相界，17/17 满足 $C_1 < 0$；`test_b1` 在 $N=3..10$ 全部 $2 \le K \le N-1$ 上用精确 `Fraction` 验证二项恒等式误差为 0。
  - `results-v4/tables/b2_180_phase_recheck_vs_v3_v4.csv`：全部 180 组 / 31,320 点与 V3 逐点完全吻合（`180/180`、`max_abs_diff = 0.00e+00`）。
  - `src/plots_v4.py::plot_fig2` 与 `test_c3`：图 2(a) 采用对数纵轴完整渲染 $p=0.05$ 全部 **45 个节点**（标题明确标注“45 展示节点；总表共 180 组/31,320 点”），自动化单测断言 45/45 节点严格位于视口内且颜色/标记与总表零错配。
- **验证命令**：`PYTHONPATH=. pytest tests/test_pr4_v4_regressions.py -k "test_b1 or test_c3" -v`
- **残余限制**：有限样本穿零次数 $\le 2$（猜想 5C）与 $\hat{\theta}_{\mathrm{tan}}(0.05) \approx 4.24147$ 的全局区间算术认证仍未闭式证明，在论文与附录中均明确保持猜想/数值估计定位。

### P4-4（对应 REVIEW.md 第四节：精确超几何对照、1.39 倍去夸大与 IVOL 五种子收敛）
- **问题确认**：完全认同共享内层抽样无法消除分位区间宽度噪声、方差相减零截断非无噪声证明、80 格共享同一面板非独立观测。
- **V4 改进与实测**：
  1. 在 `src/exact_bp_signals_v4.py` 中实现 `LO-MOM` 与 `LO-REV` 的精确超几何解析对照 `analytical_hypergeom_long_only_mean`（含离散整数基点平局组均分），`test_d1` 在 $N \in \{4,5,6,7\}$ 含频繁平局的全子集枚举上验证误差 `< 1e-14`。
  2. 在 `results-v4/tables/d1_kf49_exact_paired_boot_v4.csv` 中，四类策略中的三类（`L-MOM`、`LO-MOM`、`LO-REV`）在全部 112 格与每次自助抽样中均为**零内层抽样噪声**，`IVOL` 提升至 `M_sub = 100`。80 个主规格单元格（`block_len=12`）宽度比中位数为 **`1.356x`**（IQR `1.198x–1.518x`），正文严格界定为共享面板的描述性统计量。
  3. 在 `results-v4/tables/d1b_ivol_multiseed_quantile_conv_v4.csv` 中，废除方差相减零截断，改用 **5 组独立种子**直接观测 `IVOL`（`KF49_VW, K=15, B=250`）在 $M_{\mathrm{sub}} \in \{10, 50, 100, 200, 500\}$ 上的 95% 分位区间宽度收敛：复利重选宽度从 $M=10$ 的 `1.849 ± 0.163` 收敛至 $M=100$ 的 `1.766 ± 0.115`（与 $M=500$ 的 `1.774 ± 0.140` 高度一致；宽度比 `1.469 ± 0.120` vs `1.483 ± 0.133`）。
- **验证命令**：`PYTHONPATH=. pytest tests/test_pr4_v4_regressions.py -k test_d1 -v`
- **残余限制**：`IVOL` 因权重含非线性随机分母，尚无闭式解析全子集期望，仍依赖 $M_{\mathrm{sub}}=100$ 共享内层蒙特卡洛（已由 5 种子收敛表给出直接量化误差）。

### P4-5（对应 REVIEW.md 第五节：整数基点信号消除跨环境漂移、平局规则与纯净 TC 归因）
- **问题确认**：完全复现并认同 277/685 VW 月与 273/685 EW 月的精确 3 个月信号平局是 Env A (`30/192`) 与 Env B (`29/192`) 分歧的根源，同时确认 V3 存在 `vol_floor` 不统一、旧归因混入对照种子差异及遗漏近零翻转的缺陷。
- **V4 改进与实测**：
  1. `src/exact_bp_signals_v4.py` 将 KF49 收益按精确整数基点 $\times 10000$ 载入并作整数滚动求和，`test_c1` 验证注入 $\pm 5\times 10^{-16}$ 扰动后 100% 逐位不变；全库统一 `vol_floor = 1e-4`；`test_c3` 验证 EP 与对照组在静态池/滚动池、两种平局规则下的 TC 核算微分一致至 `< 1e-14`。
  2. `results-v4/tables/d3c_tie_rule_and_rolling_ctrl_sensitivity_v4.csv` 精确锁定：主规则 `tie_average` 下 `|ΔD_{30-0}| > 0.04` 为 **`29/192`**，敏感性规则 `index_lexicographic` 下为 **`30/192`**，**唯一差异格正是 `KF49_VW, rolling_formation_pseudo_oos, K=25, L=3, LO-MOM`**（2 个截断平局月；`tie_avg = -0.039620` vs `lex = -0.040161`），彻底解释跨环境分歧。V4 统一精确引擎下 0→30 bps 符号翻转数为 `0/192`（原 V3 近零翻转格 `KF49_EW, full_compound, K=10, L=12, L-MOM` 在 V4 为 `-0.001303 -> -0.000176`，$\Delta = +0.001127$，论文与本回复均透明披露）。
  3. `results-v4/tables/d3b_clean_boundary_attribution_v4.csv` 在完全冻结输入下仅开关 `boundary_tc_enabled`：最大纯净边界净影响绝对值为 **`0.0258 pp/yr`**（解析恒等误差 `1.38e-15`）；等频 60 月滚动随机池对照敏感性相对静态对照最大改变 $D_{30}$ 为 `0.0740 pp/yr`。
- **验证命令**：`PYTHONPATH=. pytest tests/test_pr4_v4_regressions.py -k "test_c1 or test_c2 or test_c3" -v`
- **残余限制**：交易成本仅考虑线性双边比例费率（0/10/30 bps），未建模价格冲击与卖空借券费率。

### P4-6（对应 REVIEW.md 第六节：协议零偏离、哈希强制断言与顺序无关 D2 校准）
- **问题确认**：在 Commit 1 独立审计 `protocol-v4/protocol-v3-deviation-audit.md` 中完整溯源并披露 V3 的全部参数偏离以及 D2 表 5 M2/M3 6 行未复现的根因（V3 将 `M0+M1` 与 `M2+M3` 分两进程、分别以 `seed=20261321` 和 `20261322` 运行后合并，导致单进程顺序复跑时 `M2/M3` 随机流状态偏移）。
- **V4 改进与实测**：
  1. `protocol-v4/protocol-v4.0.json` 与 `protocol-v4/data-manifest-v4.json` 在 Commit 1 全部实验启动前冻结；`load_verified_kf49_panels` 强制校验 3 个数据文件 SHA-256、维度、日期与列序（`test_c1` 验证篡改哈希即报错）。
  2. `run_d2_coverage_calibration_v4` 采用按场景编号与角色严格隔离的 `SeedSequence([20261421, scenario_id, role_id])`，`test_d2` 证明正序、反序、单场景运行逐位一致（`max_diff = 0.0`）。
  3. `results-v4/tables/d2_coverage_calibration_v4.csv` 严格按协议预算（`R_cal=100, B_truth=10,000, B_boot=100, M_ctrl_ivol_pt=120, M_ctrl_ivol_boot=25`）完成全部 6 场景 20 行：5 组 i.i.d. 场景下固定池覆盖率 `0.93–0.99`、重选池保守过覆盖 `0.97–1.00`（且真值 $\pm 1.96\mathrm{SE}$ 端点覆盖率完全不变）；新增探索性 `M4_Exploratory_FactorAR1_Compound` 压力测试中，NW 与固定池对 `L-MOM` 发生严重低覆盖（`0.67` 与 `0.71`）、对 `LO-MOM` 低覆盖（`0.85` 与 `0.89`），重选池将其分别稳健修复至 `0.99` 与 `1.00`。
  4. `scripts/verify_v4_consistency.py` 自动化核验协议参数与全部 11 张表、5 张图及论文的 0 偏离、0 占位符与 0 旧版改动。
- **验证命令**：`PYTHONPATH=. pytest -v && PYTHONPATH=. python3 scripts/verify_v4_consistency.py && bash scripts/reproduce_v4.sh --smoke`
- **残余限制**：`D2` 的 `R_cal=100` 决定了单行覆盖率的 Clopper–Pearson 95% 区间宽度约 0.07–0.19（已在表 5 与图 4 中逐行如实呈现，不作过度精确解读）。
