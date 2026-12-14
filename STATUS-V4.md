# V4 研究工程执行状态账本（STATUS-V4.md）

- **交付分支**：`research/pr4-reproducible-v4`
- **只读基线提交**：`56b95758e3ac54b6c011bddc80c05cca8ec0ccde`（`research/pr3-major-revision`，全部旧版目录零修改）
- **评审参考提交**：`a3d0d9699c7a6caad637bccc356255449d98d4c9`（`origin/main`）
- **协议一致性**：严格遵循 `protocol-v4/protocol-v4.0.json`，**协议与执行偏离数 = 0**

## 分阶段提交清单
1. **Commit 1 (`03dae7c`) — 预实验冻结与 V3 偏差审计**：冻结 `protocol-v4/protocol-v4.0.json`、`data-manifest-v4.json`、`experiment-protocol-v4.0.md`、`protocol-v3-deviation-audit.md`、`v3-baseline-audit.txt`、`requirements-lock.txt`、`RESPONSE-V4.md` 初稿及 7 项红灯回归测试。
2. **Commit 2 (`283b9fb`) — Part A & Part B 理论重建与全 K 相图核验**：交付 `theory-v4/rebuilt-proofs-v4.md`、`counterexamples-and-open-v4.md`、`src/finite_n_theory_v4.py`、`src/run_phase_diagram_v4.py` 及表 `a1..b2`（31,320 点最大差 `0.00e+00`）。
3. **Commit 3 (`59bf1fa`) — Part C & Part D 精确基点与解析对照实证**：交付 `src/exact_bp_signals_v4.py`、`src/run_empirical_kf49_v4.py`、`src/plots_v4.py`、表 `d1, d1b, d2, d3, d3b, d3c` 及 5 张视觉审核通过的出版级图表（`results-v4/figures/fig1..fig5`），8/8 V4 回归测试全部绿灯。
4. **Commit 4 (本提交) — Part E 论文 V4、完整回复与跨环境复现封装**：交付 `paper-v4/manuscript-v4.md`、`manuscript-v4.pdf`、`tables_v4.md`、`generate_tables_v4.py`、`build_paper_v4_pdf.py`、完结版 `RESPONSE-V4.md`、`DECISION-V4.md`、`STATUS-V4.md`、`README-REPRODUCE-V4.md`、`audit/claims-v4.csv`、`scripts/reproduce_v4.sh` 与 `scripts/verify_v4_consistency.py`。

## 全量产出验收矩阵

| 模块 | 核心产出文件 | 行数 / 规格 | 核心验收指标 | 状态 |
|---|---|---|---|---|
| Part A1 | `results-v4/tables/a1_mirror_counterexample_v4.csv` | 5 行（GL64/96 + B=2,000,000） | `sum=+0.0377201`, GL err `3.33e-16`, comp err `0.0` | 完成 |
| Part A1 | `results-v4/tables/a2_universal_6a_extended_v4.csv` | 6 组扩展场景（B=50,000） | 6/6 `top<0 & bot>0`, comp err $\le 1.36\times 10^{-12}$ | 完成 |
| Part A2 | `results-v4/tables/a3_prop_6c_general_km_v4.csv` | 14 行（$K=3..6$, 全 $m$） | 14/14 精确匹配 $\mathrm{sgn}(K-2m)$ | 完成 |
| Part B1 | `results-v4/tables/b1_general_k_phase_boundaries_v4.csv` | 17 行（$N=3..100$, 一般 $K$） | 17/17 `C1 < 0`, 精确修正 $p^*_{5,4}, p^*_{10,9}$ | 完成 |
| Part B2 | `results-v4/tables/b2_180_phase_recheck_vs_v3_v4.csv` | 180 组 / 31,320 点 | `180/180` 匹配 V3, max diff `0.00e+00` | 完成 |
| Part D1 | `results-v4/tables/d1_kf49_exact_paired_boot_v4.csv` | 112 行（80 主格 + 32 块长） | 3 策略零内层噪声；80 格中位比 `1.356x` | 完成 |
| Part D1b | `results-v4/tables/d1b_ivol_multiseed_quantile_conv_v4.csv` | 10 行（5 种子 $\times$ 5 档 $M_{\mathrm{sub}}$） | 直接分位收敛证实 $M=100$ 稳定 | 完成 |
| Part D2 | `results-v4/tables/d2_coverage_calibration_v4.csv` | 20 行（6 场景含 M1c, M4） | 顺序无关 `max_diff=0.0`; M4 揭示 `0.67/0.71 -> 0.99` | 完成 |
| Part C | `results-v4/tables/d3*.csv` (`d3`, `d3b`, `d3c`) | 576 / 48 / 192 行 | `29/192` (`tie_avg`) vs `30/192` (`lex`); 边界恒等 err `1.38e-15` | 完成 |
| 图表与论文 | `results-v4/figures/*.png` + `paper-v4/manuscript-v4.pdf` | 5 张 300dpi PNG + 完整 PDF | 0 原始 LaTeX 泄漏、0 审稿行话、Fig 2 45 节点零截断 | 完成 |
