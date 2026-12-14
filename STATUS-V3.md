# 研究执行状态与交付清单（STATUS-V3.md）

**分支**：`research/pr3-major-revision`（基于 PR #3 固定提交 `b445a6c2f42afc687ad469952bead053b88e1be0`）
**审稿参照**：`origin/main` 提交 `9b28d631cdf221faeef79218b9bb76ce4c0d4533`
**总体状态**：全部工作包（WP-A 至 WP-E）已执行完毕，全量与干净 Smoke 复现通过，原版成果完整保留未覆盖。

## 1. 数据版本与散列核验
本地 Kenneth French 49 Industry Portfolios 原始与处理文件与 PR #2 / PR #3 完全一致（SHA-256 核验通过）：
- `data/raw/49_Industry_Portfolios_CSV.zip`: `13935b0f6e099f8c37561e111a9c4c4e8658b9be53e52db540f96ff3c8c1522e`
- `data/processed/kf49_vw_monthly.csv`: `e28b6bd8d3a5f5c566b1c7b709aaae08990a3a25d277296805934088e6e757db`
- `data/processed/kf49_ew_monthly.csv`: `88451aa389d0e5f3ab687dbbee29a2fd1a7e8ea97225cd8602dc3793a861273c`

## 2. 执行日志与计算指标摘要
| 模块 | 脚本 | 关键规模与数值精度 | 状态 |
|---|---|---|---|
| 先写后修回归测试 | `tests/test_pr3_revision_regressions.py` | R1 精确分数、R2 11/40 旧冲突+0/180 新冲突、R4 `arcsin` & 通用 6A、R5 精确全子集恒等式、R6 6 组手算跨窗 TC | **PASS** |
| WP-A/B/C 全量运行 | `src/run_phase_diagram_v3.py` | 180 组全 $K$ 穷举（31,320 点，max quad err `5.20e-12`）；50 位 `mpmath` 最大差 `1.78e-14`；固定 $B=200,000$ MC；19/19 通用 6A/6C 核验通过 | **PASS (80.8s)** |
| WP-D1 配对自举分解 | `src/run_empirical_kf49_v3.py --stages d1` | 112 行配对 CRN 面板自举 + 26 行 $M_{\mathrm{sub}}\in\{10,50,200,\text{exact}\}$ 收敛扫描；净展宽中位数 `1.39x` | **PASS (452.9s)** |
| WP-D2 覆盖率校准 V3 | `src/run_empirical_kf49_v3.py` (parallel D2) | 4 个 DGP（含 `compound` 与 `IVOL`），10 组配置，$R_{\mathrm{cal}}=100, B_{\mathrm{truth}}=10,000$，附 Clopper–Pearson 95% CI | **PASS** |
| WP-D3 统一坐标跨窗 TC | `src/run_empirical_kf49_v3.py --stages d3` | 精确对齐旧 D4 全部 192 组配置（576 行），跨 5 个 60 月边界追踪全 49 行业漂移持仓；29/192 超 `0.04 pp/yr` | **PASS (189.5s)** |
| WP-D4 对数正态扩展 | `src/run_empirical_kf49_v3.py --stages d4` | 32 行，严格分列等算术均值（Jensen 拖累）与等对数均值（凸性抬升），$B=4,000$ | **PASS (20.0s)** |
| V3 制图、表与 PDF | `src/plots_v3.py`, `paper-v3/generate_tables_v3.py`, `paper-v3/build_paper_v3_pdf.py` | 4 张 300 dpi 出版图（均经视觉审查无遮挡）、`tables_v3.md`、`manuscript-v3.md` & `manuscript-v3.pdf` | **PASS** |

## 3. 未运行 / 未闭合事项诚实记录
- **未闭合证明**：猜想 5C（联合 $(N,\theta)$ Gamma 标度律一致余项）、猜想 5D（$\theta_{\mathrm{crit}}$ 关于 $\theta$ 的全局唯一性）、异方差下 `IVOL vs LO-REV` 零斜率起点差距条件 (H0)——均已在正文、摘要、图题与 `theory-v3/counterexamples-and-open-v3.md` 中同步降级。
- **数据局限**：无付费 CRSP 个股退市数据库权限；KF49 实证严格限定为存续行业组合上的事后赢家筛选对照试验。
