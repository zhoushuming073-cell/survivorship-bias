# 项目执行状态与断点恢复记录（STATUS.md）

- **更新日期**：2026-12-13 UTC
- **当前分支**：`p0-p3/research-execution`（基于 `origin/main` commit `d8353e4` 独立创建；`main` 与 PR #1 分支 `p0/literature-review` commit `574fbb0` 均完整保留未修改）
- **总体状态**：**P0 修订（WP-A）、P1 数学证明（WP-B）、P2 蒙特卡洛模拟与稳健性检验（WP-C）、P3 Kenneth French 49 行业实证与 RQ4 数据审计（WP-D）及最终论文式报告与打包验证均已全部执行完成。**

---

## 一、各阶段完成状态与实际运行记录

| 工作包 | 状态 | 核心产出文件 | 实际运行命令与实测指标 |
|---|---|---|---|
| **WP-A · P0 文献复核与纠错** | ✅ 已完成 | `review/corrections.md`, `review/closest-equivalents.md`, `review/search-log-v2.csv` (28条), `review/evidence-v2.csv` (105条) | 核验 `574fbb0` 基线，公开更正 6 项口径疏漏（`L029`/`L006`/`L032`/`N010`/`N005`/`N001`），新增 9 篇关键文献（`N021`–`N029`）；精读 8、待核 25、背景 54、排除 18 |
| **WP-B · 数学建模、证明与反例** | ✅ 已完成 | `theory/notation-and-assumptions.md`, `theory/proofs.md`, `theory/counterexamples-and-open.md` | 严格证伪 P0 猜想 `P1-MFP`；完成引理 1–2、定理 1、2A、2B、3、4A/4B、5 与命题 6A/6B 证明；梳理 5 项已证反例与 4 项开放问题 |
| **预注册协议与不变性单测** | ✅ 已完成 | `protocol/experiment-protocol-v1.0.md`, `protocol/changelog.md`, `tests/test_*.py` | `PYTHONPATH=. pytest -v` → **12/12 PASSED（7.32s）**；发现并修正固定阈值面板条件化偏差（定理 4B，`v1.0.1`） |
| **WP-C · 主蒙特卡洛与压力测试** | ✅ 已完成 | `results/tables/mc_*.csv` (10张表), `results/logs/mc_run_1.0-main.json` | E1（210行，77/77=**100% 理论容忍度通过**）、E1b（30行）、E1c（18行）、E2（156行，100% `L-MOM<0` & `IVOL<0`）、E3（169行，双穿零校验）、E4（540策略行+594翻转行）、S1–S5 压力测试（96行）、独立种子 `20261299` 复核（11行）、失效猜想归档表；E4+S1–S5+Seed 阶段实测 **158.01s**（优化 `O(1)` 累和滑窗后） |
| **WP-D · Kenneth French 49 行业验证 + RQ4 审计** | ✅ 已完成 | `results/data_manifest.json`, `results/tables/emp_kf49_*.csv` (3张表), `results/tables/rq4_data_feasibility_audit.csv`, `results/logs/empirical_kf49_run.json` | 在线拉取官方 ZIP（490,180 bytes，SHA-256 `13935b0f...`，202610 CRSP 构建，平衡期 `1969-07..2026-10` 共 688 月），完成 VW/EW × 4 子期 × 2,000 随机抽池 + 形成期 OOS 对照（1,080+768+140 行），实测 **395.37s** |
| **图表生成与端到端一致性核验** | ✅ 已完成 | `results/figures/fig1..fig6.png` | `PYTHONPATH=. python3 -m src.plots --results-dir results` & `scripts/verify_consistency.py --results-dir results` → **ALL CONSISTENCY CHECKS PASSED**，全部 6 张图已逐张人工视觉检视 |
| **最终报告与合规归档** | ✅ 已完成 | `DECISION.md`, `REPORT.md`, `README.md`, `STATUS.md`, 合规 `.tar.gz` 归档 | 零受限原始数据、零版权 PDF 混入仓库与归档 |

---

## 二、未获取材料与客观外部受限项（如实记录）

1. **商业出版商付费墙 / 扫描件 / 平台拦截（影响 WP-A 4 篇优先补核文献）**：
   - `L032`（*JPM* 2009 期刊版, `10.3905/jpm.2009.36.1.121`）：已精读 2008 arXiv 预印本全文并核验 JPM 摘要，期刊版 PDF 受付费墙限制（`待核`）。
   - `L011`（ter Horst et al. 2001, *JEF* 8(4):345–374）：Tilburg 机构库 PDF 仅封面有文本层，第 2–30 页为图像扫描无文本层（`待核`）。
   - `N003`（Eisdorfer 2008, *JFM*）：Elsevier 付费墙受限，经多篇开放后续文核实核心结论（`待核`）。
   - `L034`（Chen 2025, SSRN 5719682）：SSRN 反爬拦截且外部搜索零命中（`待核`）。
   - `N021`（Lo & MacKinlay 1990a）、`N022`（Conrad & Kaul 1998）：开放扫描 PDF 无文本层，按严格口径降标为 `待核`（核心公式经 `N023` 与公开摘录核实）。
   - 中文付费库（CNKI/万方/维普）：无直连权限，中文文献覆盖存在缺口。
2. **商业金融数据库缺口（影响 RQ4）**：
   - 本环境无机构 WRDS/CRSP + Compustat 订阅；未购买或虚构真实个股/基金幸存者偏差实证，已严格通过 `results/tables/rq4_data_feasibility_audit.csv` 完成数据可行性审计并暂缓 RQ4。

---

## 三、断点续做与独立复现恢复命令

若后续环境中断或需从任意阶段断点重跑，可直接执行以下命令（均使用确定性随机种子 `seed_main=20261213`, `seed_replication=20261299`）：

```bash
# 1. 运行全部 12 项不变性/无前视单元测试（约 7s）
PYTHONPATH=. pytest -v

# 2. 缩小版端到端冒烟复现（输出至独立 results_smoke/，约 45s，不覆盖 results/）
bash scripts/reproduce_all.sh --smoke

# 3. 蒙特卡洛支持按阶段断点续跑（可选 e1,e1b,e1c,e2,e3,e4,stress,rep 或 all）
PYTHONPATH=. python3 -m src.run_mc --config configs/exp_main_v1.yaml --stages e4,stress,rep

# 4. 单独重跑 Kenneth French 49 行业实证（自动复用 data/raw/ 缓存或重新在线拉取校验）
PYTHONPATH=. python3 -m src.run_empirical_kf49 --config configs/exp_empirical_kf49.yaml

# 5. 重新出图与端到端一致性自动审计
PYTHONPATH=. python3 -m src.plots --results-dir results
PYTHONPATH=. python3 scripts/verify_consistency.py --results-dir results

# 6. 生成不含受限数据/PDF 的可分发归档
python3 scripts/make_archive.py --output survivorship-bias-p0-p3-archive.tar.gz
```
