# 可复现研究工程说明（`README-REPRODUCE.md`）

本说明提供第二轮完整研究工程（`research/finite-sample-audit`，基于 PR #2 提交 `94f69daff54e07297ae0725b4c7aa5952957f21a`）的**环境锁定、数据校验、逐步恢复与一键复现指南**。上一轮所有原始成果（`results/`、`theory/`、`protocol/`、`DECISION.md`、`REPORT.md`）均保持原样不动。

---

## 1. 计算环境与依赖锁定

- **参考硬件与系统**：Ubuntu 24.04 Linux x86_64，2 vCPU Intel Xeon 2.30 GHz，7.8 GB RAM（完整快照见 [`results-v2/logs/env_and_baseline_snapshot.json`](results-v2/logs/env_and_baseline_snapshot.json)）。
- **核心软件版本**（完整锁文件见 [`protocol-v2/requirements-lock.txt`](protocol-v2/requirements-lock.txt)）：
  - `Python 3.12.16`
  - `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `pyyaml`, `pytest 9.2.0`
  - 新增高精度与 PDF 排版依赖：`mpmath 1.4.1`, `weasyprint 70.0`, `markdown`
  - 中文字体：`Noto Serif CJK SC` 与 `Noto Sans CJK SC`（用于出版级中文图表与 `paper/manuscript.pdf` 渲染）。

```bash
pip install -r protocol-v2/requirements-lock.txt
```

---

## 2. 随机种子与数据哈希登记

| 模块 | 随机种子 | 对应配置 / 脚本 | 说明 |
|---|---|---|---|
| PR #2 基线复核（MC） | `20261214` / `20261299` | `configs/exp_main_v1.yaml` | 独立重跑至 `results-v2/replication/tables/`，12/14 表逐比特一致，2 表记录 `TO` 掩码差异于 `audit/replication-diff.csv` |
| PR #2 基线复核（KF49） | `20261213` | `configs/exp_empirical_kf49.yaml` | 3/3 表逐比特一致（`0.00e+00`） |
| WP-C 有限 $N$ 与 `LO-MOM` | `20261241`（及偏移 `+101`, `+202`） | `configs/exp_finite_n_v2.yaml` / `src/run_finite_n_study.py` | 独立新种子，与 PR #2 完全隔离 |
| WP-D 49 行业重估与扩展 | `20261273`, `20261279`, `20261283`, `20261289` | `src/run_empirical_kf49_v2.py` | 分别用于 D2 三层不确定性、D3 覆盖率校准、D4 四模式配对比较、D5 有界复利扩展 |

- **公开数据源 SHA-256 核验**：
  - Kenneth French 49 Industry Portfolios ZIP (`https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/49_Industry_Portfolios_CSV.zip`)
  - 实测 SHA-256：`13935b0f6e099f8c37561e111a9c4c4e8658b9be53e52db540f96ff3c8c1522e`（与 PR #2 `results/data_manifest.json` 逐字符完全一致；原始下载缓存 `data/raw/` 与 `data/processed/` 均已被 `.gitignore` 排除，不提交大文件与外部原始包）。

---

## 3. 一键复现与烟雾验收命令

```bash
# 快速干净环境独立烟雾验收（运行全部 pytest + WP-C/D 烟雾流程 + 一致性审计 + PDF 构建，约 30 秒）
bash scripts/reproduce_v2.sh --smoke

# 全量复现本轮所有表格、图表、一致性校验与渲染版 PDF（约 7–8 分钟）
bash scripts/reproduce_v2.sh --full
```

---

## 4. 分阶段逐步恢复命令

1. **运行全部单元测试与独立慢速参考差分测试（WP-A.2 / WP-B / WP-C）**：
   ```bash
   PYTHONPATH=. pytest -v
   ```
2. **独立复现 PR #2 全部 14 张主表并生成 `audit/replication-diff.csv`（WP-A.1）**：
   ```bash
   PYTHONPATH=. python3 -u scripts/run_v2_replication.py
   ```
3. **运行 WP-C 有限 $N$ 一维精确积分、50 位 `mpmath` 交叉核验、固定 $r$ 消失边界、自适应 MC 与 `LO-MOM` 迁移**：
   ```bash
   PYTHONPATH=. python3 -u -m src.run_finite_n_study --config configs/exp_finite_n_v2.yaml --out-dir results-v2/tables
   ```
4. **运行 WP-D Kenneth French 49 行业 Holm 审计、三层不确定性、覆盖率校准、四模式配对对照与有界对数正态复利扩展**：
   ```bash
   PYTHONPATH=. python3 -u -m src.run_empirical_kf49_v2 --out-dir results-v2/tables
   ```
5. **生成本轮 4 张出版级中文图表（`results-v2/figures/`）**：
   ```bash
   PYTHONPATH=. python3 -u -m src.plots_v2
   ```
6. **编译候选学术论文渲染版 PDF（`paper/manuscript.pdf`）并执行全量数字一致性校验**：
   ```bash
   PYTHONPATH=. python3 -u paper/build_paper_pdf.py
   PYTHONPATH=. python3 -u scripts/verify_v2_consistency.py
   ```

---

## 5. 明确列出的未运行/受限项目

- **RQ4 真实个股/基金点时面板（含退市收益 `DLRET`）**：本环境未连接付费 WRDS/CRSP 或 Lipper/TASS 机构数据库，未执行真实退市市场实证（仍维持暂缓与 `results/tables/rq4_data_feasibility_audit.csv` 边界）。
- **付费墙文献全文 PDF**：`L032`（*JPM* 2009 正式期刊印刷版）、`L011`（2001 *JEF*）、`N003`、`L034` 及中文 CNKI 付费库仍未获可检索全文，已在 `audit/dedup-v2.md` 与 `review/evidence-v3.csv` 中诚实标注 `待核`。
