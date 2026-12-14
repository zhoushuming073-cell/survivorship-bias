# 研究工程执行状态总清单（`STATUS-V2.md`）

- **工作分支**：`research/finite-sample-audit`（基线提交：PR #2 `94f69daff54e07297ae0725b4c7aa5952957f21a`，原 `results/`、`theory/`、`protocol/`、`DECISION.md`、`REPORT.md` 零改动完整保留）
- **生成时间 (UTC)**：2026-12-14
- **环境锁文件**：[`protocol-v2/requirements-lock.txt`](protocol-v2/requirements-lock.txt)
- **硬件与基线哈希快照**：[`results-v2/logs/env_and_baseline_snapshot.json`](results-v2/logs/env_and_baseline_snapshot.json)

---

## 一、五大工作包完成矩阵

| 工作包 | 核心交付物 | 实际执行状态 | 关键核验指标 |
|---|---|---|---|
| **WP-A：独立复现与质量审计** | `audit/replication-diff.csv`, `audit/claims.csv`, `src/reference_slow.py`, `tests/test_audit_reference.py`, `protocol-v2/experiment-protocol-v2.0.md`, `protocol-v2/changelog-v2.md`, `results-v2/replication/` | **已完成** | 12/14 原表逐比特一致（`0.00e+00`）；捕获 `mc_e2`/`mc_e3` 312/338 处 `TO` NaN 掩码漂移；独立慢速参考 + 全量 $\binom{N}{K}$ 枚举测试 10/10 通过；登记审计 15 项核心主张 |
| **WP-B：数学定理重建与反例** | `theory-v2/rebuilt-proofs.md`, `theory-v2/counterexamples-and-open-v2.md` | **已完成** | 拆分定理 2A-i/ii 并构造指数漂移 EMG 反例 1B；给出定理 4A/4B 精确 $N=3$ 手算例；以两资产交换耦合补证带 `vol_floor` 的命题 6B-V2 并分立命题 6C |
| **WP-C：有限 $N$ 双穿零与多头迁移** | `src/finite_n_exact.py`, `src/run_finite_n_study.py`, `configs/exp_finite_n_v2.yaml`, `tests/test_finite_n_and_e3_v2.py`, `scripts/verify_consistency.py`（升级 E3 有序 $K$ 校验）, `results-v2/tables/c1`–`c6` | **已完成** | 18 个临界点与 50 位 `mpmath` 交叉核验最大差 `1.36e-12`（18/18 通过）；定理 5B 标度律 $N=500$ 精度 `99.72%`；独立自适应 MC 精确分辨 $N=100, T=12$ 的 $K=98\to 99$（`+0.0250 -> -0.0082 bp`）与 $N=50$ 消失；新证定理 6A-General 并 63/63 核验通过 |
| **WP-D：49 行业重估与复利扩展** | `src/run_empirical_kf49_v2.py`, `results-v2/tables/d1`–`d5`, `results-v2/figures/fig1`–`fig4` | **已完成** | 纠正 PR #2 Holm 零显著错误（实有 35 行组内、3 行 900 项全局 Holm 显著）；Tier 3 面板重选池 95% CI 中位放大 `1.45×` 且 0/80 排除零；D3 已知真值校准覆盖率 Tier 2 `91%–94%` vs Tier 3 `100%`；D4 共同 358 月四模式配对对照 576 行；D5 合法有界对数正态模型 72 行（复利 vs 加总 `IVOL` 符号翻转 `-1.10%` vs `+0.69%`） |
| **WP-E：查重、候选论文与交付** | `audit/dedup-v2.md`, `review/evidence-v3.csv`, `paper/manuscript.md`, `paper/generate_tables_v2.py`, `paper/build_paper_pdf.py`, `paper/manuscript.pdf`, `DECISION-V2.md`, `README-REPRODUCE.md`, `scripts/reproduce_v2.sh`, `scripts/verify_v2_consistency.py` | **已完成** | 增补 5 篇选择后推断与回填文献（`N029`–`N033`，总库 110 条）；渲染中文学术 PDF 并目视核验；全量测试 + 干净烟雾验收 + 一致性脚本全通过 |

---

## 二、单元测试与验证结果汇总

- **全量单元测试**：`PYTHONPATH=. pytest -v` — 29/29 通过（涵盖原测试、WP-A 慢速参考与全量枚举测试、WP-B/C 有限 $N$ / `mpmath` / EMG 反例 / 定理 6A-General / 升级版 E3 有序 $K$ 测试）。
- **自动化一致性审计**：`PYTHONPATH=. python3 scripts/verify_v2_consistency.py` — 校验全部 40 项必需交付文件、`audit/claims.csv`、`audit/replication-diff.csv`、50 位 `mpmath` 容限、Holm 审计计数与 PDF 文件完整性。
- **干净环境烟雾验收**：`bash scripts/reproduce_v2.sh --smoke` — 独立输出至临时目录 `results-v2_smoke/` 后验证并自动清理，退出码 0。

---

## 三、明确列出的未运行/外部受限项目

1. **RQ4 真实个股/基金点时退市数据库实证**：无 WRDS/CRSP 或 Lipper/TASS 机构访问权限，未运行，维持暂缓状态。
2. **付费墙文献原版全文**：`L032`（*JPM* 2009 正式印刷版）、`L011`（2001 *JEF*）、`N003`、`L034` 及中文 CNKI 付费库因访问受限未获全文，已在 `audit/dedup-v2.md` 与 `review/evidence-v3.csv` 中保留 `待核`。
3. **$T \ge 3$ 一般 $K$ 纯多头 `LO-m` 严格解析证明**：尚未获得闭合解析证明，作为开放问题 OP-1 明确保留。
