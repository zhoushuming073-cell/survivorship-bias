# Survivorship Bias & Ex-Post Selection Research

**幸存者偏差、事后资产筛选与量化投资策略的有效性研究**

*Ex-Post Asset Selection, Survivorship Bias, and the Relative Validity of Quantitative Investment Strategies*

![Stage](https://img.shields.io/badge/Stage-P0--P3%20Completed-brightgreen)
![Tests](https://img.shields.io/badge/Invariants%20%26%20Tests-12%2F12%20Passing-brightgreen)
![RQ4](https://img.shields.io/badge/RQ4%20Real%20Survivorship-Data%20Audit%20Only%20(No%20CRSP)-orange)

---

## 一、唯一研究主线与统一估计口径

本项目围绕以下唯一核心问题展开系统的文献复核（P0 修订）、数学建模与定理证明（P1）、预注册蒙特卡洛模拟与压力测试（P2）以及公开金融数据验证（P3）：

> **若资产池由全期收益事后选出（Ex-Post Selection），而策略调仓规则严格只使用历史可得信息，策略相对同池、同频再平衡等权基准（$1/K$）的超额收益差 $D_s$ 如何改变？在何种数学条件下影响为零、为正或为负？非镜像策略的相对排序何时发生严格翻转？**

统一衡量口径（详见 [`theory/notation-and-assumptions.md`](theory/notation-and-assumptions.md) 与 [`protocol/experiment-protocol-v1.0.md`](protocol/experiment-protocol-v1.0.md)）：
- 单池主动收益：$G_s(U) := \frac{1}{T-L}\sum_{t=L+1}^{T}\big(R_{s,t}(U) - \bar{R}_{\text{EW},t}(U)\big)$（逐期简单收益差之算术均值）；
- 配对相对偏差：$D_s := G_s(U_{EP}) - G_s(U_{\text{ctrl}})$，每次实现完整保存四格汇总（事后池策略 $A$、事后池等权 $B$、对照池策略 $C$、对照池等权 $D$）；
- 严格区分三类现象：相对偏差符号 $\mathrm{sign}(\mathbb{E}[D_s])$、单策略相对等权变号（$G_s(U_{EP}) \cdot G_s(U_{\text{ctrl}}) < 0$）以及两策略**严格排序翻转**（$\Delta_{12}(U_{EP}) \cdot \Delta_{12}(U_{\text{ctrl}}) < 0$，打平另列，并严格区隔机械镜像对 `L-MOM vs L-REV` 与非镜像策略对 `LO-MOM/LO-REV/LO-TOPQ/POS-MOM vs IVOL`）。

---

## 二、核心交付文档导航

| 交付文件 / 目录 | 内容定位 |
|---|---|
| [`DECISION.md`](DECISION.md) | **一页中文决策结论**：原猜想成立/证伪/未知清单、最接近已有研究、真正学术增量、最强反例、核心局限与唯一下一步建议 |
| [`REPORT.md`](REPORT.md) | **完整中文论文式研究报告**：含摘要、文献定位、模型、定理、蒙特卡洛、Kenneth French 49 行业实证、RQ4 可行性边界及可核验参考文献（逐项标注证据类型） |
| [`STATUS.md`](STATUS.md) | **阶段执行状态与断点恢复手册**：实际运行命令、耗时、校验通过记录、受限文献/数据缺口与快速恢复方式 |
| [`review/`](review/) | **工作包 A（P0 修订与定向查重）**：`corrections.md`（6 项 P0 公开纠错）、`closest-equivalents.md`、`search-log-v2.csv`（28 条）、`evidence-v2.csv`（105 条） |
| [`theory/`](theory/) | **工作包 B（数学推导与证明）**：`notation-and-assumptions.md`、`proofs.md`（引理 1–2、定理 1–5、命题 6A–6B）、`counterexamples-and-open.md`（5 个已证反例 + 4 项开放问题） |
| [`protocol/`](protocol/) | **预注册实验协议与变更记录**：`experiment-protocol-v1.0.md`、`changelog.md`（含 `P1-MFP` 证伪与定理 4B 面板条件化发现记录） |
| [`configs/`](configs/) | **版本化实验参数**：`exp_main_v1.yaml`、`exp_stress_v1.yaml`、`exp_empirical_kf49.yaml`、`exp_smoke.yaml`、`exp_empirical_kf49_smoke.yaml` |
| [`src/`](src/) & [`tests/`](tests/) | **可复现研究代码与 12 项不变性/无前视/管道单元测试**（含 `theory_exact.py`, `dgp.py`, `selection.py`, `strategies.py`, `metrics.py`, `run_mc.py`, `fetch_kf49.py`, `run_empirical_kf49.py`, `plots.py`） |
| [`results/`](results/) | **可追溯实验产出**：`tables/*.csv`（含主理论校验、多期翻转、S1–S5 压力测试、独立种子复核、失效猜想归档、KF49 实证与 RQ4 审计表）、`figures/fig1..fig6.png`、`logs/*.json`、`data_manifest.json` |
| [`scripts/`](scripts/) | **一键复现与核验脚本**：`reproduce_all.sh`、`verify_consistency.py`、`make_archive.py` |

> **版本与分支说明**：本分支（`p0-p3/research-execution`）在保留 `main` 与 PR #1（`p0/literature-review`, commit `574fbb0c82272611f4e8fac5359f8b3f6168e476`）原貌的前提下独立推进，未覆盖或合并历史提交。

---

## 三、环境依赖与一键复现

### 3.1 环境安装（Python 3.12）

```bash
pip install -r requirements.txt
```

核心依赖：`numpy`, `scipy`, `pandas`, `matplotlib`, `PyYAML`, `pytest`（若需中文图例清晰渲染，Linux 环境建议安装 `fonts-noto-cjk` 或 `fonts-wqy-zenhei`）。

### 3.2 运行 12 项必做不变性与无前视单元测试

```bash
PYTHONPATH=. pytest -v
```

涵盖：$K=N$ 恒零校验、同池等权基准恒零校验、双随机对照零期望校验、固定池反事实未来扰动零策略前视校验、事后选池信息泄漏独立检出、定理 1–4 & 命题 6A 精确理论-模拟一致性校验、KF49 缺失码解析与 Newey-West / Holm-Bonferroni 检验。

### 3.3 缩小版端到端冒烟复现（输出至独立目录 `results_smoke/`，不覆盖 `results/`）

```bash
bash scripts/reproduce_all.sh --smoke
```

### 3.4 完整预注册实验复现（写入 `results/`）

```bash
bash scripts/reproduce_all.sh --full
```

或分步执行：

```bash
# 1. 预注册蒙特卡洛主实验 + S1-S5 压力测试 + 独立种子复核
PYTHONPATH=. python3 -m src.run_mc --config configs/exp_main_v1.yaml

# 2. Kenneth French 49 行业官方数据在线获取、SHA-256 校验与实证分析
PYTHONPATH=. python3 -m src.run_empirical_kf49 --config configs/exp_empirical_kf49.yaml

# 3. 生成全部 6 张论文主图
PYTHONPATH=. python3 -m src.plots --results-dir results

# 4. 自动化端到端表-图-日志一致性核验
PYTHONPATH=. python3 scripts/verify_consistency.py --results-dir results
```

### 3.5 生成合规可分发压缩归档（自动排除 `data/`、原始压缩包与 PDF）

```bash
python3 scripts/make_archive.py --output survivorship-bias-p0-p3-archive.tar.gz
```

---

## 四、数据许可、合规与范围边界

1. **禁止再分发受限材料**：`.gitignore` 与 `scripts/make_archive.py` 严格排除 `data/raw/`、`data/processed/`、`*.pdf` 与 `*.zip`。仓库仅保存 Kenneth French 49 行业官方 URL、下载时间、CRSP 数据版本标识、SHA-256 校验和及清洗统计于 [`results/data_manifest.json`](results/data_manifest.json)；复现时由 `src/fetch_kf49.py` 自动从 Kenneth French Data Library 公开地址拉取并校验。
2. **实证范围声明**：工作包 D 采用 Kenneth French 49 行业平衡月度组合（1969-07 至今）**仅用于检验事后选择（Ex-Post Selection）机制**，绝不冒充真实个股或公募基金幸存者偏差。
3. **RQ4（真实股票/基金幸存者偏差）现状**：本轮未购买或连接机构级 CRSP/WRDS 商业数据库，因此对 RQ4 严格执行结构化数据可行性审计（详见 [`results/tables/rq4_data_feasibility_audit.csv`](results/tables/rq4_data_feasibility_audit.csv)），绝不使用 Yahoo Finance 等免费现存列表宣称“无幸存者偏差实证”。
