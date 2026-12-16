# 事后资产筛选与量化策略偏差

**当前工作论文：V6。默认分支 `main` 是统一入口。** 本仓库保留各版论文、证明和复现代码。内部复核不等于外部同行评审或已确认首创。

| 从哪里读 | 研究问题 | 文件 |
|---|---|---|
| **V6 · 双层排名的无偏边界** | 独立高斯模型下，对随机化后的筛选政策，什么时候能对新数据表现作精确无偏估计？ | [论文 PDF](v6/PAPER.pdf) · [数学证明](v6/theory/FRONTIER.md) · [复现](v6/README.md) |
| **V5 · 事后筛选的统计推断** | 为什么重选 Bootstrap 的覆盖率可能接近名义值，所估分布却不一致？ | [论文 PDF](v5/PAPER.pdf) · [复现](v5/README.md) |
| **V4 · 偏差方向与行业数据** | 事后选池如何改变相对同池等权的表现？ | [论文 PDF](paper-v4/manuscript-v4.pdf) · [复现](README-REPRODUCE-V4.md) |

V4/V5 的行业组合不包含用于验证个股退市偏差的完整历史成分。V6 的精确边界只在所列模型假设下成立，随机化会改变估计目标，并非对原硬筛选的无偏修复。

[分支与版本地图](docs/RESEARCH-MAP.md) · [V6 内部复核](v6/review/REFEREE.md)

---

## V4 摘要与历史记录

[阅读论文 PDF](paper-v4/manuscript-v4.pdf) · [在线阅读](paper-v4/manuscript-v4.md) · [数学附录](theory-v4/rebuilt-proofs-v4.md) · [证据表](audit/claims-v4.csv) · [复现指南](README-REPRODUCE-V4.md)

如果先用整个样本期的收益挑出赢家，再回到同一时期回测，策略相对池内等权基准的表现会被高估还是低估？本项目把这种回测与从同一总体随机抽取相同数量资产的回测进行比较。

### 主要结果

- **动量和反转的偏差方向可以相反。** 在按全期收益之和选池、同方差独立高斯噪声、独立同分布且对数凹的漂移和零交易成本下，纯多头动量的期望偏差为负，纯多头反转为正。一般情况下，即使持仓数量相同，两者的偏差幅度也会不同。
- **线性动量的偏差取决于高漂移资产占比。** 在两群组高斯模型的高信噪比极限下，每个有限总体规模 N 和入池规模 2 ≤ K < N 都对应一个唯一的临界占比。低于临界值时，信号充分强后偏差为正。达到或超过临界值时，偏差为负。[有限样本相图](results-v4/figures/fig2_finite_n_phase_diagram_v4.png) 展示了数值结果。有限信号下随 K 变化的变号次数上界仍是猜想。
- **行业数据说明了影响的量级及其不确定性。** 在 49 个行业组合的 80 个主配置中，重新选池与固定池的自举区间宽度比中位数为 1.356。各配置共享历史数据。该数字只描述本次实验，不能作为其他回测的通用调整系数。

样本覆盖 1969 年 7 月至 2026 年 10 月。行业面板不能回答真实退市股票缺失造成多大偏差。相关数据条件见[可行性审计](results/tables/rq4_data_feasibility_audit.csv)。

### 核验与使用

- [数据清单](protocol-v4/data-manifest-v4.json)记录样本、行业列序和哈希。原始数据未随仓库分发。按[复现说明](README-REPRODUCE-V4.md)准备环境后，可在独立副本中运行 `PYTHONPATH=. python3 src/fetch_kf49.py` 获取公开数据。数据源可能更新，请先核对版本。完整历史检查需要保留 Git 提交记录。
- [结果表](results-v4/tables/)与[实验方案](protocol-v4/protocol-v4.0.json)可逐项对照。论文第 3.1 节的方差差值展开沿用[标准化变量定义](theory-v3/rebuilt-proofs-v3.md)。使用 Y = √T X 时直接应用表中系数，若按原始样本均值 X 计算方差，须将展开式整体除以 T。该换算不改变符号与临界占比。
- [上轮复审](docs/reviews/pr4/REVIEW.md)与[V4 答复](RESPONSE-V4.md)记录了主要修订。按[分批运行记录](protocol-v4/protocol-v3-deviation-audit.md)用随机种子 20261322 重跑 V3 的 M2、M3，复现了此前存疑的 6 行，数值列最大绝对差小于 10⁻¹²。
- [早期文献初稿](https://github.com/zhoushuming073-cell/survivorship-bias/tree/574fbb0c82272611f4e8fac5359f8b3f6168e476/docs/p0)仅供追溯。引用时请查阅[六项更正](review/corrections.md)和[修订证据矩阵](review/evidence-v3.csv)。

---

<details>
<summary>历史版本说明与早期复现命令（P0–P3）</summary>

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

</details>
