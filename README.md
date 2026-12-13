# Survivorship Bias Research

**幸存者偏差与量化投资策略的有效性研究**

*Survivorship Bias and the Validity of Quantitative Investment Strategies*

![Status](https://img.shields.io/badge/Status-Exploratory%20Research-blue)
![Market](https://img.shields.io/badge/Market-US%20Equities%20%26%20Funds-lightgrey)

## Research Overview

An empirical and theoretical investigation of survivorship bias, ex-post asset selection, and their effects on quantitative strategy performance and backtesting validity.

本项目从数学、统计学与金融计量经济学的角度，研究幸存者偏差及事后资产筛选对资产收益统计特征、时间依赖结构、动态配置策略绩效与回测可信度的影响。初期关注美股及基金，具体研究对象由文献与数据可行性决定。

核心候选问题：即使动态调仓规则仅使用历史决策时点已知信息，且策略与基准使用同一资产池，事后确定资产池是否仍会扭曲策略相对基准的增量收益与策略排名？

## Research Questions

- RQ1: 生存选择及事后绩效筛选分别如何改变资产收益分布、横截面结构和时间依赖结构？
- RQ2: 策略与同池等权基准之间的相对绩效是否会受到未来信息决定的资产池影响？影响方向及成立条件是什么？
- RQ3: 不同调仓规则、回看窗口及样本筛选机制是否产生不同方向与程度的偏差？
- RQ4: 在具备可审计的历史总体与退出记录后，模拟机制能否在真实股票或基金数据中得到验证？

这些问题属于候选假说，不宣称原创性已确认或存在显著效应。

## P0 · 前置研究

先核查已有文献对 RQ2 的覆盖程度，再决定是否进入理论研究。当前已完成 P0 文献定位与研究空白评估，待项目负责人审核决策。

- [项目统筹书](docs/P0-PLAN.md) 说明比较口径、任务顺序和验收标准。
- [初步文献库](docs/LITERATURE_REGISTER.md) 收录 76 条待筛选记录，保留原编号以便追踪。
- [Gemini 研究任务书](docs/GEMINI-P0.md) 提供可直接复制的提示词和四份交付文件的要求。
- **P0 交付成果（2026-12-13）**：[最近邻逐篇对照](docs/p0/01-neighbors.md) · [检索日志](docs/p0/02-search-log.csv) · [96 篇证据矩阵](docs/p0/03-evidence.csv) · [独立决策报告](docs/p0/04-decision.md)

## Research Design

严格区分三个概念：

- **Survivorship bias:** 历史样本因未来存续状态而被筛选，例如忽略已退市股票或已清算基金。
- **Ex-post selection bias:** 使用完整样本期业绩等未来信息确定资产池，不一定涉及真实退出事件。
- **Look-ahead bias:** 在历史决策中直接或间接使用当时不可得的信息；事后选池可构成其中一种形式。

初步实验采用具有已知数据生成机制的模拟资产，比较事前随机选择的资产池与按完整样本期收益事后筛选的等规模资产池。在两池内分别实施相同的、仅使用过去信息的动态策略及等权基准，比较策略超额收益。该设计用于隔离事后选择效应，不等同于检验真实幸存者偏差。

后续将考虑条件分布与时间依赖的理论推导、配对模拟、参数敏感性、历史总体重建、样本外检验及交易摩擦。具体参数和统计检验需在确认性实验前明确。

## Data Resources

See **[Free Research Data Sources](docs/DATA_SOURCES.md)** for access links, research applications and limitations.

优先使用 Kenneth French Data Library、Open Source Asset Pricing、SEC EDGAR、Yahoo Finance、Alpaca、FRED 与 ALFRED。免费数据的历史总体与退出覆盖须核验；行业组合和现存资产行情不替代无幸存者偏差的证券或基金数据库。CRSP 等商业数据库仅作为后续可能的补充。

## Roadmap

| Stage | Deliverable | Status |
| --- | --- | --- |
| P0 | Literature review and research-gap assessment | Completed (Pending PI review) |
| P1 | Formal hypotheses, estimands and mathematical mechanism | Planned |
| P2 | Reproducible Monte Carlo experiments and robustness checks | Planned |
| P3 | Public-data exploratory validation of ex-post selection | Planned |
| P4 | Real-market survivorship analysis with audited historical universe | Conditional on data access |
| P5 | Research manuscript, code and replication package | Planned |

此前对话中的初步模拟不作为本仓库已复现或已确认的结果。

## Research Principles

- 不预设结论，不以显著性作为唯一目标；保留失败实验与反例。
- 区分事实、理论推导、模拟证据与真实市场实证。
- 记录历史信息集（PIT）、数据版本、代码版本、随机种子与实验配置。
- 不将同池基准比较视为自动消除选择偏差；审查多重检验、统计依赖及经济显著性。
- 未获许可的原始数据、API 密钥及私密数据库不得提交公开仓库。

## Project Status

**Early-stage Research · December 2026**

已完成 P0 文献定位与研究空白评估（交付物见 `docs/p0/`），待项目负责人审核决策。尚未启动模拟实验、数据获取或实证检验，尚无确认性研究结论。
