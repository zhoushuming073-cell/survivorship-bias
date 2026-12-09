# Free Research Data Sources | 免费科研数据源

Updated: 2026-12-09

本目录整理可免费访问或具有免费基础额度的数据源，供幸存者偏差、事后资产筛选及量化回测研究使用。免费访问不等于允许公开再分发；具体权限、覆盖和版本须在下载时核验。本目录是资源索引，不表示数据已下载或通过质量审计。

| Source | Access | Research use | Limitations |
| --- | --- | --- | --- |
| [Yahoo Finance](https://finance.yahoo.com/) / [yfinance](https://github.com/ranaroussi/yfinance) | 免费访问；非官方 Python 客户端 | 个股、ETF 历史行情；探索性回测 | 不能保证退市证券、历史总体、公司行动及退市收益完整；当前股票列表不可作为历史总体 |
| [Alpaca Market Data API](https://docs.alpaca.markets/docs/about-market-data-api) | 免费基础额度，需账户 | 美股日频、分钟行情；已有基础设施的复用 | 免费与付费 feed、覆盖和历史权限有差异；不能直接假定无幸存者偏差 |
| [SEC EDGAR](https://www.sec.gov/edgar/search/) / [API](https://www.sec.gov/search-filings/edgar-application-programming-interfaces) | 免费公开 | 原始申报、公司事件、基金披露及身份核验 | 遵守 fair access；记录 CIK、accession number 与披露时间；不能单独重建完整历史可交易总体或总收益 |
| [FRED](https://fred.stlouisfed.org/) / [API](https://fred.stlouisfed.org/docs/api/fred/) | 免费访问；API 需 key | 利率、宏观变量、无风险利率辅助数据 | 部分序列有第三方许可；当前版本可能含历史修订 |
| [ALFRED](https://alfred.stlouisfed.org/) | 免费访问 | 宏观历史版本及当时信息集 | 需核查 vintage、公布时间与修订；并非全部序列具备所需历史版本 |
| [Kenneth French Data Library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html) | 免费下载 | Fama–French 因子、动量、49 行业组合；基准与受控筛选实验 | 组合收益不是个股或基金历史总体；行业实验只能检验事后筛选机制，不可冒充真实幸存者偏差研究 |
| [Open Source Asset Pricing](https://www.openassetpricing.com/) / [Replication code](https://github.com/OpenSourceAP/CrossSection) | 免费公开资源 | 已发表资产定价信号、因子组合及论文复现 | 核查具体版本、许可、信号可用时间及原始数据依赖；不自动满足完整历史总体要求 |

## Data priorities

1. **机制实验：** 先使用可控模拟，以及 Kenneth French 行业组合数据，检验事后选择是否引入条件依赖并改变策略相对同池基准的表现。
2. **因子研究：** 使用 Open Source Asset Pricing 的公开信号和组合收益，复现并核查既有研究。
3. **真实证券实证：** 使用 Yahoo Finance、Alpaca、SEC EDGAR 做探索与交叉核验。历史总体、证券身份、公司行动、退出与退市收益未核实前，不声称获得无幸存者偏差的结果。
4. **学术级补充：** [CRSP](https://www.crsp.org/)、[WRDS](https://wrds-www.wharton.upenn.edu/)、Compustat 通常需要机构订阅，不列为免费数据源；可向学校咨询。NYSE TAQ 同样不属于本次免费清单，且非初期日频研究必需。

## Data audit checklist

- source, dataset, version/vintage, retrieval time, sample period, frequency, timezone, identifier, return/adjustment conventions, availability time, license, checksum.
- 历史时点的可投资总体、证券/基金身份变化、退出与合并、退市收益、缺失原因。
- 基金份额类别、费后收益、分红再投资及合并清算口径；不可将现存基金列表当成历史总体。
- 事后选样实验与真实生存选择实验分别报告；相同资产池基准不保证偏差抵消。
- 原始受许可数据、凭证及本地数据库不上传公开仓库；只提交允许公开的代码、清单与汇总结果。

## Literature discovery

[Google Scholar](https://scholar.google.com/) · [SSRN](https://www.ssrn.com/) · [arXiv q-fin](https://arxiv.org/list/q-fin/recent) · [NBER](https://www.nber.org/) · [Zotero](https://www.zotero.org/) · [Connected Papers](https://www.connectedpapers.com/)

以上为检索和管理入口，非所有论文均可免费获取。
