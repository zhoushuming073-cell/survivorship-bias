# V4 研究摘要与复核记录

[返回首页](../README.md) · [版本地图](RESEARCH-MAP.md) · [历史首页与 P0–P3 运行命令](https://github.com/zhoushuming073-cell/survivorship-bias/blob/3656f1156d966359bbbb95db11139303ca62f74b/README.md)

[阅读论文 PDF](../paper-v4/manuscript-v4.pdf) · [在线阅读](../paper-v4/manuscript-v4.md) · [数学附录](../theory-v4/rebuilt-proofs-v4.md) · [证据表](../audit/claims-v4.csv) · [复现指南](../README-REPRODUCE-V4.md)

如果先用整个样本期的收益挑出赢家，再回到同一时期回测，策略相对池内等权基准的表现会被高估还是低估？本项目把这种回测与从同一总体随机抽取相同数量资产的回测进行比较。

## 主要结果

- **动量和反转的偏差方向可以相反。** 在按全期收益之和选池、同方差独立高斯噪声、独立同分布且对数凹的漂移和零交易成本下，纯多头动量的期望偏差为负，纯多头反转为正。一般情况下，即使持仓数量相同，两者的偏差幅度也会不同。
- **线性动量的偏差取决于高漂移资产占比。** 在两群组高斯模型的高信噪比极限下，每个有限总体规模 N 和入池规模 2 ≤ K < N 都对应一个唯一的临界占比。低于临界值时，信号充分强后偏差为正。达到或超过临界值时，偏差为负。[有限样本相图](../results-v4/figures/fig2_finite_n_phase_diagram_v4.png) 展示了数值结果。有限信号下随 K 变化的变号次数上界仍是猜想。
- **行业数据说明了影响的量级及其不确定性。** 在 49 个行业组合的 80 个主配置中，重新选池与固定池的自举区间宽度比中位数为 1.356。各配置共享历史数据。该数字只描述本次实验，不能作为其他回测的通用调整系数。

样本覆盖 1969 年 7 月至 2026 年 10 月。行业面板不能回答真实退市股票缺失造成多大偏差。相关数据条件见[可行性审计](../results/tables/rq4_data_feasibility_audit.csv)。

## 核验与使用

- [数据清单](../protocol-v4/data-manifest-v4.json)记录样本、行业列序和哈希。原始数据未随仓库分发。按[复现说明](../README-REPRODUCE-V4.md)准备环境后，可在独立副本中运行 `PYTHONPATH=. python3 src/fetch_kf49.py` 获取公开数据。数据源可能更新，请先核对版本。完整历史检查需要保留 Git 提交记录。
- [结果表](../results-v4/tables/)与[实验方案](../protocol-v4/protocol-v4.0.json)可逐项对照。论文第 3.1 节的方差差值展开沿用[标准化变量定义](../theory-v3/rebuilt-proofs-v3.md)。使用 Y = √T X 时直接应用表中系数，若按原始样本均值 X 计算方差，须将展开式整体除以 T。该换算不改变符号与临界占比。
- [上轮复审](reviews/pr4/REVIEW.md)与[V4 答复](../RESPONSE-V4.md)记录了主要修订。按[分批运行记录](../protocol-v4/protocol-v3-deviation-audit.md)用随机种子 20261322 重跑 V3 的 M2、M3，复现了此前存疑的 6 行，数值列最大绝对差小于 10⁻¹²。
- [早期文献初稿](https://github.com/zhoushuming073-cell/survivorship-bias/tree/574fbb0c82272611f4e8fac5359f8b3f6168e476/docs/p0)仅供追溯。引用时请查阅[六项更正](../review/corrections.md)和[修订证据矩阵](../review/evidence-v3.csv)。
