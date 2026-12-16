# V6 · 双层排名的精确无偏边界

[英文论文 PDF（含证明）](PAPER.pdf) · [正文](PAPER.md) · [完整证明](theory/FRONTIER.md) · [内部独立审查](review/REFEREE.md) · [逐条审查回复](RESPONSE.md)

**结论：V5 的核心结果在原假设下通过复核，V6 可作为方法工作论文继续打磨，不宜直接投稿。** 以 [实际 V5 提交 c999667b](https://github.com/zhoushuming073-cell/survivorship-bias/tree/c999667b138f5baffc16268a4d4113592751e0e7/v5) 为基线，V6 只新增 v6/。

- **推广成立的范围**：独立高斯日期、正定横截面协方差、外层先选 K 个、内层在池中按 L 期信号持有 r 个（2≤K<N，1≤r<K）。外层有效信息 q=T/(1+λ)。对**随机化后**的独立数据评估，精确无偏估计的边界是 q+L≤T；未知协方差需要 T≥3。等号用残差对的共同旋转构造，不必知道协方差。硬筛选本身仍不能无偏修正。
- **故意打破条件**：只有共同噪声时，价差没有噪声，硬筛选可以无偏。K=N、r=K 则对比为零。这些情形不能套用正定、双层非平凡筛选的结论；单层赢家评价也可能要求严格不等式。
- **查重后缩窄主张**：Shah & Li 的一层赢家边界和 V5 的单对资产核有直接重合；Gaussian splitting、Stein 边界与复分析障碍有文献先例。保留双层的精确弱不等式、不能抵消的证明及未知协方差下可执行的等号构造。定向检索不是首创证明。
- **有用而有限的补验**：四个单元、两种随机化设置，共 192 万外层样本。两套独立真值实现相差不超过 0.013 bp。等号构造的四个估计在 0.34 个综合标准误内；漏掉修正的误差方向可以变。无需重复 V5 行业回测，因为它无法验证这个模型边界。

## 复现

测试版本为 Python 3.12.16，依赖锁在 [requirements.txt](requirements.txt)。只使用合成数据，不需要行情、账户、原始文件或联网查询。选一个不存在的输出路径。分组日志说明见 [PROTOCOL.md](PROTOCOL.md)；所有 12 行保存在 [out/endpoint.csv](out/endpoint.csv)。

```bash
python -m pip install -r v6/requirements.txt
WORKERS=3 bash v6/reproduce.sh /tmp/v6-replay
# 独立确定性复核，三个 Gauss–Legendre 阶数：
OPENBLAS_NUM_THREADS=1 python v6/review/ranking_oracle.py > /tmp/v6-rank.csv
```

复现测试覆盖共同漂移与共同噪声的路径不变性、资产标签交换、线性缩放、退化边界、内层互补及 V5 锚点。确定性参考采用互斥排序事件和高斯正交象限积分；QMC 则使用独立 Sobol 扰动分别估计外层排名概率与内层收益。两者不复用估计公式。阈值必要性只来自数学证明，不是样本结果。审查与论文均为 AI 辅助内部研究，不是外部同行评审。

打印版（自带完整证明）需要 Pandoc 与可用的 XeLaTeX：

```bash
python v6/build_paper.py /tmp/v6-print
```
