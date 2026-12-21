# 事后选池与双层排名的无偏评估

如果先用整段历史挑出表现最好的资产，再回到这段历史检验交易规则，即使每次调仓只用过去的信息，选池时也已经看过了未来。**只凭这份历史，能否无偏地估计同一套规则在新样本上的表现？要求无偏，又会付出多少估计误差？**

[**V7 英文论文**](v7/paper/main.pdf) · [V7 中文摘要与结论](v7/REPORT_ZH.md) · [**V6 英文修订稿**](v6-revision/manuscript/main.pdf) · [版本与复现地图](docs/RESEARCH-MAP.md)

## 两篇工作论文

| 论文 | 研究问题 | 材料 |
|---|---|---|
| [**V7 · The price of unbiased evaluation in nested Gaussian rankings**](v7/paper/main.pdf) · 13 页 | 允许偏差与要求精确无偏时，最坏均方误差各能降到什么量级？ | [证明与源码](v7/paper/main.tex) · [复现](v7/README.md) · [未成立的猜想](v7/FAILURES.md) |
| [**V6 修订稿 · Exact Unbiased Evaluation of Nested Gaussian Rankings**](v6-revision/manuscript/main.pdf) · 30 页 | 什么条件下存在精确无偏估计量？刚好用尽样本信息时如何构造？ | [阅读指南](v6-revision/README.md) · [复现](v6-revision/reproduction/README.md) |

V7 延续 V6 的模型，引用了 V6 关于不可行性的证明。首次阅读建议先看 V6 第 2–3 节的目标与边界，再看 V7 第 1 节的两个定理。两篇均为 AI 辅助研究稿，仓库中的[内部复核](v7/round3/verdict.md)不能替代外部同行评审，学术优先权仍待核实。

## 核心结果

从 $N$ 个候选资产中初筛出 $K$ 个，再按独立的第二轮信号持有其中 $r$ 个。先算所持资产相对池内等权的收益，再减去随机抽取同样大小的池、执行同一规则时的平均主动收益。研究目标是这项差值对两轮选择取期望后的结果。

**V6 给出可行边界。** 设历史包含 $T$ 期独立高斯观测，横截面协方差正定，$2\le K<N$、$1\le r<K$、$1\le L<T$。第二轮使用 $L$ 期信号，初筛分数加入方差比为 $\lambda$ 的独立高斯噪声，有效精度为 $q=T/(1+\lambda)$。已知协方差时，精确无偏评估的充要条件为

$$
q+L\le T.
$$

未知协方差时，论文在 $T\ge 3$ 下得到同一边界。原始硬筛选对应 $q=T$，只要 $L>0$ 就越界。加噪会改变筛选规则，得到的无偏保证只对改变后的规则有效。

**V7 解释边界上的风险差异。** 在维度固定、协方差已知且所有成对收益差的方差相同的模型中，以下两种设计都满足 $q+L=T$，精确无偏的代价却不同。

| 初筛与排名精度 | 允许有偏的最小最大均方误差 | 精确无偏的最小最大均方误差 |
|---|---|---|
| $q=L=T/2$ | $1/T$ 阶 | $1/T$ 阶 |
| $L$ 固定，$q=T-L$，$T$ 增大 | $1/T$ 阶 | $1/\sqrt{TL}$ 阶 |

第二种设计下，两类风险之比按 $\sqrt{T/L}$ 的量级增长。一般协方差下，允许有偏的风险也可能升高。完整条件见 [V7 定理 1](v7/paper/main.tex)，表中比较的是风险阶。

## 复现 V7

从仓库根目录进入 `v7/`，使用 Python 3.12。实验使用合成数据，安装依赖后可离线运行。

```bash
cd v7
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python src/test_optimal.py
```

快速检查通过时末行显示 `PASS`。如需重算全部结果，请在干净副本的同一目录执行以下命令，它会重写 `results/` 和 `paper/risk.pdf`。

```bash
bash reproduce.sh --numeric-only
shasum -a 256 -c NUMERICS.sha256
```

也可用 `sha256sum -c NUMERICS.sha256`。不同平台的数值库和字体可能影响字节级校验。详见[实验记录](v7/PROTOCOL.md)和[论文编译说明](v7/README.md)。

## 从回测问题读起

- [V4 · 偏差方向与行业数据](docs/V4-NOTES.md) 讨论动量与反转为何可能出现方向相反的偏差。
- [V5 · 事后筛选与 Bootstrap](v5/README.md) 讨论区间覆盖率接近名义水平时，重抽样分布为何仍可能不一致。

V4、V5 使用 Kenneth French 49 行业组合检验选池机制。该面板缺少逐期个股成分与退市记录，无法据此量化真实个股幸存者偏差。V6、V7 的理论也未覆盖一般时间序列依赖。见[数据可行性审计](results/tables/rq4_data_feasibility_audit.csv)。
