# 论文、复现与版本地图

[返回首页](../README.md) · [V7 中文结论](../v7/REPORT_ZH.md) · [V6 修订说明](../v6-revision/AUTHOR_NOTES_ZH.md)

## 按研究问题找材料

| 研究问题 | 论文与证明 | 数据和复现 |
|---|---|---|
| V7 · 精确无偏的风险代价 | [论文](../v7/paper/main.pdf) · [一般风险阶](../v7/paper/rates.tex) · [两候选特例的精确常数](../v7/paper/sharp.tex) | [运行指南](../v7/README.md) · [实验表](../v7/results/) · [校验清单](../v7/NUMERICS.sha256) |
| V6 修订稿 · 无偏可行性的充要条件 | [论文与附录](../v6-revision/manuscript/main.pdf) · [LaTeX](../v6-revision/manuscript/main.tex) | [复现与补充实验](../v6-revision/reproduction/README.md) · [输出](../v6-revision/reproduction/out/) |
| V6 原稿 · 双层排名 | [原稿](../v6/PAPER.pdf) · [证明](../v6/theory/FRONTIER.md) · [内部复核](../v6/review/REFEREE.md) | [复现](../v6/README.md) · [边界实验](../v6/out/endpoint.csv) |
| V5 · 新样本推断与 Bootstrap | [论文](../v5/PAPER.pdf) · [证明](../v5/theory/RESULTS.md) | [复现](../v5/README.md) · [覆盖率图](../v5/out/tie.svg) |
| V4 · 回测偏差的方向 | [论文](../paper-v4/manuscript-v4.pdf) · [摘要、勘误与证据](V4-NOTES.md) | [复现](../README-REPRODUCE-V4.md) · [数据清单](../protocol-v4/data-manifest-v4.json) |
| V3 · 有限样本与多期策略 | [论文](../paper-v3/manuscript-v3.pdf) | [复现](../README-REPRODUCE-V3.md) |
| V2 与早期研究 | [有限样本审计稿](../paper/manuscript.pdf) · [早期报告](../REPORT.md) | [V2 复现](../README-REPRODUCE.md) · [P0–P3 历史说明](https://github.com/zhoushuming073-cell/survivorship-bias/blob/3656f1156d966359bbbb95db11139303ca62f74b/README.md) |

## 复核时应区分的材料

- **V7** 用合成数据比较固定目标下的估计风险。论文与[最终内部复核](../v7/round3/verdict.md)列出最终采用的结论。[第一轮推导](../v7/round1/)、[第二轮质疑](../v7/round2/)和[失败记录](../v7/FAILURES.md)中保留了已被修正的论证。
- **V6 修订稿** 调用原版 `v6/` 中的代码和数值基准。请保留两个目录的相对位置。V7 引用的是修订稿。
- **V4、V5** 的行业实验依赖指定版本的原始数据。重新下载后先核对哈希。V5 的模拟部分可独立执行。
- **早期工作** 中根目录的 `src/`、`tests/` 和带版本号的实验目录沿用原路径。运行各版脚本前先查对应指南，根目录的依赖清单不适用于所有版本。

## 可追溯快照

下表中的提交链接固定到各版研究快照。分支名用于查找历史，引用论文或复现实验时可记录对应的完整提交号。

| 分支 | 固定快照 | 内容与处理 |
|---|---|---|
| `research/v7-minimax-risk` | [5c8344b](https://github.com/zhoushuming073-cell/survivorship-bias/tree/5c8344bb8941e9075d07695138eb4f59706569f4/v7) | 在修订稿上新增 V7，含英文论文、数值实验与三轮内部记录。 |
| `research/v6-revision-manuscript` | [9d3c255](https://github.com/zhoushuming073-cell/survivorship-bias/tree/9d3c255db87409cfcbf0648d482223350c2f98a3/v6-revision) | [PR #6](https://github.com/zhoushuming073-cell/survivorship-bias/pull/6) 对应的独立修订稿，原版 V6 仍可复查。 |
| `main` 历史节点 | [3656f11](https://github.com/zhoushuming073-cell/survivorship-bias/commit/3656f1156d966359bbbb95db11139303ca62f74b) | 纳入 V6 修订稿和 V7 之前的主分支，含 V4–V6 导航。 |
| `research/v6-information-boundary-audit` | [59a89cd](https://github.com/zhoushuming073-cell/survivorship-bias/tree/59a89cd2064e9d354a7fb5b783fbb8b2bfda9d5f/v6) | 双层高斯排名的无偏边界、等号构造、反例与复现。已整合到主线，保留原分支。 |
| `research/v5-post-selection-inference` | [c999667](https://github.com/zhoushuming073-cell/survivorship-bias/tree/c999667b138f5baffc16268a4d4113592751e0e7/v5) | Bootstrap 与偏差修正，V6 的直接前序。已随 V6 整合。 |
| `research/pr4-reproducible-v4` | [72febb7](https://github.com/zhoushuming073-cell/survivorship-bias/commit/72febb7cc671d83080fe3044cd9c9fac25e964e5) | V4，已通过 [PR #5](https://github.com/zhoushuming073-cell/survivorship-bias/pull/5) 合入。 |
| `research/pr3-major-revision` | [56b9575](https://github.com/zhoushuming073-cell/survivorship-bias/commit/56b95758e3ac54b6c011bddc80c05cca8ec0ccde) | V3，已通过 [PR #4](https://github.com/zhoushuming073-cell/survivorship-bias/pull/4) 合入。 |
| `research/finite-sample-audit` | [b445a6c](https://github.com/zhoushuming073-cell/survivorship-bias/commit/b445a6c2f42afc687ad469952bead053b88e1be0) | 有限样本与独立复现审计，已通过 [PR #3](https://github.com/zhoushuming073-cell/survivorship-bias/pull/3) 合入。 |
| `p0-p3/research-execution` | [94f69da](https://github.com/zhoushuming073-cell/survivorship-bias/commit/94f69daff54e07297ae0725b4c7aa5952957f21a) | 早期研究、代码与行业验证，已通过 [PR #2](https://github.com/zhoushuming073-cell/survivorship-bias/pull/2) 合入。 |
| `p0/literature-review` | [574fbb0](https://github.com/zhoushuming073-cell/survivorship-bias/tree/574fbb0c82272611f4e8fac5359f8b3f6168e476/docs/p0) | [PR #1](https://github.com/zhoushuming073-cell/survivorship-bias/pull/1) 关闭但未合并。该分叉保留早期首页和四份初稿；后续主线有[更正](../review/corrections.md)和[更新证据](../review/evidence-v3.csv)，本次不合并旧初稿。 |
