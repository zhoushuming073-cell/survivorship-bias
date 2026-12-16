# 分支与版本地图

**从 `main` 开始。** 各研究分支保留当时的交付快照，不代表还有未合并任务。只有当前工作论文入口和这个地图是整合时新增的导航；论文、数据审计、实验结果和历史提交没有被改写。以下链接固定到各版本整理时的提交。

| 分支 | 固定快照 | 内容与处理 |
|---|---|---|
| `main` | [整理前 538f7da](https://github.com/zhoushuming073-cell/survivorship-bias/commit/538f7daddf044c2b87a5b20a0553e573e3e7fb40) | V4 原主线；沿 V5、V6 的既有祖先链快进，保留旧主线。 |
| `research/v6-information-boundary-audit` | [59a89cd](https://github.com/zhoushuming073-cell/survivorship-bias/tree/59a89cd2064e9d354a7fb5b783fbb8b2bfda9d5f/v6) | 双层高斯排名的无偏边界、等号构造、反例与复现。已整合到主线，保留原分支。 |
| `research/v5-post-selection-inference` | [c999667](https://github.com/zhoushuming073-cell/survivorship-bias/tree/c999667b138f5baffc16268a4d4113592751e0e7/v5) | Bootstrap 与偏差修正，V6 的直接前序。已随 V6 整合。 |
| `research/pr4-reproducible-v4` | [72febb7](https://github.com/zhoushuming073-cell/survivorship-bias/commit/72febb7cc671d83080fe3044cd9c9fac25e964e5) | V4，已通过 [PR #5](https://github.com/zhoushuming073-cell/survivorship-bias/pull/5) 合入。 |
| `research/pr3-major-revision` | [56b9575](https://github.com/zhoushuming073-cell/survivorship-bias/commit/56b95758e3ac54b6c011bddc80c05cca8ec0ccde) | V3，已通过 [PR #4](https://github.com/zhoushuming073-cell/survivorship-bias/pull/4) 合入。 |
| `research/finite-sample-audit` | [b445a6c](https://github.com/zhoushuming073-cell/survivorship-bias/commit/b445a6c2f42afc687ad469952bead053b88e1be0) | 有限样本与独立复现审计，已通过 [PR #3](https://github.com/zhoushuming073-cell/survivorship-bias/pull/3) 合入。 |
| `p0-p3/research-execution` | [94f69da](https://github.com/zhoushuming073-cell/survivorship-bias/commit/94f69daff54e07297ae0725b4c7aa5952957f21a) | 早期研究、代码与行业验证，已通过 [PR #2](https://github.com/zhoushuming073-cell/survivorship-bias/pull/2) 合入。 |
| `p0/literature-review` | [574fbb0](https://github.com/zhoushuming073-cell/survivorship-bias/tree/574fbb0c82272611f4e8fac5359f8b3f6168e476/docs/p0) | [PR #1](https://github.com/zhoushuming073-cell/survivorship-bias/pull/1) 关闭但未合并。该分叉保留早期首页和四份初稿；后续主线有[更正](../review/corrections.md)和[更新证据](../review/evidence-v3.csv)，本次不合并旧初稿。 |

## 选择复现入口

- [V6](../v6/README.md)：合成模型、证明、与独立参考的对照；无需外部行情。
- [V5](../v5/README.md)：Bootstrap 模拟可独立运行；如需复现行业表，使用与清单 SHA-256 完全相符的公开源文件。
- [V4](../README-REPRODUCE-V4.md)、[V3](../README-REPRODUCE-V3.md)、[早期版本](../README-REPRODUCE.md)：保留各自指南、测试和原结果路径。不同版本的筛选目标和结论不能互换。
