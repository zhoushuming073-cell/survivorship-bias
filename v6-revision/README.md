# Exact Unbiased Evaluation of Nested Gaussian Rankings

[英文修订稿 PDF](manuscript/main.pdf) · [LaTeX 源码](manuscript/main.tex) · [参考文献](manuscript/references.bib) · [中文作者说明](AUTHOR_NOTES_ZH.md)

本稿给出双层高斯排名下精确无偏评估的可行边界。[V7](../v7/paper/main.pdf) 在该边界内进一步比较估计风险。

## 阅读顺序

- **第 2–3 节** 定义池内等权与随机池两个基准，给出定理 1 的条件。评价目标对两轮选择取平均。
- **第 4–5 节与附录 A、B** 证明必要性和充分性。重点是等号成立时已知与未知协方差的两种构造。未知协方差且仅有两期观测的情形仍未解决。
- **第 6 节与附录 C** 比较偏差与均方根误差。[原始四组配对结果](reproduction/out/original_4cells_paired_risk.csv)和[补充实验](reproduction/out/supplementary_n5k3_paired_risk.csv)分别报告。省略修正项只是一种具体对照，无法用它确定所有有偏程序的最优风险。

## 复核与编译

[复现指南](reproduction/README.md)分别列出原版基准、探索性补充实验和未执行的设计。计算依赖同一仓库的 [V6 原始目录](../v6/README.md)。以下命令从仓库根目录运行，前两条检查原始计算，最后一条用 pdfLaTeX 和 BibTeX 编译修订稿。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6/test_v6.py -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 v6/review/pathwise.py
bash v6-revision/manuscript/build.sh
```

[返回首页](../README.md) · [原始修订快照](https://github.com/zhoushuming073-cell/survivorship-bias/tree/9d3c255db87409cfcbf0648d482223350c2f98a3/v6-revision) · [全部版本](../docs/RESEARCH-MAP.md)
