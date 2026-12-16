# V5 · 事后选池后，如何评估新样本中的表现？

**内部复核结论：计算复现通过；论文仍需修订，尚未确认首创。** 这是从 [V4 已合并基线](https://github.com/zhoushuming073-cell/survivorship-bias/tree/538f7daddf044c2b87a5b20a0553e573e3e7fb40) 独立推进的方法论文。仅新增 v5/，未改动历史版本。

[16 页论文 PDF（含证明）](PAPER.pdf) · [英文正文](PAPER.md) · [主证明](theory/RESULTS.md) · [未知方差扩展](theory/UNKNOWN_VARIANCE.md) · [查重对照](theory/PRIOR_ART.md) · [独立交叉查重](review/COLLISIONS.md) · [复现审查](review/REVIEW.md)

## 核心判断

1. **“用了同一段历史”和“换一段独立数据”是两个目标。** 对同样本目标，原始统计量按定义无偏；对独立评价目标，在独立高斯、先选两只再按过去 L 期持有其中一只的模型里，硬筛选没有对所有均值都精确无偏的估计量。若给初筛评分增加方差比 λ 的高斯噪声，针对**改变后的目标**才有明确边界：T/(1+λ)+L ≤ T，等号也能达到。改变筛选规则不等于修复原目标。
2. **重选池区间接近 95% 覆盖，也可能估错了分布。** 在异方差、两只候选资产均值打平、长度 1,920 的模拟里，固定池区间覆盖 0/1,200，重选池覆盖 1,135/1,200，但其选择概率的跨样本标准差仍为 0.287。把有符号差距改成 −1 个标准误，重选覆盖只有 86%。反过来，差距为 +3 时有限样本覆盖 95.25%，与理想极限约 14.9% 相距甚远，不能把极限结论当成眼前的表现。
3. **现有文献直接重合。** Shah 与 Li（2026）的双候选估计公式在相应条件下与这里的单对资产核完全一致，复分析证明方法也有先例。值得继续审查的是双层筛选的边界、等号构造及特定推断结论。检索不是付费全文查重或期刊审稿。
4. **行业数据仅检验机制。** 1969-07 至 2026-10 的 688 个月、49 行业、VW/EW 两组表与 V4 同一压缩包。并非历史时点逐只股票成分，也不是含退市记录的个股幸存者偏差证据。

![覆盖率与重选概率离散度](out/tie.svg)

## Study record

- [Initial protocol](PROTOCOL.md), [supplement](SUPPLEMENT.md), [chronology and corrections](CHANGELOG.md). Initial freeze [dce89b4](https://github.com/zhoushuming073-cell/survivorship-bias/commit/dce89b43d64cd7df22ef3329b0678aa113621164); supplementary design [112e99c](https://github.com/zhoushuming073-cell/survivorship-bias/commit/112e99c7bb3722ac5c48c0aa32b030c2c89f2856).
- [Quadrature](review/oracle.py) gives [28 model truths](review/truth.csv) and [96 fresh-target rows](review/fresh.csv). [Independent MC checks](out/oracle_check.csv) use 250,000 iid score vectors or 100,000 autoregressive panel pairs per cell.
- [Simulation](simulate.py) and [aggregation](summarize.py): 25 baseline designs, three supplemental designs, two second-seed reruns, each with 1,200 outer panels and 499 resamples per scheme. [Coverage](out/coverage.csv), [paired contrasts](out/paired.csv), [selection weights](out/weights.csv), [point estimates and error](out/estimators.csv), [changed-target estimates](out/randomized.csv). Returns are decimal per date; multiply by 10,000 for basis points. Coverage and probabilities are fractions. Bias MCSE uses sample SD divided by the square root of the outer count; RMSE SE uses a first-order delta method. The independent trial is the **panel**, not a draw within it.
- [Industry replay](empirical.py): [source digest](out/kf_provenance.json), [four estimates and time splits](out/kf_levels.csv), [12 block configurations](out/kf_blocks.csv). Data source: [Kenneth French Data Library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_49_ind_port.html), October 2026 CRSP vintage, obtained 2026-12-16 from its [official monthly ZIP](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/49_Industry_Portfolios_CSV.zip). Access is public; no redistribution right is assumed. No raw market data are included. Updated archives will fail the strict hash check. Use a lawfully obtained copy with exactly the recorded digest, not a relabeled vintage.
- [Cross-implementation replication](review/crosscheck.py) checks 36,000 raw trials, selected independent recomputations, the industry point estimates and all primary two-industry block comparisons. [Separate exploratory endpoint experiment](theory/boundary_check.csv) and [raw-panel check](review/angular_check.csv) are not part of the original protocol.
- The code and text were produced with AI assistance; the internal reviewer also contributed the numerical oracle. There is no claim of external peer review or independent human authorship.

## Reproduce

Use the whole repository at this branch, not v5/ alone; the historical bridge imports the V4 exact-control helper and reads V4's manifest and published table. Tested on Linux, Python 3.12.16. Install the pinned direct dependencies into a clean virtual environment. Select a **nonexistent** output directory outside the checkout for each invocation.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r v5/requirements.txt
# Full numerical and empirical replication with your matching source file:
WORKERS=2 bash v5/reproduce.sh /tmp/v5-full /path/to/49_Industry_Portfolios_CSV.zip
# Or numerical results and independent simulation checks only:
WORKERS=2 bash v5/reproduce.sh /tmp/v5-numerical
```

The driver writes to a new directory, never to the baseline. It runs seven unit tests, recomputes both quadrature tables, all simulation outputs and the separate implementation checks, then compares keys and values to the published tables (absolute tolerance 5e−11, relative tolerance 1e−8; tighter internal checks are separate). The empirical leg verifies the archive hash, column order, dates, sentinels, integer basis points, two V4 contrasts, and the provenance file. The checked rerun used a second source copy in the same environment, not a second operating system.

```bash
# Optional diagnostics, run from the repository root. The first script
# writes its own boundary_check.csv; use a scratch copy to leave the repo clean.
mkdir /tmp/v5-boundary
cp v5/theory/check_boundary.py /tmp/v5-boundary/
python /tmp/v5-boundary/check_boundary.py
python v5/review/angular_check.py > /tmp/v5-boundary/angular_check.csv
# Optional figures and printable paper with proof appendices:
python -m pip install matplotlib==3.10.8
python v5/figure.py /tmp/v5-figures
# Also requires Pandoc and a working XeLaTeX installation.
python v5/build_paper.py /tmp/v5-paper
```

Seed family: NumPy default generator from [20261216, design index, T, gap index, seed replicate, role]. Design and gap orders are explicitly listed in simulate.py; roles 0…4 correspond to panel, full blocks, reduced blocks, light and unit randomization. Role 80 is the separate truth check. Industry draws use [20261216, 49, block length] and share dates across designs. The endpoint scripts have separate seeds. Source code fixes the RNG call order and batching.
