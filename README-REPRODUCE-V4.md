# V4 跨环境完全可复现运行指南（README-REPRODUCE-V4.md）

本指南说明如何在任意 Linux/macOS Python 3.12+ 环境中一键复现 V4 全部理论核验、数值相图、KF49 行业实证、六场景覆盖率校准、出版级图表与 PDF 论文，且完全不受 `pandas`/`numpy` 十进制解析末尾 $10^{-17}$ 差异或场景运行顺序影响。

## 1. 环境与冻结数据依赖
- 推荐环境：Python 3.12（锁定包版本见 `protocol-v4/requirements-lock.txt`，核心依赖：`numpy`, `scipy`, `pandas`, `matplotlib`, `pytest`, `markdown`, `weasyprint`）。
- 数据清单：`protocol-v4/data-manifest-v4.json` 锁定了 `data/raw/49_Industry_Portfolios_CSV.zip`、`data/processed/kf49_vw_monthly.csv` 与 `data/processed/kf49_ew_monthly.csv` 的 SHA-256 哈希、$688 \times 49$ 维度、`1969-07` 至 `2026-10` 日期区间与 49 行业列序。数据载入器 `load_verified_kf49_panels` 会在任何哈希或维度不符时立即抛出 `ValueError`。

## 2. 一键快速烟雾验证（推荐首次运行，约 1.5 分钟）
```bash
bash scripts/reproduce_v4.sh --smoke
```
该命令依次执行：
1. 全部单元测试（44 项 `pytest` 测试，包含精确整数基点抗 $10^{-16}$ 扰动测试、超几何全子集枚举对拍、EP vs Control $<10^{-14}$ TC 微分对拍、D2 顺序无关 `max_diff=0.0` 测试与 Fig 2 45 节点渲染一致性测试）；
2. Part A & B 理论与相图烟雾核验（输出至独立目录 `results-v4_smoke/`，不覆盖正式结果）；
3. Part C & D 实证与覆盖率校准烟雾核验；
4. 全部 5 张 V4 图表生成。

验证完毕后可安全删除临时目录 `rm -rf results-v4_smoke/`。

## 3. 全量协议复现（严格按 `protocol-v4/protocol-v4.0.json`，零偏离）
```bash
bash scripts/reproduce_v4.sh --full
```
如需分阶段运行或并行加速 D2 六场景（由于采用场景与角色严格隔离的 `SeedSequence([20261421, scenario_id, role_id])`，单场景并行运行后合并与单进程顺序运行**逐位完全一致**）：
```bash
export PYTHONPATH=.
# 1. Part A & B (~15 秒)
python3 -u src/run_phase_diagram_v4.py --out-dir results-v4/tables

# 2. Part D1, D1b & Part C (D3) (~10 分钟)
python3 -u src/run_empirical_kf49_v4.py --stages d1 --out-dir results-v4/tables
python3 -u src/run_empirical_kf49_v4.py --stages d3 --out-dir results-v4/tables

# 3. Part D2 六场景（可单场景并行，逐位一致）
python3 -u src/run_empirical_kf49_v4.py --stages d2 --out-dir results-v4/tables

# 4. 图表、程序化表格、PDF 与一致性审计 (~15 秒)
python3 -u src/plots_v4.py
python3 -u paper-v4/generate_tables_v4.py
python3 -u paper-v4/build_paper_v4_pdf.py
python3 -u scripts/verify_v4_consistency.py
```

## 4. 关键一致性与防回归检验
- 运行 `PYTHONPATH=. python3 scripts/verify_v4_consistency.py` 可一键校验：11 张表与 5 张图齐备、`protocol-v4.0.json` 参数 0 偏离、`RESPONSE-V4.md` 0 占位符、`audit/claims-v4.csv` 全部证据路径有效，以及相对基线 `56b9575` 全部旧版目录零修改。
