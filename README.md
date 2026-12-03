# 苜蓿根瘤空间转录组复现

[![reproduction-checks](https://github.com/sailan-huang/medicago-spatial-reproduction/actions/workflows/ci.yml/badge.svg)](https://github.com/sailan-huang/medicago-spatial-reproduction/actions/workflows/ci.yml)

基于 Shao et al., *Cell* (2026) 的公开数据和固定作者代码，复现 P1-P5 苜蓿根瘤 Stereo-seq 研究中的可计算干实验证据。

[论文 DOI](https://doi.org/10.1016/j.cell.2026.07.033) ·
[公开数据](https://db.cngb.org/stomics/stamrn/download/) ·
[作者代码](https://github.com/XiangSH111/Legume_Spatial_Atlas) ·
[最终 Word 报告](docs/author_reproduction_report_final.docx) ·
[PPT 交接说明](docs/presentation_handoff.md) ·
[代码审查](docs/code_review.md)

## 最终结果

- 20 个 P1-P5 根瘤切片，20,883 个空间 bin，40,160 个共享基因。
- 4 个根尖切片，5,035 个 bin。
- 作者代码固定提交：`2bc183e224e9c981bcd6d0e90b002fc624155264`。
- 作者 `Cell_cluster.R` 在指定单切片上真实运行，并记录五处 Seurat 6 兼容补丁。
- 参数校准：20 PC、k=10、resolution 0.2、10 个主簇。
- 与作者 9 类标签：ARI 0.094、NMI 0.186；基线分别为 0.067、0.174。
- **31 张正式 PDF 图**，目录中无其他图片格式。

正式结果：

- [31 张 PDF 图](results/figures/full_reproduction)
- [逐面板复现覆盖表](author_pipeline/results/tables/reproduction_coverage.csv)
- [运行摘要与输入哈希](author_pipeline/results/tables/run_summary.json)
- [参数扫描](author_pipeline/results/tables/cluster_parameter_sweep.csv)
- [作者单切片验证输出](author_pipeline/results/author_code_validation)

## 复现内容

- 按作者 `Harmony.R` 构建 20 个 Seurat Spatial 对象并完成 Harmony 整合。
- 重建跨阶段图谱、阶段组织组成和代表性 P1-P5 空间图。
- 使用 Table S2-3 指定的 652 个分生区基因完成 18 簇 Mfuzz。
- 重建根瘤菌六簇时间程序和 MtDOF53/MtERF82 空间表达。
- 复现九类组织 marker、空间 marker 程序及 Table S1-5 注释。
- 重绘 Table S2 的空间共表达模块、GO、WGCNA 基因类别与调控程序。
- 重建五阶段 pseudobulk WGCNA，并输出热图与圆形网络。
- 完成根尖与根瘤共享基因比较。
- 从 Table S4 复算 MtERF71/MtCBF1 靶基因、SRDX DEG、GO 和空间靶程序。

![整合后的空间图谱](docs/figure_A1_global_umap_preview.png)

## 复现边界

可计算分析已覆盖公开数据支持的主线，但以下内容不能被等价重建：

- 10-bp 高度感染层：公开对象仅提供 60-bp bin。
- RNA velocity：缺少 spliced/unspliced layer 或 BAM。
- Monocle 3：缺少作者 `Medicago_part_nodule.RDS`。
- RCTD：缺少匹配的单细胞参考矩阵。
- 原始 Giotto 和 WGCNA 精确网络：中间对象及原始表达矩阵未公开。
- CRISPR、RNAi、GUS、NBT、EMSA、双荧光素酶、qRT-PCR、ARA 和显微表型：属于湿实验。

逐面板对应关系与限制见
[`reproduction_coverage.csv`](author_pipeline/results/tables/reproduction_coverage.csv)。

## 运行

依赖：

- Python 3.12、[uv](https://docs.astral.sh/uv/)
- R 4.5.3、Rtools45
- Node.js/npm（仅重建 Word 报告时需要）

完整流程：

```powershell
cd D:\课堂\cds
.\run.ps1
```

只验证已有交付：

```powershell
uv sync --frozen
uv run pytest -q
uvx ruff check analysis scripts tests
uv run python scripts/validate_author_results.py
uv run python scripts/validate_author_docx.py
```

公开 h5ad、补充表和论文 PDF 不随 Git 发布；下载与哈希逻辑位于
`scripts/download_full_data.py` 和 `scripts/fetch_author_code.py`。

## 目录

```text
analysis/                     Python 数据导出与完整性检查
author_pipeline/scripts/      R 聚类、空间图、Mfuzz、marker、WGCNA 与调控分析
author_pipeline/results/      派生表、作者代码验证和运行摘要
config/                      20 个根瘤与 4 个根尖样本清单
data/                        下载数据说明；原始数据不进入 Git
docs/                        最终报告、代码审查、PPT 交接说明、原论文
results/figures/full_reproduction/
                             31 张正式 PDF 结果图
scripts/                     下载、证据构建、DOCX 生成与验证
tests/                       最终结果契约测试
```

数据与第三方注释遵循各自上游条款；仓库代码采用 MIT License。
