# Medicago 根瘤空间转录组复现

[![reproduction-checks](https://github.com/sailan-huang/medicago-spatial-reproduction/actions/workflows/ci.yml/badge.svg)](https://github.com/sailan-huang/medicago-spatial-reproduction/actions/workflows/ci.yml)

基于 Shao et al., *Cell* (2026) 的公开数据，复现苜蓿根瘤 P1-P5 空间转录组的可计算干实验
主线。主流程使用全部 20 个公开根瘤对象和 4 个根尖对象，并固定作者 GitHub 代码提交；
同时保留一个 P3 切片的独立 Python 可重复分析作为轻量审计路径。

[论文 DOI](https://doi.org/10.1016/j.cell.2026.07.033) ·
[公开数据](https://db.cngb.org/stomics/stamrn/download/) ·
[作者代码](https://github.com/XiangSH111/Legume_Spatial_Atlas) ·
[多阶段 Word 复现报告](docs/author_reproduction_report_final.docx) ·
[单切片旧版报告](docs/medicago_spatial_reproduction_report.docx) ·
[质量审查记录](docs/quality_audit.md) ·
[Markdown 源稿](docs/analysis_report.md)

## 已完成内容

- 下载并校验全部 20 个 P1-P5 根瘤 h5ad：20,883 个 bin、40,160 个共享基因。
- 下载 4 个根尖对象，并完成根尖与根瘤的共享基因比较。
- 固定作者仓库 commit `2bc183e224e9c981bcd6d0e90b002fc624155264`，记录完整 SHA-256 manifest。
- 真实执行作者 `Cell_cluster.R`；仅应用三处 Seurat 6 API 兼容补丁并保留补丁记录。
- 按作者 `Harmony.R` 思路完成 20 切片 Seurat Spatial/Harmony/UMAP；初版 res 0.5 后做参数敏感性校准。
- 输出 31 张单页 PDF 结果图，`results/figures/full_reproduction/` 中只保留 PDF。
- 复现 Table S2-3 指定的 652 个分生区基因 Mfuzz、根瘤菌六簇 Mfuzz 及候选 TF 空间图。
- 重建阶段组织组成、marker、空间共表达重绘、GO、根尖比较、WGCNA 和 TF 靶程序。
- 生成中文无乱码 Word 报告，并自动检查 DOCX 包结构、中文字符、图片和 A4 页面。
- 读取并校验 `FP200000569BR_C5_bottom4_MXP3.h5ad`：1,284 个空间 bin、40,160 个基因。
- 重建每个 bin 的总计数、检测基因数、植物计数、根瘤菌计数和根瘤菌占比。
- 用同一基因展示原始计数与标准化表达，明确标准化对空间解释的影响。
- 仅使用植物基因独立完成 HVG、PCA、邻居图、UMAP 和两档 Leiden 聚类。
- 从论文 Table S1-5 和 Mt5.0 官方注释解析区域标记，输出点图和空间图。
- 比较独立聚类与作者组织分区，输出混淆矩阵、轮廓系数和空间邻域一致性。
- 输出 9 组核心 PDF 图、派生表、可执行 Notebook、Word 报告和测试。

## 主要结果

| 项目 | 结果 |
|---|---|
| 多阶段样本 | 20 个 P1-P5 根瘤切片 + 4 个根尖切片 |
| 公开根瘤 bin | 20,883（Table S1-3 为 20,841，差 42） |
| 共享基因 | 40,160 |
| 重建簇 / 作者组织标签 | 10 / 9 |
| 一致性（校准后） | ARI 0.094、NMI 0.186；基线为 0.067 / 0.174 |
| 作者单切片代码 | `FP200000343BR_C4_5_P4` 已跑通（三处 Seurat 6 补丁） |
| 单切片轻量分析 | P3，`FP200000569BR_C5_bottom4_MXP3`，1,284 bins |
| 植物 / 根瘤菌基因 | 34,349 / 5,811 |
| 独立分辨率 0.8 | 6 个簇，ARI 0.199、NMI 0.300（对照作者区域） |
| 方法质量指标 | PCA 轮廓系数、空间 6-近邻同类比例 |
| 标记验证 | 9 个可检测标记，其中 4 个的最高区域与 Table S1-5 预期一致 |
| 根瘤菌占比 | 感染区和交界区较高，固氮区低于感染区 |

多阶段图片中使用的是作者组织标签；当前 Seurat/Harmony 从头簇与作者标签的 ARI、NMI
较低，这一差异在报告中明确披露，不将标签重绘误称为无监督聚类完全复现。

[查看多阶段整合 UMAP PDF](results/figures/full_reproduction/A1_global_umap_by_tissue.pdf)

## 快速运行

依赖：Python 3.12、[uv](https://docs.astral.sh/uv/) 和 Node.js/npm。

Windows PowerShell：

```powershell
cd D:\课堂\cds
.\run.ps1
```

首次运行会创建 `.venv`、安装锁定的 Python 与 Node 依赖、下载公开数据、
检查 SHA-256、执行测试、从零运行 Notebook，并生成 Word 报告。

手动运行：

```powershell
uv venv .venv --python 3.12
uv pip install -r requirements.txt
npm install
.\.venv\Scripts\python.exe scripts\download_data.py
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -c "from analysis.reproduction import run_analysis; run_analysis()"
.\.venv\Scripts\python.exe scripts\build_report.py
```

完整作者代码导向流程（Windows，需 R 4.5.3 + Rtools45）：

```powershell
.\author_pipeline\run_author_pipeline.ps1
```

## 仓库结构

```text
analysis/                 可复用分析函数
config/analysis.yaml      参数、数据 URL 与 SHA-256
data/                     公开数据说明；原始文件不入 Git
notebooks/                 Notebook 源码与执行后的 .ipynb
author_pipeline/           作者代码导向的多阶段复现、表格与脚本
results/figures/full_reproduction/
                          31 张全切片 PDF；顶层其余 9 张为早期单切片审计
results/                   单切片 Python 审计结果
scripts/                  下载、报告生成与结果验证脚本
tests/                    输入契约和数据守恒测试
docs/author_reproduction_report_final.docx
                          多阶段方法、论文解析、图表、覆盖矩阵与边界
docs/medicago_spatial_reproduction_report.docx
                          单切片轻量复现报告
```

## 复现边界

本仓库已完成公开处理后数据支持的完整多切片整合、分生区和根瘤菌 Mfuzz、空间 marker、
阶段组成、根尖比较、重建 WGCNA 与补充表重绘。

RNA velocity 因缺少 spliced/unspliced layer 或 BAM、Monocle 3 因缺少作者 RDS、RCTD
因缺少单细胞参考矩阵、Giotto 因缺少原始对象与 1.0.4 环境，均不能严格重跑。论文中的
CRISPR、RNAi、GUS、NBT、ROS、EMSA、双荧光素酶、qRT-PCR、ARA 和显微表型属于湿实验，
不能由空间矩阵计算替代。逐面板说明见
`author_pipeline/results/tables/reproduction_coverage.csv`。

论文补充表 S1-3 对同一样本报告 1,270 个 cell/bin，而公开 `.h5ad` 为 1,284 个 bin。
本复现保留公开对象的 1,284 个 bin，并在 `run_metadata.json` 中记录该上游差异。

数据与第三方注释不随仓库分发，遵循各自上游条款。仓库代码采用 MIT License。

