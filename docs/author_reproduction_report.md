# 苜蓿根瘤空间转录组：作者代码导向的多阶段复现

**论文：** Shao et al. (2026). *Spatiotemporal co-transcriptomics uncovers coordinated rhizobia-legume stress programs supporting nitrogen fixation in Medicago*. Cell 189, 6847-6864.

**复现定位：** 以公开处理后数据为输入，最大限度复用作者公开代码和补充表，重建所有可计算的干实验证据；不把示意图、湿实验或缺少输入文件的分析伪称为“已复现”。

## 执行摘要

本复现使用论文提供的 20 个 P1-P5 根瘤空间转录组对象、4 个根尖对象和 Table S1-S4，并使用作者仓库 `XiangSH111/Legume_Spatial_Atlas` 的固定提交 `2bc183e224e9c981bcd6d0e90b002fc624155264`。公开根瘤对象合计 20,883 个空间 bin，论文 Table S1-3 汇总为 20,841 个 cell/bin，二者相差 42。复现保留公开对象本身，不无依据地删去 42 个 bin。

主流程遵循作者 `Harmony.R`：每个切片建立 Seurat Spatial 对象，使用 LogNormalize、2,000 个高变基因、PCA、按样本 Harmony 整合和 UMAP。作者代码的初版 resolution 0.5 得到 19 个细簇；结合论文最终展示的 9 类组织，进一步对 20/30 PC、k=10/20/30 和 0.10-0.50 分辨率做敏感性分析，并选择 20 PC、k=10、resolution 0.2 的 10 簇方案。与作者标签比较，ARI 从 0.067 提高到 0.094，NMI 从 0.174 提高到 0.186。调参使用作者标签作为基准，因此这是监督式视觉/结构校准，不包装成独立无监督发现。

作者 `Cell_cluster.R` 也在其代码指定的样本 `FP200000343BR_C4_5_P4` 上重新执行。由于环境为 Seurat 6.0.1，而不是论文年代的 Seurat 3.2.1，必须应用三处兼容补丁：移除旧 `SCTransform` 的 `min.cells` 参数、将 `SpatiallyVariableFeatures(selection.method=)` 改为 `method=`、把 `avg_logFC` 改为 `avg_log2FC` 并保证热图使用 SCT scale-data。补丁没有替换核心分析算法；该运行生成了 QC、elbow、UMAP、空间高变基因、聚类、marker 热图和 marker 表。

## 1. 文献在研究什么

论文要回答的核心问题是：在苜蓿与 *Sinorhizobium meliloti* 形成固氮根瘤的过程中，宿主细胞和根瘤菌的转录程序如何在时间和空间上协同变化，哪些调控因子维持根瘤分生组织并支持固氮。

研究对象是形成无限型根瘤的蒺藜苜蓿 *Medicago truncatula*。作者采集 P1-P5 五个发育阶段：P1 为 3 dpi 根瘤原基，P2 为 7 dpi 半圆根瘤，P3 为 14 dpi 圆形根瘤，P4 为 21 dpi 椭圆根瘤，P5 为 28 dpi 成熟根瘤。Stereo-seq 使用混合探针同时捕获植物 mRNA 和细菌 RNA，因此同一个空间 bin 可同时包含宿主与根瘤菌信息。

作者的主要发现包括：

- 构建 20 个切片的宿主-根瘤菌共转录组图谱，注释出皮层、维管束、分生区、近端/远端感染区、过渡区、固氮区和衰老区等 9 类组织。
- 根瘤菌转录本随发育逐渐增加，并在成熟根瘤的固氮区形成明显的空间分布。
- 利用 Mfuzz、空间共表达、RNA velocity、Monocle 3 和 WGCNA 组织发育程序，提出从分生组织向成熟固氮组织的分化路径。
- 鉴定 MtDOF53 与 MtERF82 为维持无限型根瘤分生组织的重要候选因子。
- 发现 MtERF71 与 MtCBF1 通过调节 ROS 稳态和共生基因表达支持高效固氮，说明“胁迫响应”在共生中并非单纯有害。

## 2. 作者的整体思路

论文采用“先建立图谱，再提取程序，最后做功能验证”的漏斗式设计。

第一步是湿实验取样与建库：获取五个阶段的根瘤组织，进行冷冻包埋、切片、Stereo-seq 捕获和测序。第二步是干实验重建：对 bin × gene 矩阵做过滤、整合、降维、聚类和 marker 注释，建立跨阶段空间图谱。第三步是从图谱中提出候选机制：比较阶段组成，重建分生区时间程序，分析宿主-根瘤菌空间共表达和 WGCNA 网络，筛选调控因子。第四步回到湿实验：用启动子-GUS、原位杂交、RNAi、SRDX、CRISPR、NBT、EMSA、双荧光素酶、qRT-PCR 和乙炔还原实验验证表达、表型和分子互作。

干实验回答“哪些细胞、哪些区域、哪些基因程序相关”；湿实验回答“这个因子是否真的影响根瘤发育、ROS 或固氮”。二者不能互相替代。

## 3. 本次复现实际做了什么

| 模块 | 方法 | 主要输出 |
|---|---|---|
| 数据与代码审计 | 20 个根瘤对象、4 个根尖对象、Table S1-S4、固定作者 commit | `run_summary.json`、代码 manifest、输入 SHA-256 |
| 作者单切片代码 | 作者 `Cell_cluster.R`，三处 Seurat 6 兼容补丁 | 7 张验证 PDF、marker 表、`data.RDS` |
| 多切片整合 | LogNormalize、2,000 HVG、PCA、Harmony；作者基线 res 0.5，基准调参后 20 PC/k=10/res 0.2 | 20,883 bins、10 个主簇 |
| 空间图谱 | 作者组织标签、代表性切片、全切片补图 | A1-A8 |
| 时间程序 | 准确使用 Table S2-3 的 652 个分生区基因，Mfuzz 18 簇 | B1、B1b |
| 根瘤菌时间程序 | 6 簇 Mfuzz | B6 |
| 候选因子空间定位 | MtDOF53、MtERF82 的 P1-P5 表达图 | B7 |
| marker 与组成 | Table S1-5 marker、组织组成、alluvial、根瘤菌 UMI 比例 | B2-B5 |
| 宿主-根瘤菌模块 | Table S2-4、S2-5 的模块大小与 GO | C1-C2 |
| 发育与宿主 GO | Table S2-2、S2-7 | C5 |
| 根与根瘤比较 | 4 个根尖对象与根瘤共享基因整合、top markers | D1-D2 |
| WGCNA | 5 阶段 pseudobulk、3,000 个阶段变异最大基因、作者 power=6 思路 | D3-D4 |
| TF 调控补充 | Table S4 的靶基因、SRDX DEG、GO、空间靶程序 | E1-E4 |

### 为什么“全部切片”的图没有显得更多？

之前顶层 `results/figures/` 放的是早期单切片流程的 9 张图；完整多切片流程的 29 张图放在
`author_pipeline/results/figures/`，所以从顶层目录看会误以为没有增加。现在完整结果统一复制到
`results/figures/full_reproduction/`，并新增 marker 空间程序和圆形 WGCNA 网络，共 31 张 PDF。

“31 张结果图”不等于“31 个原文主图面板”。原文 Figure 1-6 中大量面板是显微照片、GUS/NBT
染色、EMSA、双荧光素酶和植株表型；另一些分析缺少作者原始对象。真正能重画的计算面板会产出独立
PDF，不能计算的面板不会被伪造。逐面板对应关系以 `reproduction_coverage.csv` 为准。

![作者代码重建的整合组织 UMAP](../results/figures/full_reproduction/A1_global_umap_by_tissue.pdf)

图 1. 20 个 P1-P5 切片的 Harmony 整合 UMAP，颜色为作者组织注释。该图展示公开数据可重建跨阶段图谱，但颜色是作者标签，不代表本次从头注释已达到原注释精度。

![原始单切片空间共检测](../results/figures/full_reproduction/A6_rhizobia_spatial_main.pdf)

图 2. 每个阶段一个代表性切片的宿主-根瘤菌共检测图。红色表示同一 60-bp bin 同时检测到植物和根瘤菌基因；灰色表示仅检测到宿主或未感染。

![全部切片空间共检测](../results/figures/full_reproduction/A7_rhizobia_spatial_all_samples.pdf)

图 3. 全部 20 个切片的共检测补图。因为公开对象只有 60-bp 聚合 bin，原论文中依赖 10-bp bin 的黄色“高度感染区域”不能在完全相同分辨率上重建。

![分生区 Mfuzz 时间程序](../results/figures/full_reproduction/B1_mfuzz_meristem.pdf)

图 4. 使用 Table S2-3 的 652 个分生区基因生成的 18 个 Mfuzz 程序。灰线为单基因，红线为簇均值。

![分生区程序热图](../results/figures/full_reproduction/B1b_meristem_heatmap.pdf)

图 5. 同一 652 个基因按 Mfuzz 簇排序的 P1-P5 标准化表达热图。

![根瘤菌 Mfuzz](../results/figures/full_reproduction/B6_rhizobial_mfuzz.pdf)

图 6. 根瘤菌基因的 6 个时间程序，对应可计算的 Figure S1G 部分。多数程序在后期增强，与根瘤菌逐渐占据成熟根瘤的生物学解释一致。

![候选 TF 空间图](../results/figures/full_reproduction/B7_candidate_tf_spatial.pdf)

图 7. MtDOF53 与 MtERF82 在五个阶段的代表性空间切片中表达。为零的 bin 用灰色显示，阳性细胞使用连续色阶。

![九类组织 marker 空间程序](../results/figures/full_reproduction/A9_marker_program_spatial.pdf)

图 8. 对应 Figure 2D 可计算部分的九类组织 marker 空间程序。每个阶段选一个公开代表性切片，红色越深表示标准化表达越高。

![阶段组织组成](../results/figures/full_reproduction/B4_stage_alluvial.pdf)

图 9. 作者注释的组织组成随 P1-P5 的变化。该图直接从所有公开 bin 计数，不复用论文的原始绘图数据。

![根和根瘤比较](../results/figures/full_reproduction/D2_root_vs_nodule_umap.pdf)

图 10. 根尖与根瘤共享基因的整合 UMAP。根与根瘤分离明显，说明组织身份是主导转录差异；这是 Figure S2 中可重建的静态比较部分。

![重建 WGCNA 网络](../results/figures/full_reproduction/D3_wgcna_network_heatmap.pdf)

图 11. 基于五阶段 pseudobulk 的 WGCNA 网络热图。为保持 PDF 清晰且适合版本控制，图中显示按模块分层的代表基因；完整模块表保留所有 3,000 个输入基因。

![WGCNA 圆形网络](../results/figures/full_reproduction/D5_wgcna_circular_network.pdf)

图 12. 对应 Figure 4H 视觉结构的紧凑圆形 WGCNA 网络。节点颜色为共表达模块，大小反映连接度；该图是公开数据重建，不是作者原始 8,901 基因网络。

![WGCNA module-trait](../results/figures/full_reproduction/D4_wgcna_module_trait.pdf)

图 13. 模块特征基因与发育阶段、组织比例的关联。

![TF 靶基因数量](../results/figures/full_reproduction/E1_tf_target_counts.pdf)

图 14. Table S4-1 中 MtERF71 和 MtCBF1 的预测直接靶基因。修复表头说明行后，数量分别为 570 与 1,186，和论文正文一致。

### 参数调优思路

调参不是把所有图强行改成论文的像素外观。先将论文方法明确的 9 类组织和 20 PC 作为结构目标，再保留作者标签不参与聚类本身，只用于选择图的展示参数。扫描范围包括 20/30 个 Harmony 维度、10/20/30 个最近邻和 0.10-0.50 Louvain 分辨率。要求簇数位于 9-10，并以 ARI 与 NMI 的综合得分选择稳定折中点，最终参数为 20 PC、k=10、resolution=0.2。完整 42 组扫描结果保存在 `author_pipeline/results/tables/cluster_parameter_sweep.csv`。

共检测图采用更保守的 `>=5 个根瘤菌基因` 作为“较可信共检测”阈值。原因是公开对象是 60-bp bin，若只要 1 个根瘤菌基因就判红，低深度 bin 几乎全部变红；而论文原 60-bp 图并非这种效果。该阈值是被明确记录的可视化规则，不改变 UMAP 聚类或原始表达矩阵。

## 4. 为什么图片与原文献不完全一样

第一，原始作者 RDS 与公开 h5ad 不是同一个对象。公开数据是已经聚合、注释过的 bin 级对象，作者原分析使用了他们内部的 Seurat 对象、额外过滤和手工组织判断。本次没有原始 `Medicago_nodule.RDS`，只能用公开矩阵重建。

第二，版本不同。论文使用 Seurat 3.2.1，当前环境是 Seurat 6.0.1 与 Harmony 2.0.5。Seurat 5/6 的 layer、SCT 和 marker 接口发生变化，因此原脚本需要兼容补丁。即使保留同一算法，PCA、邻接图、Leiden/Louvain 和 UMAP 的数值细节也不会逐点相同。

第三，bin 数不同。公开数据为 20,883 bins，Table S1-3 为 20,841，相差 42。作者可能在上游做了额外过滤。为了可审计，本次没有为了追求数字一致而删除 bin。

第四，作者的 9 类标签包含人工解剖和 marker 交叉验证，不是单一算法输出。本次同时保留作者标签用于可视化和注释依据，并独立生成 Seurat 簇用于一致性检查。调参后 10 个主簇与作者标签的 ARI 为 0.094、NMI 为 0.186；这是改善后的结果，但仍说明当前全局簇并不等价于作者精细组织标签，不能把 A1 的标签图解释为无监督聚类完全复现。

第五，部分图是“公开补充结果重绘”，不是重跑原始环境。例如 Giotto 共表达模块和 GO、Table S4 的 FIMO 靶基因结果。作者代码仓库没有包含 Giotto 1.0.4 对象和全部中间矩阵。

第六，原论文中的湿实验照片、GUS/NBT 染色、EMSA、双荧光素酶和植物表型不可能由空间转录组矩阵生成。相同标题不等于同一证据类型。

## 5. 是否使用了论文提到的 GitHub 代码

是。代码来源固定为 `https://github.com/XiangSH111/Legume_Spatial_Atlas`，commit 为 `2bc183e224e9c981bcd6d0e90b002fc624155264`。仓库中的 `author_code_manifest.tsv` 记录了作者 `code/` 目录下每个文件的 SHA-256。

作者 `Cell_cluster.R` 已在其指定的 `FP200000343BR_C4_5_P4` 上真实执行。执行前由脚本自动对三处 Seurat 6 API 不兼容处应用补丁，并保留原始仓库作为 `external/` 下的只读审计对象。因此准确表述是：

> 作者原始脚本在重建兼容输入并应用三处明确的 Seurat 6 兼容补丁后成功执行，不是未经修改的原样执行。

作者 `Harmony.R` 的核心组织逻辑用于多切片整合：单切片对象、合并、高变基因、PCA、Harmony、UMAP、邻居图与 resolution 0.5 聚类。当前脚本重新实现了 I/O 与绘图，但没有把作者的主算法替换成另一套工具。

## 6. 能复现到什么程度

| 论文内容 | 当前状态 | 原因 |
|---|---|---|
| Figure 1B 宿主-根瘤菌空间共检测 | 部分复现 | 公开数据只有 60-bp bin；10-bp bin 未公开 |
| Figure 1C marker 热图 | 复现 | Table S1-5 和公开矩阵可用 |
| Figure 1D UMAP/空间组织 | 部分复现 | 作者标签可绘制；从头聚类受版本与上游过滤影响 |
| Figure 2B 组成与 Sankey | 复现 | 阶段和组织标签可直接统计 |
| Figure 2C/4G GO | 补充数据重绘 | 原始富集中间表和软件环境未公开 |
| Figure 3A 分生区 Mfuzz | 复现 | 精确使用 Table S2-3 的 652 个基因 |
| Figure 3B/C 候选 TF 空间图 | 复现 | 公共基因矩阵包含对应基因 |
| Figure 4A/B 空间共表达 | 补充数据重绘 | Giotto 1.0.4 原始对象未公开 |
| Figure 4H WGCNA | 部分重建 | 原始 `expression.txt` 缺失；使用阶段 pseudobulk |
| Figure S1G 根瘤菌 Mfuzz | 复现 | 公共根瘤菌基因可重建六簇程序 |
| Figure S2 根/根瘤比较 | 部分复现 | 静态图谱和 marker 可做；Monocle 3 输入缺失 |
| Table S4 TF 靶基因/DEG/GO | 补充数据重算与可视化 | 不包含原湿实验验证 |
| 所有 CRISPR/RNAi/GUS/NBT/EMSA/荧光素酶/ARA 图 | 不可计算复现 | 需要植物、细菌与分子实验材料 |

完整的面板级对应表见 `author_pipeline/results/tables/reproduction_coverage.csv`，运行摘要与输入哈希见 `author_pipeline/results/tables/run_summary.json`。

## 7. 无法严格重跑的分析

RNA velocity 需要 spliced/unspliced layer 或 BAM。公开 h5ad 中没有这些层，不能仅靠普通表达矩阵推断真实速度场。

Monocle 3 需要作者的 `Medicago_part_nodule.RDS`；该对象没有随公开数据发布。当前 Windows 环境中 `monocle3` 还受 `BPCells` 原生包构建问题影响，因此不把替代 pseudotime 当作原结果。

RCTD 需要作者使用的单细胞参考矩阵和 barcode。公开仓库只提供调用代码，没有参考数据，因此不能得到同一细胞类型权重。

Giotto 共表达分析的原始对象、邻接矩阵和 1.0.4 环境未发布；本复现复算并重绘了公开的模块和 GO 结果。

WGCNA 原始 `expression.txt` 未发布。本次从公开空间数据构建五阶段 pseudobulk，并选择 3,000 个阶段变异最大的基因。该方法保留作者 WGCNA 的 signed adjacency、power 6、TOM、动态切树与 module-trait 思路，但不能宣称与作者网络节点逐个一致。

## 8. 正确性与质量检查

所有最终图只以单页 PDF 保存在 `results/figures/full_reproduction/`，无 PNG/SVG 混入。PDF 检查包括文件存在、非空、单页和可解析。表格检查包括 20,883 行整合元数据、20 个样本、9 个作者组织标签、调参后的 10 个重建簇，以及 ARI/NMI 范围。

数据检查保留 20 个根瘤对象的 40,160 个共享基因，并输出每个输入文件的 SHA-256。作者代码 manifest 与 commit 固定。Table S4-1 的标题、说明行和 FIMO 注释不会再被误当为生物样本；MtERF71/MtCBF1 的靶基因数量已精确核为 570/1,186。

图和文字分开验证。图 PDF 先渲染为预览图再做目视审查，Word 报告再验证 XML 包结构、中文字符、嵌入图片数量和页面尺寸，避免“扩展名是 docx、内容却打不开”的情况。

## 9. 结论

在公开处理后数据、补充表和作者代码可提供的范围内，本复现覆盖了可计算的高价值主线：跨阶段整合、空间宿主-根瘤菌检测、marker、组织组成、分生区 652 基因 Mfuzz、根瘤菌 Mfuzz、候选 TF 空间图、根尖比较、WGCNA、TF 靶基因和补充 GO。作者 `Cell_cluster.R` 在明确兼容补丁下已实际跑通。

严格不能复现的是输入本身缺失的速度/拟时序/RCTD/Giotto 对象，以及依赖活体植物和分子实验的全部湿实验。把这些结果画成相似外观的替代图会制造错误科学证据，因此本报告保留边界，不追求“看起来像论文”而牺牲真实性。

## 附录：运行与文件

作者代码固定提交：`2bc183e224e9c981bcd6d0e90b002fc624155264`

主要运行入口：`author_pipeline/run_author_pipeline.ps1`

作者单切片验证输出：`author_pipeline/results/author_code_validation/`

全部结果图：`results/figures/full_reproduction/`，仅 PDF。

全部派生表和哈希：`author_pipeline/results/tables/`

原始论文副本：`docs/Shao_et_al_2026_Cell_Medicago_nodule_spatial_transcriptomics.pdf`

项目地址：https://github.com/sailan-huang/medicago-spatial-reproduction
