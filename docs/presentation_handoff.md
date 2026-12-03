# 课堂汇报交接说明

## 推荐汇报主线

建议用 6 张内容页讲完：

1. **论文问题**：苜蓿根瘤中，宿主与根瘤菌如何在时间和空间上协同完成固氮？
2. **研究设计**：P1-P5、20 个 Stereo-seq 切片，同时捕获植物和根瘤菌 RNA。
3. **干实验复现**：公开矩阵 → Seurat/Harmony → 空间图谱 → Mfuzz → 空间 marker → WGCNA → TF 靶程序。
4. **核心结果**：跨阶段图谱、发育阶段组成、652 基因分生区程序、MtDOF53/MtERF82 空间定位。
5. **与原论文的关系**：方法链和主要空间结构接近；因版本、原始 RDS、bin 分辨率和缺失对象而无法逐像素一致。
6. **湿实验边界与结论**：计算可以提出候选和建立图谱，但不能替代 CRISPR、GUS、EMSA、ARA 等验证。

## 可直接用于 PPT 的图

| 页面主题 | PDF | 推荐用途 |
|---|---|---|
| 整体图谱 | `results/figures/full_reproduction/A1_global_umap_by_tissue.pdf` | 展示 20 切片整合和 9 类组织 |
| 宿主-根瘤菌 | `results/figures/full_reproduction/A6_rhizobia_spatial_main.pdf` | 展示 P1-P5 共检测梯度 |
| 全部切片 | `results/figures/full_reproduction/A7_rhizobia_spatial_all_samples.pdf` | 备份页或展示数据量 |
| 空间 marker | `results/figures/full_reproduction/A9_marker_program_spatial.pdf` | 对应原文 Figure 2D |
| 分生区程序 | `results/figures/full_reproduction/B1_mfuzz_meristem.pdf` | 对应原文 Figure 3A |
| 分生区热图 | `results/figures/full_reproduction/B1b_meristem_heatmap.pdf` | 备份页 |
| 根瘤菌程序 | `results/figures/full_reproduction/B6_rhizobial_mfuzz.pdf` | 对应 Figure S1G |
| 候选 TF | `results/figures/full_reproduction/B7_candidate_tf_spatial.pdf` | 对应 Figure 3B/C |
| 阶段组成 | `results/figures/full_reproduction/B4_stage_alluvial.pdf` | 对应 Figure 2B |
| 根和根瘤 | `results/figures/full_reproduction/D2_root_vs_nodule_umap.pdf` | 对应 Figure S2 |
| WGCNA | `results/figures/full_reproduction/D5_wgcna_circular_network.pdf` | 对应 Figure 4H 的视觉结构 |
| TF 靶基因 | `results/figures/full_reproduction/E1_tf_target_counts.pdf` | 570 与 1,186 个预测靶基因 |

## 推荐讲稿

> 本文用 Stereo-seq 同时捕获苜蓿和根瘤菌转录本，建立了 P1 到 P5 的根瘤时空图谱。干实验部分先做切片级 QC 和 Harmony 整合，再注释九类组织，随后分析阶段组成、分生区时间程序、空间共表达和 WGCNA。湿实验部分进一步用转基因、CRISPR、GUS、NBT、EMSA 和固氮活性实验验证候选基因。
>
> 本次复现使用公开的 20 个根瘤切片和 4 个根尖切片，共 20,883 个空间 bin。按照作者 Harmony 流程整合后，对参数做了合理校准，最终得到 10 个主簇；与作者 9 类标签的 ARI 为 0.094、NMI 为 0.186。这个数值说明公开数据能够恢复主要空间结构，但公开对象不是作者原始 RDS，不能期待逐点一致。
>
> 我们复现了 652 个分生区基因的 Mfuzz 时间程序、根瘤菌的六类时间程序、九类 marker 空间图，以及 MtDOF53 和 MtERF82 的分布。宿主-根瘤菌共检测呈现明显的阶段变化。图中采用至少 5 个根瘤菌基因作为较可信共检测阈值，以避免低深度 bin 的假阳性。
>
> 与原论文差异最大的地方来自数据边界，而不是随意绘图：公开数据只有 60-bp bin，不能重建 10-bp 的高度感染层；RNA velocity、Monocle 3、RCTD 和原始 Giotto/WGCNA 对象缺少输入；所有分子与植物表型图都必须通过湿实验完成。因此，本复现的结论是“尽可能重建可计算证据”，而不是声称完整重做整篇论文。

## 汇报时必须避免的说法

- 不要说“完全复现全部 Figure 1–6”。
- 不要说本次 UMAP 就是作者原始 UMAP。
- 不要把 `A1` 的作者标签颜色说成本项目从头注释的结果。
- 不要说 WGCNA 与作者 8,901 基因网络完全一致。
- 不要把根瘤菌 UMI 比例解释成细菌数量或固氮效率。

## 最终材料

- Word 报告：`docs/author_reproduction_report_final.docx`
- 31 张结果 PDF：`results/figures/full_reproduction/`
- 逐面板覆盖：`author_pipeline/results/tables/reproduction_coverage.csv`
- 参数扫描：`author_pipeline/results/tables/cluster_parameter_sweep.csv`
- 最终参数：`author_pipeline/results/tables/selected_cluster_parameters.csv`
- 原论文：`docs/Shao_et_al_2026_Cell_Medicago_nodule_spatial_transcriptomics.pdf`
