source(file.path("author_pipeline", "scripts", "common.R"))

message("Loading integrated Seurat object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
meta <- merged@meta.data
counts <- GetAssayData(merged, assay = "Spatial", layer = "counts")

if (!"author_organ" %in% colnames(meta)) {
  meta$author_organ <- meta$organ
}
if (!"author_cluster" %in% colnames(meta)) {
  meta$author_cluster <- meta$seurat_clusters
}
meta$phase <- factor(meta$phase, levels = c("P1", "P2", "P3", "P4", "P5"))

plant_genes <- grep("^MtrunA17", rownames(counts), value = TRUE)
rhizobia_genes <- grep("^SM-", rownames(counts), value = TRUE)
meta$plant_genes_detected <- Matrix::colSums(counts[plant_genes, , drop = FALSE] > 0)
meta$rhizobia_genes_detected <- Matrix::colSums(counts[rhizobia_genes, , drop = FALSE] > 0)
meta$rhizobia_gene_fraction <- meta$rhizobia_genes_detected /
  pmax(1, meta$plant_genes_detected + meta$rhizobia_genes_detected)
meta$rhizobia_only <- meta$plant_genes_detected == 0 & meta$rhizobia_genes_detected > 0
meta$both_kingdoms <- meta$plant_genes_detected > 0 & meta$rhizobia_genes_detected > 0
meta$infection_class <- ifelse(
  meta$rhizobia_only,
  "Rhizobia only",
  ifelse(
    meta$both_kingdoms & meta$rhizobia_genes_detected >= 5,
    "Host + rhizobia (>=5 rhizobial genes)",
    "Host only / low rhizobial signal"
  )
)
merged$plant_genes_detected <- meta$plant_genes_detected
merged$rhizobia_genes_detected <- meta$rhizobia_genes_detected
merged$rhizobia_gene_fraction <- meta$rhizobia_gene_fraction
merged$infection_class <- meta$infection_class

umap <- as.data.frame(Embeddings(merged, "umap")[, 1:2])
colnames(umap) <- c("UMAP_1", "UMAP_2")
plot_meta <- cbind(meta, umap)

tissue_levels <- c(
  "Cortex_1", "Cortex_2", "Vascular bundle", "Meristematic zone",
  "Proximal infection zone", "Distal infection zone", "Interzone",
  "Nitrogen fixation zone", "Senescence zone"
)
plot_meta$author_organ <- factor(
  plot_meta$author_organ,
  levels = intersect(tissue_levels, unique(plot_meta$author_organ))
)

tissue_palette <- c(
  "Cortex_1" = "#4C78A8",
  "Cortex_2" = "#9ECAE9",
  "Vascular bundle" = "#8C8C8C",
  "Meristematic zone" = "#E45756",
  "Proximal infection zone" = "#F2A93B",
  "Distal infection zone" = "#B279A2",
  "Interzone" = "#72B7B2",
  "Nitrogen fixation zone" = "#54A24B",
  "Senescence zone" = "#B07AA1"
)
phase_palette <- c(
  "P1" = "#B8C7D9",
  "P2" = "#79A9D1",
  "P3" = "#E39A6D",
  "P4" = "#B66B9B",
  "P5" = "#4E9F6B"
)

base_theme <- theme_publication(10)

p_umap_organ <- ggplot(
  plot_meta,
  aes(UMAP_1, UMAP_2, color = author_organ)
) +
  geom_point(size = 0.65, alpha = 0.85) +
  scale_color_manual(values = tissue_palette, drop = TRUE) +
  guides(color = guide_legend(override.aes = list(size = 2.5), ncol = 1)) +
  labs(
    title = "Integrated Medicago nodule atlas",
    subtitle = "20 sections, P1-P5; Harmony embedding",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Author annotation"
  ) +
  base_theme
save_pdf(p_umap_organ, file.path(figure_root, "A1_global_umap_by_tissue.pdf"), 8, 6.5)

p_umap_phase <- ggplot(
  plot_meta,
  aes(UMAP_1, UMAP_2, color = phase)
) +
  geom_point(size = 0.65, alpha = 0.8) +
  scale_color_manual(values = phase_palette) +
  labs(
    title = "Developmental stages in the integrated embedding",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Stage"
  ) +
  base_theme
save_pdf(p_umap_phase, file.path(figure_root, "A2_global_umap_by_phase.pdf"), 7, 5.8)

p_umap_cluster <- DimPlot(
  merged,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.6
) +
  labs(title = "Harmony + Seurat clusters", x = "UMAP 1", y = "UMAP 2") +
  base_theme
save_pdf(p_umap_cluster, file.path(figure_root, "A3_global_umap_clusters.pdf"), 8, 6.5)

stage_composition <- plot_meta %>%
  count(phase, author_organ, name = "n_bins") %>%
  group_by(phase) %>%
  mutate(fraction = n_bins / sum(n_bins)) %>%
  ungroup()
write.csv(
  stage_composition,
  file.path(table_root, "stage_tissue_composition.csv"),
  row.names = FALSE
)

p_composition <- ggplot(
  stage_composition,
  aes(phase, fraction, fill = author_organ)
) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_fill_manual(values = tissue_palette) +
  labs(
    title = "Cell-state composition across nodule development",
    x = "Stage",
    y = "Fraction of spatial bins",
    fill = "Annotation"
  ) +
  base_theme
save_pdf(p_composition, file.path(figure_root, "A4_stage_composition.pdf"), 9, 5)

qc_summary <- plot_meta %>%
  group_by(sample, phase) %>%
  summarise(
    n_bins = n(),
    median_umi = median(nCount_Spatial, na.rm = TRUE),
    median_gene = median(nFeature_Spatial, na.rm = TRUE),
    median_rhizobia_gene_fraction = median(rhizobia_gene_fraction, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(qc_summary, file.path(table_root, "sample_qc_summary.csv"), row.names = FALSE)

p_qc <- ggplot(qc_summary, aes(phase, median_umi, color = phase)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "grey35") +
  geom_jitter(width = 0.08, size = 2.4, alpha = 0.9) +
  scale_color_manual(values = phase_palette, guide = "none") +
  scale_y_log10() +
  labs(
    title = "Sequencing depth across samples",
    x = "Stage",
    y = "Median UMI per bin (log10)"
  ) +
  base_theme
save_pdf(p_qc, file.path(figure_root, "A5_sample_qc.pdf"), 6.5, 4.8)

# One representative section per stage for the main spatial figure.
representatives <- c(
  P1 = "FP200000598BR_D4_MX_P1_1",
  P2 = "P2_SS200000127BL_B2_1_MXP2",
  P3 = "FP200000569BR_C5_bottom4_MXP3",
  P4 = "FP200000569BR_C3_bottom1_P4",
  P5 = "FP200000343BR_E3_P5_P5"
)
rep_meta <- plot_meta %>%
  filter(sample == representatives[as.character(phase)])
rep_meta$phase <- factor(rep_meta$phase, levels = names(representatives))

p_spatial_main <- ggplot(
  rep_meta,
  aes(spatial_x, spatial_y, color = infection_class)
) +
  geom_point(size = 0.75, shape = 15) +
  scale_color_manual(
    values = c(
      "Host only / low rhizobial signal" = "#D9D9D9",
      "Host + rhizobia (>=5 rhizobial genes)" = "#C53434",
      "Rhizobia only" = "#E2C400"
    )
  ) +
  scale_y_reverse() +
  coord_equal() +
  facet_wrap(~phase, nrow = 1) +
  labs(
    title = "Host-rhizobium co-detection across nodule development",
    x = "Bin x",
    y = "Bin y",
    color = "Detection"
  ) +
  base_theme +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_pdf(p_spatial_main, file.path(figure_root, "A6_rhizobia_spatial_main.pdf"), 13, 4)

# All 20 sections, same encoding, provided as a supplement.
p_spatial_all <- ggplot(
  plot_meta,
  aes(spatial_x, spatial_y, color = infection_class)
) +
  geom_point(size = 0.45, shape = 15) +
  scale_color_manual(
    values = c(
      "Host only / low rhizobial signal" = "#D9D9D9",
      "Host + rhizobia (>=5 rhizobial genes)" = "#C53434",
      "Rhizobia only" = "#E2C400"
    )
  ) +
  scale_y_reverse() +
  facet_wrap(~sample, ncol = 4, scales = "free") +
  labs(
    x = "Bin x",
    y = "Bin y",
    color = "Detection"
  ) +
  base_theme +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_pdf(p_spatial_all, file.path(figure_root, "A7_rhizobia_spatial_all_samples.pdf"), 14, 18)

# Spatial atlas colored by the author's tissue annotation.
p_spatial_annotation <- ggplot(
  plot_meta,
  aes(spatial_x, spatial_y, color = author_organ)
) +
  geom_point(size = 0.45, shape = 15) +
  scale_color_manual(values = tissue_palette, drop = TRUE) +
  scale_y_reverse() +
  facet_wrap(~sample, ncol = 4, scales = "free") +
  labs(
    title = "Spatial tissue atlas across all recovered sections",
    x = "Bin x",
    y = "Bin y",
    color = "Tissue"
  ) +
  base_theme +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_pdf(p_spatial_annotation, file.path(figure_root, "A8_spatial_tissue_all_samples.pdf"), 14, 18)

write.csv(
  data.frame(
    sample = names(representatives),
    selected = unname(representatives)
  ),
  file.path(table_root, "representative_sections.csv"),
  row.names = FALSE
)

message("Core atlas figures complete")

