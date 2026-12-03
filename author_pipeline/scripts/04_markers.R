source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages({
  library(readr)
  library(pheatmap)
})

message("Loading integrated object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
merged$author_organ <- factor(
  merged$author_organ,
  levels = c(
    "Cortex_1", "Cortex_2", "Vascular bundle", "Meristematic zone",
    "Proximal infection zone", "Distal infection zone", "Interzone",
    "Nitrogen fixation zone", "Senescence zone"
  )
)

marker_table <- read_csv(
  file.path(input_root, "markers_S1_5.csv"),
  show_col_types = FALSE
)
features <- unique(marker_table$gene_id)
features <- intersect(features, rownames(merged))
if (length(features) < 20) {
  stop("Too few published marker genes are available")
}

Idents(merged) <- "author_organ"
dot <- DotPlot(
  merged,
  features = features,
  group.by = "author_organ",
  assay = "Spatial",
  dot.scale = 5
) +
  RotatedAxis() +
  scale_color_gradientn(
    colours = c("#F7FBFF", "#F7B799", "#B30000"),
    name = "Mean expression"
  ) +
  labs(
    title = "Published cell-type markers in the integrated atlas",
    x = "",
    y = "Author tissue annotation"
  ) +
  theme_publication(9) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1))
save_pdf(dot, file.path(figure_root, "B2_marker_dotplot.pdf"), 18, 6.5)

avg <- AverageExpression(
  merged,
  features = features,
  group.by = "author_organ",
  assays = "Spatial",
  layer = "data",
  verbose = FALSE
)$Spatial
avg_names <- gsub("-", "_", sub("^g", "", colnames(avg)))
avg <- avg[, match(levels(merged$author_organ), avg_names), drop = FALSE]
colnames(avg) <- levels(merged$author_organ)
scaled <- t(scale(t(as.matrix(avg))))
scaled[is.na(scaled)] <- 0
scaled <- pmax(pmin(scaled, 2.5), -2.5)
colnames(scaled) <- gsub("^g", "", colnames(scaled))

gene_symbols <- setNames(marker_table$gene_symbol, marker_table$gene_id)
rownames(scaled) <- ifelse(
  rownames(scaled) %in% names(gene_symbols),
  gene_symbols[rownames(scaled)],
  rownames(scaled)
)
rownames(scaled) <- make.unique(rownames(scaled))

pdf(
  file.path(figure_root, "B3_marker_heatmap.pdf"),
  width = 9,
  height = 10,
  useDingbats = FALSE
)
pheatmap(
  scaled,
  color = colorRampPalette(c("#2C4A8A", "white", "#B2182B"))(101),
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  fontsize_row = 6.5,
  fontsize_col = 8,
  angle_col = 45,
  border_color = NA,
  main = "Marker expression across annotated nodule zones"
)
dev.off()

write.csv(
  as.data.frame(as.matrix(avg)) %>% tibble::rownames_to_column("gene_id"),
  file.path(table_root, "author_region_marker_average_expression.csv"),
  row.names = FALSE
)

# Figure 2D-style multi-stage spatial marker panel.
representatives <- c(
  P1 = "FP200000598BR_D4_MX_P1_1",
  P2 = "P2_SS200000127BL_B2_1_MXP2",
  P3 = "FP200000569BR_C5_bottom4_MXP3",
  P4 = "FP200000569BR_C3_bottom1_P4",
  P5 = "FP200000343BR_E3_P5_P5"
)
zone_markers <- c(
  "Cortex_1" = "MtDES",
  "Cortex_2" = "MtPT1",
  "Vascular bundle" = "MtPHO1.1",
  "Meristematic zone" = "MtPLT3",
  "Proximal infection zone" = "MtNOD25",
  "Distal infection zone" = "MtENOD8.1",
  "Interzone" = "MtSymCRK",
  "Nitrogen fixation zone" = "MtNCR160",
  "Senescence zone" = "MtCYP"
)
marker_lookup <- marker_table %>%
  filter(gene_symbol %in% zone_markers) %>%
  distinct(gene_symbol, .keep_all = TRUE)
zone_gene_ids <- setNames(marker_lookup$gene_id, marker_lookup$gene_symbol)
stopifnot(all(unname(zone_markers) %in% names(zone_gene_ids)))

plot_meta <- merged@meta.data
plot_meta$phase <- factor(plot_meta$phase, levels = names(representatives))
plot_meta <- plot_meta[
  plot_meta$sample == representatives[as.character(plot_meta$phase)],
  ,
  drop = FALSE
]
expr <- GetAssayData(merged, assay = "Spatial", layer = "data")
spatial_markers <- lapply(names(zone_markers), function(zone) {
  symbol <- zone_markers[[zone]]
  data.frame(
    zone = zone,
    marker = symbol,
    phase = plot_meta$phase,
    spatial_x = plot_meta$spatial_x,
    spatial_y = plot_meta$spatial_y,
    expression = as.numeric(expr[zone_gene_ids[[symbol]], rownames(plot_meta)])
  )
})
spatial_markers <- do.call(rbind, spatial_markers)
spatial_markers$zone <- factor(spatial_markers$zone, levels = names(zone_markers))
upper <- quantile(spatial_markers$expression, 0.995, na.rm = TRUE)
p_spatial_markers <- ggplot(
  spatial_markers,
  aes(spatial_x, spatial_y, color = expression)
) +
  geom_point(size = 0.62, shape = 15) +
  scale_color_gradientn(
    colours = c("#E2E2E2", "#FCB97D", "#E66101", "#B2182B"),
    limits = c(0, upper)
  ) +
  scale_y_reverse() +
  facet_grid(zone ~ phase, scales = "free", switch = "y") +
  labs(
    title = "Spatially resolved cell-type marker programs",
    subtitle = "Representative public section for each developmental stage",
    x = "Bin x",
    y = "Annotated tissue",
    color = "Normalized\nexpression"
  ) +
  theme_publication(8) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold")
  )
save_pdf(
  p_spatial_markers,
  file.path(figure_root, "A9_marker_program_spatial.pdf"),
  14,
  15
)
write.csv(
  data.frame(
    zone = names(zone_markers),
    marker = unname(zone_markers),
    gene_id = unname(zone_gene_ids[unname(zone_markers)]),
    source = "Table S1-5"
  ),
  file.path(table_root, "spatial_marker_panel.csv"),
  row.names = FALSE
)

message("Published marker reproduction complete")

