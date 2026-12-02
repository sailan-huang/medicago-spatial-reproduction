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
avg <- avg[, colnames(avg) %in% levels(merged$author_organ), drop = FALSE]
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

message("Published marker reproduction complete")

