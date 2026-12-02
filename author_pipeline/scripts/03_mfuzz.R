source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages({
  library(Mfuzz)
  library(pheatmap)
  library(readxl)
})

message("Loading integrated object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))

run_mfuzz <- function(expression, cluster_num, seed = 123) {
  expression <- as.matrix(expression)
  mfuzz_class <- new("ExpressionSet", exprs = expression)
  mfuzz_class <- filter.NA(mfuzz_class, thres = 0.25)
  mfuzz_class <- fill.NA(mfuzz_class, mode = "mean")
  mfuzz_class <- filter.std(mfuzz_class, min.std = 0)
  mfuzz_class <- standardise(mfuzz_class)
  set.seed(seed)
  list(
    expression = mfuzz_class,
    result = mfuzz(
      mfuzz_class,
      c = cluster_num,
      m = mestimate(mfuzz_class)
    )
  )
}

plot_mfuzz_curves <- function(mfuzz_output, title) {
  membership <- as.data.frame(exprs(mfuzz_output$expression))
  membership$gene <- rownames(membership)
  membership$cluster <- factor(
    mfuzz_output$result$cluster[membership$gene],
    levels = seq_len(max(mfuzz_output$result$cluster))
  )
  long <- tidyr::pivot_longer(
    membership,
    cols = -c(gene, cluster),
    names_to = "stage",
    values_to = "standardized_expression"
  )
  long$stage <- factor(long$stage, levels = c("P1", "P2", "P3", "P4", "P5"))
  means <- aggregate(
    standardized_expression ~ cluster + stage,
    data = long,
    FUN = mean
  )
  ggplot(
    long,
    aes(stage, standardized_expression, group = gene)
  ) +
    geom_line(color = "#A9B7C6", linewidth = 0.18, alpha = 0.28) +
    geom_line(
      data = means,
      aes(stage, standardized_expression, group = cluster),
      inherit.aes = FALSE,
      color = "#B2182B",
      linewidth = 0.85
    ) +
    geom_point(
      data = means,
      aes(stage, standardized_expression),
      inherit.aes = FALSE,
      color = "#B2182B",
      size = 0.7
    ) +
    facet_wrap(~cluster, scales = "free_y") +
    labs(
      title = title,
      subtitle = "Thin lines: genes; red line: cluster mean",
      x = "Developmental stage",
      y = "Standardized expression"
    ) +
    theme_publication(9)
}

meristem <- subset(merged, subset = author_organ == "Meristematic zone")
message("Meristem bins: ", ncol(meristem))
if (ncol(meristem) < 50) {
  stop("Too few meristematic bins to reproduce the Mfuzz analysis")
}

meristem$phase <- factor(meristem$phase, levels = c("P1", "P2", "P3", "P4", "P5"))
phase_expression <- AverageExpression(
  meristem,
  assays = "Spatial",
  group.by = "phase",
  layer = "data",
  verbose = FALSE
)$Spatial
phase_expression <- as.matrix(phase_expression[, c("P1", "P2", "P3", "P4", "P5")])
s2_file <- file.path(
  project_root,
  "author_pipeline",
  "work",
  "supplementary",
  "cell2026_mmc3.xlsx"
)
author_mfuzz_table <- read_excel(
  s2_file,
  sheet = "S2-3",
  col_names = FALSE
)
author_genes <- unique(
  grep(
    "^MtrunA17",
    as.character(author_mfuzz_table[[1]]),
    value = TRUE
  )
)
if (length(author_genes) != 652) {
  stop(sprintf("Expected 652 published meristem Mfuzz genes, found %d", length(author_genes)))
}
author_genes <- intersect(author_genes, rownames(phase_expression))
if (length(author_genes) < 640) {
  stop("Too few of the 652 published meristem genes are available in the public matrix")
}
phase_expression <- phase_expression[author_genes, , drop = FALSE]

mfuzz_input <- file.path(input_root, "MX_anno_exp.txt")
write.table(
  phase_expression,
  mfuzz_input,
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

protein <- read.delim(mfuzz_input, row.names = 1, check.names = FALSE)
protein <- as.matrix(protein)
mfuzz_host <- run_mfuzz(protein, cluster_num = 18)
save_pdf(
  plot_mfuzz_curves(
    mfuzz_host,
    "Meristematic-zone temporal programs"
  ),
  file.path(figure_root, "B1_mfuzz_meristem.pdf"),
  14,
  7
)

standardized <- as.data.frame(exprs(mfuzz_host$expression))
standardized$cluster <- factor(mfuzz_host$result$cluster[rownames(standardized)])
standardized <- standardized[
  order(standardized$cluster, rownames(standardized)),
  c("P1", "P2", "P3", "P4", "P5", "cluster")
]
standardized$gene <- rownames(standardized)
standardized$gene_order <- seq_len(nrow(standardized))
heat_long <- tidyr::pivot_longer(
  standardized,
  cols = c("P1", "P2", "P3", "P4", "P5"),
  names_to = "stage",
  values_to = "standardized_expression"
)
heat_long$stage <- factor(heat_long$stage, levels = c("P1", "P2", "P3", "P4", "P5"))
p_heat <- ggplot(
  heat_long,
  aes(stage, reorder(gene, gene_order), fill = standardized_expression)
) +
  geom_tile() +
  facet_grid(cluster ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradientn(
    colours = c("#2C4A8A", "white", "#B2182B"),
    limits = c(-2.5, 2.5),
    oob = scales::squish
  ) +
  labs(
    title = "Meristematic-zone Mfuzz programs (P1-P5)",
    x = "Developmental stage",
    y = "Genes grouped by Mfuzz cluster",
    fill = "Scaled\nexpression"
  ) +
  theme_publication(9) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold")
  )
save_pdf(
  p_heat,
  file.path(figure_root, "B1b_meristem_heatmap.pdf"),
  8,
  10
)

protein_cluster <- mfuzz_host$result$cluster
protein_cluster <- cbind(
  protein[names(protein_cluster), , drop = FALSE],
  cluster = protein_cluster
)
write.table(
  protein_cluster,
  file.path(table_root, "mfuzz_meristem_gene_clusters.txt"),
  sep = "\t",
  col.names = NA,
  quote = FALSE
)
write.csv(
  data.frame(
    cluster = seq_along(mfuzz_host$result$size),
    n_genes = as.integer(mfuzz_host$result$size)
  ),
  file.path(table_root, "mfuzz_cluster_sizes.csv"),
  row.names = FALSE
)

# Figure S1G: six temporal programs among rhizobial genes.
counts <- GetAssayData(merged, assay = "Spatial", layer = "data")
rhizobia_genes <- grep("^SM-", rownames(counts), value = TRUE)
rhizobia_expression <- AverageExpression(
  merged,
  features = rhizobia_genes,
  assays = "Spatial",
  group.by = "phase",
  layer = "data",
  verbose = FALSE
)$Spatial
rhizobia_expression <- as.matrix(
  rhizobia_expression[, c("P1", "P2", "P3", "P4", "P5")]
)
rhizobia_expression <- rhizobia_expression[
  rowSums(rhizobia_expression > 0) >= 3,
  ,
  drop = FALSE
]
mfuzz_rhizobia <- run_mfuzz(rhizobia_expression, cluster_num = 6, seed = 124)
save_pdf(
  plot_mfuzz_curves(
    mfuzz_rhizobia,
    "Rhizobial temporal programs across nodule development"
  ),
  file.path(figure_root, "B6_rhizobial_mfuzz.pdf"),
  10,
  5
)
rhizobia_clusters <- data.frame(
  gene_id = names(mfuzz_rhizobia$result$cluster),
  cluster = as.integer(mfuzz_rhizobia$result$cluster),
  rhizobia_expression[names(mfuzz_rhizobia$result$cluster), , drop = FALSE]
)
write.csv(
  rhizobia_clusters,
  file.path(table_root, "mfuzz_rhizobial_gene_clusters.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    cluster = seq_along(mfuzz_rhizobia$result$size),
    n_genes = as.integer(mfuzz_rhizobia$result$size)
  ),
  file.path(table_root, "mfuzz_rhizobial_cluster_sizes.csv"),
  row.names = FALSE
)

# Figure 3B and 3C: reconstructed spatial maps for the two meristem candidates.
representatives <- c(
  P1 = "SS200000170BR_E5_MXP1_4",
  P2 = "SS200000127BL_B2_MX_P2_4",
  P3 = "FP200000569BR_C5_bottom4_MXP3",
  P4 = "FP200000569BR_C3_bottom1_P4",
  P5 = "FP200000343BR_E3_P5_P5"
)
candidates <- c(
  MtDOF53 = "MtrunA17Chr2g0282051",
  MtERF82 = "MtrunA17Chr5g0438801"
)
stopifnot(all(candidates %in% rownames(merged)))
meta <- merged@meta.data
meta$phase <- factor(meta$phase, levels = c("P1", "P2", "P3", "P4", "P5"))
selected <- meta$sample == representatives[as.character(meta$phase)]
spatial_data <- meta[selected, c("sample", "phase", "spatial_x", "spatial_y")]
spatial_data$gene <- NA_character_
spatial_data$expression <- NA_real_
for (gene_name in names(candidates)) {
  rows <- rownames(spatial_data)
  frame <- meta[rows, c("sample", "phase", "spatial_x", "spatial_y")]
  frame$gene <- gene_name
  frame$expression <- as.numeric(
    GetAssayData(merged, assay = "Spatial", layer = "data")[
      candidates[[gene_name]],
      rows
    ]
  )
  if (identical(spatial_data$gene, rep(NA_character_, nrow(spatial_data)))) {
    spatial_data <- frame
  } else {
    spatial_data <- rbind(spatial_data, frame)
  }
}
spatial_data$gene <- factor(spatial_data$gene, levels = names(candidates))
p_candidates <- ggplot(
  spatial_data,
  aes(spatial_x, spatial_y, color = expression)
) +
  geom_point(size = 0.75, shape = 15) +
  scale_color_gradientn(
    colours = c("#D9D9D9", "#F9D56E", "#E67E22", "#9B1B30"),
    limits = c(0, quantile(spatial_data$expression, 0.995, na.rm = TRUE))
  ) +
  scale_y_reverse() +
  facet_grid(gene ~ phase, scales = "free", switch = "y") +
  labs(
    title = "Spatial expression of meristem-regulator candidates",
    subtitle = "Normalized expression in one public section per stage",
    x = "Bin x",
    y = "Bin y",
    color = "Expression"
  ) +
  theme_publication(9) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold")
  )
save_pdf(p_candidates, file.path(figure_root, "B7_candidate_tf_spatial.pdf"), 12, 6)
write.csv(
  data.frame(
    gene = names(candidates),
    gene_id = unname(candidates),
    source = "Table S2-3 / paper Figure 3"
  ),
  file.path(table_root, "meristem_candidate_genes.csv"),
  row.names = FALSE
)

message("Mfuzz reproduction complete")

