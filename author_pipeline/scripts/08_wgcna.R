source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages({
  library(WGCNA)
  library(readxl)
  library(igraph)
})
allowWGCNAThreads(nThreads = 4)

message("Loading integrated object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
supplementary_dir <- file.path(project_root, "author_pipeline", "work", "supplementary")
wgcna_table <- read_excel(
  file.path(supplementary_dir, "cell2026_mmc3.xlsx"),
  sheet = "S2-9",
  skip = 2
)
stage_levels <- c("P1", "P2", "P3", "P4", "P5")
merged$phase <- factor(merged$phase, levels = stage_levels)

# The author's original expression matrix is not distributed. Reconstruct the
# stage-level input used for temporal WGCNA from the public bins. Limit the
# network to the 3,000 most stage-variable genes to keep TOM construction
# tractable and reproducible on a workstation.
stage_expression <- AverageExpression(
  merged,
  assays = "Spatial",
  group.by = "phase",
  layer = "data",
  verbose = FALSE
)$Spatial
stage_expression <- as.matrix(stage_expression[, stage_levels])
stage_expression <- stage_expression[
  apply(stage_expression, 1, stats::var) > 0,
  ,
  drop = FALSE
]
gene_variance <- apply(stage_expression, 1, stats::var)
genes <- names(sort(gene_variance, decreasing = TRUE))[
  seq_len(min(3000, nrow(stage_expression)))
]
expr <- t(stage_expression[genes, , drop = FALSE])
gsg <- goodSamplesGenes(expr, verbose = 0)
if (!gsg$allOK) {
  expr <- expr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
}

meta <- merged@meta.data
traits <- data.frame(
  stage_index = seq_along(stage_levels),
  row.names = stage_levels
)
for (organ in sort(unique(as.character(meta$author_organ)))) {
  safe_name <- gsub("[^A-Za-z0-9]+", "_", organ)
  traits[[paste0("region_", safe_name)]] <- vapply(
    stage_levels,
    function(stage) {
      mean(as.character(meta$author_organ[meta$phase == stage]) == organ)
    },
    numeric(1)
  )
}
traits <- traits[rownames(expr), , drop = FALSE]

soft_power <- 6
adjacency_matrix <- adjacency(expr, type = "signed", power = soft_power)
tom <- TOMsimilarity(adjacency_matrix)
diss_tom <- 1 - tom
gene_tree <- hclust(as.dist(diss_tom), method = "average")
dynamic_modules <- cutreeDynamic(
  dendro = gene_tree,
  distM = diss_tom,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 20
)
dynamic_colors <- labels2colors(dynamic_modules)
merged_modules <- mergeCloseModules(
  expr,
  dynamic_colors,
  cutHeight = 0.25,
  verbose = 0
)
module_colors <- merged_modules$colors
module_eigengenes <- merged_modules$newMEs

pdf(
  file.path(figure_root, "D3_wgcna_network_heatmap.pdf"),
  width = 10,
  height = 10,
  useDingbats = FALSE
)
# Plot a module-stratified subset so the PDF stays vector-crisp and
# repository-friendly; all 3,000 genes remain in the exported module table.
module_indices <- split(seq_along(module_colors), module_colors)
selected_indices <- unlist(
  lapply(module_indices, function(index) head(index, 80)),
  use.names = FALSE
)
selected_indices <- sort(unique(selected_indices))
selected_tom <- diss_tom[selected_indices, selected_indices, drop = FALSE]
selected_tree <- hclust(as.dist(selected_tom), method = "average")
plotTOM <- selected_tom
diag(plotTOM) <- NA
TOMplot(
  plotTOM,
  selected_tree,
  module_colors[selected_indices],
  main = "Reconstructed stage-level WGCNA network (selected genes)"
)
dev.off()

module_trait_cor <- cor(module_eigengenes, traits, use = "p")
module_trait_pvalues <- corPvalueStudent(module_trait_cor, nrow(expr))
text_matrix <- paste0(
  signif(module_trait_cor, 2),
  "\n(",
  signif(module_trait_pvalues, 1),
  ")"
)
dim(text_matrix) <- dim(module_trait_cor)
pdf(
  file.path(figure_root, "D4_wgcna_module_trait.pdf"),
  width = 11,
  height = 7,
  useDingbats = FALSE
)
par(mar = c(7, 10, 3, 3))
labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = colnames(traits),
  yLabels = names(module_eigengenes),
  ySymbols = names(module_eigengenes),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = text_matrix,
  setStdMargins = FALSE,
  cex.text = 0.55,
  zlim = c(-1, 1),
  main = "WGCNA module-trait relationships"
)
dev.off()

module_table <- data.frame(
  gene_id = colnames(expr),
  module = module_colors
)
module_table <- module_table %>%
  left_join(
    wgcna_table %>% select(`Gene ID`, `Gene type`, `Gene name`),
    by = c("gene_id" = "Gene ID")
  )
write.csv(
  module_table,
  file.path(table_root, "wgcna_gene_modules.csv"),
  row.names = FALSE
)
write.csv(
  as.data.frame(expr) %>% tibble::rownames_to_column("stage"),
  file.path(table_root, "wgcna_stage_pseudobulk_input.csv"),
  row.names = FALSE
)
write.csv(
  as.data.frame(module_trait_cor) %>% tibble::rownames_to_column("module"),
  file.path(table_root, "wgcna_module_trait_correlation.csv"),
  row.names = FALSE
)

edge_table <- exportNetworkToCytoscape(
  selected_tom,
  edgeFile = file.path(table_root, "wgcna_edges.tsv"),
  nodeFile = file.path(table_root, "wgcna_nodes.tsv"),
  weighted = TRUE,
  threshold = 0.65,
  nodeNames = colnames(expr)[selected_indices],
  nodeAttr = module_colors[selected_indices]
)

# Figure 4H-style compact circular network view.
network_edges <- read.delim(
  file.path(table_root, "wgcna_edges.tsv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
network_nodes <- read.delim(
  file.path(table_root, "wgcna_nodes.tsv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
network_edges <- head(
  network_edges[order(network_edges$weight, decreasing = TRUE), ],
  1800
)
network <- graph_from_data_frame(
  network_edges[, c("fromNode", "toNode", "weight")],
  directed = FALSE,
  vertices = network_nodes
)
network <- delete_vertices(network, degree(network) == 0)
if (vcount(network) > 180) {
  keep_nodes <- names(sort(degree(network), decreasing = TRUE))[seq_len(180)]
  network <- induced_subgraph(network, keep_nodes)
}
module_colors_network <- vertex_attr(network, "nodeAttr[nodesPresent, ]")
module_colors_network[is.na(module_colors_network)] <- "grey"
vertex_colors <- ifelse(
  grepl("^#[0-9A-Fa-f]{6}$", module_colors_network),
  module_colors_network,
  module_colors_network
)
pdf(
  file.path(figure_root, "D5_wgcna_circular_network.pdf"),
  width = 10,
  height = 10,
  useDingbats = FALSE
)
par(mar = c(1, 1, 3, 1))
plot(
  network,
  layout = layout_in_circle(network),
  vertex.size = 2 + 4 * degree(network) / max(degree(network)),
  vertex.label = NA,
  vertex.frame.color = "white",
  vertex.color = vertex_colors,
  edge.color = adjustcolor("#8F9AA6", alpha.f = 0.18),
  edge.width = 0.35 + 1.3 * edge_attr(network, "weight"),
  main = "Reconstructed WGCNA network (top circular view)"
)
legend(
  "bottomright",
  legend = names(sort(table(module_colors_network), decreasing = TRUE))[1:6],
  pt.bg = names(sort(table(module_colors_network), decreasing = TRUE))[1:6],
  pch = 21,
  pt.cex = 1.4,
  bty = "n",
  title = "Module"
)
dev.off()

message("WGCNA reproduction complete")

