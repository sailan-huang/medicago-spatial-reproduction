source(file.path("author_pipeline", "scripts", "common.R"))

root_input <- file.path(project_root, "author_pipeline", "work", "r_inputs_root")
root_manifest <- read.csv(
  file.path(project_root, "config", "root_samples.csv"),
  stringsAsFactors = FALSE
)

build_object <- function(sample_id, input_dir, base_dir) {
  counts <- ReadMtx(
    mtx = file.path(input_dir, sample_id, "matrix.mtx.gz"),
    cells = file.path(input_dir, sample_id, "barcodes.tsv"),
    features = file.path(input_dir, sample_id, "features.tsv"),
    feature.column = 1,
    cell.column = 1
  )
  metadata <- read.csv(
    file.path(input_dir, sample_id, "metadata.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(metadata) <- metadata$barcode
  metadata <- metadata[colnames(counts), , drop = FALSE]
  spatial <- read.csv(
    file.path(input_dir, sample_id, "spatial.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(spatial) <- spatial$barcode
  spatial <- spatial[colnames(counts), c("x", "y"), drop = FALSE]
  metadata$spatial_x <- spatial$x
  metadata$spatial_y <- spatial$y
  object <- CreateSeuratObject(
    counts = counts,
    assay = "Spatial",
    meta.data = metadata,
    project = sample_id
  )
  object[["image"]] <- new(
    Class = "SlideSeq",
    assay = "Spatial",
    coordinates = spatial
  )
  object <- NormalizeData(object, verbose = FALSE)
  object <- FindVariableFeatures(object, nfeatures = 2000, verbose = FALSE)
  object
}

message("Building root-tip objects")
roots <- lapply(root_manifest$sample, function(sample_id) {
  build_object(sample_id, root_input, project_root)
})
names(roots) <- root_manifest$sample
roots <- lapply(names(roots), function(sample_id) {
  object <- roots[[sample_id]]
  object$sample <- sample_id
  object$tissue <- "root_tip"
  object
})
root_merged <- merge(roots[[1]], y = roots[-1], add.cell.ids = names(roots))
root_merged <- NormalizeData(root_merged, verbose = FALSE)
root_merged <- FindVariableFeatures(root_merged, nfeatures = 2000, verbose = FALSE)
root_merged <- ScaleData(root_merged, verbose = FALSE)
root_merged <- RunPCA(root_merged, npcs = 30, verbose = FALSE)
root_merged <- RunHarmony(root_merged, group.by.vars = "sample", reduction.use = "pca", dims.use = 1:30)
root_merged <- RunUMAP(root_merged, reduction = "harmony", dims = 1:30)
root_merged <- FindNeighbors(root_merged, reduction = "harmony", dims = 1:30)
root_merged <- FindClusters(root_merged, resolution = 0.5)
saveRDS(root_merged, file.path(output_root, "root_tip.RDS"))

root_meta <- root_merged@meta.data
root_umap <- as.data.frame(Embeddings(root_merged, "umap"))
root_plot <- cbind(root_meta, root_umap)
colnames(root_plot)[(ncol(root_plot) - 1):ncol(root_plot)] <- c("UMAP_1", "UMAP_2")
p_root_spatial <- ggplot(
  root_plot,
  aes(spatial_x, spatial_y, color = organ)
) +
  geom_point(size = 0.5, shape = 15) +
  scale_y_reverse() +
  facet_wrap(~sample, ncol = 2, scales = "free") +
  labs(
    title = "Root-tip spatial atlas",
    x = "Bin x",
    y = "Bin y",
    color = "Root region"
  ) +
  theme_publication(10) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_pdf(p_root_spatial, file.path(figure_root, "D1_root_tip_spatial.pdf"), 10, 8)

message("Building shared-gene root/nodule object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
common_genes <- intersect(rownames(root_merged), rownames(merged))
nodule_common <- subset(merged, features = common_genes)
nodule_common$tissue <- "nodule"
nodule_common$source_organ <- nodule_common$author_organ
root_common <- subset(root_merged, features = common_genes)
root_common$source_organ <- root_common$organ

root_nodule <- merge(
  nodule_common,
  root_common,
  add.cell.ids = c("nodule", "root"),
  project = "root_nodule"
)
root_nodule <- NormalizeData(root_nodule, verbose = FALSE)
root_nodule <- FindVariableFeatures(root_nodule, nfeatures = 2000, verbose = FALSE)
root_nodule <- ScaleData(root_nodule, verbose = FALSE)
root_nodule <- RunPCA(root_nodule, npcs = 30, verbose = FALSE)
root_nodule <- RunHarmony(
  root_nodule,
  group.by.vars = "sample",
  reduction.use = "pca",
  dims.use = 1:30
)
root_nodule <- RunUMAP(root_nodule, reduction = "harmony", dims = 1:30)
root_nodule <- FindNeighbors(root_nodule, reduction = "harmony", dims = 1:30)
root_nodule <- FindClusters(root_nodule, resolution = 0.5)
root_nodule$tissue_broad <- ifelse(
  grepl("root", as.character(root_nodule$tissue), ignore.case = TRUE),
  "root",
  "nodule"
)
saveRDS(root_nodule, file.path(output_root, "root_nodule_common.RDS"))

rn_umap <- as.data.frame(Embeddings(root_nodule, "umap"))
colnames(rn_umap) <- c("UMAP_1", "UMAP_2")
rn_plot <- cbind(root_nodule@meta.data, rn_umap)
p_root_nodule <- ggplot(
  rn_plot,
  aes(UMAP_1, UMAP_2, color = tissue_broad)
) +
  geom_point(size = 0.55, alpha = 0.75) +
  labs(
    title = "Root and nodule integrated transcriptomes",
    subtitle = paste(length(common_genes), "shared genes"),
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Tissue"
  ) +
  theme_publication(10)
save_pdf(p_root_nodule, file.path(figure_root, "D2_root_vs_nodule_umap.pdf"), 7.5, 6)

top_deg <- FindMarkers(
  root_nodule,
  ident.1 = "root",
  ident.2 = "nodule",
  group.by = "tissue_broad",
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25,
  verbose = FALSE
)
top_deg <- top_deg[order(top_deg$p_val_adj, -top_deg$avg_log2FC), ]
write.csv(
  head(top_deg, 100),
  file.path(table_root, "root_vs_nodule_top_markers.csv"),
  row.names = TRUE
)

message("Root/nodule comparison complete")

