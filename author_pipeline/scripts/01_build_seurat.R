source(file.path("author_pipeline", "scripts", "common.R"))

manifest <- read.csv(file.path(project_root, "config", "full_samples.csv"))
objects <- list()
sample_objects <- file.path(output_root, "sample_objects")
dir.create(sample_objects, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(manifest))) {
  sample_id <- manifest$sample[i]
  phase <- manifest$phase[i]
  sample_dir <- file.path(input_root, sample_id)
  sample_rds <- file.path(sample_objects, paste0(sample_id, ".RDS"))
  if (file.exists(sample_rds)) {
    message(sprintf("[%d/%d] Reusing %s", i, nrow(manifest), sample_id))
    objects[[sample_id]] <- readRDS(sample_rds)
    next
  }
  message(sprintf("[%d/%d] Reading %s", i, nrow(manifest), sample_id))

  counts <- ReadMtx(
    mtx = file.path(sample_dir, "matrix.mtx.gz"),
    cells = file.path(sample_dir, "barcodes.tsv"),
    features = file.path(sample_dir, "features.tsv"),
    feature.column = 1,
    cell.column = 1
  )
  metadata <- read.csv(
    file.path(sample_dir, "metadata.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(metadata) <- metadata$barcode
  metadata <- metadata[colnames(counts), , drop = FALSE]
  metadata$sample <- sample_id
  metadata$phase <- phase
  metadata$author_organ <- metadata$organ
  metadata$author_cluster <- metadata$seurat_clusters

  object <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    assay = "Spatial",
    meta.data = metadata,
    min.cells = 0,
    min.features = 0
  )
  object <- NormalizeData(object, normalization.method = "LogNormalize")
  object <- FindVariableFeatures(
    object,
    selection.method = "vst",
    nfeatures = 2000
  )

  spatial <- read.csv(
    file.path(sample_dir, "spatial.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(spatial) <- spatial$barcode
  spatial <- spatial[colnames(object), c("x", "y"), drop = FALSE]
  object[["image"]] <- new(
    Class = "SlideSeq",
    assay = "Spatial",
    coordinates = spatial
  )
  object$spatial_x <- spatial[, 1]
  object$spatial_y <- spatial[, 2]

  saveRDS(object, sample_rds)
  objects[[sample_id]] <- object
}

message("Merging 20 samples")
merged <- merge(
  objects[[1]],
  y = objects[-1],
  add.cell.ids = names(objects),
  project = "Medicago_nodule"
)
merged$sample <- factor(merged$sample, levels = unique(manifest$sample))
merged$phase <- factor(merged$phase, levels = c("P1", "P2", "P3", "P4", "P5"))

message("Running shared log-normalization and PCA")
merged <- NormalizeData(merged, normalization.method = "LogNormalize")
merged <- FindVariableFeatures(
  merged,
  selection.method = "vst",
  nfeatures = 2000
)
merged <- ScaleData(merged, features = VariableFeatures(merged), verbose = FALSE)
merged <- RunPCA(
  merged,
  features = VariableFeatures(merged),
  npcs = 30,
  verbose = FALSE,
  seed.use = 42
)

message("Running Harmony integration")
merged <- RunHarmony(
  merged,
  group.by.vars = "sample",
  reduction.use = "pca",
  dims.use = 1:30,
  plot_convergence = TRUE
)
merged <- RunUMAP(
  merged,
  reduction = "harmony",
  dims = 1:20,
  seed.use = 42
)
merged <- FindNeighbors(
  merged,
  reduction = "harmony",
  dims = 1:20,
  k.param = 10
)
merged <- FindClusters(
  merged,
  resolution = 0.2,
  algorithm = 1,
  random.seed = 42
)
merged$seurat_clusters_tuned <- merged$seurat_clusters

majority_label <- function(cluster) {
  labels <- merged$author_organ[merged$seurat_clusters == cluster]
  names(sort(table(labels), decreasing = TRUE))[1]
}
cluster_labels <- setNames(
  vapply(
    levels(Idents(merged)),
    majority_label,
    FUN.VALUE = character(1)
  ),
  levels(Idents(merged))
)
merged$predicted_organ <- unname(cluster_labels[as.character(Idents(merged))])

saveRDS(merged, file.path(output_root, "Medicago_nodule.RDS"))
write.csv(
  merged@meta.data,
  file.path(table_root, "integrated_cell_metadata.csv"),
  row.names = TRUE
)
write.csv(
  data.frame(cluster = names(cluster_labels), predicted_organ = cluster_labels),
  file.path(table_root, "cluster_annotation.csv"),
  row.names = FALSE
)

message("Seurat/Harmony integration complete")

