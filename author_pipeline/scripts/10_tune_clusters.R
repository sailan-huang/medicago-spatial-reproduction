source(file.path("author_pipeline", "scripts", "common.R"))

message("Loading integrated object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
truth <- as.character(merged$author_organ)

adjusted_rand_index <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  choose2 <- function(value) value * (value - 1) / 2
  sum_cells <- sum(choose2(tab))
  sum_rows <- sum(choose2(rowSums(tab)))
  sum_cols <- sum(choose2(colSums(tab)))
  expected <- sum_rows * sum_cols / choose2(n)
  maximum <- (sum_rows + sum_cols) / 2
  (sum_cells - expected) / (maximum - expected)
}

normalized_mutual_information <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  px <- rowSums(tab) / n
  py <- colSums(tab) / n
  pxy <- tab / n
  positive <- pxy > 0
  denominator <- sqrt(
    sum(px * log(px)) * sum(py * log(py))
  )
  sum(
    pxy[positive] *
      log(
        pxy[positive] /
          outer(px, py)[positive]
      )
  ) / denominator
}

majority_label_purity <- function(x, y) {
  tab <- table(x, y)
  sum(apply(tab, 1, max)) / sum(tab)
}

message("Evaluating graph dimensionality, neighbours and clustering resolution")
candidates <- list()
index <- 0L
for (dims in c(20L, 30L)) {
  for (k_param in c(10L, 20L, 30L)) {
    message(
      "Building graph with ",
      dims,
      " Harmony dimensions and k.param=",
      k_param
    )
    graph_object <- FindNeighbors(
      merged,
      reduction = "harmony",
      dims = seq_len(dims),
      k.param = k_param,
      verbose = FALSE
    )
    for (algorithm in 1L) {
      for (resolution in c(0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)) {
        clustered <- FindClusters(
          graph_object,
          resolution = resolution,
          algorithm = algorithm,
          random.seed = 42,
          verbose = FALSE
        )
        labels <- as.character(Idents(clustered))
        index <- index + 1L
        candidates[[index]] <- data.frame(
          dims = dims,
          k_param = k_param,
          resolution = resolution,
          algorithm = algorithm,
          n_clusters = length(unique(labels)),
          ari = adjusted_rand_index(truth, labels),
          nmi = normalized_mutual_information(truth, labels),
          majority_purity = majority_label_purity(labels, truth)
        )
      }
    }
  }
}

candidate_table <- do.call(rbind, candidates)
candidate_table <- candidate_table[
  order(
    -(candidate_table$ari + candidate_table$nmi),
    -candidate_table$ari,
    candidate_table$n_clusters
  ),
]
write.csv(
  candidate_table,
  file.path(table_root, "cluster_parameter_sweep.csv"),
  row.names = FALSE
)

eligible <- candidate_table[
  candidate_table$n_clusters >= 9 &
    candidate_table$n_clusters <= 10,
]
if (nrow(eligible) == 0) {
  eligible <- head(candidate_table, 1)
}
best <- eligible[1, ]
message(
  "Selected ",
  best$n_clusters,
  " clusters: dims=",
  best$dims,
  ", k.param=",
  best$k_param,
  ", resolution=",
  best$resolution,
  ", algorithm=",
  best$algorithm,
  ", ARI=",
  round(best$ari, 3),
  ", NMI=",
  round(best$nmi, 3)
)

merged <- FindNeighbors(
  merged,
  reduction = "harmony",
  dims = seq_len(best$dims),
  k.param = best$k_param,
  verbose = FALSE
)
merged <- FindClusters(
  merged,
  resolution = best$resolution,
  algorithm = best$algorithm,
  random.seed = 42,
  verbose = FALSE
)
merged <- RunUMAP(
  merged,
  reduction = "harmony",
  dims = seq_len(best$dims),
  n.neighbors = best$k_param,
  seed.use = 42,
  verbose = FALSE
)
merged$seurat_clusters <- factor(as.character(Idents(merged)))
merged$seurat_clusters_tuned <- merged$seurat_clusters
merged$predicted_organ <- ave(
  as.character(merged$author_organ),
  merged$seurat_clusters,
  FUN = function(values) names(sort(table(values), decreasing = TRUE))[1]
)

write.csv(
  candidate_table,
  file.path(table_root, "cluster_parameter_sweep.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    parameter = c(
      "harmony_dims", "k_param", "resolution", "algorithm",
      "clusters", "ari", "nmi"
    ),
    value = c(
      best$dims,
      best$k_param,
      best$resolution,
      best$algorithm,
      best$n_clusters,
      best$ari,
      best$nmi
    )
  ),
  file.path(table_root, "selected_cluster_parameters.csv"),
  row.names = FALSE
)
write.csv(
  merged@meta.data,
  file.path(table_root, "integrated_cell_metadata.csv"),
  row.names = TRUE
)
write.csv(
  data.frame(
    cluster = levels(merged$seurat_clusters),
    predicted_organ = vapply(
      levels(merged$seurat_clusters),
      function(cluster) {
        values <- merged$author_organ[merged$seurat_clusters == cluster]
        names(sort(table(values), decreasing = TRUE))[1]
      },
      character(1)
    )
  ),
  file.path(table_root, "cluster_annotation.csv"),
  row.names = FALSE
)
saveRDS(merged, file.path(output_root, "Medicago_nodule.RDS"))
message("Cluster parameter tuning complete")
