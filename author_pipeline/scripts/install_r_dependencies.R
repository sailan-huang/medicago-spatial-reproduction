options(timeout = 3600)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))

cran_packages <- c(
  "Matrix", "Seurat", "harmony", "readr", "readxl", "cowplot",
  "patchwork", "RColorBrewer", "gridExtra", "pheatmap", "igraph",
  "BiocManager", "remotes", "ggalluvial", "ggrepel", "WGCNA",
  "highcharter", "sankeywheel", "ape", "Rfast2"
)
install.packages(
  cran_packages,
  repos = c(CRAN = "https://cloud.r-project.org"),
  type = "binary"
)
BiocManager::install(
  c("Mfuzz", "impute", "preprocessCore"),
  update = FALSE,
  ask = FALSE
)

optional <- data.frame(
  package = c("Giotto", "monocle3", "spacexr", "STdeconvolve"),
  available = c(
    requireNamespace("Giotto", quietly = TRUE),
    requireNamespace("monocle3", quietly = TRUE),
    requireNamespace("spacexr", quietly = TRUE),
    requireNamespace("STdeconvolve", quietly = TRUE)
  )
)
print(optional)

