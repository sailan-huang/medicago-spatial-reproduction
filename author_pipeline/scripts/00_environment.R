source(file.path("author_pipeline", "scripts", "common.R"))

packages <- c(
  "Seurat", "SeuratObject", "harmony", "Mfuzz", "WGCNA",
  "ggplot2", "patchwork", "readxl", "pheatmap", "igraph"
)
versions <- data.frame(
  software = c("R", packages),
  version = c(
    as.character(getRversion()),
    vapply(
      packages,
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    )
  )
)
write.csv(
  versions,
  file.path(table_root, "software_versions.csv"),
  row.names = FALSE
)
sink(file.path(table_root, "r_session_info.txt"))
print(utils::sessionInfo())
sink()
message("Environment manifest complete")
