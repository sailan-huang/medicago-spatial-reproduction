options(
  Seurat.object.assay.version = "v3",
  future.globals.maxSize = 8 * 1024^3,
  timeout = 3600
)

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
})

set.seed(42)
project_root <- getwd()
input_root <- file.path(project_root, "author_pipeline", "work", "r_inputs")
output_root <- file.path(project_root, "author_pipeline", "work", "r_outputs")
figure_root <- file.path(project_root, "results", "figures", "full_reproduction")
table_root <- file.path(project_root, "author_pipeline", "results", "tables")

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)
dir.create(table_root, recursive = TRUE, showWarnings = FALSE)

save_pdf <- function(plot, filename, width = 8, height = 6) {
  pdf(filename, width = width, height = height, useDingbats = FALSE)
  print(plot)
  dev.off()
}

theme_publication <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(colour = "#222222"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2)
    )
}

