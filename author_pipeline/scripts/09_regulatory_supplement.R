source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages({
  library(readxl)
  library(pheatmap)
})

supplementary_dir <- file.path(project_root, "author_pipeline", "work", "supplementary")
s4_file <- file.path(supplementary_dir, "cell2026_mmc5.xlsx")

targets <- read_excel(s4_file, sheet = "S4-1", skip = 3)
targets <- targets %>%
  filter(`motif id` %in% c("Medtr2g014300", "Medtr5g010940"))
if (!identical(sort(unique(targets$`motif id`)),
               sort(c("Medtr2g014300", "Medtr5g010940")))) {
  stop("Unexpected transcription-factor identifiers in Table S4-1")
}
target_counts <- targets %>%
  count(`motif id`, name = "n_targets")
if (!identical(
  target_counts$n_targets[match(c("Medtr2g014300", "Medtr5g010940"),
                                target_counts$`motif id`)],
  c(570L, 1186L)
)) {
  stop("Table S4-1 target counts do not match the paper (570, 1186)")
}
write.csv(
  target_counts,
  file.path(table_root, "tf_target_counts.csv"),
  row.names = FALSE
)
p_targets <- ggplot(
  target_counts,
  aes(reorder(`motif id`, n_targets), n_targets, fill = `motif id`)
) +
  geom_col(width = 0.65, show.legend = FALSE) +
  coord_flip() +
  labs(
    title = "Predicted direct targets of MtERF71 and MtCBF1",
    x = "",
    y = "Predicted target genes"
  ) +
  theme_publication(10)
save_pdf(p_targets, file.path(figure_root, "E1_tf_target_counts.pdf"), 7, 4)

deg_erf71 <- read_excel(s4_file, sheet = "S4-4", skip = 2)
deg_cbf1 <- read_excel(s4_file, sheet = "S4-5", skip = 2)
deg_summary <- bind_rows(
  deg_erf71 %>%
    count(Regulation, name = "n_genes") %>%
    mutate(comparison = "MtERF71-SRDX vs EV"),
  deg_cbf1 %>%
    count(Regulation, name = "n_genes") %>%
    mutate(comparison = "MtCBF1-SRDX vs EV")
)
write.csv(
  deg_summary,
  file.path(table_root, "tf_srdx_deg_summary.csv"),
  row.names = FALSE
)
p_deg <- ggplot(
  deg_summary,
  aes(comparison, n_genes, fill = Regulation)
) +
  geom_col(width = 0.65, position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Down" = "#4C78A8", "Up" = "#C53434")) +
  labs(
    title = "Transcriptional changes after TF repression",
    x = "",
    y = "Differentially expressed genes",
    fill = "Regulation"
  ) +
  theme_publication(10)
save_pdf(p_deg, file.path(figure_root, "E2_tf_srdx_deg.pdf"), 8, 4.8)

target_go <- read_excel(s4_file, sheet = "S4-2", skip = 2) %>%
  mutate(
    `p.adjust` = as.numeric(`p.adjust`),
    Count = as.numeric(Count)
  ) %>%
  arrange(`p.adjust`, desc(Count)) %>%
  slice_head(n = 12)
p_target_go <- ggplot(
  target_go,
  aes(Count, reorder(Description, Count), color = -log10(`p.adjust` + 1e-300))
) +
  geom_point(size = 3) +
  scale_color_gradientn(colours = c("#E1D8F0", "#8D6AA5", "#38244D")) +
  labs(
    title = "GO enrichment of predicted TF targets",
    x = "Gene count",
    y = "",
    color = "-log10(adj. P)"
  ) +
  theme_publication(9)
save_pdf(p_target_go, file.path(figure_root, "E3_target_go.pdf"), 10, 5.5)

spatial_targets <- read_excel(s4_file, sheet = "S4-6", skip = 2)
spatial_columns <- c(
  "Cortex_1", "Cortex_2", "Meristematic zone", "Proximal infection zone",
  "Distal infection zone", "Interzone", "Nitrogen fixation zone",
  "Senescence zone", "Vascular bundle"
)
spatial_targets <- spatial_targets %>%
  filter(if_all(all_of(spatial_columns), ~ !is.na(.x))) %>%
  mutate(
    signal = apply(
      across(all_of(spatial_columns)),
      1,
      function(x) max(as.numeric(x))
    )
  ) %>%
  arrange(desc(signal)) %>%
  slice_head(n = 35)
spatial_matrix <- as.matrix(
  data.frame(lapply(spatial_targets[spatial_columns], as.numeric))
)
rownames(spatial_matrix) <- make.unique(
  ifelse(
    is.na(spatial_targets$`Gene name`),
    spatial_targets$`Gene ID`,
    spatial_targets$`Gene name`
  )
)
pdf(
  file.path(figure_root, "E4_tf_target_spatial_programs.pdf"),
  width = 10,
  height = 8,
  useDingbats = FALSE
)
pheatmap(
  log1p(spatial_matrix),
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("#2C4A8A", "white", "#B2182B"))(101),
  fontsize_row = 6.5,
  fontsize_col = 8,
  angle_col = 45,
  border_color = NA,
  main = "Spatial expression of predicted TF targets"
)
dev.off()

message("Regulatory supplement reproduction complete")

