source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages(library(ggalluvial))

message("Loading integrated object")
merged <- readRDS(file.path(output_root, "Medicago_nodule.RDS"))
meta <- merged@meta.data
meta$phase <- factor(meta$phase, levels = c("P1", "P2", "P3", "P4", "P5"))
meta$author_organ <- factor(
  meta$author_organ,
  levels = c(
    "Cortex_1", "Cortex_2", "Vascular bundle", "Meristematic zone",
    "Proximal infection zone", "Distal infection zone", "Interzone",
    "Nitrogen fixation zone", "Senescence zone"
  )
)

composition <- meta %>%
  count(phase, author_organ, name = "n_bins") %>%
  group_by(phase) %>%
  mutate(fraction = n_bins / sum(n_bins)) %>%
  ungroup()

tissue_palette <- c(
  "Cortex_1" = "#4C78A8",
  "Cortex_2" = "#9ECAE9",
  "Vascular bundle" = "#8C8C8C",
  "Meristematic zone" = "#E45756",
  "Proximal infection zone" = "#F2A93B",
  "Distal infection zone" = "#B279A2",
  "Interzone" = "#72B7B2",
  "Nitrogen fixation zone" = "#54A24B",
  "Senescence zone" = "#B07AA1"
)

p_alluvial <- ggplot(
  composition,
  aes(
    x = phase,
    stratum = author_organ,
    alluvium = author_organ,
    y = fraction,
    fill = author_organ
  )
) +
  geom_flow(alpha = 0.55, width = 0.22, curve_type = "sine") +
  geom_stratum(width = 0.22, color = "white", linewidth = 0.25) +
  geom_text(
    stat = "stratum",
    aes(label = after_stat(stratum)),
    size = 2.4,
    color = "black"
  ) +
  scale_fill_manual(values = tissue_palette, drop = TRUE) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(
    title = "Nodule cell-state composition through development",
    subtitle = "Public sections ordered P1-P5",
    x = "Stage",
    y = "Fraction of spatial bins",
    fill = "Tissue annotation"
  ) +
  theme_publication(10)
save_pdf(p_alluvial, file.path(figure_root, "B4_stage_alluvial.pdf"), 9, 6)

composition_wide <- composition %>%
  select(phase, author_organ, fraction) %>%
  pivot_wider(names_from = phase, values_from = fraction, values_fill = 0)
write.csv(
  composition_wide,
  file.path(table_root, "stage_tissue_composition_wide.csv"),
  row.names = FALSE
)

# Host-rhizobium signal increases toward mature nodule stages.
counts <- GetAssayData(merged, assay = "Spatial", layer = "counts")
rhizobia_genes <- grep("^SM-", rownames(counts), value = TRUE)
plant_genes <- grep("^MtrunA17", rownames(counts), value = TRUE)
kingdom_metrics <- data.frame(
  phase = meta$phase,
  sample = meta$sample,
  rhizobia_umi = Matrix::colSums(counts[rhizobia_genes, , drop = FALSE]),
  plant_umi = Matrix::colSums(counts[plant_genes, , drop = FALSE]),
  rhizobia_genes_detected = Matrix::colSums(
    counts[rhizobia_genes, , drop = FALSE] > 0
  )
)
kingdom_metrics$rhizobia_fraction <- kingdom_metrics$rhizobia_umi /
  pmax(1, kingdom_metrics$rhizobia_umi + kingdom_metrics$plant_umi)

kingdom_summary <- kingdom_metrics %>%
  group_by(phase) %>%
  summarise(
    median_rhizobia_fraction = median(rhizobia_fraction),
    q25 = quantile(rhizobia_fraction, 0.25),
    q75 = quantile(rhizobia_fraction, 0.75),
    median_rhizobia_genes = median(rhizobia_genes_detected),
    .groups = "drop"
  )
write.csv(
  kingdom_summary,
  file.path(table_root, "stage_host_rhizobium_summary.csv"),
  row.names = FALSE
)

p_rhizo_stage <- ggplot(
  kingdom_metrics,
  aes(phase, rhizobia_fraction, fill = phase)
) +
  geom_boxplot(
    width = 0.6,
    outlier.alpha = 0.25,
    linewidth = 0.35,
    color = "grey35"
  ) +
  scale_fill_manual(
    values = c(
      P1 = "#B8C7D9", P2 = "#79A9D1", P3 = "#E39A6D",
      P4 = "#B66B9B", P5 = "#4E9F6B"
    ),
    guide = "none"
  ) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = "Progressive rhizobial transcript contribution",
    x = "Stage",
    y = "Rhizobial UMI fraction"
  ) +
  theme_publication(10)
save_pdf(p_rhizo_stage, file.path(figure_root, "B5_rhizobium_fraction_by_stage.pdf"), 7, 5)

message("Developmental structure reproduction complete")

