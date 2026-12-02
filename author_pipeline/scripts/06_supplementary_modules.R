source(file.path("author_pipeline", "scripts", "common.R"))
suppressPackageStartupMessages({
  library(readxl)
  library(ggrepel)
})

supplementary_dir <- file.path(project_root, "author_pipeline", "work", "supplementary")
s2_file <- file.path(supplementary_dir, "cell2026_mmc3.xlsx")

module_genes <- read_excel(
  s2_file,
  sheet = "S2-4",
  skip = 2
) %>%
  select(1:3)
colnames(module_genes) <- c("organization", "module", "gene_id")
module_counts <- module_genes %>%
  count(organization, module, name = "n_genes")
write.csv(
  module_counts,
  file.path(table_root, "author_coexpression_module_sizes.csv"),
  row.names = FALSE
)

p_module <- ggplot(
  module_counts,
  aes(module, n_genes, fill = organization)
) +
  geom_col(position = "dodge", width = 0.72) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Medicago infection zone" = "#B66B9B",
    "Medicago nitrogen fixation zone" = "#4E9F6B",
    "Rhizobium infection zone" = "#E39A6D",
    "Rhizobium nitrogen fixation zone" = "#D6A520"
  )) +
  labs(
    title = "Published spatial co-expression modules",
    x = "",
    y = "Number of genes",
    fill = "Module"
  ) +
  theme_publication(10)
save_pdf(p_module, file.path(figure_root, "C1_coexpression_module_sizes.pdf"), 9, 5.5)

module_go <- read_excel(
  s2_file,
  sheet = "S2-5",
  skip = 2
)
module_go <- module_go %>%
  mutate(
    p.adjust = as.numeric(p.adjust),
    Count = as.numeric(Count)
  ) %>%
  filter(!is.na(p.adjust), !is.na(Count)) %>%
  group_by(Organization) %>%
  arrange(p.adjust, desc(Count), .by_group = TRUE) %>%
  slice_head(n = 8) %>%
  ungroup()

p_go <- ggplot(
  module_go,
  aes(Count, reorder(Description, Count), size = Count, color = -log10(p.adjust + 1e-300))
) +
  geom_point(alpha = 0.9) +
  facet_wrap(~Organization, scales = "free_y", ncol = 2) +
  scale_color_gradientn(colours = c("#F4E1C1", "#D57A4A", "#7B1F3A")) +
  labs(
    title = "GO programs in published co-expression modules",
    x = "Gene count",
    y = "",
    color = "-log10(adj. P)"
  ) +
  theme_publication(9) +
  theme(axis.text.y = element_text(size = 7))
save_pdf(p_go, file.path(figure_root, "C2_coexpression_go.pdf"), 12, 8)

# Published GO summaries underlying Figure 2C and Figure 4G.
go_development <- read_excel(
  s2_file,
  sheet = "S2-2",
  skip = 2
) %>%
  mutate(
    dataset = "Nodule vs root differentiation",
    p.adjust = as.numeric(p.adjust),
    Count = as.numeric(Count)
  )
go_all_host <- read_excel(
  s2_file,
  sheet = "S2-7",
  skip = 2
) %>%
  mutate(
    dataset = "All captured Medicago genes",
    p.adjust = as.numeric(p.adjust),
    Count = as.numeric(Count)
  )
go_developmental <- bind_rows(
  go_development %>% select(dataset, Ontology, Description, p.adjust, Count),
  go_all_host %>% select(dataset, Ontology, Description, p.adjust, Count)
) %>%
  filter(!is.na(p.adjust), !is.na(Count), Ontology == "BP") %>%
  group_by(dataset) %>%
  arrange(p.adjust, desc(Count), .by_group = TRUE) %>%
  slice_head(n = 8) %>%
  ungroup()
p_developmental_go <- ggplot(
  go_developmental,
  aes(
    Count,
    reorder(Description, Count),
    color = -log10(p.adjust + 1e-300),
    size = Count
  )
) +
  geom_point(alpha = 0.9) +
  facet_wrap(~dataset, scales = "free_y", ncol = 2) +
  scale_color_gradientn(colours = c("#F4E1C1", "#D57A4A", "#7B1F3A")) +
  labs(
    title = "Published developmental and host GO programs",
    x = "Gene count",
    y = "",
    color = "-log10(adj. P)",
    size = "Genes"
  ) +
  theme_publication(9) +
  theme(axis.text.y = element_text(size = 7))
save_pdf(
  p_developmental_go,
  file.path(figure_root, "C5_developmental_GO.pdf"),
  12,
  7
)

wgcna_genes <- read_excel(
  s2_file,
  sheet = "S2-9",
  skip = 2
)
category_counts <- wgcna_genes %>%
  count(`Gene type`, name = "n_genes")
write.csv(
  category_counts,
  file.path(table_root, "author_wgcna_gene_categories.csv"),
  row.names = FALSE
)

p_wgcna_category <- ggplot(
  category_counts,
  aes(reorder(`Gene type`, n_genes), n_genes, fill = `Gene type`)
) +
  geom_col(width = 0.7, show.legend = FALSE) +
  coord_flip() +
  labs(
    title = "Author-curated WGCNA hub-gene categories",
    x = "",
    y = "Number of genes"
  ) +
  theme_publication(10)
save_pdf(
  p_wgcna_category,
  file.path(figure_root, "C3_wgcna_gene_categories.pdf"),
  8,
  5
)

wgcna_go <- read_excel(
  s2_file,
  sheet = "S2-10",
  skip = 2
) %>%
  mutate(
    p.adjust = as.numeric(p.adjust),
    Count = as.numeric(Count)
  ) %>%
  filter(!is.na(p.adjust), !is.na(Count)) %>%
  arrange(p.adjust, desc(Count)) %>%
  slice_head(n = 15)

p_wgcna_go <- ggplot(
  wgcna_go,
  aes(-log10(p.adjust + 1e-300), reorder(Description, p.adjust), size = Count)
) +
  geom_point(color = "#5B3A70", alpha = 0.85) +
  labs(
    title = "GO enrichment of author-curated WGCNA genes",
    x = "-log10(adjusted P)",
    y = "",
    size = "Genes"
  ) +
  theme_publication(9) +
  theme(axis.text.y = element_text(size = 7))
save_pdf(p_wgcna_go, file.path(figure_root, "C4_wgcna_go.pdf"), 10, 6)

message("Supplementary module reproductions complete")

