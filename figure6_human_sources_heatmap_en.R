library(dplyr)
library(ggplot2)
library(viridisLite)

meta <- read.csv(
  "metadadossocorro.csv",
  sep = ";",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  encoding = "UTF-8"
)

res <- read.delim(
  "resistance_summary_all.tsv",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  row.names = NULL,
  stringsAsFactors = FALSE
)

# Remove only the intrinsic determinant aac(2')-Ia
res_filt <- res %>%
  mutate(gene_clean = sub("_.*$", "", gene)) %>%
  filter(gene_clean != "aac(2')-Ia")

n_total_genomes <- length(unique(res$genome_id))

# Filter Homo sapiens isolates with specific clinical isolation sources
# (excluding 'Not determined' and heterogeneous 'Other Clinical')
human_df <- meta %>%
  mutate(
    acc_clean  = trimws(`Assembly Accession`),
    host_clean = trimws(`Assembly BioSample Host`),
    src_clean  = trimws(`Assembly BioSample Isolation source`),
    src_lower  = tolower(src_clean)
  ) %>%
  filter(
    host_clean == "Homo sapiens",
    !is.na(src_clean),
    src_clean != "",
    !src_lower %in% c("not determined", "other clinical")
  )

n_human_defined <- nrow(human_df)

# ==============================================================================
# FIGURE 6A: Distribution of Human Isolates by Specific Isolation Source
# ==============================================================================
src_dist <- human_df %>%
  count(src_clean, name = "n_isolates") %>%
  arrange(n_isolates, desc(src_clean)) %>%
  mutate(
    pct        = (n_isolates / n_human_defined) * 100,
    label_txt  = sprintf("%d (%.1f%%)", n_isolates, pct),
    src_factor = factor(src_clean, levels = src_clean)
  )

p_human_src <- ggplot(src_dist, aes(x = src_factor, y = n_isolates, fill = n_isolates)) +
  geom_col(width = 0.72, color = "white", size = 0.25) +
  geom_text(
    aes(label = label_txt),
    hjust = -0.12,
    size  = 3.6
  ) +
  coord_flip(ylim = c(0, max(src_dist$n_isolates) * 1.18)) +
  scale_fill_viridis_c(
    option    = "viridis",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Isolates (n)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 10),
    axis.text.y      = element_text(size = 10.5),
    axis.title       = element_text(size = 12, face = "bold"),
    legend.title     = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Human Isolation Source",
    y = "Number of Isolates"
  )

ggsave(
  filename = "Figure_6A_Human_Isolation_Sources.png",
  plot     = p_human_src,
  width    = 8.5,
  height   = 5.2,
  units    = "in",
  dpi      = 300
)

# ==============================================================================
# FIGURE 6B: Heatmap of Top 10 Acquired Resistance Genes Across Human Sources
# ==============================================================================
top10_genes <- res_filt %>%
  group_by(gene_clean) %>%
  summarise(n_gen = n_distinct(genome_id), .groups = "drop") %>%
  mutate(pct_all = (n_gen / n_total_genomes) * 100) %>%
  arrange(desc(pct_all), gene_clean) %>%
  head(10) %>%
  pull(gene_clean)

src_counts <- human_df %>%
  count(src_clean, name = "n_src") %>%
  arrange(desc(n_src), src_clean) %>%
  mutate(src_axis_lbl = sprintf("%s\n(n=%d)", src_clean, n_src))

grid_df <- expand.grid(
  src_clean  = src_counts$src_clean,
  gene_clean = rev(top10_genes),
  stringsAsFactors = FALSE
)

res_human_top10 <- res_filt %>%
  filter(
    genome_id %in% human_df$acc_clean,
    gene_clean %in% top10_genes
  ) %>%
  inner_join(human_df %>% select(acc_clean, src_clean), by = c("genome_id" = "acc_clean")) %>%
  group_by(src_clean, gene_clean) %>%
  summarise(n_pos = n_distinct(genome_id), .groups = "drop")

heat_df <- grid_df %>%
  left_join(src_counts, by = "src_clean") %>%
  left_join(res_human_top10, by = c("src_clean", "gene_clean")) %>%
  mutate(
    n_pos       = ifelse(is.na(n_pos), 0L, n_pos),
    prev_pct    = (n_pos / n_src) * 100,
    cell_lbl    = sprintf("%.1f%%", prev_pct),
    txt_color   = ifelse(prev_pct >= 55, "white", "black"),
    src_factor  = factor(src_axis_lbl, levels = src_counts$src_axis_lbl),
    gene_factor = factor(gene_clean, levels = rev(top10_genes))
  )

esc_q <- function(s) gsub("'", "\\\\'", s)

gene_to_plotmath <- function(g) {
  sapply(g, function(x) {
    if (grepl("^bla([A-Za-z0-9]+)-(.+)$", x)) {
      fam <- sub("^bla([A-Za-z0-9]+)-(.+)$", "\\1", x)
      var <- sub("^bla([A-Za-z0-9]+)-(.+)$", "\\2", x)
      sprintf("italic(bla)['%s-%s']", esc_q(fam), esc_q(var))
    } else {
      sprintf("italic('%s')", esc_q(x))
    }
  }, USE.NAMES = FALSE)
}

gene_labels_map <- setNames(gene_to_plotmath(top10_genes), top10_genes)

p_heatmap <- ggplot(heat_df, aes(x = src_factor, y = gene_factor, fill = prev_pct)) +
  geom_tile(color = "white", size = 0.6) +
  geom_text(
    aes(label = cell_lbl, color = txt_color),
    size     = 3.4,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_identity() +
  scale_y_discrete(
    labels = function(breaks) {
      parse(text = unname(gene_labels_map[breaks]))
    }
  ) +
  scale_fill_viridis_c(
    option    = "mako",
    direction = -1,
    begin     = 0.12,
    end       = 0.88,
    limits    = c(0, 100),
    name      = "Prevalence (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(size = 9.5, angle = 25, hjust = 1),
    axis.text.y      = element_text(size = 10.5),
    axis.title       = element_text(size = 12, face = "bold"),
    legend.title     = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    panel.grid       = element_blank()
  ) +
  labs(
    x = "Human Isolation Source",
    y = "Acquired Resistance Gene (Top 10)"
  )

ggsave(
  filename = "Figure_6B_Heatmap_Top10_ARGs_Human_Sources.png",
  plot     = p_heatmap,
  width    = 9.0,
  height   = 6.0,
  units    = "in",
  dpi      = 300
)

message("Done! Regenerated Figure 6A and 6B excluding 'Other Clinical' (n = 179).")
