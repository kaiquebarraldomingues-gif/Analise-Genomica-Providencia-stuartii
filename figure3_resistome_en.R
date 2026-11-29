library(dplyr)
library(ggplot2)
library(viridisLite)

res <- read.delim(
  "resistance_summary_all.tsv",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  row.names = NULL,
  stringsAsFactors = FALSE
)

res_filt <- res %>%
  mutate(gene_clean = sub("_.*$", "", gene)) %>%
  filter(gene_clean != "aac(2')-Ia")

n_genomes <- length(unique(res$genome_id))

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

# ==============================================================================
# FIGURE 3A: Top 15 Acquired Resistance Genes (%) - True Horizontal Bars
# ==============================================================================
top_genes <- res_filt %>%
  group_by(gene_clean) %>%
  summarise(n_gen = n_distinct(genome_id), .groups = "drop") %>%
  mutate(pct = (n_gen / n_genomes) * 100) %>%
  arrange(desc(pct), gene_clean) %>%
  head(15) %>%
  arrange(pct) %>%
  mutate(
    gene_factor = factor(gene_clean, levels = gene_clean),
    expr_label  = gene_to_plotmath(gene_clean),
    pct_label   = sprintf("%.1f%%", pct)
  )

label_lookup <- setNames(top_genes$expr_label, top_genes$gene_clean)

p_genes <- ggplot(top_genes, aes(x = gene_factor, y = pct, fill = pct)) +
  geom_col(width = 0.72, color = "white", size = 0.25) +
  geom_text(
    aes(label = pct_label),
    hjust = -0.15,
    size  = 3.6
  ) +
  coord_flip(ylim = c(0, max(top_genes$pct) * 1.15)) +
  scale_x_discrete(
    labels = function(breaks) {
      parse(text = unname(label_lookup[breaks]))
    }
  ) +
  scale_fill_viridis_c(
    option    = "mako",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Prevalence (%)"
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
    x = "Acquired Resistance Gene",
    y = "Genomes (%)"
  )

ggsave(
  filename = "Figure_3A_Top15_Acquired_Genes.png",
  plot     = p_genes,
  width    = 8.5,
  height   = 5.8,
  units    = "in",
  dpi      = 300
)

# ==============================================================================
# FIGURE 3B: Top 15 Predicted Resistance Phenotypes/Classes (%) - Horizontal Bars
# ==============================================================================
res_expanded <- res_filt %>%
  mutate(item = strsplit(ifelse(is.na(resistance), "", resistance), ";")) %>%
  tidyr::unnest(item) %>%
  mutate(item = trimws(item)) %>%
  filter(item != "")

top_classes <- res_expanded %>%
  group_by(item) %>%
  summarise(n_gen = n_distinct(genome_id), .groups = "drop") %>%
  mutate(
    pct        = (n_gen / n_genomes) * 100,
    item_clean = gsub("_", " ", item),
    item_clean = gsub("\\+", " + ", item_clean),
    pct_label  = sprintf("%.1f%%", pct)
  ) %>%
  arrange(desc(pct), item_clean) %>%
  head(15) %>%
  arrange(pct) %>%
  mutate(item_factor = factor(item_clean, levels = item_clean))

p_classes <- ggplot(top_classes, aes(x = item_factor, y = pct, fill = pct)) +
  geom_col(width = 0.72, color = "white", size = 0.25) +
  geom_text(
    aes(label = pct_label),
    hjust = -0.15,
    size  = 3.6
  ) +
  coord_flip(ylim = c(0, max(top_classes$pct) * 1.15)) +
  scale_fill_viridis_c(
    option    = "viridis",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Prevalence (%)"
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
    x = "Antimicrobial / Class",
    y = "Genomes (%)"
  )

ggsave(
  filename = "Figure_3B_Top15_Resistance_Classes.png",
  plot     = p_classes,
  width    = 8.5,
  height   = 5.8,
  units    = "in",
  dpi      = 300
)

message("Done! Generated Figure_3A_Top15_Acquired_Genes.png and Figure_3B_Top15_Resistance_Classes.png")
