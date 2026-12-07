library(dplyr)
library(ggplot2)
library(viridisLite)
library(patchwork)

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
# PANEL A: Heatmap of Top 10 ARGs Across Human Clinical Sources (n = 179)
# ==============================================================================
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

gene_labels_map <- setNames(gene_to_plotmath(top10_genes), top10_genes)

p_heatmap <- ggplot(heat_df, aes(x = src_factor, y = gene_factor, fill = prev_pct)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = cell_lbl, color = txt_color),
    size        = 2.35,
    fontface    = "bold",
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
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 28, hjust = 1, size = 8),
    axis.text.y      = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid       = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "A",
    x   = "Human Isolation Source",
    y   = "Acquired Resistance Gene (Top 10)"
  )

# ==============================================================================
# TEMPORAL DATA (2016-2025) FOR PANELS B AND C
# ==============================================================================
arg_counts <- res_filt %>%
  group_by(genome_id) %>%
  summarise(n_args = n(), .groups = "drop")

carb_genes <- res_filt %>%
  filter(grepl("NDM|KPC|IMP|VIM|OXA-48|GES|SPM|GIM", gene_clean, ignore.case = TRUE)) %>%
  pull(genome_id) %>%
  unique()

df_time <- meta %>%
  mutate(
    acc_clean = trimws(`Assembly Accession`),
    year_num  = suppressWarnings(as.numeric(trimws(`Assembly BioSample Collection date`)))
  ) %>%
  left_join(arg_counts, by = c("acc_clean" = "genome_id")) %>%
  mutate(
    n_args   = ifelse(is.na(n_args), 0L, as.integer(n_args)),
    has_carb = acc_clean %in% carb_genes
  ) %>%
  filter(!is.na(year_num), year_num >= 2016, year_num <= 2025)

yearly_summary <- df_time %>%
  group_by(year_num) %>%
  summarise(
    n_gen     = n(),
    mean_args = mean(n_args),
    sd_args   = ifelse(n() > 1, sd(n_args), 0),
    se_args   = sd_args / sqrt(n()),
    n_carb    = sum(has_carb),
    pct_carb  = (n_carb / n()) * 100,
    .groups   = "drop"
  ) %>%
  arrange(year_num)

year_breaks <- seq(min(yearly_summary$year_num), max(yearly_summary$year_num), by = 1)

# ==============================================================================
# PANEL B: Annual Mean Acquired ARG Burden (+/- SE)
# ==============================================================================
col_arg <- viridis(1, option = "mako", begin = 0.35, end = 0.35)

p_arg_trend <- ggplot(yearly_summary, aes(x = year_num, y = mean_args)) +
  geom_ribbon(
    aes(ymin = pmax(0, mean_args - se_args), ymax = mean_args + se_args),
    fill  = col_arg,
    alpha = 0.22
  ) +
  geom_line(color = col_arg, linewidth = 0.9) +
  geom_point(color = col_arg, size = 2.2) +
  geom_text(
    aes(label = sprintf("%.1f", mean_args)),
    vjust = -1.0,
    size  = 2.6
  ) +
  scale_x_continuous(breaks = year_breaks) +
  ylim(0, max(yearly_summary$mean_args + yearly_summary$se_args) * 1.18) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8.5),
    axis.text.y      = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "B",
    x   = "Collection Year",
    y   = "Mean Acquired ARGs per Genome (± SE)"
  )

# ==============================================================================
# PANEL C: Annual Carbapenemase Prevalence (%)
# ==============================================================================
col_carb <- viridis(1, option = "viridis", begin = 0.72, end = 0.72)

p_carb_trend <- ggplot(yearly_summary, aes(x = year_num, y = pct_carb)) +
  geom_line(color = col_carb, linewidth = 0.9) +
  geom_point(color = col_carb, size = 2.2) +
  geom_text(
    aes(label = sprintf("%.1f%%", pct_carb)),
    vjust = -1.0,
    size  = 2.6
  ) +
  scale_x_continuous(breaks = year_breaks) +
  ylim(0, 115) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8.5),
    axis.text.y      = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "C",
    x   = "Collection Year",
    y   = "Carbapenemase-Positive Genomes (%)"
  )

# ==============================================================================
# COMBINE PANELS (Heatmap on left, two temporal trends stacked on right)
# ==============================================================================
fig3_combined <- p_heatmap | (p_arg_trend / p_carb_trend) +
  plot_layout(widths = c(1.15, 1))

ggsave(
  filename    = "Figure_3.tif",
  plot        = fig3_combined,
  device      = "tiff",
  compression = "lzw",
  width       = 10.5,
  height      = 7.2,
  units       = "in",
  dpi         = 600
)

message("Done! Generated Figure_3.tif (panels A-C, 600 dpi, LZW TIFF).")
