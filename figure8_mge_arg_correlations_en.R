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

res <- read.delim("resistance_summary_all.tsv", header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
pla <- read.delim("plasmidfinder_summary_all.tsv", header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
phi <- read.delim("phigaro_summary_all.tsv", header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
is  <- read.delim("isescan_summary_all.tsv", header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
ice <- read.delim("icefinder_summary_all.tsv", header = TRUE, sep = "\t", check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)

res_filt <- res %>%
  mutate(gene_clean = sub("_.*$", "", gene)) %>%
  filter(gene_clean != "aac(2')-Ia")

base_genomes <- data.frame(
  genome_id = unique(trimws(meta$`Assembly Accession`)),
  stringsAsFactors = FALSE
)

res_counts <- res_filt %>%
  mutate(genome_id = trimws(genome_id)) %>%
  group_by(genome_id) %>%
  summarise(count_ARGs = n(), .groups = "drop")

pla_counts <- pla %>%
  mutate(genome_id = trimws(genome_id)) %>%
  group_by(genome_id) %>%
  summarise(count_Plasmid = n(), .groups = "drop")

phi_counts <- phi %>%
  mutate(genome_id = trimws(genome_id)) %>%
  group_by(genome_id) %>%
  summarise(count_Prophage = n(), .groups = "drop")

is_counts <- is %>%
  mutate(genome_id = trimws(genome_id)) %>%
  group_by(genome_id) %>%
  summarise(count_IS = n(), .groups = "drop")

ice_counts <- ice %>%
  mutate(genome_id = trimws(genome_id)) %>%
  group_by(genome_id) %>%
  summarise(count_ICE = n(), .groups = "drop")

df_master <- base_genomes %>%
  left_join(res_counts, by = "genome_id") %>%
  left_join(pla_counts, by = "genome_id") %>%
  left_join(phi_counts, by = "genome_id") %>%
  left_join(is_counts,  by = "genome_id") %>%
  left_join(ice_counts, by = "genome_id")

df_master[is.na(df_master)] <- 0

pal_cols <- viridis(4, option = "mako", begin = 0.22, end = 0.72)

fmt_p <- function(p_val) {
  if (is.na(p_val)) return("p = NA")
  if (p_val < 0.001) return("p < 0.001")
  sprintf("p = %.3f", p_val)
}

plot_mge_corr <- function(x_col, x_label, point_col, out_file) {
  x_vec <- df_master[[x_col]]
  y_vec <- df_master$count_ARGs
  ct <- suppressWarnings(cor.test(x_vec, y_vec, method = "spearman", exact = FALSE))
  rho_val <- unname(ct$estimate)
  p_txt <- fmt_p(ct$p.value)
  stat_label <- sprintf("Spearman rho = %.2f, %s (n = %d)", rho_val, p_txt, length(x_vec))

  p <- ggplot(df_master, aes(x = .data[[x_col]], y = count_ARGs)) +
    geom_point(size = 2.2, alpha = 0.65, color = point_col) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "#1f1f1f", fill = "#d9d9d9", linewidth = 1.0) +
    annotate(
      "label",
      x = Inf, y = Inf,
      label = stat_label,
      hjust = 1.04, vjust = 1.4,
      size = 3.8,
      fill = "white",
      color = "#1f1f1f",
      label.size = 0.25
    ) +
    labs(
      x = x_label,
      y = "Acquired Resistance Genes per Genome"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      plot.subtitle = element_blank()
    )

  ggsave(
    filename = out_file,
    plot     = p,
    width    = 8.5,
    height   = 7.2,
    units    = "in",
    dpi      = 300
  )
}

plot_mge_corr("count_Plasmid",  "Plasmids per Genome",                                  pal_cols[1], "Figure_8A_Correlation_Plasmids_ARGs.png")
plot_mge_corr("count_Prophage", "Prophages per Genome",                                 pal_cols[2], "Figure_8B_Correlation_Prophages_ARGs.png")
plot_mge_corr("count_IS",       "Insertion Sequences (ISs) per Genome",                 pal_cols[3], "Figure_8C_Correlation_ISs_ARGs.png")
plot_mge_corr("count_ICE",      "Integrative and Conjugative Elements (ICEs) per Genome", pal_cols[4], "Figure_8D_Correlation_ICEs_ARGs.png")

message("Concluido! Gerados Figure_8A a Figure_8D com pontos exatos em 300 dpi.")
