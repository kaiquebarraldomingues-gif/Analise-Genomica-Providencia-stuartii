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

make_mge_panel <- function(x_col, x_label, point_col, tag_lbl, use_boxplot = TRUE) {
  x_vec <- df_master[[x_col]]
  y_vec <- df_master$count_ARGs
  ct <- suppressWarnings(cor.test(x_vec, y_vec, method = "spearman", exact = FALSE))
  rho_val <- unname(ct$estimate)
  p_txt <- fmt_p(ct$p.value)
  stat_label <- sprintf("Spearman rho = %.2f, %s (n = %d)", rho_val, p_txt, length(x_vec))

  if (use_boxplot) {
    df_box <- df_master %>%
      mutate(x_fct = factor(.data[[x_col]], levels = sort(unique(.data[[x_col]]))))

    p <- ggplot(df_box, aes(x = x_fct, y = count_ARGs)) +
      geom_boxplot(
        fill          = point_col,
        color         = "#1f1f1f",
        alpha         = 0.28,
        outlier.shape = NA,
        width         = 0.55,
        linewidth     = 0.55
      ) +
      geom_jitter(
        width  = 0.16,
        height = 0,
        size   = 1.5,
        alpha  = 0.65,
        color  = point_col
      )
  } else {
    p <- ggplot(df_master, aes(x = .data[[x_col]], y = count_ARGs)) +
      geom_point(size = 1.6, alpha = 0.65, color = point_col) +
      geom_smooth(
        method    = "lm",
        formula   = y ~ x,
        se        = TRUE,
        color     = "#1f1f1f",
        fill      = "#d9d9d9",
        linewidth = 0.85
      )
  }

  p +
    annotate(
      "label",
      x         = Inf,
      y         = Inf,
      label     = stat_label,
      hjust     = 1.03,
      vjust     = 1.35,
      size      = 2.6,
      fill      = "white",
      color     = "#1f1f1f",
      linewidth = 0.25
    ) +
    labs(
      tag = tag_lbl,
      x   = x_label,
      y   = "Acquired Resistance Genes per Genome"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text        = element_text(size = 8.5),
      axis.title       = element_text(size = 9.5, face = "bold"),
      plot.tag         = element_text(size = 13, face = "bold"),
      panel.grid.minor = element_blank(),
      plot.margin      = margin(8, 10, 8, 10)
    )
}

# Order matching Section 3.7: A = ISs, B = Plasmids, C = ICEs, D = Prophages
p_is  <- make_mge_panel("count_IS",       "Insertion Sequences (ISs) per Genome",                 pal_cols[3], "A", use_boxplot = FALSE)
p_pla <- make_mge_panel("count_Plasmid",  "Plasmids per Genome",                                  pal_cols[1], "B", use_boxplot = TRUE)
p_ice <- make_mge_panel("count_ICE",      "Integrative and Conjugative Elements (ICEs) per Genome", pal_cols[4], "C", use_boxplot = TRUE)
p_phi <- make_mge_panel("count_Prophage", "Prophages per Genome",                                 pal_cols[2], "D", use_boxplot = TRUE)

fig_corr_combined <- (p_is | p_pla) / (p_ice | p_phi) 

ggsave(
  filename    = "Figure_6.tif",
  plot        = fig_corr_combined,
  device      = "tiff",
  compression = "lzw",
  width       = 10.0,
  height      = 8.2,
  units       = "in",
  dpi         = 600
)

message("Done! Generated Figure_6.tif (A: ISs, B: Plasmids, C: ICEs, D: Prophages; 600 dpi, LZW TIFF).")
