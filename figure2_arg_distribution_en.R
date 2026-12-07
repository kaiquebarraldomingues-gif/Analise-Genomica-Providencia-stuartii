library(dplyr)
library(ggplot2)
library(viridisLite)
library(patchwork)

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
# PANEL A: Acquired ARG Burden Distribution per Genome
# ==============================================================================
arg_counts <- res_filt %>%
  group_by(genome_id) %>%
  summarise(n_args = n(), .groups = "drop")

mean_val   <- mean(arg_counts$n_args)
median_val <- median(arg_counts$n_args)

stats_df <- data.frame(
  Metric = factor(
    c(
      sprintf("Mean (%.1f)", mean_val),
      sprintf("Median (%.0f)", median_val)
    ),
    levels = c(
      sprintf("Mean (%.1f)", mean_val),
      sprintf("Median (%.0f)", median_val)
    )
  ),
  Value    = c(mean_val, median_val),
  Linetype = c("dotted", "dashed")
)

p_dist <- ggplot(arg_counts, aes(x = n_args)) +
  geom_histogram(
    binwidth  = 2,
    boundary  = 0,
    fill      = "#4A5568",
    color     = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    data        = stats_df,
    aes(xintercept = Value, color = Metric, linetype = Metric),
    linewidth   = 0.9,
    show.legend = TRUE
  ) +
  scale_color_manual(
    name   = "Summary Statistics",
    values = c("#D55E00", "#009E73")
  ) +
  scale_linetype_manual(
    name   = "Summary Statistics",
    values = c("dotted", "dashed")
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text        = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8.5),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "A",
    x   = "Acquired Resistance Genes per Genome",
    y   = "Number of Genomes"
  )

# ==============================================================================
# PANEL B: Resistance Profile by Antimicrobial Class
# ==============================================================================
class_lookup <- c(
  "Chloramphenicol"             = "Phenicols",
  "Florfenicol"                 = "Phenicols",
  "Amikacin"                    = "Aminoglycosides",
  "Gentamicin"                  = "Aminoglycosides",
  "Tobramycin"                  = "Aminoglycosides",
  "Streptomycin"                = "Aminoglycosides",
  "Doxycycline"                 = "Tetracyclines",
  "Tetracycline"                = "Tetracyclines",
  "Minocycline"                 = "Tetracyclines",
  "Sulfamethoxazole"            = "Sulfonamides",
  "Trimethoprim"                = "Trimethoprim",
  "Amoxicillin"                 = "Beta-lactams",
  "Amoxicillin+Clavulanic_acid" = "Beta-lactams",
  "Ampicillin"                  = "Beta-lactams",
  "Ampicillin+Clavulanic_acid"  = "Beta-lactams",
  "Cefepime"                    = "Beta-lactams",
  "Cefixime"                    = "Beta-lactams",
  "Cefotaxime"                  = "Beta-lactams",
  "Cefoxitin"                   = "Beta-lactams",
  "Ceftazidime"                 = "Beta-lactams",
  "Ceftriaxone"                 = "Beta-lactams",
  "Cephalothin"                 = "Beta-lactams",
  "Ertapenem"                   = "Beta-lactams",
  "Imipenem"                    = "Beta-lactams",
  "Meropenem"                   = "Beta-lactams",
  "Piperacillin"                = "Beta-lactams",
  "Piperacillin+Tazobactam"     = "Beta-lactams",
  "Ticarcillin"                 = "Beta-lactams",
  "Ticarcillin+Clavulanic_acid" = "Beta-lactams",
  "Aztreonam"                   = "Beta-lactams",
  "Ciprofloxacin"               = "Fluoroquinolones",
  "Erythromycin"                = "Macrolides",
  "Azithromycin"                = "Macrolides",
  "Spiramycin"                  = "Macrolides",
  "Telithromycin"               = "Macrolides",
  "Lincomycin"                  = "Lincosamides",
  "Clindamycin"                 = "Lincosamides",
  "Quinupristin"                = "Streptogramins",
  "Pristinamycin_IA"            = "Streptogramins",
  "Virginiamycin_S"             = "Streptogramins",
  "Colistin"                    = "Polymyxins",
  "Fosfomycin"                  = "Fosfomycin"
)

rows_class <- lapply(seq_len(nrow(res_filt)), function(i) {
  r_str <- res_filt$resistance[i]
  g_id  <- res_filt$genome_id[i]
  g_cln <- res_filt$gene_clean[i]
  out   <- list()

  if (!is.na(r_str) && trimws(r_str) != "") {
    items <- trimws(unlist(strsplit(r_str, ";")))
    items <- items[items != ""]
    mapped <- unique(unname(class_lookup[items[items %in% names(class_lookup)]]))
    if (length(mapped) > 0) {
      out[[length(out) + 1]] <- data.frame(
        genome_id           = rep(g_id, length(mapped)),
        antimicrobial_class = mapped,
        stringsAsFactors    = FALSE
      )
    }
  }

  if (startsWith(g_cln, "ARR")) {
    out[[length(out) + 1]] <- data.frame(
      genome_id           = g_id,
      antimicrobial_class = "Rifamycins",
      stringsAsFactors    = FALSE
    )
  }

  if (length(out) == 0) return(NULL)
  bind_rows(out)
})

res_class_exp <- bind_rows(rows_class)

df_classes <- res_class_exp %>%
  group_by(antimicrobial_class) %>%
  summarise(n_gen = n_distinct(genome_id), .groups = "drop") %>%
  mutate(
    pct       = (n_gen / n_genomes) * 100,
    pct_label = sprintf("%.1f%%", pct)
  ) %>%
  arrange(pct, antimicrobial_class) %>%
  mutate(class_factor = factor(antimicrobial_class, levels = antimicrobial_class))

p_classes <- ggplot(df_classes, aes(x = class_factor, y = pct, fill = pct)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = pct_label),
    hjust = -0.12,
    size  = 2.7
  ) +
  coord_flip(ylim = c(0, max(df_classes$pct) * 1.18)) +
  scale_fill_viridis_c(
    option    = "viridis",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Prevalence (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text        = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8.5),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "B",
    x   = "Antimicrobial Class",
    y   = "Genomes (%)"
  )

# ==============================================================================
# PANEL C: Top 15 Acquired Resistance Genes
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
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = pct_label),
    hjust = -0.12,
    size  = 2.6
  ) +
  coord_flip(ylim = c(0, max(top_genes$pct) * 1.18)) +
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
  theme_minimal(base_size = 11) +
  theme(
    axis.text        = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8.5),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "C",
    x   = "Acquired Resistance Gene",
    y   = "Genomes (%)"
  )

# ==============================================================================
# PANEL D: Simultaneous Antimicrobial Classes per Genome
# ==============================================================================
gene_fallback <- list(
  "msr(E)" = "Macrolides",
  "mph(E)" = "Macrolides",
  "erm("   = "Macrolides",
  "mef("   = "Macrolides",
  "aph("   = "Aminoglycosides",
  "aac("   = "Aminoglycosides",
  "ant("   = "Aminoglycosides",
  "aadA"   = "Aminoglycosides",
  "armA"   = "Aminoglycosides",
  "dfrA"   = "Trimethoprim",
  "sul"    = "Sulfonamides",
  "tet("   = "Tetracyclines",
  "cat"    = "Phenicols",
  "floR"   = "Phenicols",
  "cml"    = "Phenicols",
  "bla"    = "Beta-lactams",
  "qnr"    = "Fluoroquinolones",
  "oqx"    = "Fluoroquinolones",
  "ARR"    = "Rifamycins",
  "mcr"    = "Polymyxins",
  "fos"    = "Fosfomycin",
  "lnu"    = "Lincosamides",
  "vat"    = "Streptogramins",
  "vga"    = "Streptogramins"
)

rows_burden <- lapply(seq_len(nrow(res_filt)), function(i) {
  r_str  <- res_filt$resistance[i]
  g_id   <- res_filt$genome_id[i]
  g_cln  <- res_filt$gene_clean[i]
  mapped <- character(0)

  if (!is.na(r_str) && trimws(r_str) != "") {
    items <- trimws(unlist(strsplit(r_str, ";")))
    items <- items[items != ""]
    hit   <- items[items %in% names(class_lookup)]
    if (length(hit) > 0) {
      mapped <- c(mapped, unname(class_lookup[hit]))
    }
  }

  for (pref in names(gene_fallback)) {
    if (startsWith(g_cln, pref)) {
      mapped <- c(mapped, gene_fallback[[pref]])
    }
  }

  mapped <- unique(mapped)
  if (length(mapped) == 0) return(NULL)

  data.frame(
    genome_id           = rep(g_id, length(mapped)),
    antimicrobial_class = mapped,
    stringsAsFactors    = FALSE
  )
})

res_burden_exp <- bind_rows(rows_burden)

genome_class_counts <- res_burden_exp %>%
  group_by(genome_id) %>%
  summarise(n_classes = n_distinct(antimicrobial_class), .groups = "drop")

dist_df <- genome_class_counts %>%
  count(n_classes, name = "n_genomes") %>%
  arrange(n_classes) %>%
  mutate(
    pct         = (n_genomes / n_genomes) * 100
  )

dist_df <- genome_class_counts %>%
  count(n_classes, name = "n_genomes") %>%
  arrange(n_classes) %>%
  mutate(
    pct         = (n_genomes / n_genomes) * 100
  )

dist_df <- genome_class_counts %>%
  count(n_classes, name = "n_genomes") %>%
  arrange(n_classes) %>%
  mutate(
    pct         = (n_genomes / n_genomes) * 100
  )

dist_df <- genome_class_counts %>%
  count(n_classes, name = "n_genomes") %>%
  arrange(n_classes) %>%
  mutate(
    pct         = (n_genomes / length(unique(res$genome_id))) * 100,
    label_txt   = sprintf("%.1f%%\n(n=%d)", pct, n_genomes),
    n_class_fct = factor(n_classes, levels = as.character(n_classes))
  )

p_burden <- ggplot(dist_df, aes(x = n_class_fct, y = pct, fill = pct)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = label_txt),
    vjust      = -0.22,
    size       = 2.05,
    lineheight = 0.90
  ) +
  scale_fill_viridis_c(
    option    = "viridis",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Genomes (%)"
  ) +
  ylim(0, max(dist_df$pct) * 1.24) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text        = element_text(size = 8.5),
    axis.title       = element_text(size = 9.5, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8.5),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 8, 10)
  ) +
  labs(
    tag = "D",
    x   = "Number of Antimicrobial Classes with Detected Genes",
    y   = "Genomes (%)"
  )

# ==============================================================================
# COMBINE PANELS (2x2) & EXPORT AS TIFF (600 DPI, FULL-PAGE WIDTH)
# ==============================================================================
fig2_combined <- (p_dist | p_classes) / (p_genes | p_burden)

ggsave(
  filename    = "Figure_2.tif",
  plot        = fig2_combined,
  device      = "tiff",
  compression = "lzw",
  width       = 10.0,
  height      = 7.8,
  units       = "in",
  dpi         = 600
)

message("Done! Generated updated Figure_2.tif (2x2 panels A-D, 600 dpi, LZW TIFF).")
