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

# Remove only the intrinsic determinant aac(2')-Ia
res_filt <- res %>%
  mutate(gene_clean = sub("_.*$", "", gene)) %>%
  filter(gene_clean != "aac(2')-Ia")

total_genomes <- length(unique(res$genome_id))

# Antimicrobial-to-class mapping (13 unified classes, all beta-lactams grouped)
class_lookup <- c(
  "Chloramphenicol"               = "Phenicols",
  "Florfenicol"                   = "Phenicols",
  "Amikacin"                      = "Aminoglycosides",
  "Gentamicin"                    = "Aminoglycosides",
  "Tobramycin"                    = "Aminoglycosides",
  "Streptomycin"                  = "Aminoglycosides",
  "Doxycycline"                   = "Tetracyclines",
  "Tetracycline"                  = "Tetracyclines",
  "Minocycline"                   = "Tetracyclines",
  "Sulfamethoxazole"              = "Sulfonamides",
  "Trimethoprim"                  = "Trimethoprim",
  "Amoxicillin"                   = "Beta-lactams",
  "Amoxicillin+Clavulanic_acid"   = "Beta-lactams",
  "Ampicillin"                    = "Beta-lactams",
  "Ampicillin+Clavulanic_acid"    = "Beta-lactams",
  "Cefepime"                      = "Beta-lactams",
  "Cefixime"                      = "Beta-lactams",
  "Cefotaxime"                    = "Beta-lactams",
  "Cefoxitin"                     = "Beta-lactams",
  "Ceftazidime"                   = "Beta-lactams",
  "Ceftriaxone"                   = "Beta-lactams",
  "Cephalothin"                   = "Beta-lactams",
  "Ertapenem"                     = "Beta-lactams",
  "Imipenem"                      = "Beta-lactams",
  "Meropenem"                     = "Beta-lactams",
  "Piperacillin"                  = "Beta-lactams",
  "Piperacillin+Tazobactam"       = "Beta-lactams",
  "Ticarcillin"                   = "Beta-lactams",
  "Ticarcillin+Clavulanic_acid"   = "Beta-lactams",
  "Aztreonam"                     = "Beta-lactams",
  "Ciprofloxacin"                 = "Fluoroquinolones",
  "Erythromycin"                  = "Macrolides",
  "Azithromycin"                  = "Macrolides",
  "Spiramycin"                    = "Macrolides",
  "Telithromycin"                 = "Macrolides",
  "Lincomycin"                    = "Lincosamides",
  "Clindamycin"                   = "Lincosamides",
  "Quinupristin"                  = "Streptogramins",
  "Pristinamycin_IA"              = "Streptogramins",
  "Virginiamycin_S"               = "Streptogramins",
  "Colistin"                      = "Polymyxins",
  "Fosfomycin"                    = "Fosfomycin"
)

# Gene-prefix fallback for entries where the TSV 'resistance' column is blank/NaN
gene_fallback <- list(
  "msr(E)"       = "Macrolides",
  "mph(E)"       = "Macrolides",
  "erm("         = "Macrolides",
  "mef("         = "Macrolides",
  "aph("         = "Aminoglycosides",
  "aac("         = "Aminoglycosides",
  "ant("         = "Aminoglycosides",
  "aadA"         = "Aminoglycosides",
  "armA"         = "Aminoglycosides",
  "dfrA"         = "Trimethoprim",
  "sul"          = "Sulfonamides",
  "tet("         = "Tetracyclines",
  "cat"          = "Phenicols",
  "floR"         = "Phenicols",
  "cml"          = "Phenicols",
  "bla"          = "Beta-lactams",
  "qnr"          = "Fluoroquinolones",
  "oqx"          = "Fluoroquinolones",
  "ARR"          = "Rifamycins",
  "mcr"          = "Polymyxins",
  "fos"          = "Fosfomycin",
  "lnu"          = "Lincosamides",
  "vat"          = "Streptogramins",
  "vga"          = "Streptogramins"
)

rows_list <- lapply(seq_len(nrow(res_filt)), function(i) {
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

res_expanded <- bind_rows(rows_list)

genome_class_counts <- res_expanded %>%
  group_by(genome_id) %>%
  summarise(n_classes = n_distinct(antimicrobial_class), .groups = "drop")

dist_df <- genome_class_counts %>%
  count(n_classes, name = "n_genomes") %>%
  arrange(n_classes) %>%
  mutate(
    pct         = (n_genomes / total_genomes) * 100,
    label_txt   = sprintf("%.1f%%\n(n=%d)", pct, n_genomes),
    n_class_fct = factor(n_classes, levels = as.character(n_classes))
  )

p_burden <- ggplot(dist_df, aes(x = n_class_fct, y = pct, fill = pct)) +
  geom_col(width = 0.72, color = "white", size = 0.25) +
  geom_text(
    aes(label = label_txt),
    vjust      = -0.25,
    size       = 3.3,
    lineheight = 0.95
  ) +
  scale_fill_viridis_c(
    option    = "viridis",
    direction = -1,
    begin     = 0.15,
    end       = 0.85,
    name      = "Genomes (%)"
  ) +
  ylim(0, max(dist_df$pct) * 1.18) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text        = element_text(size = 10),
    axis.title       = element_text(size = 12, face = "bold"),
    legend.title     = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Number of Antimicrobial Classes with Detected Genes",
    y = "Genomes (%)"
  )

ggsave(
  filename = "Figure_4_Simultaneous_Classes_EN.png",
  plot     = p_burden,
  width    = 8.5,
  height   = 5.5,
  units    = "in",
  dpi      = 300
)

message("Done! Generated Figure_4_Simultaneous_Classes_EN.png")
