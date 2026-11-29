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

rows_list <- lapply(seq_len(nrow(res_filt)), function(i) {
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

res_expanded <- bind_rows(rows_list)

df_classes <- res_expanded %>%
  group_by(antimicrobial_class) %>%
  summarise(n_gen = n_distinct(genome_id), .groups = "drop") %>%
  mutate(
    pct       = (n_gen / n_genomes) * 100,
    pct_label = sprintf("%.1f%%", pct)
  ) %>%
  arrange(pct, antimicrobial_class) %>%
  mutate(class_factor = factor(antimicrobial_class, levels = antimicrobial_class))

p_classes <- ggplot(df_classes, aes(x = class_factor, y = pct, fill = pct)) +
  geom_col(width = 0.72, color = "white", size = 0.25) +
  geom_text(
    aes(label = pct_label),
    hjust = -0.15,
    size  = 3.6
  ) +
  coord_flip(ylim = c(0, max(df_classes$pct) * 1.15)) +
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
    x = "Antimicrobial Class",
    y = "Genomes (%)"
  )

ggsave(
  filename = "Figure_3B_Resistance_Classes_EN.png",
  plot     = p_classes,
  width    = 8.5,
  height   = 5.8,
  units    = "in",
  dpi      = 300
)

message("Done! Regenerated Figure_3B_Resistance_Classes_EN.png with Rifamycins included.")
