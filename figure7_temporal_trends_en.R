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

# Count acquired ARGs per genome across all 297 assemblies
arg_counts <- res_filt %>%
  group_by(genome_id) %>%
  summarise(n_args = n(), .groups = "drop")

# Identify genomes carrying carbapenemase genes (NDM, KPC, IMP, VIM, OXA-48-like, GES, SPM, GIM)
carb_genes <- res_filt %>%
  filter(grepl("NDM|KPC|IMP|VIM|OXA-48|GES|SPM|GIM", gene_clean, ignore.case = TRUE)) %>%
  pull(genome_id) %>%
  unique()

df_time <- meta %>%
  mutate(
    acc_clean  = trimws(`Assembly Accession`),
    year_num   = suppressWarnings(as.numeric(trimws(`Assembly BioSample Collection date`)))
  ) %>%
  left_join(arg_counts, by = c("acc_clean" = "genome_id")) %>%
  mutate(
    n_args     = ifelse(is.na(n_args), 0L, as.integer(n_args)),
    has_carb   = acc_clean %in% carb_genes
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
# FIGURE 7A: Annual Mean Acquired ARG Burden (+/- SE)
# ==============================================================================
col_arg <- viridis(1, option = "mako", begin = 0.35, end = 0.35)

p_arg_trend <- ggplot(yearly_summary, aes(x = year_num, y = mean_args)) +
  geom_ribbon(
    aes(ymin = pmax(0, mean_args - se_args), ymax = mean_args + se_args),
    fill  = col_arg,
    alpha = 0.22
  ) +
  geom_line(color = col_arg, size = 1.0) +
  geom_point(color = col_arg, size = 2.8) +
  geom_text(
    aes(label = sprintf("%.1f", mean_args)),
    vjust = -1.1,
    size  = 3.4
  ) +
  scale_x_continuous(breaks = year_breaks) +
  ylim(0, max(yearly_summary$mean_args + yearly_summary$se_args) * 1.18) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(size = 10),
    axis.title       = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Collection Year",
    y = "Mean Acquired ARGs per Genome (± SE)"
  )

ggsave(
  filename = "Figure_7A_Temporal_ARG_Burden.png",
  plot     = p_arg_trend,
  width    = 8.5,
  height   = 5.2,
  units    = "in",
  dpi      = 300
)

# ==============================================================================
# FIGURE 7B: Annual Carbapenemase Prevalence (%)
# ==============================================================================
col_carb <- viridis(1, option = "viridis", begin = 0.72, end = 0.72)

p_carb_trend <- ggplot(yearly_summary, aes(x = year_num, y = pct_carb)) +
  geom_line(color = col_carb, size = 1.0) +
  geom_point(color = col_carb, size = 2.8) +
  geom_text(
    aes(label = sprintf("%.1f%%", pct_carb)),
    vjust = -1.1,
    size  = 3.4
  ) +
  scale_x_continuous(breaks = year_breaks) +
  ylim(0, 115) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(size = 10),
    axis.title       = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Collection Year",
    y = "Carbapenemase-Positive Genomes (%)"
  )

ggsave(
  filename = "Figure_7B_Temporal_Carbapenemases.png",
  plot     = p_carb_trend,
  width    = 8.5,
  height   = 5.2,
  units    = "in",
  dpi      = 300
)

message("Done! Generated Figure_7A_Temporal_ARG_Burden.png and Figure_7B_Temporal_Carbapenemases.png")
