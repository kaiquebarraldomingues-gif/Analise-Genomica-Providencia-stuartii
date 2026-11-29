library(dplyr)
library(ggplot2)

res <- read.delim(
  "resistance_summary_all.tsv",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  row.names = NULL,
  stringsAsFactors = FALSE
)

res_clean <- res %>%
  mutate(gene_clean = sub("_.*$", "", gene)) %>%
  filter(gene_clean != "aac(2')-Ia")

arg_counts <- res_clean %>%
  group_by(genome_id) %>%
  summarise(n_args = n(), .groups = "drop")

mean_val   <- mean(arg_counts$n_args)
median_val <- median(arg_counts$n_args)

stats_df <- data.frame(
  Metric   = factor(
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
    binwidth = 2,
    boundary = 0,
    fill     = "#4A5568",
    color    = "white",
    size     = 0.3
  ) +
  geom_vline(
    data        = stats_df,
    aes(xintercept = Value, color = Metric, linetype = Metric),
    size        = 1.1,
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
  theme_minimal(base_size = 12) +
  theme(
    axis.text        = element_text(size = 10),
    axis.title       = element_text(size = 12, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 11, face = "bold"),
    legend.text      = element_text(size = 10),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Acquired Resistance Genes per Genome",
    y = "Number of Genomes"
  )

ggsave(
  filename = "Figure_2_ARG_Burden_Distribution.png",
  plot     = p_dist,
  width    = 8.5,
  height   = 5.2,
  units    = "in",
  dpi      = 300
)

message(sprintf("Done! Mean = %.2f | Median = %.1f", mean_val, median_val))
