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

arg_counts <- res_filt %>%
  group_by(genome_id) %>%
  summarise(n_args = n(), .groups = "drop")

df <- meta %>%
  mutate(acc_clean = trimws(`Assembly Accession`)) %>%
  left_join(arg_counts, by = c("acc_clean" = "genome_id")) %>%
  mutate(n_args = ifelse(is.na(n_args), 0L, as.integer(n_args)))

# ==============================================================================
# FIGURE 5A: Top 5 Countries (Violin + Individual Points + Mean Bar)
# ==============================================================================
df_geo <- df %>%
  mutate(
    geo_raw   = trimws(`Assembly BioSample Geographic location`),
    geo_lower = tolower(geo_raw)
  ) %>%
  filter(!is.na(geo_raw), geo_raw != "", geo_lower != "not determined")

top5_geo <- df_geo %>%
  count(geo_raw, name = "n_tot") %>%
  arrange(desc(n_tot), geo_raw) %>%
  head(5) %>%
  pull(geo_raw)

df_geo_top5 <- df_geo %>%
  filter(geo_raw %in% top5_geo) %>%
  mutate(geo_fct = factor(geo_raw, levels = top5_geo))

p_geo_top5 <- ggplot(df_geo_top5, aes(x = geo_fct, y = n_args, fill = geo_fct, color = geo_fct)) +
  geom_violin(trim = FALSE, alpha = 0.25, size = 0.4) +
  geom_jitter(width = 0.14, height = 0, size = 1.6, alpha = 0.75) +
  stat_summary(
    fun = mean,
    fun.min = mean,
    fun.max = mean,
    geom = "crossbar",
    width = 0.35,
    color = "black",
    size = 0.55
  ) +
  scale_fill_viridis_d(option = "mako", begin = 0.18, end = 0.82, guide = "none") +
  scale_color_viridis_d(option = "mako", begin = 0.18, end = 0.82, guide = "none") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text        = element_text(size = 10.5),
    axis.title       = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Country of Origin",
    y = "Acquired Resistance Genes per Genome"
  )

ggsave(
  filename = "Figure_5A_Violin_Top5_Countries.png",
  plot     = p_geo_top5,
  width    = 8.5,
  height   = 5.5,
  units    = "in",
  dpi      = 300
)

# ==============================================================================
# FIGURE 5B: Top 3 Hosts (Violin + Individual Points + Mean Bar)
# ==============================================================================
df_host <- df %>%
  mutate(
    host_raw   = trimws(`Assembly BioSample Host`),
    host_lower = tolower(host_raw)
  ) %>%
  filter(!is.na(host_raw), host_raw != "", host_lower != "not determined")

top3_hosts <- df_host %>%
  count(host_raw, name = "n_tot") %>%
  arrange(desc(n_tot), host_raw) %>%
  head(3) %>%
  pull(host_raw)

host_expr_map <- c(
  "Homo sapiens"           = "'Human ('*italic('Homo sapiens')*')'",
  "Invertebrado"           = "'Invertebrate'",
  "Canis lupus familiaris" = "'Dog ('*italic('Canis lupus familiaris')*')'"
)

df_host_top3 <- df_host %>%
  filter(host_raw %in% top3_hosts) %>%
  mutate(
    host_fct  = factor(host_raw, levels = top3_hosts),
    expr_lbl  = ifelse(host_raw %in% names(host_expr_map), host_expr_map[host_raw], sprintf("'%s'", host_raw))
  )

host_label_lookup <- setNames(df_host_top3$expr_lbl, df_host_top3$host_raw)

p_host_top3 <- ggplot(df_host_top3, aes(x = host_fct, y = n_args, fill = host_fct, color = host_fct)) +
  geom_violin(trim = FALSE, alpha = 0.25, size = 0.4) +
  geom_jitter(width = 0.14, height = 0, size = 1.6, alpha = 0.75) +
  stat_summary(
    fun = mean,
    fun.min = mean,
    fun.max = mean,
    geom = "crossbar",
    width = 0.35,
    color = "black",
    size = 0.55
  ) +
  scale_x_discrete(
    labels = function(breaks) {
      parse(text = unname(host_label_lookup[breaks]))
    }
  ) +
  scale_fill_viridis_d(option = "viridis", begin = 0.18, end = 0.82, guide = "none") +
  scale_color_viridis_d(option = "viridis", begin = 0.18, end = 0.82, guide = "none") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text        = element_text(size = 10.5),
    axis.title       = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Host",
    y = "Acquired Resistance Genes per Genome"
  )

ggsave(
  filename = "Figure_5B_Violin_Top3_Hosts.png",
  plot     = p_host_top3,
  width    = 8.5,
  height   = 5.5,
  units    = "in",
  dpi      = 300
)

message("Done! Generated Figure_5A_Violin_Top5_Countries.png and Figure_5B_Violin_Top3_Hosts.png")
