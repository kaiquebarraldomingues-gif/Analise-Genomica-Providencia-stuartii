library(dplyr)
library(ggplot2)
library(maps)
library(viridisLite)
library(patchwork)

meta <- read.csv(
  "metadadossocorro.csv",
  sep = ";",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  encoding = "UTF-8"
)

# ==============================================================================
# PANEL A: Temporal Distribution (Collection Year)
# ==============================================================================
df_year <- meta %>%
  mutate(Year = suppressWarnings(as.numeric(trimws(`Assembly BioSample Collection date`)))) %>%
  filter(!is.na(Year)) %>%
  count(Year, name = "Isolates")

year_breaks <- seq(min(df_year$Year), max(df_year$Year), by = 2)

p_year <- ggplot(df_year, aes(x = Year, y = Isolates)) +
  geom_col(fill = "#2B6CB0", color = "white", linewidth = 0.25) +
  scale_x_continuous(breaks = year_breaks) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8.5),
    axis.text.y      = element_text(size = 9),
    axis.title       = element_text(size = 10, face = "bold"),
    plot.tag         = element_text(size = 13, face = "bold"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(8, 10, 6, 14)
  ) +
  labs(
    tag = "A",
    x   = "Collection Year",
    y   = "Number of Isolates"
  )

# ==============================================================================
# PANEL B: Global Geographic Distribution
# ==============================================================================
world_map <- map_data("world")

df_geo <- meta %>%
  mutate(
    loc_clean = trimws(`Assembly BioSample Geographic location`),
    loc_lower = tolower(loc_clean)
  ) %>%
  filter(!is.na(loc_clean), loc_clean != "", loc_lower != "not determined") %>%
  mutate(
    region = dplyr::recode(
      loc_clean,
      "United Kingdom" = "UK",
      .default = loc_clean
    )
  ) %>%
  count(region, name = "Isolates")

map_full <- left_join(world_map, df_geo, by = "region")

p_map <- ggplot(map_full, aes(x = long, y = lat, group = group, fill = Isolates)) +
  geom_polygon(color = "grey35", linewidth = 0.18) +
  coord_quickmap() +
  scale_fill_viridis_c(
    option   = "plasma",
    na.value = "grey85",
    name     = "Isolates (n)"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position   = "bottom",
    legend.key.height = unit(0.30, "cm"),
    legend.key.width  = unit(1.3, "cm"),
    legend.title      = element_text(size = 9.5, face = "bold"),
    legend.text       = element_text(size = 8.5),
    plot.tag          = element_text(size = 13, face = "bold"),
    plot.margin       = margin(8, 8, 6, 8)
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  labs(tag = "B")

# ==============================================================================
# PANEL C: Hosts
# ==============================================================================
df_host <- meta %>%
  mutate(
    host_clean = trimws(`Assembly BioSample Host`),
    host_lower = tolower(host_clean)
  ) %>%
  filter(!is.na(host_clean), host_clean != "", host_lower != "not determined") %>%
  mutate(
    Host = dplyr::recode(
      host_clean,
      "Homo sapiens"           = "Human (Homo sapiens)",
      "Canis lupus familiaris" = "Dog (Canis lupus familiaris)",
      "Gallus gallus"          = "Chicken (Gallus gallus)",
      "Invertebrado"           = "Invertebrate",
      "Planta"                 = "Plant",
      "Ambiental"              = "Environmental",
      .default                 = host_clean
    )
  ) %>%
  count(Host, name = "Isolates")

p_host <- ggplot(df_host, aes(x = 2, y = Isolates, fill = Host)) +
  geom_bar(stat = "identity", color = "white", linewidth = 0.3) +
  coord_polar(theta = "y") +
  xlim(0.5, 2.5) +
  scale_fill_viridis_d(option = "viridis") +
  theme_void(base_size = 11) +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 9.5, face = "bold"),
    legend.text     = element_text(size = 8.5),
    plot.tag        = element_text(size = 13, face = "bold"),
    plot.margin     = margin(6, 10, 6, 14)
  ) +
  labs(tag = "C", fill = "Host")

# ==============================================================================
# PANEL D: Human Clinical Isolation Sources (n = 179)
# ==============================================================================
df_source <- meta %>%
  mutate(
    host_clean = trimws(`Assembly BioSample Host`),
    src_clean  = trimws(`Assembly BioSample Isolation source`),
    src_lower  = tolower(src_clean)
  ) %>%
  filter(
    host_clean == "Homo sapiens",
    !is.na(src_clean),
    src_clean != "",
    !src_lower %in% c("not determined", "other clinical")
  ) %>%
  rename(Isolation_Source = src_clean) %>%
  count(Isolation_Source, name = "Isolates")

p_source <- ggplot(df_source, aes(x = 2, y = Isolates, fill = Isolation_Source)) +
  geom_bar(stat = "identity", color = "white", linewidth = 0.3) +
  coord_polar(theta = "y") +
  xlim(0.5, 2.5) +
  scale_fill_viridis_d(option = "cividis") +
  theme_void(base_size = 11) +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 9.5, face = "bold"),
    legend.text     = element_text(size = 8.5),
    plot.tag        = element_text(size = 13, face = "bold"),
    plot.margin     = margin(6, 8, 6, 8)
  ) +
  labs(tag = "D", fill = "Human Source")

# ==============================================================================
# COMBINE PANELS (2x2) & EXPORT AS TIFF (600 DPI, FULL-PAGE WIDTH)
# ==============================================================================
fig1_combined <- (p_year | p_map) / (p_host | p_source)

ggsave(
  filename    = "Figure_1.tif",
  plot        = fig1_combined,
  device      = "tiff",
  compression = "lzw",
  width       = 8.5,
  height      = 7.0,
  units       = "in",
  dpi         = 600
)

message("Done! Generated Figure_1.tif (2x2 panels A-D, 600 dpi, LZW TIFF).")
