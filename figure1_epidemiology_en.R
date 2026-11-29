library(dplyr)
library(ggplot2)
library(maps)
library(viridisLite)

meta <- read.csv(
  "metadadossocorro.csv",
  sep = ";",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  encoding = "UTF-8"
)

# PANEL A: Temporal Distribution
df_year <- meta %>%
  mutate(Year = suppressWarnings(as.numeric(trimws(`Assembly BioSample Collection date`)))) %>%
  filter(!is.na(Year)) %>%
  count(Year, name = "Isolates")

year_breaks <- seq(min(df_year$Year), max(df_year$Year), by = 2)

p_year <- ggplot(df_year, aes(x = Year, y = Isolates)) +
  geom_col(fill = "#2B6CB0", color = "white", size = 0.25) +
  scale_x_continuous(breaks = year_breaks) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(size = 10),
    axis.title       = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    tag = "A",
    x   = "Collection Year",
    y   = "Number of Isolates"
  )

# PANEL B: Global Geographic Distribution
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
  geom_polygon(color = "grey35", size = 0.2) +
  scale_fill_viridis_c(
    option   = "plasma",
    na.value = "grey82",
    name     = "Number of Isolates"
  ) +
  theme_void(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title    = element_text(size = 11, face = "bold"),
    legend.text     = element_text(size = 10)
  ) +
  labs(tag = "B")

# PANEL C: Hosts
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
  geom_bar(stat = "identity", color = "white", size = 0.3) +
  coord_polar(theta = "y") +
  xlim(0.5, 2.5) +
  scale_fill_viridis_d(option = "viridis") +
  theme_void(base_size = 12) +
  theme(
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10)
  ) +
  labs(tag = "C", fill = "Host")

# PANEL D: Isolation Sources
df_source <- meta %>%
  mutate(
    src_clean = trimws(`Assembly BioSample Isolation source`),
    src_lower = tolower(src_clean)
  ) %>%
  filter(!is.na(src_clean), src_clean != "", src_lower != "not determined") %>%
  rename(Isolation_Source = src_clean) %>%
  count(Isolation_Source, name = "Isolates")

p_source <- ggplot(df_source, aes(x = 2, y = Isolates, fill = Isolation_Source)) +
  geom_bar(stat = "identity", color = "white", size = 0.3) +
  coord_polar(theta = "y") +
  xlim(0.5, 2.5) +
  scale_fill_viridis_d(option = "cividis") +
  theme_void(base_size = 12) +
  theme(
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10)
  ) +
  labs(tag = "D", fill = "Isolation Source")

ggsave(
  filename = "Figure_1A_Temporal.png",
  plot     = p_year,
  width    = 8.5,
  height   = 5.0,
  units    = "in",
  dpi      = 300
)

ggsave(
  filename = "Figure_1B_Geographic_Map.png",
  plot     = p_map,
  width    = 8.5,
  height   = 5.2,
  units    = "in",
  dpi      = 300
)

ggsave(
  filename = "Figure_1C_Hosts.png",
  plot     = p_host,
  width    = 8.5,
  height   = 5.5,
  units    = "in",
  dpi      = 300
)

ggsave(
  filename = "Figure_1D_Isolation_Sources.png",
  plot     = p_source,
  width    = 8.5,
  height   = 5.5,
  units    = "in",
  dpi      = 300
)

message("Done! All Figure 1 panels updated at 300 dpi.")
