## ASEAN peer exchange map
library(sf)
library(ggplot2)
library(rnaturalearth)
library(dplyr)

# Load country polygons
world <- ne_countries(scale = "medium", returnclass = "sf")

# Define countries to highlight
highlight <- c("Philippines", "Indonesia", "East Timor")

# Create a new column for colouring
world <- world %>%
  mutate(colour_flag = if_else(sovereignt %in% highlight, sovereignt, "ASEAN"))

# Subset only ASEAN member states by region bounding box
asean <- world %>%
  filter(sovereignt == "Indonesia" | sovereignt == "Philippines" | sovereignt == "East Timor")

# ASEAN region bbox (approximate)
bbox_asean <- c(xmin = 92, xmax = 142, ymin = -12, ymax = 28)

# Crop view
asean_crop <- st_crop(asean, bbox_asean)

# Plot
ggplot(asean_crop) +
  geom_sf(aes(fill = colour_flag), linewidth = 0.3) +
  scale_fill_manual(values = c(
    "East Timor" = "#2D74DA",
    "Indonesia"   = "#E39A35",
    "Philippines" = "#3AA76D",
    "ASEAN"       = "grey85"
  )) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )
