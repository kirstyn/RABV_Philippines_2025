## Lineages through time plot
library(ggplot2)
library(dplyr)

df <- read.csv("analysis/MADDOG/PHL_Jan2026/Outputs/sequence_data.csv")

# Clean year column
df <- df %>%
  mutate(
    year = ifelse(year == "-", NA, year),
    year = as.numeric(year)
  ) %>%
  filter(!is.na(year))

# Count sequences per year per lineage
df_sum <- df %>%
  dplyr::count(year, lineage)

# Plot (relative frequencies sum to 100%)
ggplot(df_sum, aes(x = year, y = n, fill = lineage)) +
  geom_area(
    position = "fill",
    colour = "white",
    linewidth = 0.2
  ) +
  scale_y_continuous(
    labels = scales::percent,
    expand = c(0, 0)
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank()
  )
