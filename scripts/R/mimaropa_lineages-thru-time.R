
# ============================================================
# MIMAROPA RABIES VIRUS LINEAGE DIVERSITY THROUGH TIME
# Standalone analysis
#
# Outputs:
#   1. Regional lineage richness plot
#   2. Regional Shannon diversity plot
#   3. Regional effective number of lineages plot
#   4. Faceted province-level lineage richness plot
#   5. Faceted province-level Shannon diversity plot
#   6. Faceted province-level effective lineages plot
#   7. Annual diversity summary CSV
# ============================================================


# ------------------------------------------------------------
# 1. Load packages
# ------------------------------------------------------------

library(tidyverse)
library(lubridate)
library(scales)


# ------------------------------------------------------------
# 2. Set input and output paths
# ------------------------------------------------------------

project_root <- path.expand(
  "~/GitHub/RABV_Philippines_2025"
)

metadata_file <- file.path(
  project_root,
  "processed_data",
  "processed_metadata",
  "gathered_metadata",
  "final",
  "PHL_metadata_matchedToSeq_2026-12-11_n825.csv"
)

output_dir <- file.path(
  project_root,
  "reports",
  "lineage_diversity"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(metadata_file)) {
  stop("Metadata file not found: ", metadata_file)
}


# ------------------------------------------------------------
# 3. Load and prepare metadata
# ------------------------------------------------------------

metadata <- read_csv(
  metadata_file,
  show_col_types = FALSE
)

# Check required columns
required_columns <- c(
  "seq_name",
  "Region_std",
  "Province_std",
  "Preferred_date",
  "lineage"
)

missing_columns <- setdiff(
  required_columns,
  names(metadata)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Standardise relevant fields and parse dates
metadata <- metadata %>%
  mutate(
    seq_name = str_trim(as.character(seq_name)),
    Region_std = str_trim(as.character(Region_std)),
    Province_std = str_trim(as.character(Province_std)),
    
    lineage = na_if(
      str_trim(as.character(lineage)),
      ""
    ),
    
    # Try day-month-year first, then year-month-day
    parsed_date = coalesce(
      suppressWarnings(dmy(as.character(Preferred_date))),
      suppressWarnings(ymd(as.character(Preferred_date)))
    ),
    
    Year = year(parsed_date)
  )


# ------------------------------------------------------------
# 4. Filter to Mimaropa
# ------------------------------------------------------------

mimaropa <- metadata %>%
  filter(
    Region_std == "Mimaropa Region",
    !is.na(parsed_date),
    !is.na(lineage),
    lineage != ""
  )

if (nrow(mimaropa) == 0) {
  stop(
    "No dated Mimaropa sequences with assigned lineages found. ",
    "Check Region_std, Preferred_date and lineage."
  )
}

message(
  "\nMimaropa sequences included: ",
  nrow(mimaropa)
)

message(
  "Sampling years: ",
  paste(sort(unique(mimaropa$Year)), collapse = ", ")
)

message(
  "Distinct lineages: ",
  n_distinct(mimaropa$lineage)
)

message(
  "Provinces represented: ",
  n_distinct(na.omit(mimaropa$Province_std))
)


# ------------------------------------------------------------
# 5. Calculate annual lineage diversity
# ------------------------------------------------------------

# Calculate:
#   - Number of sequences
#   - Observed lineage richness
#   - Shannon diversity
#   - Effective number of lineages
#
# grouping_vars determines whether calculations are
# regional (Year) or province-level (Province_std + Year).

calculate_diversity <- function(data, grouping_vars) {
  
  data %>%
    group_by(
      across(all_of(c(grouping_vars, "lineage")))
    ) %>%
    summarise(
      n = n(),
      .groups = "drop"
    ) %>%
    group_by(
      across(all_of(grouping_vars))
    ) %>%
    summarise(
      n_sequences = sum(n),
      
      n_lineages = n_distinct(lineage),
      
      shannon = {
        proportions <- n / sum(n)
        -sum(proportions * log(proportions))
      },
      
      effective_lineages = exp(shannon),
      
      .groups = "drop"
    ) %>%
    arrange(Year)
}


# ------------------------------------------------------------
# 6. Calculate regional and province-level diversity
# ------------------------------------------------------------

# Overall Mimaropa
regional_diversity <- calculate_diversity(
  mimaropa,
  "Year"
) %>%
  mutate(
    Analysis = "Mimaropa overall",
    Province_std = NA_character_
  )

# Individual provinces
province_diversity <- mimaropa %>%
  filter(
    !is.na(Province_std),
    Province_std != ""
  ) %>%
  calculate_diversity(
    c("Province_std", "Year")
  ) %>%
  mutate(
    Analysis = Province_std
  )

# Combine results for export
lineage_diversity <- bind_rows(
  regional_diversity,
  province_diversity
) %>%
  select(
    Analysis,
    Province_std,
    Year,
    n_sequences,
    n_lineages,
    shannon,
    effective_lineages
  ) %>%
  arrange(Analysis, Year)

# Display results
print(lineage_diversity)

# Export summary table
write_csv(
  lineage_diversity,
  file.path(
    output_dir,
    "Mimaropa_lineage_diversity_by_province.csv"
  )
)


# ------------------------------------------------------------
# 7. Shared plotting settings
# ------------------------------------------------------------

# Regional plot theme
regional_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# Province-level faceted plot theme
province_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    
    strip.text = element_text(
      face = "bold"
    ),
    
    strip.background = element_rect(
      fill = "grey95",
      colour = NA
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "none"
  )


# ------------------------------------------------------------
# 8. Regional diversity plots
# ------------------------------------------------------------

# All three plots show the number of sequences through
# point size, with a shared legend.


# 8a. Observed lineage richness

p_mimaropa_richness <- ggplot(
  regional_diversity,
  aes(
    x = Year,
    y = n_lineages
  )
) +
  geom_line(
    linewidth = 0.8,
    colour = "steelblue"
  ) +
  geom_point(
    aes(size = n_sequences),
    colour = "steelblue"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(integer = TRUE)
  ) +
  labs(
    title = "Rabies virus lineage richness through time",
    subtitle = "Mimaropa Region, Philippines",
    x = "Year",
    y = "Number of lineages detected",
    size = "Sequences",
    caption = paste(
      "Observed lineage richness represents the number of distinct",
      "lineages among sampled sequences. Estimates are influenced",
      "by sampling effort."
    )
  ) +
  regional_theme


# 8b. Shannon diversity

p_mimaropa_shannon <- ggplot(
  regional_diversity,
  aes(
    x = Year,
    y = shannon
  )
) +
  geom_line(
    linewidth = 0.8,
    colour = "darkorange"
  ) +
  geom_point(
    aes(size = n_sequences),
    colour = "darkorange"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  labs(
    title = "Rabies virus lineage diversity through time",
    subtitle = "Mimaropa Region, Philippines",
    x = "Year",
    y = "Shannon diversity index",
    size = "Sequences",
    caption = paste(
      "Higher values indicate greater lineage diversity, accounting",
      "for both lineage richness and relative abundance.",
      "Estimates are influenced by sampling effort."
    )
  ) +
  regional_theme


# 8c. Effective number of lineages

p_mimaropa_effective <- ggplot(
  regional_diversity,
  aes(
    x = Year,
    y = effective_lineages
  )
) +
  geom_line(
    linewidth = 0.8,
    colour = "darkgreen"
  ) +
  geom_point(
    aes(size = n_sequences),
    colour = "darkgreen"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  labs(
    title = "Effective number of rabies virus lineages through time",
    subtitle = "Mimaropa Region, Philippines",
    x = "Year",
    y = "Effective number of lineages",
    size = "Sequences",
    caption = paste(
      "Exponential Shannon diversity, expressed as the equivalent",
      "number of equally abundant lineages."
    )
  ) +
  regional_theme


# Display regional plots
print(p_mimaropa_richness)
print(p_mimaropa_shannon)
print(p_mimaropa_effective)


# ------------------------------------------------------------
# 9. Province-level faceted diversity plots
# ------------------------------------------------------------

# Each province has its own panel.
# The number of sequences contributing to each annual
# estimate is displayed directly above the observation.
#
# Free y-axis scales make within-province temporal patterns
# easier to see, but absolute values should not be compared
# by visual height between panels.


# 9a. Observed lineage richness by province

p_province_richness <- ggplot(
  province_diversity,
  aes(
    x = Year,
    y = n_lineages,
    group = Province_std
  )
) +
  geom_line(
    colour = "steelblue",
    linewidth = 0.8
  ) +
  geom_point(
    colour = "steelblue",
    size = 2.5
  ) +
  geom_text(
    aes(
      label = paste0(n_sequences)
    ),
    vjust = -1,
    size = 3,
    colour = "grey30"
  ) +
  facet_wrap(
    ~ Province_std,
    scales = "free_y"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(integer = TRUE),
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  labs(
    title = "Rabies virus lineage richness through time",
    subtitle = "By province, Mimaropa Region",
    x = "Year",
    y = "Number of lineages detected",
    caption = "Labels show the number of sequences sampled in each province and year."
  ) +
  province_theme


# 9b. Shannon diversity by province

p_province_shannon <- ggplot(
  province_diversity,
  aes(
    x = Year,
    y = shannon,
    group = Province_std
  )
) +
  geom_line(
    colour = "darkorange",
    linewidth = 0.8
  ) +
  geom_point(
    colour = "darkorange",
    size = 2.5
  ) +
  geom_text(
    aes(
      label = paste0(n_sequences)
    ),
    vjust = -1,
    size = 3,
    colour = "grey30"
  ) +
  facet_wrap(
    ~ Province_std,
    scales = "free_y"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  labs(
    title = "Rabies virus lineage diversity through time",
    subtitle = "Shannon diversity by province, Mimaropa Region",
    x = "Year",
    y = "Shannon diversity index",
    caption = "Labels show the number of sequences sampled in each province and year."
  ) +
  province_theme


# 9c. Effective number of lineages by province

p_province_effective <- ggplot(
  province_diversity,
  aes(
    x = Year,
    y = effective_lineages,
    group = Province_std
  )
) +
  geom_line(
    colour = "darkgreen",
    linewidth = 0.8
  ) +
  geom_point(
    colour = "darkgreen",
    size = 2.5
  ) +
  geom_text(
    aes(
      label = paste0(n_sequences)
    ),
    vjust = -1,
    size = 3,
    colour = "grey30"
  ) +
  facet_wrap(
    ~ Province_std,
    scales = "free_y"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks()
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  labs(
    title = "Effective number of rabies virus lineages through time",
    subtitle = "By province, Mimaropa Region",
    x = "Year",
    y = "Effective number of lineages",
    caption = "Labels show the number of sequences sampled in each province and year."
  ) +
  province_theme


# Display province-level plots
print(p_province_richness)
print(p_province_shannon)
print(p_province_effective)


# ------------------------------------------------------------
# 10. Save all plots
# ------------------------------------------------------------

# Regional plots
ggsave(
  file.path(
    output_dir,
    "Mimaropa_lineage_richness.png"
  ),
  p_mimaropa_richness,
  width = 10,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "Mimaropa_lineage_shannon.png"
  ),
  p_mimaropa_shannon,
  width = 10,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "Mimaropa_lineage_effective_number.png"
  ),
  p_mimaropa_effective,
  width = 10,
  height = 6,
  dpi = 300
)

# Province-level faceted plots
ggsave(
  file.path(
    output_dir,
    "Mimaropa_province_lineage_richness_faceted.png"
  ),
  p_province_richness,
  width = 12,
  height = 8,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "Mimaropa_province_shannon_diversity_faceted.png"
  ),
  p_province_shannon,
  width = 12,
  height = 8,
  dpi = 300
)

ggsave(
  file.path(
    output_dir,
    "Mimaropa_province_effective_lineages_faceted.png"
  ),
  p_province_effective,
  width = 12,
  height = 8,
  dpi = 300
)


# ------------------------------------------------------------
# 11. Completion message
# ------------------------------------------------------------

message(
  "\nMimaropa lineage diversity analysis complete.\n",
  "Regional and province-level plots saved to:\n",
  output_dir,
  "\n\nSummary table:\n",
  file.path(
    output_dir,
    "Mimaropa_lineage_diversity_by_province.csv"
  )
)
