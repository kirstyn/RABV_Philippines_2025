
# ============================================================
# PHILIPPINES RABIES
# DATED PHYLOGENY AND LINEAGE-THROUGH-TIME ANALYSIS
#
# TreeTime 0.12.1
# Original root retained; clock filtering disabled
#
# Outputs:
# - Dated phylogeny
# - MIMAROPA lineage accumulation
# - Annual lineage richness and diversity
# - Province-level lineage analyses
# - Annual lineage composition
# - Province-level relative lineage composition (stacked areas)
# - Persistent lineage colour key
# ============================================================


# ------------------------------------------------------------
# 1. Libraries and paths
# ------------------------------------------------------------

library(ape)
library(dplyr)
library(lubridate)
library(readr)
library(stringr)
library(tidyr)
library(ggplot2)

meta_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-12-11_n825.csv"

treetime_exe <- "/Users/kirstyn.brunker/miniforge3/envs/rabv-phl/bin/treetime"

tree_file <- "analysis/treetime/input/PHL_rabies_ML_tree.nwk"
alignment_file <- "analysis/treetime/input/PHL_rabies_aligned.fasta"
dates_file <- "analysis/treetime/input/PHL_rabies_treetime_dates.csv"

timetree_outdir <- "analysis/treetime/output/PHL_rabies_dated_tree"
output_dir <- "reports/lineage_diversity/dated_phylogeny"

dir.create(timetree_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 2. Validate inputs and run TreeTime
# ------------------------------------------------------------

input_files <- c(
  meta_file, treetime_exe, tree_file,
  alignment_file, dates_file
)

if (!all(file.exists(input_files))) {
  stop(
    "Missing input files:\n",
    paste(input_files[!file.exists(input_files)], collapse = "\n")
  )
}

tree_original <- read.tree(tree_file)

if (!is.rooted(tree_original)) {
  stop("Input tree is not rooted.")
}

if (anyDuplicated(tree_original$tip.label)) {
  stop("Duplicate tip labels in input tree.")
}

timetree_args <- c(
  "--tree", tree_file,
  "--aln", alignment_file,
  "--dates", dates_file,
  "--name-column", "seq_name",
  "--date-column", "date",
  "--keep-root",
  "--clock-filter", "0",
  "--outdir", timetree_outdir,
  "--verbose", "3"
)

message("Running TreeTime time-tree inference...")

timetree_result <- system2(
  treetime_exe,
  args = timetree_args,
  stdout = TRUE,
  stderr = TRUE
)

timetree_status <- attr(timetree_result, "status")

if (is.null(timetree_status)) timetree_status <- 0

if (timetree_status != 0) {
  cat(timetree_result, sep = "\n")
  stop("TreeTime inference failed.")
}

reroot_messages <- grep(
  "TreeTime.reroot|Tree was re-rooted",
  timetree_result,
  value = TRUE,
  ignore.case = TRUE
)

if (length(reroot_messages) > 0) {
  stop(
    "TreeTime reported rerooting. Inspect its output:\n",
    paste(reroot_messages, collapse = "\n")
  )
}


# ------------------------------------------------------------
# 3. Read and validate dated tree
# ------------------------------------------------------------

timetree_nexus <- file.path(timetree_outdir, "timetree.nexus")

if (!file.exists(timetree_nexus)) {
  stop("TreeTime did not produce timetree.nexus.")
}

dated_tree <- read.nexus(timetree_nexus)

if (!inherits(dated_tree, "phylo") || !is.rooted(dated_tree)) {
  stop("Invalid or unrooted TreeTime output.")
}

if (!setequal(tree_original$tip.label, dated_tree$tip.label)) {
  stop("Dated tree does not contain exactly the original tip set.")
}

if (
  is.null(dated_tree$edge.length) ||
  any(!is.finite(dated_tree$edge.length)) ||
  any(dated_tree$edge.length < 0)
) {
  stop("Invalid branch lengths in dated tree.")
}

dated_tree_newick <- file.path(
  timetree_outdir,
  "PHL_rabies_dated_tree.nwk"
)

write.tree(dated_tree, dated_tree_newick)


# ------------------------------------------------------------
# 4. Read and prepare metadata
# ------------------------------------------------------------

meta <- read_csv(meta_file, show_col_types = FALSE)

required_columns <- c(
  "seq_name", "lineage", "Region_std",
  "Province_std", "Preferred_date"
)

if (!all(required_columns %in% names(meta))) {
  stop(
    "Missing metadata columns: ",
    paste(setdiff(required_columns, names(meta)), collapse = ", ")
  )
}

meta <- meta %>%
  mutate(
    across(
      c(seq_name, lineage, Region_std, Province_std),
      ~ str_trim(as.character(.x))
    ),
    Preferred_date = as.character(Preferred_date),
    parsed_date = dmy(Preferred_date, quiet = TRUE),
    Year = year(parsed_date)
  )

if (anyDuplicated(meta$seq_name)) {
  stop("Duplicate sequence names in metadata.")
}

tree_metadata <- meta %>%
  filter(
    seq_name %in% dated_tree$tip.label,
    !is.na(Year)
  )

write_csv(
  tree_metadata,
  file.path(output_dir, "dated_tree_matched_metadata.csv")
)

mimaropa_meta <- tree_metadata %>%
  filter(
    Region_std == "Mimaropa Region",
    !is.na(lineage),
    lineage != ""
  )

if (nrow(mimaropa_meta) == 0) {
  stop("No matched MIMAROPA sequences with lineage assignments.")
}

write_csv(
  mimaropa_meta,
  file.path(output_dir, "MIMAROPA_matched_metadata.csv")
)


# ------------------------------------------------------------
# 5. Persistent lineage colours
# ------------------------------------------------------------

source("scripts/R/lineage_colours.R")

lineage_colours <- get_lineage_colours(mimaropa_meta$lineage)


# ------------------------------------------------------------
# 6. Helper functions
# ------------------------------------------------------------

# Calculate annual lineage diversity
calculate_diversity <- function(df, grouping_columns) {
  
  df %>%
    group_by(across(all_of(grouping_columns))) %>%
    summarise(
      n_sequences = n(),
      n_lineages = n_distinct(lineage),
      
      shannon = {
        counts <- table(lineage)
        proportions <- counts / sum(counts)
        -sum(proportions * log(proportions))
      },
      
      effective_lineages = exp(shannon),
      .groups = "drop"
    )
}


# Save a plot
save_plot <- function(plot, filename, width = 10, height = 7) {
  
  ggsave(
    file.path(output_dir, filename),
    plot,
    width = width,
    height = height,
    dpi = 300
  )
}


# Common province facet styling
province_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  )


# Plot annual richness or effective diversity
plot_annual_metric <- function(
    data,
    metric,
    y_label,
    plot_title,
    filename,
    province_level = FALSE) {
  
  p <- ggplot(
    data,
    aes(
      x = Year,
      y = .data[[metric]]
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    geom_text(
      aes(label = n_sequences),
      vjust = -0.8,
      size = if (province_level) 2.8 else 3
    ) +
    labs(
      title = plot_title,
      x = "Year",
      y = y_label
    )
  
  if (province_level) {
    p <- p +
      facet_wrap(~ Province_std, scales = "free_y") +
      province_theme
  } else {
    p <- p +
      scale_x_continuous(breaks = pretty(data$Year)) +
      theme_classic(base_size = 12)
  }
  
  save_plot(
    p,
    filename,
    width = if (province_level) 12 else 9,
    height = if (province_level) 8 else 6
  )
  
  p
}


# ------------------------------------------------------------
# 7. Annual lineage diversity
# ------------------------------------------------------------

mimaropa_diversity <- calculate_diversity(
  mimaropa_meta,
  "Year"
) %>%
  arrange(Year)

province_diversity <- mimaropa_meta %>%
  filter(!is.na(Province_std), Province_std != "") %>%
  calculate_diversity(c("Province_std", "Year")) %>%
  arrange(Province_std, Year)

write_csv(
  mimaropa_diversity,
  file.path(output_dir, "MIMAROPA_annual_lineage_diversity.csv")
)

write_csv(
  province_diversity,
  file.path(output_dir, "MIMAROPA_province_annual_lineage_diversity.csv")
)


# ------------------------------------------------------------
# 8. Lineage accumulation through time
# ------------------------------------------------------------

# Overall MIMAROPA
mimaropa_accumulation <- mimaropa_meta %>%
  group_by(lineage) %>%
  summarise(first_year = min(Year), .groups = "drop") %>%
  dplyr::count(first_year, name = "new_lineages") %>%
  arrange(first_year) %>%
  mutate(cumulative_lineages = cumsum(new_lineages))

write_csv(
  mimaropa_accumulation,
  file.path(output_dir, "MIMAROPA_cumulative_lineage_accumulation.csv")
)

p_mimaropa_accumulation <- ggplot(
  mimaropa_accumulation,
  aes(first_year, cumulative_lineages)
) +
  geom_step(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = pretty(mimaropa_accumulation$first_year)) +
  labs(
    title = "Rabies lineage accumulation through time",
    subtitle = "MIMAROPA Region",
    x = "Year",
    y = "Cumulative number of observed lineages"
  ) +
  theme_classic(base_size = 12)

save_plot(
  p_mimaropa_accumulation,
  "MIMAROPA_lineage_accumulation_through_time.png",
  9, 6
)


# Province-level accumulation
province_accumulation <- mimaropa_meta %>%
  filter(!is.na(Province_std), Province_std != "") %>%
  group_by(Province_std, lineage) %>%
  summarise(first_year = min(Year), .groups = "drop") %>%
  dplyr::count(Province_std, first_year, name = "new_lineages") %>%
  arrange(Province_std, first_year) %>%
  group_by(Province_std) %>%
  mutate(cumulative_lineages = cumsum(new_lineages)) %>%
  ungroup()

write_csv(
  province_accumulation,
  file.path(output_dir, "MIMAROPA_province_cumulative_lineage_accumulation.csv")
)

p_province_accumulation <- ggplot(
  province_accumulation,
  aes(first_year, cumulative_lineages)
) +
  geom_step(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~ Province_std, scales = "free_y") +
  labs(
    title = "Rabies lineage accumulation through time",
    subtitle = "MIMAROPA provinces",
    x = "Year",
    y = "Cumulative number of observed lineages"
  ) +
  province_theme

save_plot(
  p_province_accumulation,
  "MIMAROPA_province_lineage_accumulation_faceted.png",
  12, 8
)


# ------------------------------------------------------------
# 9. Annual lineage richness and effective diversity
# ------------------------------------------------------------

# MIMAROPA overall
p_mimaropa_richness <- plot_annual_metric(
  mimaropa_diversity,
  "n_lineages",
  "Number of observed lineages",
  "Annual rabies lineage richness: MIMAROPA",
  "MIMAROPA_annual_lineage_richness.png"
)

p_mimaropa_effective <- plot_annual_metric(
  mimaropa_diversity,
  "effective_lineages",
  "Effective number of lineages",
  "Rabies lineage diversity through time: MIMAROPA",
  "MIMAROPA_effective_lineage_diversity.png"
)


# Province-level
p_province_richness <- plot_annual_metric(
  province_diversity,
  "n_lineages",
  "Number of observed lineages",
  "Annual rabies lineage richness: MIMAROPA provinces",
  "MIMAROPA_province_lineage_richness_faceted.png",
  province_level = TRUE
)

p_province_effective <- plot_annual_metric(
  province_diversity,
  "effective_lineages",
  "Effective number of lineages",
  "Rabies lineage diversity through time: MIMAROPA provinces",
  "MIMAROPA_province_effective_lineage_diversity_faceted.png",
  province_level = TRUE
)


# ------------------------------------------------------------
# 10. Annual lineage composition
# ------------------------------------------------------------

# Calculate annual counts and proportions
mimaropa_lineage_counts <- mimaropa_meta %>%
  dplyr::count(Year, lineage, name = "n_sequences") %>%
  group_by(Year) %>%
  mutate(
    total_sequences = sum(n_sequences),
    proportion = n_sequences / total_sequences,
    percentage = proportion * 100
  ) %>%
  ungroup()

province_lineage_counts <- mimaropa_meta %>%
  filter(!is.na(Province_std), Province_std != "") %>%
  dplyr::count(Province_std, Year, lineage, name = "n_sequences") %>%
  group_by(Province_std, Year) %>%
  mutate(
    total_sequences = sum(n_sequences),
    proportion = n_sequences / total_sequences,
    percentage = proportion * 100
  ) %>%
  ungroup()

write_csv(
  mimaropa_lineage_counts,
  file.path(output_dir, "MIMAROPA_annual_lineage_counts.csv")
)

write_csv(
  province_lineage_counts,
  file.path(output_dir, "MIMAROPA_province_annual_lineage_counts.csv")
)

write_csv(
  mimaropa_lineage_counts,
  file.path(output_dir, "MIMAROPA_annual_lineage_proportions.csv")
)

write_csv(
  province_lineage_counts,
  file.path(output_dir, "MIMAROPA_province_annual_lineage_proportions.csv")
)


# ------------------------------------------------------------
# 11. Stacked lineage composition plots
# ------------------------------------------------------------

# Overall MIMAROPA: annual sequence counts
p_mimaropa_composition <- ggplot(
  mimaropa_lineage_counts,
  aes(Year, n_sequences, fill = lineage)
) +
  geom_col() +
  scale_fill_manual(values = lineage_colours, drop = FALSE) +
  labs(
    title = "Rabies lineage composition through time",
    subtitle = "MIMAROPA Region",
    x = "Year",
    y = "Number of sequences",
    fill = "Lineage"
  ) +
  theme_classic(base_size = 12)

save_plot(
  p_mimaropa_composition,
  "MIMAROPA_lineage_composition_through_time.png",
  11, 7
)


# Province-level annual sequence counts
p_province_composition <- ggplot(
  province_lineage_counts,
  aes(Year, n_sequences, fill = lineage)
) +
  geom_col() +
  scale_fill_manual(values = lineage_colours, drop = FALSE) +
  facet_wrap(~ Province_std, scales = "free_y") +
  labs(
    title = "Rabies lineage composition through time",
    subtitle = "MIMAROPA provinces",
    x = "Year",
    y = "Number of sequences",
    fill = "Lineage"
  ) +
  province_theme

save_plot(
  p_province_composition,
  "MIMAROPA_province_lineage_composition_faceted.png",
  13, 9
)


# ------------------------------------------------------------
# 12. Province-level relative lineage composition
# ------------------------------------------------------------

# 100% stacked area plot.
# Each province is scaled independently.
#
# Note: areas connect observed sampling years. They should not
# be interpreted as continuous observations in unsampled years.

p_province_relative_composition <- ggplot(
  province_lineage_counts,
  aes(
    x = Year,
    y = proportion,
    fill = lineage,
    group = lineage
  )
) +
  geom_area(
    position = "stack",
    linewidth = 0
  ) +
  scale_fill_manual(
    values = lineage_colours,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = c(0, 0)
  ) +
  facet_wrap(~ Province_std) +
  labs(
    title = "Relative rabies lineage composition through time",
    subtitle = "100% stacked area plots by MIMAROPA province",
    x = "Year",
    y = "Proportion of sequences",
    fill = "Lineage"
  ) +
  province_theme

save_plot(
  p_province_relative_composition,
  "MIMAROPA_province_relative_lineage_composition_faceted.png",
  13, 9
)


# ------------------------------------------------------------
# 13. Final summary
# ------------------------------------------------------------

message(
  "\nAnalysis complete.\n",
  "Dated tree: ", timetree_outdir, "\n",
  "MIMAROPA sequences: ", nrow(mimaropa_meta), "\n",
  "Lineages: ", n_distinct(mimaropa_meta$lineage), "\n",
  "Provinces: ", n_distinct(mimaropa_meta$Province_std), "\n",
  "Outputs: ", output_dir
)

# ------------------------------------------------------------
# 13. Quarterly lineage-through-time bubble plot
# ------------------------------------------------------------

# ------------------------------------------------------------
# 13. Quarterly lineage-through-time bubble plot
# ------------------------------------------------------------

# Province order
province_order <- c(
  "Oriental Mindoro",
  "Occidental Mindoro",
  "Romblon",
  "Marinduque",
  "Palawan"
)


# Create quarterly lineage counts from the original metadata
province_quarter_lineages <- mimaropa_meta %>%
  filter(
    !is.na(Province_std),
    Province_std != "",
    !is.na(parsed_date),
    !is.na(lineage),
    trimws(lineage) != ""
  ) %>%
  mutate(
    Quarter = lubridate::floor_date(
      parsed_date,
      unit = "quarter"
    ),
    lineage = trimws(as.character(lineage))
  ) %>%
  dplyr::count(
    Province_std,
    Quarter,
    lineage,
    name = "n_sequences"
  ) %>%
  mutate(
    Province_std = factor(
      Province_std,
      levels = province_order
    )
  ) %>%
  arrange(Province_std, Quarter, lineage)


# Check data before plotting
message(
  "Quarterly plot rows: ",
  nrow(province_quarter_lineages)
)

message(
  "Missing lineage values: ",
  sum(is.na(province_quarter_lineages$lineage))
)

message(
  "Lineages without colours: ",
  paste(
    setdiff(
      unique(province_quarter_lineages$lineage),
      names(lineage_colours)
    ),
    collapse = ", "
  )
)

# Stop if any lineage is missing a colour
missing_colours <- setdiff(
  unique(province_quarter_lineages$lineage),
  names(lineage_colours)
)

if (length(missing_colours) > 0) {
  stop(
    "Some lineages do not have colours: ",
    paste(missing_colours, collapse = ", ")
  )
}


# Save quarterly counts
readr::write_csv(
  province_quarter_lineages,
  file.path(
    output_dir,
    "MIMAROPA_province_quarterly_lineage_counts.csv"
  )
)


# ------------------------------------------------------------
# Quarterly lineage bubble plot
# ------------------------------------------------------------

p_province_quarterly_bubbles <- ggplot(
  province_quarter_lineages,
  aes(
    x = Quarter,
    y = lineage,
    size = n_sequences,
    colour = lineage
  )
) +
  geom_point(alpha = 0.8) +
  
  scale_colour_manual(
    values = lineage_colours,
    na.translate = FALSE,
    drop = FALSE
  ) +
  
  scale_size_continuous(
    name = "Number of sequences",
    range = c(2, 10),
    breaks = pretty(
      province_quarter_lineages$n_sequences,
      n = 4
    )
  ) +
  
  scale_x_date(
    date_breaks = "1 year",
    date_labels = "%Y",
    minor_breaks = seq(
      min(province_quarter_lineages$Quarter),
      max(province_quarter_lineages$Quarter),
      by = "3 months"
    ),
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  
  facet_wrap(
    ~ Province_std,
    ncol = 1,
    scales = "free_y",
    drop = TRUE
  ) +
  
  labs(
    title = "Rabies lineage detection through time",
    subtitle = "Quarterly sequence counts by lineage and province in MIMAROPA",
    x = "Year",
    y = "Lineage",
    colour = "Lineage"
  ) +
  
  theme_classic(base_size = 11) +
  
  theme(
    axis.text.x = element_text(size = 9),
    panel.grid.minor.x = element_line(
      colour = "grey90",
      linewidth = 0.3
    ),
    panel.grid.major.x = element_line(
      colour = "grey80",
      linewidth = 0.4
    ),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  );p_province_quarterly_bubbles


# Display plot
print(p_province_quarterly_bubbles)


# Save plot
save_plot(
  p_province_quarterly_bubbles,
  "MIMAROPA_province_quarterly_lineage_bubbles.png",
  14, 14
)
