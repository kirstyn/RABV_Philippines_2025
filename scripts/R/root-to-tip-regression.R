# ============================================================
# Root-to-tip regression (temporal signal) for PHL rabies tree
# ============================================================

library(tidyverse)   # dplyr, ggplot2, stringr, lubridate, readr
library(ape)
library(ggtree)

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
tree_file <- "processed_data/processed_sequences/20261215_updated_alignment_shortnames.ft.tre"
meta_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-12-15_n839.csv"

outgroup_pattern <- "_SEA2[ab]"             # regex for the outgroup tips (as in the original script)
out_dir          <- "analysis/Temporal_signal"
stamp            <- format(Sys.Date(), "%Y%m%d")   # use "%Y%m%d_%H%M" to keep several runs per day

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Read tree and metadata
# ------------------------------------------------------------
tree <- read.tree(tree_file)
tree$tip.label <- str_trim(tree$tip.label)
tree$tip.label[tree$tip.label == "EU643590.1"] <- "EU643590_SEA2a"   # label the outgroup reference

meta <- read_csv(meta_file, show_col_types = FALSE) %>%
  mutate(
    across(any_of(c("seq_name", "Sample_ID", "Accession", "Source")), str_trim),
    Preferred_date = dmy(Preferred_date),
    decimal_date   = decimal_date(Preferred_date)
  )

# Tree / metadata match
tips_without_meta <- setdiff(tree$tip.label, meta$seq_name)
meta_without_tip  <- setdiff(meta$seq_name, tree$tip.label)
cat(length(tips_without_meta), "tree tips without metadata\n")
cat(length(meta_without_tip), "metadata rows not in the tree\n")

# ------------------------------------------------------------
# 2. Root on outgroup, then drop it
# ------------------------------------------------------------

outgroup_ids  <- c("GU358653", "JQ970480", "FJ712195", "GU647092")
outgroup_tips <- grep(paste(outgroup_ids, collapse = "|"), tree$tip.label, value = TRUE)

tree_rooted <- root(tree, outgroup = outgroup_tips, resolve.root = TRUE)
tree_final  <- drop.tip(tree_rooted, outgroup_tips)
#outgroup_tips <- grep("SEA2", tree$tip.label, ignore.case = TRUE, value = TRUE)




# tree_rooted <- ape::root(tree, outgroup = outgroup_tips[1], resolve.root = TRUE)
tree_rooted <- ape::ladderize(tree_rooted, right = FALSE)
# Quick QC plot of the rooted tree (outgroup removed)
p_tree <- ggtree(tree_final, size = 0.25) + theme_tree2() +
  ggtitle("Rooted tree (outgroup removed)")
p_tree

# ------------------------------------------------------------
# 3. Root-to-tip distances joined to metadata
# ------------------------------------------------------------
rtt_all <- tibble(
  seq_name = tree_final$tip.label,
  distance = node.depth.edgelength(tree_final)[seq_along(tree_final$tip.label)]
) %>%
  left_join(meta, by = "seq_name")

rtt_meta <- rtt_all %>% filter(!is.na(decimal_date))

rtt_missing_dates <- rtt_all %>%
  filter(is.na(decimal_date)) %>%
  select(any_of(c("seq_name", "Sample_ID", "Accession", "Preferred_date", "Source", "Region_std")))

cat(nrow(rtt_missing_dates), "tips have no sampling date and are excluded\n")

# Output naming: <date>_PHL_RTT_n<sequences>_<content>.<ext>
out_prefix <- file.path(out_dir, sprintf("%s_PHL_RTT_n%d", stamp, nrow(rtt_meta)))
out_path   <- function(content, ext) paste0(out_prefix, "_", content, ".", ext)

# ------------------------------------------------------------
# 4. Regression: overall, by island, by region
# ------------------------------------------------------------
rtt_stats <- function(data, ...) {
  data %>%
    group_by(...) %>%
    summarise(
      n         = n(),
      min_year  = min(decimal_date),
      max_year  = max(decimal_date),
      year_span = max_year - min_year,
      rate      = coef(lm(distance ~ decimal_date))[2],   # subs/site/year
      R2        = summary(lm(distance ~ decimal_date))$r.squared,
      .groups   = "drop"
    )
}

stats_all    <- rtt_stats(rtt_meta)
stats_island <- rtt_stats(filter(rtt_meta, !is.na(Major_Island)), Major_Island)
stats_region <- rtt_stats(filter(rtt_meta, !is.na(Region_short)), Region_short)

fit_all <- lm(distance ~ decimal_date, data = rtt_meta)
summary(fit_all)

# Estimated date of the root (x-intercept of the regression)
root_decimal_year <- unname(-coef(fit_all)[1] / coef(fit_all)[2])
cat("Estimated root date (decimal year):", round(root_decimal_year, 1), "\n")

stats_island
stats_region

# ------------------------------------------------------------
# 5. Plots
# ------------------------------------------------------------
# 5a. All sequences, one regression
p_all <- ggplot(rtt_meta, aes(decimal_date, distance)) +
  geom_point(aes(colour = Major_Island), size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, colour = "black", linetype = "dashed") +
  annotate("text", x = min(rtt_meta$decimal_date), y = max(rtt_meta$distance),
           hjust = 0, vjust = 1,
           label = sprintf("R² = %.3f\nRate = %s subs/site/year",
                           stats_all$R2, signif(stats_all$rate, 3))) +
  theme_minimal(base_size = 14) +
  labs(title = "Root-to-tip regression",
       x = "Sampling date (decimal year)", y = "Root-to-tip distance",
       colour = "Major island")

# 5b. One regression per major island
p_island <- rtt_meta %>%
  filter(!is.na(Major_Island)) %>%
  ggplot(aes(decimal_date, distance, colour = Major_Island)) +
  geom_point(size = 1.8, alpha = 0.75) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1) +
  scale_colour_viridis_d(option = "D", end = 0.9) +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(size = 16, face = "bold")) +
  labs(title = "Root-to-tip regression by major island group",
       x = "Sampling date (decimal year)", y = "Root-to-tip genetic distance",
       colour = "Major island")

# 5c. One panel per region, with rate and R² in the corner
region_labels <- stats_region %>%
  mutate(label = sprintf("Rate = %s\nR² = %.3f", signif(rate, 3), R2))

p_region <- rtt_meta %>%
  filter(!is.na(Region_short)) %>%
  ggplot(aes(decimal_date, distance)) +
  geom_point(size = 1.8, alpha = 0.75, colour = "steelblue") +
  geom_smooth(method = "lm", se = FALSE, colour = "darkred", linewidth = 1) +
  facet_wrap(~ Region_short, scales = "free_y") +
  geom_text(data = region_labels, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 3.5) +
  theme_classic(base_size = 14) +
  theme(strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold")) +
  labs(title = "Root-to-tip regression by region",
       x = "Sampling date (decimal year)", y = "Root-to-tip genetic distance")

p_all
p_island
p_region

# ------------------------------------------------------------
# 6. Save everything to analysis/Temporal_signal
# ------------------------------------------------------------
# Tree (outgroup retained, rooted)
write.tree(tree_rooted, out_path("rooted_tree", "newick"))

# Tables
write_csv(rtt_meta,           out_path("data", "csv"))
write_csv(rtt_missing_dates,  out_path("missing_dates", "csv"))
write_csv(bind_rows(all    = stats_all,
                    island = dplyr::rename(stats_island, group = Major_Island),
                    region = dplyr::rename(stats_region, group = Region_short),
                    .id = "level"),
          out_path("regression_stats", "csv"))

# Figures
ggsave(out_path("plot_all",    "png"), p_all,    width = 8,   height = 6,   dpi = 300)
ggsave(out_path("plot_island", "svg"), p_island, width = 180, height = 140, units = "mm")
ggsave(out_path("plot_region", "png"), p_region, width = 12,  height = 8,   dpi = 600)


# ============================================================
# 7. Prepare inputs for TreeTime
# ============================================================

# ------------------------------------------------------------
# 7a. Input and output paths
# ------------------------------------------------------------

treetime_dir <- "analysis/treetime"

treetime_input_dir  <- file.path(treetime_dir, "input")
treetime_output_dir <- file.path(treetime_dir, "output")

dir.create(treetime_input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(treetime_output_dir, recursive = TRUE, showWarnings = FALSE)

# Original alignment containing the outgroups
alignment_file <- "processed_data/processed_sequences/20261215_updated_alignment_shortnames.fasta"

# TreeTime input filenames
treetime_tree_file <- file.path(
  treetime_input_dir,
  "PHL_rabies_ML_tree.nwk"
)

treetime_alignment_file <- file.path(
  treetime_input_dir,
  "PHL_rabies_aligned.fasta"
)

treetime_dates_file <- file.path(
  treetime_input_dir,
  "PHL_rabies_dates.csv"
)


# ------------------------------------------------------------
# 7b. Check the rooted, outgroup-free tree
# ------------------------------------------------------------

# tree_final was rooted using the outgroups, then had the
# outgroup tips removed in section 2.

stopifnot(is.rooted(tree_final))
stopifnot(!anyDuplicated(tree_final$tip.label))

# Check that no outgroup tips remain
remaining_outgroups <- grep(
  outgroup_pattern,
  tree_final$tip.label,
  value = TRUE
)

if (length(remaining_outgroups) > 0) {
  stop("Outgroup sequences remain in tree_final.")
}


# ------------------------------------------------------------
# 7c. Export the TreeTime tree
# ------------------------------------------------------------

write.tree(
  tree_final,
  file = treetime_tree_file
)


# ------------------------------------------------------------
# 7d. Read and filter the alignment
# ------------------------------------------------------------

alignment <- read.dna(
  alignment_file,
  format = "fasta"
)

# Extract sequence identifiers correctly
alignment_names <- rownames(alignment)

# Clean identifiers
alignment_names <- str_trim(alignment_names)
rownames(alignment) <- alignment_names

# Check sequence identifiers
if (anyDuplicated(alignment_names)) {
  stop("Duplicate sequence names in alignment.")
}

# Check every tree tip is present in the alignment
missing_alignment <- setdiff(
  tree_final$tip.label,
  alignment_names
)

if (length(missing_alignment) > 0) {
  cat("Tree tips missing from alignment:", length(missing_alignment), "\n")
  print(head(missing_alignment, 30))
  stop("Some tree tips are missing from the alignment. Check sequence identifiers.")
}

# Retain only sequences present in the outgroup-free tree
alignment_treetime <- alignment[
  match(tree_final$tip.label, alignment_names),
  ,
  drop = FALSE
]

# Check alignment and tree have identical sequence names and order
stopifnot(
  identical(
    rownames(alignment_treetime),
    tree_final$tip.label
  )
)

# Export filtered alignment
write.dna(
  alignment_treetime,
  file = treetime_alignment_file,
  format = "fasta",
  nbcol = -1,
  colsep = ""
)

cat("Alignment sequences retained:", nrow(alignment_treetime), "\n")
cat("Tree tips:", length(tree_final$tip.label), "\n")
# ------------------------------------------------------------
# 7e. Prepare TreeTime sampling dates
# ------------------------------------------------------------

# Add sequence identifiers with year-only placeholder dates
# here if you have independently confirmed that they represent
# unknown sampling dates rather than genuine 1 January dates.

year_only_seq_names <- character(0)

treetime_dates <- meta %>%
  filter(seq_name %in% tree_final$tip.label) %>%
  filter(!is.na(decimal_date)) %>%
  filter(!seq_name %in% year_only_seq_names) %>%
  transmute(
    seq_name,
    date = decimal_date
  ) %>%
  distinct(seq_name, .keep_all = TRUE)

# Check for duplicate dates
if (anyDuplicated(treetime_dates$seq_name)) {
  stop("Duplicate sequence names in TreeTime date file.")
}

# Check that all dated sequences occur in the tree
stopifnot(
  all(treetime_dates$seq_name %in% tree_final$tip.label)
)

write_csv(
  treetime_dates,
  treetime_dates_file
)


# ------------------------------------------------------------
# 7f. Final checks and summary
# ------------------------------------------------------------

cat("\nTreeTime inputs created\n")
cat("-----------------------\n")

cat("Tree tips:", length(tree_final$tip.label), "\n")
cat("Alignment sequences:", nrow(alignment_treetime), "\n")
cat("Sequences with sampling dates:", nrow(treetime_dates), "\n")
cat("Sequences without sampling dates:",
    length(tree_final$tip.label) - nrow(treetime_dates), "\n")

cat("\nInput files:\n")
cat(treetime_tree_file, "\n")
cat(treetime_alignment_file, "\n")
cat(treetime_dates_file, "\n")

cat("\nTreeTime input preparation complete.\n")
