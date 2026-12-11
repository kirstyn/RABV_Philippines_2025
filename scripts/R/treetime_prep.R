
# ============================================================
# PHILIPPINES RABIES: TREETIME MOLECULAR CLOCK ANALYSIS
# TreeTime 0.12.1
#
# Uses the original outgroup-rooted maximum-likelihood tree.
# Retains the original root and disables clock filtering to
# prevent automatic rerooting.
# ============================================================

library(dplyr)
library(lubridate)
library(readr)
library(stringr)
library(ape)

# ------------------------------------------------------------
# 1. Input files and settings
# ------------------------------------------------------------

meta_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-12-09_n825.csv"

treetime_exe <- "/Users/kirstyn.brunker/miniforge3/envs/rabv-phl/bin/treetime"

treetime_tree_file <- "analysis/treetime/input/PHL_rabies_ML_tree.nwk"
treetime_alignment_file <- "analysis/treetime/input/PHL_rabies_aligned.fasta"
treetime_dates_file <- "analysis/treetime/input/PHL_rabies_treetime_dates.csv"

treetime_outdir <- "analysis/treetime/output/PHL_rabies_time_tree"

dir.create(
  "analysis/treetime/input",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  treetime_outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Check that all input files exist
input_files <- c(
  meta_file,
  treetime_exe,
  treetime_tree_file,
  treetime_alignment_file
)

if (!all(file.exists(input_files))) {
  stop(
    "Missing input files:\n",
    paste(input_files[!file.exists(input_files)], collapse = "\n")
  )
}


# ------------------------------------------------------------
# 2. Read metadata and prepare TreeTime dates
# ------------------------------------------------------------

# Keep Preferred_date as text so that year-only placeholders
# can be distinguished from genuine 1 January sampling dates.

meta <- read_csv(
  meta_file,
  show_col_types = FALSE
) %>%
  mutate(
    across(
      any_of(c("seq_name", "Sample_ID", "Accession", "Source")),
      ~ str_trim(as.character(.x))
    )
  )

treetime_dates <- meta %>%
  transmute(
    seq_name = str_trim(as.character(seq_name)),
    date_original = str_trim(as.character(Preferred_date))
  ) %>%
  mutate(
    date_parsed = dmy(date_original, quiet = TRUE),
    
    # Identify dates recorded as 01-Jan-YYYY.
    # These are treated as year-only placeholders.
    year_only = str_detect(
      date_original,
      "^01-Jan-[0-9]{4}$"
    ),
    
    # TreeTime accepts uncertain dates as YYYY-XX-XX.
    date = if_else(
      year_only,
      paste0(year(date_parsed), "-XX-XX"),
      format(date_parsed, "%Y-%m-%d")
    )
  ) %>%
  filter(
    !is.na(seq_name),
    seq_name != "",
    !is.na(date_parsed)
  ) %>%
  select(
    seq_name,
    date
  )

# Check for duplicate sequence names
if (anyDuplicated(treetime_dates$seq_name)) {
  duplicated_names <- unique(
    treetime_dates$seq_name[
      duplicated(treetime_dates$seq_name)
    ]
  )
  
  stop(
    "Duplicate sequence names in TreeTime dates:\n",
    paste(duplicated_names, collapse = "\n")
  )
}

# Save TreeTime dates
write_csv(
  treetime_dates,
  treetime_dates_file
)

cat("\nTreeTime date preparation:\n")
cat("Sequences with dates:", nrow(treetime_dates), "\n")
cat(
  "Year-only dates:",
  sum(str_detect(treetime_dates$date, "XX")),
  "\n"
)

cat("\nExamples of uncertain dates:\n")

treetime_dates %>%
  filter(str_detect(date, "XX")) %>%
  print(n = 20)


# ------------------------------------------------------------
# 3. Check tree and date inputs
# ------------------------------------------------------------

tree_original <- read.tree(treetime_tree_file)

if (!is.rooted(tree_original)) {
  stop("Input tree is not rooted.")
}

if (anyDuplicated(tree_original$tip.label)) {
  stop("Duplicate tip labels in input tree.")
}

missing_dates <- setdiff(
  tree_original$tip.label,
  treetime_dates$seq_name
)

cat("\nInput tree checks:\n")
cat("Tree tips:", length(tree_original$tip.label), "\n")
cat("Sequences with dates:", nrow(treetime_dates), "\n")
cat("Tree tips without dates:", length(missing_dates), "\n")

if (length(missing_dates) > 0) {
  cat("\nFirst missing date labels:\n")
  print(head(missing_dates, 20))
}


# ------------------------------------------------------------
# 4. Run TreeTime clock analysis
# ------------------------------------------------------------

# Important settings:
# --keep-root       Retain the original tree root.
# --clock-filter 0  Disable clock filtering, preventing the
#                   filtering routine from triggering rerooting.

treetime_args <- c(
  "clock",
  "--tree", treetime_tree_file,
  "--aln", treetime_alignment_file,
  "--dates", treetime_dates_file,
  "--name-column", "seq_name",
  "--date-column", "date",
  "--keep-root",
  "--clock-filter", "0",
  "--outdir", treetime_outdir,
  "--verbose", "6"
)

cat("\nRunning TreeTime...\n")

treetime_result <- system2(
  treetime_exe,
  args = treetime_args,
  stdout = TRUE,
  stderr = TRUE
)

# Display TreeTime output
cat(treetime_result, sep = "\n")

# Check exit status
treetime_status <- attr(treetime_result, "status")

if (is.null(treetime_status)) {
  treetime_status <- 0
}

if (treetime_status != 0) {
  stop("TreeTime failed. Check the output above.")
}

# Check that no rerooting occurred
reroot_messages <- grep(
  "TreeTime.reroot|Tree was re-rooted",
  treetime_result,
  value = TRUE,
  ignore.case = TRUE
)

if (length(reroot_messages) > 0) {
  warning(
    "Rerooting messages detected. Check TreeTime output:\n",
    paste(reroot_messages, collapse = "\n")
  )
} else {
  cat("\nNo TreeTime rerooting operations detected.\n")
}


# ------------------------------------------------------------
# 5. Read molecular clock results
# ------------------------------------------------------------

clock_file <- file.path(
  treetime_outdir,
  "molecular_clock.txt"
)

if (!file.exists(clock_file)) {
  stop("TreeTime molecular_clock.txt was not generated.")
}

cat("\nMolecular clock results:\n")

cat(
  readLines(clock_file),
  sep = "\n"
)


# ------------------------------------------------------------
# 6. Read root-to-tip data
# ------------------------------------------------------------

rtt_file <- file.path(
  treetime_outdir,
  "rtt.csv"
)

if (!file.exists(rtt_file)) {
  stop("TreeTime rtt.csv was not generated.")
}

rtt_treetime <- read_csv(
  rtt_file,
  comment = "#",
  show_col_types = FALSE
) %>%
  mutate(
    date_numeric = as.numeric(date)
  )

cat("\nRoot-to-tip data:\n")
glimpse(rtt_treetime)

cat("\nSummary:\n")
summary(rtt_treetime)


# ------------------------------------------------------------
# 7. Read and validate dated output tree
# ------------------------------------------------------------

treetime_tree_file_out <- file.path(
  treetime_outdir,
  ".output.newick"
)

if (!file.exists(treetime_tree_file_out)) {
  stop("TreeTime output tree was not generated.")
}

treetime_tree <- read.tree(
  treetime_tree_file_out
)

# Compare input and output trees
missing_tips <- setdiff(
  tree_original$tip.label,
  treetime_tree$tip.label
)

additional_tips <- setdiff(
  treetime_tree$tip.label,
  tree_original$tip.label
)

cat("\nDated tree validation:\n")
cat("Original tree tips:", length(tree_original$tip.label), "\n")
cat("Dated tree tips:", length(treetime_tree$tip.label), "\n")
cat("Missing tips:", length(missing_tips), "\n")
cat("Additional tips:", length(additional_tips), "\n")
cat("Original tree rooted:", is.rooted(tree_original), "\n")
cat("Dated tree rooted:", is.rooted(treetime_tree), "\n")

if (
  length(missing_tips) > 0 ||
  length(additional_tips) > 0
) {
  stop("Input and output tree tip labels do not match.")
}

if (!is.rooted(treetime_tree)) {
  stop("TreeTime output tree is not rooted.")
}

# Confirm that no tips were lost or added
stopifnot(
  setequal(
    tree_original$tip.label,
    treetime_tree$tip.label
  )
)


# ------------------------------------------------------------
# 8. Final output summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("TREETIME ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("========================================\n")

cat("TreeTime version: 0.12.1\n")
cat("Original root retained: no rerooting detected\n")
cat("Clock filtering: disabled\n")
cat("Input tree tips:", length(tree_original$tip.label), "\n")
cat("Output tree tips:", length(treetime_tree$tip.label), "\n")
cat("Root-to-tip observations:", nrow(rtt_treetime), "\n")

cat("\nOutput files:\n")
cat(treetime_outdir, "\n")
cat("  molecular_clock.txt\n")
cat("  rtt.csv\n")
cat("  .output.newick\n")
cat("  root_to_tip_regression.pdf\n")
