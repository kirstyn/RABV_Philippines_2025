# ===============================================================
#  Philippines sequence-metadata matching
#  Author: Kirstyn Brunker
# ===============================================================
library(seqinr)
library(dplyr)
library(lubridate)
library(stringr)

# ---- Inputs and outputs ----
seq_file     <- "processed_data/processed_sequences/20261215_updated_alignment_shortnames.fasta"
meta_file    <- "processed_data/processed_metadata/gathered_metadata/final/16Dec26_gathered_metadata_n857_raddl_and_manual_Corrected_stdGeo_stdBgy_1_stdBgy_2.csv"
clade_file   <- "processed_data/processed_metadata/241025_glue_clade_assignment.txt"   # not used: clade is read from lineage_file
lineage_file <- "analysis/MADDOG/MADDOG2_101226_results/outputs/lineages.tsv"
out_meta_dir <- "processed_data/processed_metadata/gathered_metadata/final"
out_seq_dir  <- "processed_data/processed_sequences"

dir.create(out_meta_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_seq_dir,  recursive = TRUE, showWarnings = FALSE)

short <- function(x) sub("__.*$", "", trimws(x))
clean <- function(x) {
  x %>% str_trim() %>%
    str_replace_all("[/:;,+\\\\\\s]+", "_") %>%
    str_remove_all("[^A-Za-z0-9_.\\-]")
}
meta_path <- function(label, n, ext) {
  file.path(out_meta_dir,
            paste0("PHL_metadata_", label, "_", Sys.Date(), "_n", n, ext))
}

# ---- Load ----
seq <- seqinr::read.fasta(seq_file, forceDNAtolower = FALSE)
names(seq) <- trimws(names(seq))
stopifnot(!anyDuplicated(names(seq)))

meta <- read.csv(meta_file) %>%
  mutate(across(c(Sample_ID, Accession), trimws))

# Matching key for IDs: the lineage table writes RADDL IDs with a 4-digit year
# (RADDL4B-2026-033) but the metadata uses 2 digits (RADDL4B-26-033).
# Both sides go through this function so they compare equal.
norm_id <- function(x) {
  x <- toupper(trimws(x))
  sub("^(RADDL[0-9A-Z]*)-(\\d{2})-(\\d+)$", "\\1-20\\2-\\3", x)
}

# Lineage/clade table (one row per sequence_id)
lin <- read.table(lineage_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE) %>%
  transmute(sequence_id = trimws(sequence_id), clade, lineage) %>%
  distinct() %>%
  mutate(id_key = norm_id(sequence_id))
stopifnot("sequence_id is duplicated in the lineage table" = !anyDuplicated(lin$id_key))

# ---- Match: one row per sequence, Sample_ID first, then Accession ----
by_id  <- match(names(seq), meta$Sample_ID)
by_acc <- match(names(seq), meta$Accession)
idx    <- coalesce(by_id, by_acc)
found  <- !is.na(idx)

# stop if a matched ID appears more than once in the metadata
stopifnot(
  !any(names(seq) %in% meta$Sample_ID[duplicated(meta$Sample_ID)]),
  !any(names(seq) %in% meta$Accession[duplicated(meta$Accession)]),
  !anyDuplicated(idx[found])   # two sequences matching one record
)

# ---- Attach clade and lineage by Sample_ID, then Accession ----
lin_by_id  <- function(df) match(norm_id(df$Sample_ID), lin$id_key)
lin_by_acc <- function(df) match(norm_id(df$Accession), lin$id_key)

matched <- meta[idx[found], ] %>%
  mutate(seq_name = names(seq)[found], .before = 1)

i_lin <- coalesce(lin_by_id(matched), lin_by_acc(matched))

matched <- matched %>%
  mutate(
    clade   = lin$clade[i_lin],
    lineage = lin$lineage[i_lin],
    Preferred_date = gsub('="|"', "", Preferred_date),
    decimal_date   = decimal_date(dmy(Preferred_date))
  )

write.csv(matched, meta_path("matchedToSeq", nrow(matched), ".csv"),
          row.names = FALSE)
write.table(matched, meta_path("matchedToSeq", nrow(matched), ".txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- Keep dated records ----
dated <- filter(matched, !is.na(decimal_date))
n     <- nrow(dated)
seq_dated <- seq[dated$seq_name]

write.csv(dated, meta_path("matchedWithDates", n, ".csv"), row.names = FALSE)

# ---- Paired FASTA and metadata files ----
base_date <- clean(dated$Preferred_date)

labels <- list(
  withDates               = dated$seq_name,
  withDatesLabeled        = paste0(dated$seq_name, "__", base_date),
  withDatesRegionsLabeled = paste0(
    dated$seq_name, "_", base_date,
    ifelse(is.na(dated$Region_std) | dated$Region_std == "", "",
           paste0("_", clean(dated$Region_std))))
)

for (v in names(labels)) {
  write.fasta(seq_dated, names = labels[[v]],
              file.out = file.path(out_seq_dir,
                                   paste0("PHL_sequences_", v, "_", Sys.Date(), "_n", n, ".fasta")))
  
  write.table(mutate(dated, tip_name = labels[[v]], .before = 1),
              meta_path(v, n, ".txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

# ---- Summary ----
cat("Sequences:", length(seq),
    "\nMatched to metadata:", nrow(matched),
    "\nWith lineage assigned:", sum(!is.na(matched$lineage)),
    "\nWith valid dates:", n, "\n")
cat("Unmatched sequences:\n")
print(names(seq)[!found])

cat("Matched records without a lineage:\n")
print(matched$seq_name[is.na(matched$lineage)])