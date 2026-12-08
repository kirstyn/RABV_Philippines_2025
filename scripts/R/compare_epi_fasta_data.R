# ===============================================================
#  Philippines sequence-metadata matching
#  Author: Kirstyn Brunker
# ===============================================================
library(seqinr)
library(dplyr)
library(lubridate)
library(stringr)

# ---- Inputs and outputs ----
seq_file     <- "processed_data/processed_sequences/20261204_updated_alignment_shortnames.fasta"
meta_file    <- "processed_data/processed_metadata/gathered_metadata/final/04Dec26_gathered_metadata_n833_raddl_and_manual_Corrected_stdGeo_stdBgy_1_stdBgy_2.csv"
clade_file   <- "processed_data/processed_metadata/241025_glue_clade_assignment.txt"
lineage_file <- "analysis/MADDOG/PHL_Jan2026/Outputs/sequence_data.csv"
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
seq <- read.fasta(seq_file, forceDNAtolower = FALSE)
names(seq) <- trimws(names(seq))
stopifnot(!anyDuplicated(names(seq)))

meta <- read.csv(meta_file) %>%
  mutate(across(c(Sample_ID, Accession), trimws))

clade <- read.table(clade_file, header = TRUE, sep = "\t") %>%
  transmute(seq_name = short(queryName),
            phylogenetic_clade = trimws(minor_cladeFinalClade)) %>%
  distinct()

lineage <- read.csv(lineage_file) %>%
  transmute(seq_name = short(ID), lineage) %>%
  distinct()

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

matched <- meta[idx[found], ] %>%
  mutate(seq_name = names(seq)[found], .before = 1) %>%
  left_join(clade,   by = "seq_name", relationship = "many-to-one") %>%
  left_join(lineage, by = "seq_name", relationship = "many-to-one") %>%
  mutate(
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
    "\nWith valid dates:", n, "\n")
cat("Unmatched sequences:\n")
print(names(seq)[!found])