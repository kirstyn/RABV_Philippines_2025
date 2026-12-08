
library(redcapAPI)
library(dplyr)
library(seqinr)

# source("scripts/redcap-api.R")

# ============================================================
# METADATA
# ============================================================

source("scripts/R/redcap/redcap-download_best_sequence.R")
# redcap data = 'df_phl_90'

# NCBI dataset (pulled from V-gTK)
ncbi <- read.csv(
  "raw_data/vgtk_ncbi_data/241126_sea4_coverage_90_sequences.meta"
)

# Remove sequences excluded by V-gTK
ncbi_filt <- ncbi %>%
  filter(is.na(exclusion_status) | exclusion_status != 1)

# Filter NCBI data to remove records already in REDCap.
# Prefer newer NCBI sequencing instances where appropriate.
# Search by isolate ID rather than accession ID.

# Manually remove samples that won't match due to known sample ID typos
manual_remove <- c("Z15-185", "Z14-152", "Z14-142", "Z12-012")

# Samples in NCBI that have no match in REDCap
ncbi_otherseq <- ncbi_filt %>%
  filter(
    !isolate %in% df_selected$sample_id,
    !isolate %in% manual_remove,
    is.na(strain) | trimws(strain) == ""
  )

nrow(ncbi_otherseq)   # Expected: 412

# Export filtered metadata
write.csv(
  ncbi_otherseq,
  paste0(
    "processed_data/processed_metadata/",
    format(Sys.time(), "%Y%m%d"),
    "_filtered_ncbi.csv"
  ),
  row.names = FALSE
)


# ============================================================
# SEQUENCES: NON-ALIGNED FASTA
# ============================================================

# Read original NCBI sequences
ncbi_seq <- read.fasta(
  "raw_data/vgtk_ncbi_data/241126_sea4_coverage_90_sequences.fa.fasta"
)

# Accessions to retain, based on filtered metadata
keep_accessions <- unique(ncbi_otherseq$primary_accession)

# Filter FASTA by accession
ncbi_seq_filtered <- ncbi_seq[
  names(ncbi_seq) %in% keep_accessions
]

# Check matching
cat("NCBI metadata records:", nrow(ncbi_otherseq), "\n")
cat("NCBI non-aligned sequences retained:", length(ncbi_seq_filtered), "\n")

missing_seq <- setdiff(keep_accessions, names(ncbi_seq))

cat("Accessions missing from non-aligned FASTA:", length(missing_seq), "\n")

if (length(missing_seq) > 0) {
  print(missing_seq)
}

# Export filtered non-aligned FASTA
write.fasta(
  sequences = ncbi_seq_filtered,
  names = names(ncbi_seq_filtered),
  file.out = paste0(
    "processed_data/processed_sequences/",
    format(Sys.time(), "%Y%m%d"),
    "_filtered_ncbi_sequences.fasta"
  )
)


# ============================================================
# SEQUENCES: ALIGNED FASTA
# ============================================================

# Read original NCBI alignment
ncbi_aln <- read.fasta(
  "raw_data/vgtk_ncbi_data/241126_sea4_coverage_90_sequences.aln.fa.fasta",
  seqtype = "DNA",
  as.string = TRUE,
  forceDNAtolower = FALSE
)

# Filter alignment using the same accession list
ncbi_aln_filtered <- ncbi_aln[
  names(ncbi_aln) %in% keep_accessions
]

# Check matching
cat("NCBI alignment sequences retained:", length(ncbi_aln_filtered), "\n")

missing_aln <- setdiff(keep_accessions, names(ncbi_aln))

cat("Accessions missing from alignment:", length(missing_aln), "\n")

if (length(missing_aln) > 0) {
  print(missing_aln)
}

# Check alignment sequence lengths
aln_lengths <- lengths(ncbi_aln_filtered)

if (length(unique(aln_lengths)) > 1) {
  stop("Filtered alignment contains sequences of different lengths.")
}


# ============================================================
# REMOVE ALL-GAP COLUMNS FROM ALIGNMENT
# ============================================================

# Convert aligned sequences to character matrix
aln_matrix <- do.call(
  rbind,
  strsplit(as.character(ncbi_aln_filtered), "")
)

# Preserve sequence names
rownames(aln_matrix) <- names(ncbi_aln_filtered)

# Identify columns containing at least one nucleotide
# Remove columns containing only gaps or missing characters
keep_columns <- apply(
  aln_matrix,
  2,
  function(x) any(!x %in% c("-", ".", "?"))
)

# Remove all-gap columns
aln_matrix_trimmed <- aln_matrix[, keep_columns, drop = FALSE]

# Convert matrix back to aligned sequence strings
ncbi_aln_trimmed <- apply(
  aln_matrix_trimmed,
  1,
  paste0,
  collapse = ""
)

# Check alignment dimensions before and after trimming
cat("Original alignment length:", ncol(aln_matrix), "\n")
cat("Trimmed alignment length:", ncol(aln_matrix_trimmed), "\n")
cat("All-gap columns removed:", sum(!keep_columns), "\n")

# Export filtered and trimmed alignment
write.fasta(
  sequences = as.list(ncbi_aln_trimmed),
  names = names(ncbi_aln_filtered),
  file.out = paste0(
    "processed_data/processed_sequences/",
    format(Sys.time(), "%Y%m%d"),
    "_filtered_ncbi_alignment_trimmed.fasta"
  ),
  as.string = TRUE
)


# ============================================================
# JOIN DATASETS: REDCAP + NCBI
# ============================================================

# Read REDCap sequences
redcap_seq <- read.fasta(
  "raw_data/redcap_sequences_and_metadata/20261207_0907_redcap_sequences.fasta"
)

# Combine REDCap and filtered NCBI non-aligned sequences
combined_seq <- c(redcap_seq, ncbi_seq_filtered)

# Export combined non-aligned FASTA
write.fasta(
  sequences = combined_seq,
  names = names(combined_seq),
  file.out = paste0(
    "processed_data/processed_sequences/gathered_sequences/",
    format(Sys.time(), "%Y%m%d"),
    "_phl_combined_sequences.fasta"
  )
)
