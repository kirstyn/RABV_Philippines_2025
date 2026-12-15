library(Biostrings)

# Select aligned FASTA
input_file <- file.choose()

# Read alignment
alignment <- readDNAStringSet(input_file)

# Remove EU643590.1
keep <- !grepl("EU643590.1", names(alignment), fixed = TRUE)
alignment <- alignment[keep]

# Remove all Ns from remaining sequences
cleaned_sequences <- gsub(
  "N",
  "",
  toupper(as.character(alignment)),
  fixed = TRUE
)

# Recreate FASTA
cleaned_alignment <- DNAStringSet(cleaned_sequences)
names(cleaned_alignment) <- names(alignment)

# Save
output_file <- sub(
  "\\.(fasta|fa|fas)$",
  "_no_Ns_no_EU643590.fasta",
  input_file,
  ignore.case = TRUE
)

writeXStringSet(cleaned_alignment, output_file)

# Summary
cat("Sequences retained:", length(cleaned_alignment), "\n")
cat("EU643590.1 removed:", sum(!keep), "\n")
cat("Ns remaining:", sum(grepl("N", cleaned_sequences)), "\n")
cat("Output:", output_file, "\n")