library(seqinr)

in_file  <- "processed_data/processed_sequences/20261207_updated_alignment.fasta"
out_file <- "processed_data/processed_sequences/20261207_updated_alignment_shortnames.fasta"

# keep gaps and original case
seq <- read.fasta(in_file, as.string = TRUE, forceDNAtolower = FALSE,
                  strip.desc = TRUE)

name_map <- data.frame(original_name = trimws(names(seq)))
name_map$seq_name <- sub("__.*$", "", name_map$original_name)

# any sample with more than one sequence?
dup <- name_map$seq_name %in% name_map$seq_name[duplicated(name_map$seq_name)]
print(name_map[dup, ])
stopifnot(!any(dup))

#write.csv(name_map, sub("\\.fasta$", "_name_map.csv", out_file), row.names = FALSE)
write.fasta(seq, names = name_map$seq_name, file.out = out_file, as.string = TRUE)
