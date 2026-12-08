# -----------------------------
# Libraries
# -----------------------------
library(dplyr)
library(yaml)
library(lubridate)
library(gsheet)
library(tibble)
library(stringr)
library(purrr)


cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")

source(cfg$scripts$metadata_functions)

# -----------------------------
# Create empty phylo_meta template
# -----------------------------
phylo_meta <- data.frame(
  Sample_ID = character(),
  Case_no = character(),
  Accession = character(),
  Host = character(),
  Sample_type = character(),
  Preferred_date = character(),  # store as day-month-year string
  Date_source = character(),
  Barangay = character(),
  Municipality = character(),
  Province = character(),
  Region = character(),
  Latitude = numeric(),
  Longitude = numeric(),
  Source = character(),
  Author = character(),
  Pubmed= numeric(),
  Genome_coverage = numeric(),
  stringsAsFactors = FALSE
)

# -----------------------------
# Create directory (if doesn't already exist) for outputs
# -----------------------------
dir.create(cfg$outputs$gathered_metadata_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$outputs$final_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Load datasets
# -----------------------------
essel_file <- cfg$raw_epi$essel
vgtk_file  <- cfg$raw_epi$vgtk
genomics_link <- cfg$google_sheets$speedier
zhang_link <- cfg$raw_epi$zhang
workshop_link <- cfg$raw_epi$workshop
raddl_link <- cfg$google_sheets$raddl

# Speedier (Google Sheet)
speedier <- gsheet2tbl(genomics_link) %>%
  dplyr::rename(Host = Source) %>%
  # Remove duplicated sample first
  filter(sample_id != "RADDL4B-24-184") %>%
  mutate(Source = "speedier", Region = "MIMIROPA",
         # Correct typos in sample IDs
         sample_id = case_when(
           sample_id == "RADDL4B-24-184-C" ~ "RADDL4B-24-184",
           sample_id == "RADDL4B-24-162-D" ~ "RADDL4B-24-162",
           TRUE ~ sample_id
         )) %>%
  mutate(`% coverage (nonMasked)` = `% coverage (nonMasked)`/ 100) %>%
  filter(`% coverage (nonMasked)` >= 0.9) %>%
  mutate(Date_source = "date_collected") 

# vgtk (NCBI metadata)
vgtk <- read.csv(vgtk_file) %>%
  mutate(Source = "vgtk")%>%
  mutate(Date_source = "date_collected")

# Essel/REDCap
mydata <- read.csv(essel_file) %>%
  mutate(Source = "phd") %>%
  mutate(Isolate.ID = str_replace(Isolate.ID, "H-23-011Sk12", "H-23-011Sk_12")) %>% #corrects common typo
  mutate(Date_source = "date_collected")

# Zhang 2025 paper
zhang <- read.csv(zhang_link)%>%
  mutate(Date_source = "date_collected")

# 2018 workshop trip data
workshop <- read.csv(workshop_link)%>%
  mutate(Date_source = "date_collected")%>%
  mutate(across(
    c(lab_date, Date_sorted, Date_tested),
    ~ format(parse_date_time(., orders = c("mdy", "dmy")), "%d-%b-%Y"),
    .names = "{.col}_std"
  ))%>%
  mutate(
    Preferred_date = coalesce(lab_date_std, Date_sorted_std, Date_tested_std),
    Date_source = case_when(
      !is.na(lab_date_std) ~ "lab_date",
      !is.na(Date_sorted_std) ~ "Date_sorted",
      !is.na(Date_tested_std) ~ "Date_tested",
      TRUE ~ NA_character_
    )
  )%>%
  mutate(Source="2018_workshop")

# -----------------------------
# Check for duplicates of mydata in vgtk
# -----------------------------
# Ensure both datasets have a common key for matching
common_key <- intersect(mydata$Isolate.ID, vgtk$isolate)

if(length(common_key) > 0) {
  
  # For matched samples, add Accession from vgtk to mydata
  mydata <- mydata %>%
    left_join(
      vgtk %>%
        select(isolate, primary_accession),
      by = c("Isolate.ID" = "isolate")
    ) %>%
    dplyr::rename(Accession = primary_accession)
  
  # Remove the duplicates from vgtk
  vgtk <- vgtk %>%
    filter(!isolate %in% common_key)
}
# -----------------------------
# Check for duplicates of workshop in vgtk
# -----------------------------

# Ensure both datasets have a common key for matching
common_key <- intersect(workshop$sample_id, vgtk$isolate)

if (length(common_key) > 0) {
  
  # For matched samples, add Accession from vgtk to workshop
  workshop <- workshop %>%
    left_join(
      vgtk %>%
        select(isolate, primary_accession),
      by = c("sample_id" = "isolate")
    ) %>%
    dplyr::rename(Accession = primary_accession)
  
  # Remove the duplicates from vgtk
  vgtk <- vgtk %>%
    filter(!isolate %in% common_key)
}

# -----------------------------
# Check for duplicates of speedier in myphd
# -----------------------------

# Identify common sample IDs
common_key <- intersect(mydata$Isolate.ID, speedier$sample_id)

if(length(common_key) > 0) {
  
  # Add any useful metadata from speedier into mydata
  mydata <- mydata %>%
    left_join(
      speedier %>%
        select(sample_id, case_number, SAMPLE_TYPE, Date_collected),
      by = c("Isolate.ID" = "sample_id")
    ) %>%
    mutate(
      # Keep mydata values if present, otherwise use speedier’s
      Case_no = coalesce(Case_no, case_number),
      Sample_type = coalesce(Sample_type, SAMPLE_TYPE),
      Preferred_date = coalesce(Preferred_date, Date_collected)
      # Date_source stays "date_collected" (speedier's date is also date collected)
    ) %>%
    select(-case_number, -SAMPLE_TYPE, -Date_collected)
  
  # Remove duplicates from speedier
  speedier <- speedier %>%
    filter(!sample_id %in% common_key)
}

# -----------------------------
# Check for duplicates of speedier in workshop
# -----------------------------

# Identify common sample IDs
common_key <- intersect(workshop$sample_id, speedier$sample_id)

if (length(common_key) > 0) {
  
  # Add any useful metadata from speedier into workshop
  workshop <- workshop %>%
    left_join(
      speedier %>%
        select(sample_id, case_number, SAMPLE_TYPE, Date_collected),
      by = "sample_id"
    ) %>%
    mutate(
      # FIX: set Date_source BEFORE Preferred_date is filled, so we can tell
      # when the speedier fallback date is actually the one used
      Date_source = if_else(
        (is.na(Preferred_date) | Preferred_date == "") & !is.na(Date_collected),
        "date_collected",
        Date_source
      ),
      # Keep workshop values if present, otherwise use speedier’s
      Case_no        = coalesce(Case_no, case_number),
      Sample_type    = coalesce(Sample_type, SAMPLE_TYPE),
      Preferred_date = coalesce(Preferred_date, Date_collected)
    ) %>%
    select(-case_number, -SAMPLE_TYPE, -Date_collected)
  
  # Remove duplicates from speedier
  speedier <- speedier %>%
    filter(!sample_id %in% common_key)
}

# -----------------------------
# Check for duplicates of workshop in mydata (phd)
# -----------------------------

# Identify common sample IDs
common_key <- intersect(workshop$sample_id, mydata$Isolate.ID)

if (length(common_key) > 0) {
  
  # FIX: carry Date_source across from workshop along with the date.
  # Workshop columns are renamed so they can't clash with mydata columns.
  mydata <- mydata %>%
    left_join(
      workshop %>% select(sample_id,
                          ws_date   = Preferred_date,
                          ws_source = Date_source),
      by = c("Isolate.ID" = "sample_id")
    ) %>%
    mutate(
      # Use mydata$date first; only fall back to the workshop date if that is missing
      Date_source    = if_else(is.na(date) & !is.na(ws_date), ws_source, Date_source),
      Preferred_date = coalesce(date, ws_date)
    ) %>%
    select(-date, -ws_date, -ws_source)  # drop helper/original date columns
  
  # Remove duplicates from workshop
  workshop <- workshop %>%
    filter(!sample_id %in% common_key)
}
# -----------------------------
# Define column maps
# -----------------------------
# FIX: Date_source added to every map (previously only speedier had it, so the
# column was dropped for vgtk / mydata / workshop and later back-filled with
# "date_collected", wiping out the workshop lab_date / Date_sorted / Date_tested values)
speedier_col_map <- c(
  "sample_id" = "Sample_ID",
  "case_number" = "Case_no",
  "SAMPLE_TYPE" = "Sample_type",
  "Province" = "Province",
  "Municipality" = "Municipality",
  "Barangay" = "Barangay",
  "Region" = "Region",
  "Latitude" = "Latitude",
  "Longitude" = "Longitude",
  "Host" = "Host",
  "Date_collected" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source",
  "% coverage (nonMasked)" = "Genome_coverage"
)

vgtk_col_map <- c(
  "isolate" = "Sample_ID",
  "isolation_source" = "Sample_type",
  "geo_loc" = "Province",
  "host" = "Host",
  "collection_date" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source",
  "primary_accession" = "Accession",
  "coverage" = "Genome_coverage", 
  "authors" = "Author",
  "pubmed_id" = "Pubmed"
)

mydata_col_map <- c(
  "Isolate.ID" = "Sample_ID",
  "isolation_source" = "Sample_type",
  "brgy" = "Barangay",
  "municipality" = "Municipality",
  "province" = "Province",
  "region" = "Region",
  "species" = "Host",
  "Preferred_date" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source",
  "latitude" = "Latitude",
  "longitude" = "Longitude",
  "Accession" = "Accession"
)

workshop_col_map <- c(
  "sample_id" = "Sample_ID",
  "Barangay" = "Barangay",
  "Municipality" = "Municipality",
  "Province" = "Province",
  "Region" = "Region",
  "Specimen" = "Host",
  "Preferred_date" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source"
)

# -----------------------------
# Apply Zhang updates to vgtk
# -----------------------------
zhang_in_vgtk <- zhang[zhang$Acceccsion.No. %in% vgtk$primary_accession, ]
vgtk$geo_loc <- ifelse(
  vgtk$primary_accession %in% zhang_in_vgtk$Acceccsion.No.,
  zhang$Location[match(vgtk$primary_accession, zhang$Acceccsion.No.)],
  vgtk$geo_loc
)

# -----------------------------
# Map and bind datasets into phylo_meta
# -----------------------------
phylo_meta <- bind_rows(
  phylo_meta,
  map_and_clean(speedier, speedier_col_map),
  map_and_clean(vgtk, vgtk_col_map),
  map_and_clean(mydata, mydata_col_map),
  map_and_clean(workshop,workshop_col_map)
)

# Strip whitespace from all character columns
phylo_meta  <- phylo_meta %>%
  mutate(across(where(is.character), ~ str_trim(.)))

# -----------------------------
# Check result
# -----------------------------
head(phylo_meta)
dim(phylo_meta)

# FIX: sanity check - Date_source should now be populated straight after binding
table(phylo_meta$Source, phylo_meta$Date_source, useNA = "ifany")

# -----------------------------
# Check for duplicate Sample_id in phylo_meta
# -----------------------------

# Find duplicates
dup_ids <- phylo_meta %>%
  group_by(Sample_ID = .data[["Sample_ID"]]) %>%
  tally() %>%
  filter(n > 1) %>%
  pull(Sample_ID)

# Extract rows with duplicates for inspection
dup_rows <- phylo_meta %>%
  filter(Sample_ID %in% dup_ids) %>%
  arrange(Sample_ID)

# View results
dup_ids      # just the duplicated IDs
dup_rows     # full rows to check

# -----------------------------
# Clean and apply RADDL corrections (Zhang updates)
# -----------------------------
raddl_corrections <- gsheet2tbl(raddl_link)

# Clean column names and trim whitespace
raddl_corrections <- raddl_corrections %>%
  dplyr::rename_with(~ str_trim(.x)) %>%
  mutate(across(everything(), ~ str_trim(as.character(.x)))) %>%
  dplyr::rename(
    Sample_ID = "Sample_id",
    Accession = "Accession No.",
    Barangay = "raddl_Brgy",
    Municipality = "raddl_Municipality",
    Province = "raddl_location",
    Preferred_date = "raddl_date",
    Host = "Host"
  )

# Standardize date format
# FIX: sentence-casing is applied to every column EXCEPT Preferred_date, otherwise
# "07-Dec-2023" becomes "07-dec-2023" and no longer matches the "%d-%b-%Y" format used elsewhere
raddl_corrections <- raddl_corrections %>%
  mutate(
    Preferred_date = parse_date_time(Preferred_date, orders = c("d-b-y","d-B-y"), quiet = TRUE),
    Preferred_date = format(Preferred_date, "%d-%b-%Y")) %>%
  mutate(across(where(is.character) & !all_of("Preferred_date"), ~ str_to_sentence(.x)))


# -----------------------------
# Columns to update
# -----------------------------
key_cols <- c("Preferred_date", "Barangay", "Municipality", "Province", "Host")

# Make a copy of original
phylo_meta_corrected <- phylo_meta
# Create uppercase matching keys (do NOT overwrite Sample_ID)
phylo_meta_corrected$Sample_ID_key <- toupper(str_trim(phylo_meta_corrected$Sample_ID))
raddl_corrections$Sample_ID_key    <- toupper(str_trim(raddl_corrections$Sample_ID))

# -----------------------------
# Apply corrections safely column by column
# -----------------------------
for (col in key_cols) {
  
  new_vals <- raddl_corrections[[col]][
    match(
      phylo_meta_corrected$Sample_ID_key,
      raddl_corrections$Sample_ID_key
    )
  ]
  
  replace_idx <- !is.na(new_vals) & new_vals != ""
  
  # FIX: keep the old values so we can tell whether the date genuinely changed
  old_vals <- phylo_meta_corrected[[col]]
  
  phylo_meta_corrected[[col]][replace_idx] <- new_vals[replace_idx]
  
  # FIX: if the RADDL date replaced a different/missing date, record where it came from
  if (col == "Preferred_date") {
    date_changed <- replace_idx & (is.na(old_vals) | old_vals != new_vals)
    phylo_meta_corrected$Date_source[date_changed] <- "raddl_date"
  }
}

# -----------------------------
# Update Source ONLY for rows where at least one key column changed
# -----------------------------
changed_rows <- sapply(seq_len(nrow(phylo_meta)), function(i){
  sid <- toupper(str_trim(phylo_meta$Sample_ID[i]))
  if (sid %in% raddl_corrections$Sample_ID_key) {
    orig_vals <- phylo_meta[i, key_cols]
    new_vals  <- phylo_meta_corrected[i, key_cols]
    
    any(mapply(function(ov, nv){
      # Treat NA/blank → value as a change
      is.na(ov) && !is.na(nv) ||
        ov == "" && nv != "" ||
        (!is.na(ov) && ov != "" && ov != nv)
    }, orig_vals, new_vals))
    
  } else {
    FALSE
  }
})

# Ensure changed_rows is a logical vector with no NAs
changed_rows_safe <- ifelse(is.na(changed_rows), FALSE, changed_rows)

# Append "raddl_correction" to existing Source where changes occurred
phylo_meta_corrected$Source[changed_rows_safe] <- phylo_meta_corrected$Source[changed_rows_safe] %>%
  ifelse(
    grepl("raddl_correction", ., ignore.case = TRUE),
    .,  # leave as-is if already marked
    paste0(., ifelse(. == "" | is.na(.), "", "; "), "raddl_correction")
  )
# -----------------------------
# Clean and apply manual corrections (to Bacus data)
# -----------------------------
# manual extraction/standardisation of location data all deposited in province col

manual_corrections <- read.csv(cfg$manual_corrections$location)

# Make a copy of original
phylo_meta_corrected2 <- phylo_meta_corrected

key_cols2 <- c("Barangay", "Municipality", "Province", "Region")

# -----------------------------
# Apply corrections safely column by column
# -----------------------------
for(col in key_cols2){
  # Get matching new values
  new_vals <- manual_corrections[[col]][match(phylo_meta_corrected2$Sample_ID, manual_corrections$Sample_ID)]
  
  # Replace only if new value is not NA or blank
  phylo_meta_corrected2[[col]] <- ifelse(
    !is.na(new_vals) & new_vals != "",
    new_vals,
    phylo_meta_corrected2[[col]]
  )
}

# -----------------------------
# Update Source ONLY for rows where key_cols2 changed
# -----------------------------
changed_rows <- sapply(seq_len(nrow(phylo_meta_corrected2)), function(i) {
  sid <- phylo_meta_corrected2$Sample_ID[i]
  if (sid %in% manual_corrections$Sample_ID) {
    # Compare the same row between pre- and post-manual correction for key_cols2 only
    orig_vals <- phylo_meta_corrected[i, key_cols2, drop = FALSE]
    new_vals  <- phylo_meta_corrected2[i, key_cols2, drop = FALSE]
    
    # TRUE if any of these three columns actually changed
    any(mapply(function(ov, nv) {
      (is.na(ov) && !is.na(nv)) ||
        (ov == "" && nv != "") ||
        (!is.na(ov) && ov != "" && ov != nv)
    }, orig_vals, new_vals))
  } else {
    FALSE
  }
})


# Ensure changed_rows is logical and no NAs
changed_rows_safe <- ifelse(is.na(changed_rows), FALSE, changed_rows)

# Append "manual_correction" to Source where changes occurred
phylo_meta_corrected2$Source[changed_rows_safe] <- phylo_meta_corrected2$Source[changed_rows_safe] %>%
  ifelse(
    grepl("manual_correction", ., ignore.case = TRUE),
    .,  # leave as-is if already marked
    paste0(., ifelse(. == "" | is.na(.), "", "; "), "manual_correction")
  )

# -----------------------------
# Final fixes
# -----------------------------
# -----------------------------
# Manual correction: Province -> NA for specific sample
# -----------------------------
phylo_meta_corrected2$Province[
  phylo_meta_corrected2$Sample_ID == "R4B-2019-5816"
] <- NA_character_

# Mark as manual correction in Source
phylo_meta_corrected2$Source[
  phylo_meta_corrected2$Sample_ID == "R4B-2019-5816"
] <- phylo_meta_corrected2$Source[
  phylo_meta_corrected2$Sample_ID == "R4B-2019-5816"
] %>%
  ifelse(
    grepl("manual_correction", ., ignore.case = TRUE),
    .,
    paste0(., ifelse(. == "" | is.na(.), "", "; "), "manual_correction")
  )
# -----------------------------
# Manual date entries for Zhang paper (raddl cases) based on sample ids 
# -----------------------------

# Update Preferred_date values
phylo_meta_corrected2$Preferred_date[phylo_meta_corrected2$Sample_ID == "R2-2019-7465"] <- "01-Jan-2019"
phylo_meta_corrected2$Preferred_date[phylo_meta_corrected2$Sample_ID == "R4B-2022-00011"] <- "01-Jan-2022"
phylo_meta_corrected2$Preferred_date[phylo_meta_corrected2$Sample_ID == "Z-25-058"] <- "10-Aug-2025"

# Identify rows you just changed
changed_rows <- phylo_meta_corrected2$Sample_ID %in% c("R2-2019-7465", "R4B-2022-00011", "Z-25-058")

# Append "manual_correction" to Source for those rows
phylo_meta_corrected2$Source[changed_rows] <- phylo_meta_corrected2$Source[changed_rows] %>%
  ifelse(
    grepl("manual_correction", ., ignore.case = TRUE),
    .,  # leave as-is if already marked
    paste0(., ifelse(. == "" | is.na(.), "", "; "), "manual_correction")
  )

# FIX: record how these manual dates were derived (edit the labels if they don't fit).
# The two 01-Jan dates only have a year taken from the sample ID, so they are NOT collection dates.
phylo_meta_corrected2$Date_source[
  phylo_meta_corrected2$Sample_ID %in% c("R2-2019-7465", "R4B-2022-00011")
] <- "year_from_sample_id"
phylo_meta_corrected2$Date_source[
  phylo_meta_corrected2$Sample_ID == "Z-25-058"
] <- "manual_entry"

# -----------------------------
# Convert Preferred_date to Excel-safe text (no visible tick)
# -----------------------------
# Manually fix Preferred_date for a single sample
phylo_meta_corrected2$Preferred_date[phylo_meta_corrected2$Sample_ID == "RADDL4B-23-092"] <- "07-Dec-2023"
# FIX: record that this date was entered manually
phylo_meta_corrected2$Date_source[phylo_meta_corrected2$Sample_ID == "RADDL4B-23-092"] <- "manual_entry"

for (df_name in c("phylo_meta", "phylo_meta_corrected", "phylo_meta_corrected2")) {
  df <- get(df_name)
  
  if ("Preferred_date" %in% names(df)) {
    df <- df %>%
      mutate(
        Preferred_date = ifelse(
          !is.na(Preferred_date) & Preferred_date != "",
          paste0("=\"", Preferred_date, "\""),
          Preferred_date
        )
      )
  }
  
  assign(df_name, df)
}

# -----------------------------
# Fill in date source col
# -----------------------------
# FIX: only fill rows that actually have a date and no source yet, and apply to
# all three outputs (previously only phylo_meta_corrected2, and it stamped
# "date_collected" on everything that was NA, including rows with no date at all)
fill_date_source <- function(df) {
  df %>%
    mutate(
      Date_source = case_when(
        is.na(Preferred_date) | Preferred_date == "" ~ NA_character_,
        is.na(Date_source) | Date_source == ""       ~ "date_collected",
        TRUE                                         ~ Date_source
      )
    )
}

phylo_meta            <- fill_date_source(phylo_meta)
phylo_meta_corrected  <- fill_date_source(phylo_meta_corrected)
phylo_meta_corrected2 <- fill_date_source(phylo_meta_corrected2)

# Sanity check: expect lab_date / Date_sorted / Date_tested for 2018_workshop rows,
# raddl_date for RADDL-corrected rows, etc.
table(phylo_meta_corrected2$Source, phylo_meta_corrected2$Date_source, useNA = "ifany")

# -----------------------------
# Standardise host column - add cols for scientific, common and type host
# -----------------------------
phylo_meta <- standardise_hosts(phylo_meta)
phylo_meta_corrected <- standardise_hosts(phylo_meta_corrected)
phylo_meta_corrected2 <- standardise_hosts(phylo_meta_corrected2)

# -----------------------------
# Write results to file
# -----------------------------
# Create timestamp
timestamp <- format(Sys.time(), "%d%b%y")
records <- nrow(phylo_meta)

# ---- WRITE FILES ----

outfile  <- file.path(cfg$outputs$gathered_metadata_dir,
                      paste0(timestamp, cfg$filenames$stage1$file_prefix, records, ".csv"))

outfile2 <- file.path(cfg$outputs$gathered_metadata_dir,
                      paste0(timestamp, cfg$filenames$stage1$file_prefix, records, cfg$filenames$stage1$output2))

outfile3 <- file.path(cfg$outputs$final_dir,
                      paste0(timestamp, cfg$filenames$stage1$file_prefix, records, cfg$filenames$stage1$output3))

write.csv(phylo_meta, outfile, row.names = FALSE)
write.csv(phylo_meta_corrected, outfile2, row.names = FALSE)
write.csv(phylo_meta_corrected2, outfile3, row.names = FALSE)