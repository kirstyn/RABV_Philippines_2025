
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
# Helper functions
# -----------------------------

standardise_id <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

# Compare two metadata values safely, including NA values
value_changed <- function(old, new) {
  if (is.na(new) || new == "") return(FALSE)
  if (is.na(old) || old == "") return(TRUE)
  old != new
}


# -----------------------------
# Create empty phylo_meta template
# -----------------------------

phylo_meta <- data.frame(
  Sample_ID = character(),
  Case_no = character(),
  Accession = character(),
  Host = character(),
  Sample_type = character(),
  Preferred_date = character(),
  Date_source = character(),
  Barangay = character(),
  Municipality = character(),
  Province = character(),
  Region = character(),
  Latitude = numeric(),
  Longitude = numeric(),
  Source = character(),
  Author = character(),
  Pubmed = numeric(),
  Genome_coverage = numeric(),
  stringsAsFactors = FALSE
)


# -----------------------------
# Create output directories
# -----------------------------

dir.create(
  cfg$outputs$gathered_metadata_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  cfg$outputs$final_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# -----------------------------
# Load datasets
# -----------------------------

essel_file <- cfg$raw_epi$essel
vgtk_file <- cfg$raw_epi$vgtk
genomics_link <- cfg$google_sheets$speedier
zhang_link <- cfg$raw_epi$zhang
workshop_link <- cfg$raw_epi$workshop
raddl_link <- cfg$google_sheets$raddl


# -----------------------------
# Speedier (Google Sheet)
# -----------------------------

speedier <- gsheet::gsheet2tbl(genomics_link) %>%
  dplyr::rename(Host = Source) %>%
  filter(sample_id != "RADDL4B-24-184") %>%
  mutate(
    Source = "speedier",
    sample_id = case_when(
      sample_id == "RADDL4B-24-184-C" ~ "RADDL4B-24-184",
      sample_id == "RADDL4B-24-162-D" ~ "RADDL4B-24-162",
      sample_id == "Z-25-058" ~ "Z-25-58",
      TRUE ~ sample_id
    )
  ) %>%
  mutate(
    `% coverage (nonMasked)` = `% coverage (nonMasked)` / 100
  ) %>%
  filter(
    `% coverage (nonMasked)` >= 0.9 |
      sample_id %in% c("RADDL4B-25-023", "Z-26-024") |
      case_number %in% c("RADDL4B-25-023", "Z-26-024")
  ) %>%
  mutate(Date_source = "date_collected") 


# -----------------------------
# V-gTK (NCBI metadata)
# -----------------------------

vgtk <- read.csv(vgtk_file) %>%
  mutate(
    Source = "vgtk",
    Date_source = "date_collected"
  )


# -----------------------------
# Essel / REDCap
# -----------------------------

mydata <- read.csv(essel_file) %>%
  mutate(
    Source = "phd",
    Isolate.ID = str_replace(
      Isolate.ID,
      "H-23-011Sk12",
      "H-23-011Sk_12"
    ),
    Date_source = "date_collected"
  )

# Ensure Accession exists
if (!"Accession" %in% names(mydata)) {
  mydata$Accession <- NA_character_
}


# -----------------------------
# Zhang 2025 paper
# -----------------------------

zhang <- read.csv(zhang_link) %>%
  mutate(Date_source = "date_collected")


# -----------------------------
# 2018 workshop trip data
# -----------------------------

workshop <- read.csv(workshop_link) %>%
  mutate(Date_source = "date_collected") %>%
  mutate(across(
    c(lab_date, Date_sorted, Date_tested),
    ~ format(
      parse_date_time(., orders = c("mdy", "dmy")),
      "%d-%b-%Y"
    ),
    .names = "{.col}_std"
  )) %>%
  mutate(
    Preferred_date = coalesce(
      lab_date_std,
      Date_sorted_std,
      Date_tested_std
    ),
    Date_source = case_when(
      !is.na(lab_date_std) ~ "lab_date",
      !is.na(Date_sorted_std) ~ "Date_sorted",
      !is.na(Date_tested_std) ~ "Date_tested",
      TRUE ~ NA_character_
    ),
    Source = "2018_workshop"
  )

# Ensure Accession exists
if (!"accession" %in% names(workshop)) {
  stop("The workshop dataset does not contain an Accession column.")
}


# ============================================================
# DUPLICATE HANDLING
# ============================================================


# -----------------------------
# Check for duplicates of mydata in V-gTK
# V-gTK takes precedence
# -----------------------------

mydata_ids <- standardise_id(mydata$Isolate.ID)
vgtk_ids <- standardise_id(vgtk$isolate)

common_key <- intersect(
  na.omit(mydata_ids),
  na.omit(vgtk_ids)
)

if (length(common_key) > 0) {
  
  vgtk_lookup <- vgtk %>%
    mutate(isolate_key = standardise_id(isolate)) %>%
    filter(isolate_key %in% common_key) %>%
    select(isolate_key, primary_accession) %>%
    distinct()
  
  if (anyDuplicated(vgtk_lookup$isolate_key)) {
    stop(
      "Multiple V-gTK records found for the same isolate matching mydata."
    )
  }
  
  mydata <- mydata %>%
    mutate(Isolate_key = standardise_id(Isolate.ID)) %>%
    left_join(
      vgtk_lookup,
      by = c("Isolate_key" = "isolate_key")
    ) %>%
    mutate(
      Accession = coalesce(
        standardise_id(Accession),
        standardise_id(primary_accession)
      )
    ) %>%
    select(-Isolate_key, -primary_accession)
  
  # Remove duplicates from V-gTK
  vgtk <- vgtk %>%
    filter(!standardise_id(isolate) %in% common_key)
}


# -----------------------------
# Check for duplicates of workshop in V-gTK
# Match using either sample_id or Accession
# V-gTK takes precedence
# -----------------------------

# Build lookup of both workshop identifiers
workshop_key_map <- bind_rows(
  tibble(
    workshop_row = seq_len(nrow(workshop)),
    key = standardise_id(workshop$sample_id)
  ),
  tibble(
    workshop_row = seq_len(nrow(workshop)),
    key = standardise_id(workshop$accession)
  )
) %>%
  filter(!is.na(key)) %>%
  distinct()

# Build lookup of both V-gTK identifiers
vgtk_key_map <- bind_rows(
  tibble(
    vgtk_row = seq_len(nrow(vgtk)),
    key = standardise_id(vgtk$isolate)
  ),
  tibble(
    vgtk_row = seq_len(nrow(vgtk)),
    key = standardise_id(vgtk$primary_accession)
  )
) %>%
  filter(!is.na(key)) %>%
  distinct()

# Match all combinations of identifiers
workshop_vgtk_matches <- inner_join(
  workshop_key_map,
  vgtk_key_map,
  by = "key"
) %>%
  distinct(workshop_row, vgtk_row)

if (nrow(workshop_vgtk_matches) > 0) {
  
  # Retrieve the primary accession for each matched V-gTK record
  accession_lookup <- workshop_vgtk_matches %>%
    left_join(
      tibble(
        vgtk_row = seq_len(nrow(vgtk)),
        primary_accession = standardise_id(vgtk$primary_accession)
      ),
      by = "vgtk_row"
    ) %>%
    group_by(workshop_row) %>%
    summarise(
      n_accessions = n_distinct(
        primary_accession[!is.na(primary_accession)]
      ),
      primary_accession = {
        x <- unique(na.omit(primary_accession))
        if (length(x) == 1) x else NA_character_
      },
      .groups = "drop"
    )
  
  # Stop if a workshop record matches multiple different accessions
  if (any(accession_lookup$n_accessions > 1)) {
    stop(
      "Some workshop records match multiple V-gTK accessions. ",
      "Inspect workshop_vgtk_matches before continuing."
    )
  }
  
  # Transfer V-gTK primary accession into workshop
  rows_to_update <- accession_lookup$workshop_row[
    !is.na(accession_lookup$primary_accession)
  ]
  
  if (length(rows_to_update) > 0) {
    
    workshop$accession[rows_to_update] <-
      accession_lookup$primary_accession[
        match(
          rows_to_update,
          accession_lookup$workshop_row
        )
      ]
  }
  
  # Remove matched records from V-gTK
  matched_vgtk_rows <- unique(workshop_vgtk_matches$vgtk_row)
  
  vgtk <- vgtk[-matched_vgtk_rows, , drop = FALSE]
}


# -----------------------------
# Check for duplicates of speedier in mydata
# mydata takes precedence
# -----------------------------

common_key <- intersect(
  na.omit(standardise_id(mydata$Isolate.ID)),
  na.omit(standardise_id(speedier$sample_id))
)

if (length(common_key) > 0) {
  
  mydata <- mydata %>%
    mutate(Isolate_key = standardise_id(Isolate.ID)) %>%
    left_join(
      speedier %>%
        mutate(sample_key = standardise_id(sample_id)) %>%
        select(
          sample_key,
          speedier_case_no = case_number,
          speedier_sample_type = Sample_type,
          speedier_date = Date_collected
        ),
      by = c("Isolate_key" = "sample_key")
    ) %>%
    mutate(
      Case_no = coalesce(Case_no, speedier_case_no),
      Sample_type = coalesce(
        Sample_type,
        speedier_sample_type
      ),
      date = coalesce(
        date,
        speedier_date
      )
    ) %>%
    select(
      -Isolate_key,
      -speedier_case_no,
      -speedier_sample_type,
      -speedier_date
    )
  
  # Remove duplicates from speedier
  speedier <- speedier %>%
    filter(!standardise_id(sample_id) %in% common_key)
}


# -----------------------------
# Check for duplicates of speedier in workshop
# Workshop takes precedence
# -----------------------------

common_key <- intersect(
  na.omit(standardise_id(workshop$sample_id)),
  na.omit(standardise_id(speedier$sample_id))
)

if (length(common_key) > 0) {
  
  workshop <- workshop %>%
    mutate(sample_key = standardise_id(sample_id)) %>%
    left_join(
      speedier %>%
        mutate(sample_key = standardise_id(sample_id)) %>%
        select(
          sample_key,
          speedier_case_no = case_number,
          speedier_sample_type = Sample_type,
          speedier_date = Date_collected
        ),
      by = "sample_key"
    ) %>%
    mutate(
      Date_source = if_else(
        (is.na(Preferred_date) | Preferred_date == "") &
          !is.na(speedier_date),
        "date_collected",
        Date_source
      ),
      Case_no = coalesce(Case_no, speedier_case_no),
      Sample_type = coalesce(
        Sample_type,
        speedier_sample_type
      ),
      Preferred_date = coalesce(
        Preferred_date,
        speedier_date
      )
    ) %>%
    select(
      -sample_key,
      -speedier_case_no,
      -speedier_sample_type,
      -speedier_date
    )
  
  # Remove duplicates from speedier
  speedier <- speedier %>%
    filter(!standardise_id(sample_id) %in% common_key)
}


# -----------------------------
# Check for duplicates of workshop in mydata
# mydata takes precedence
# Transfer workshop date AND accession into mydata
# -----------------------------

common_key <- intersect(
  na.omit(standardise_id(workshop$sample_id)),
  na.omit(standardise_id(mydata$Isolate.ID))
)

if (length(common_key) > 0) {
  
  mydata <- mydata %>%
    mutate(Isolate_key = standardise_id(Isolate.ID)) %>%
    left_join(
      workshop %>%
        mutate(sample_key = standardise_id(sample_id)) %>%
        select(
          sample_key,
          workshop_date = Preferred_date,
          workshop_date_source = Date_source,
          workshop_accession = accession
        ),
      by = c("Isolate_key" = "sample_key")
    ) %>%
    mutate(
      Date_source = if_else(
        (is.na(date) | date == "") &
          !is.na(workshop_date),
        workshop_date_source,
        Date_source
      ),
      date = coalesce(
        date,
        workshop_date
      ),
      Accession = coalesce(
        na_if(standardise_id(Accession), ""),
        na_if(standardise_id(workshop_accession), "")
      )
    ) %>%
    select(
      -Isolate_key,
      -workshop_date,
      -workshop_date_source,
      -workshop_accession
    )
  
  # Remove duplicates from workshop
  workshop <- workshop %>%
    filter(!standardise_id(sample_id) %in% common_key)
}


# ============================================================
# DEFINE COLUMN MAPS
# ============================================================

speedier_col_map <- c(
  "sample_id" = "Sample_ID",
  "case_number" = "Case_no",
  "Sample_type" = "Sample_type",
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
  "date" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source",
  "latitude" = "Latitude",
  "longitude" = "Longitude",
  "Accession" = "Accession"
)

workshop_col_map <- c(
  "sample_id" = "Sample_ID",
  "accession" = "Accession",
  "Barangay" = "Barangay",
  "Municipality" = "Municipality",
  "Province" = "Province",
  "Region" = "Region",
  "Specimen" = "Host",
  "Preferred_date" = "Preferred_date",
  "Date_source" = "Date_source",
  "Source" = "Source"
)


# ============================================================
# APPLY ZHANG UPDATES TO V-GTK
# ============================================================

zhang_in_vgtk <- zhang[
  zhang$Acceccsion.No. %in% vgtk$primary_accession,
]

vgtk$geo_loc <- ifelse(
  vgtk$primary_accession %in% zhang_in_vgtk$Acceccsion.No.,
  zhang$Location[
    match(
      vgtk$primary_accession,
      zhang$Acceccsion.No.
    )
  ],
  vgtk$geo_loc
)


# ============================================================
# MAP AND BIND DATASETS INTO PHYLO_META
# ============================================================

phylo_meta <- bind_rows(
  phylo_meta,
  map_and_clean(speedier, speedier_col_map),
  map_and_clean(vgtk, vgtk_col_map),
  map_and_clean(mydata, mydata_col_map),
  map_and_clean(workshop, workshop_col_map)
)

# Strip whitespace from all character columns
phylo_meta <- phylo_meta %>%
  mutate(across(where(is.character), ~ str_trim(.)))
# Check date availability by source before corrections
phylo_meta %>%
  group_by(Source) %>%
  summarise(
    records = n(),
    with_date = sum(!is.na(Preferred_date) & Preferred_date != ""),
    without_date = sum(is.na(Preferred_date) | Preferred_date == ""),
    percentage_with_date = round(100 * with_date / records, 1),
    .groups = "drop"
  ) %>%
  print()

# -----------------------------
# Check result
# -----------------------------

head(phylo_meta)
dim(phylo_meta)

table(
  phylo_meta$Source,
  phylo_meta$Date_source,
  useNA = "ifany"
)


# -----------------------------
# Check for duplicate Sample_ID
# -----------------------------

dup_ids <- phylo_meta %>%
  group_by(Sample_ID) %>%
  tally() %>%
  filter(n > 1) %>%
  pull(Sample_ID)

dup_rows <- phylo_meta %>%
  filter(Sample_ID %in% dup_ids) %>%
  arrange(Sample_ID)

dup_ids
dup_rows


# ============================================================
# CLEAN AND APPLY RADDL CORRECTIONS
# ============================================================

raddl_corrections <- gsheet2tbl(raddl_link)

# Clean column names and trim whitespace
raddl_corrections <- raddl_corrections %>%
  dplyr::rename_with(~ str_trim(.x)) %>%
  mutate(
    across(everything(), ~ str_trim(as.character(.x)))
  ) %>%
  dplyr::rename(
    Sample_ID = "Sample_id",
    Accession = "Accession No.",
    Barangay = "raddl_Brgy",
    Municipality = "raddl_Municipality",
    Province = "raddl_location",
    Preferred_date = "raddl_date",
    Host = "Host"
  )

# Standardise date format
raddl_corrections <- raddl_corrections %>%
  mutate(
    Preferred_date = parse_date_time(
      Preferred_date,
      orders = c("d-b-y", "d-B-y"),
      quiet = TRUE
    ),
    Preferred_date = format(
      Preferred_date,
      "%d-%b-%Y"
    )
  ) %>%
  mutate(
    across(
      where(is.character) & !all_of("Preferred_date"),
      ~ str_to_sentence(.x)
    )
  )


# -----------------------------
# Columns to update
# -----------------------------

key_cols <- c(
  "Preferred_date",
  "Barangay",
  "Municipality",
  "Province",
  "Host"
)

# Make a copy of original
phylo_meta_corrected <- phylo_meta

# Create uppercase matching keys
phylo_meta_corrected$Sample_ID_key <-
  toupper(str_trim(phylo_meta_corrected$Sample_ID))

raddl_corrections$Sample_ID_key <-
  toupper(str_trim(raddl_corrections$Sample_ID))


# -----------------------------
# Apply corrections column by column
# -----------------------------

for (col in key_cols) {
  
  new_vals <- raddl_corrections[[col]][
    match(
      phylo_meta_corrected$Sample_ID_key,
      raddl_corrections$Sample_ID_key
    )
  ]
  
  replace_idx <- !is.na(new_vals) & new_vals != ""
  
  old_vals <- phylo_meta_corrected[[col]]
  
  phylo_meta_corrected[[col]][replace_idx] <-
    new_vals[replace_idx]
  
  # Record date source where the date genuinely changed
  if (col == "Preferred_date") {
    
    date_changed <- vapply(
      seq_len(nrow(phylo_meta_corrected)),
      function(i) {
        value_changed(old_vals[i], new_vals[i])
      },
      logical(1)
    )
    
    date_changed <- date_changed & replace_idx
    
    phylo_meta_corrected$Date_source[date_changed] <-
      "raddl_date"
  }
}


# -----------------------------
# Update Source for changed RADDL rows
# -----------------------------

changed_rows <- vapply(
  seq_len(nrow(phylo_meta)),
  function(i) {
    
    sid <- toupper(str_trim(phylo_meta$Sample_ID[i]))
    
    if (is.na(sid) ||
        !sid %in% raddl_corrections$Sample_ID_key) {
      return(FALSE)
    }
    
    any(vapply(
      key_cols,
      function(col) {
        value_changed(
          phylo_meta[[col]][i],
          phylo_meta_corrected[[col]][i]
        )
      },
      logical(1)
    ))
  },
  logical(1)
)

phylo_meta_corrected$Source[changed_rows] <-
  ifelse(
    grepl(
      "raddl_correction",
      phylo_meta_corrected$Source[changed_rows],
      ignore.case = TRUE
    ),
    phylo_meta_corrected$Source[changed_rows],
    paste0(
      phylo_meta_corrected$Source[changed_rows],
      ifelse(
        is.na(phylo_meta_corrected$Source[changed_rows]) |
          phylo_meta_corrected$Source[changed_rows] == "",
        "",
        "; "
      ),
      "raddl_correction"
    )
  )


# ============================================================
# CLEAN AND APPLY MANUAL CORRECTIONS
# ============================================================

manual_corrections <- read.csv(
  cfg$manual_corrections$location
)

# Make a copy of corrected metadata
phylo_meta_corrected2 <- phylo_meta_corrected

phylo_meta_corrected2 %>%
  group_by(Source) %>%
  summarise(
    records = n(),
    with_date = sum(!is.na(Preferred_date) & Preferred_date != ""),
    without_date = sum(is.na(Preferred_date) | Preferred_date == ""),
    percentage_with_date = round(100 * with_date / records, 1),
    .groups = "drop"
  ) %>%
  print()

key_cols2 <- c(
  "Barangay",
  "Municipality",
  "Province",
  "Region"
)


# -----------------------------
# Apply manual corrections
# -----------------------------

for (col in key_cols2) {
  
  new_vals <- manual_corrections[[col]][
    match(
      phylo_meta_corrected2$Sample_ID,
      manual_corrections$Sample_ID
    )
  ]
  
  replace_idx <- !is.na(new_vals) & new_vals != ""
  
  phylo_meta_corrected2[[col]][replace_idx] <-
    new_vals[replace_idx]
}


# -----------------------------
# Update Source for changed manual correction rows
# -----------------------------

changed_rows <- vapply(
  seq_len(nrow(phylo_meta_corrected2)),
  function(i) {
    
    sid <- phylo_meta_corrected2$Sample_ID[i]
    
    if (is.na(sid) ||
        !sid %in% manual_corrections$Sample_ID) {
      return(FALSE)
    }
    
    any(vapply(
      key_cols2,
      function(col) {
        value_changed(
          phylo_meta_corrected[i, col],
          phylo_meta_corrected2[i, col]
        )
      },
      logical(1)
    ))
  },
  logical(1)
)

phylo_meta_corrected2$Source[changed_rows] <-
  ifelse(
    grepl(
      "manual_correction",
      phylo_meta_corrected2$Source[changed_rows],
      ignore.case = TRUE
    ),
    phylo_meta_corrected2$Source[changed_rows],
    paste0(
      phylo_meta_corrected2$Source[changed_rows],
      ifelse(
        is.na(phylo_meta_corrected2$Source[changed_rows]) |
          phylo_meta_corrected2$Source[changed_rows] == "",
        "",
        "; "
      ),
      "manual_correction"
    )
  )


# ============================================================
# FINAL MANUAL FIXES
# ============================================================


# -----------------------------
# Manual correction: Province -> NA for specific sample
# -----------------------------

phylo_meta_corrected2$Province[
  phylo_meta_corrected2$Sample_ID == "R4B-2019-5816"
] <- NA_character_

# Mark as manual correction in Source
idx <- phylo_meta_corrected2$Sample_ID == "R4B-2019-5816"

phylo_meta_corrected2$Source[idx] <-
  ifelse(
    grepl(
      "manual_correction",
      phylo_meta_corrected2$Source[idx],
      ignore.case = TRUE
    ),
    phylo_meta_corrected2$Source[idx],
    paste0(
      phylo_meta_corrected2$Source[idx],
      ifelse(
        is.na(phylo_meta_corrected2$Source[idx]) |
          phylo_meta_corrected2$Source[idx] == "",
        "",
        "; "
      ),
      "manual_correction"
    )
  )


# -----------------------------
# Manual date entries for Zhang paper (RADDL cases)
# -----------------------------

phylo_meta_corrected2$Preferred_date[
  phylo_meta_corrected2$Sample_ID == "R2-2019-7465"
] <- "01-Jan-2019"

phylo_meta_corrected2$Preferred_date[
  phylo_meta_corrected2$Sample_ID == "R4B-2022-00011"
] <- "01-Jan-2022"

phylo_meta_corrected2$Preferred_date[
  phylo_meta_corrected2$Sample_ID == "Z-25-058"
] <- "10-Aug-2025"


# Identify rows just changed
changed_rows <- phylo_meta_corrected2$Sample_ID %in% c(
  "R2-2019-7465",
  "R4B-2022-00011",
  "Z-25-058"
)

# Append manual_correction to Source
phylo_meta_corrected2$Source[changed_rows] <-
  ifelse(
    grepl(
      "manual_correction",
      phylo_meta_corrected2$Source[changed_rows],
      ignore.case = TRUE
    ),
    phylo_meta_corrected2$Source[changed_rows],
    paste0(
      phylo_meta_corrected2$Source[changed_rows],
      ifelse(
        is.na(phylo_meta_corrected2$Source[changed_rows]) |
          phylo_meta_corrected2$Source[changed_rows] == "",
        "",
        "; "
      ),
      "manual_correction"
    )
  )

# Record date sources
phylo_meta_corrected2$Date_source[
  phylo_meta_corrected2$Sample_ID %in% c(
    "R2-2019-7465",
    "R4B-2022-00011"
  )
] <- "year_from_sample_id"

phylo_meta_corrected2$Date_source[
  phylo_meta_corrected2$Sample_ID == "Z-25-058"
] <- "manual_entry"


# -----------------------------
# Manual date entry for RADDL4B-23-092
# -----------------------------

phylo_meta_corrected2$Preferred_date[
  phylo_meta_corrected2$Sample_ID == "RADDL4B-23-092"
] <- "07-Dec-2023"

phylo_meta_corrected2$Date_source[
  phylo_meta_corrected2$Sample_ID == "RADDL4B-23-092"
] <- "manual_entry"


# ============================================================
# REMOVE TEMPORARY MATCHING COLUMNS
# ============================================================

phylo_meta_corrected <- phylo_meta_corrected %>%
  select(-any_of("Sample_ID_key"))


# ============================================================
# CONVERT PREFERRED_DATE TO EXCEL-SAFE TEXT
# ============================================================

for (df_name in c(
  "phylo_meta",
  "phylo_meta_corrected",
  "phylo_meta_corrected2"
)) {
  
  df <- get(df_name)
  
  if ("Preferred_date" %in% names(df)) {
    
    df <- df %>%
      mutate(
        Preferred_date = ifelse(
          !is.na(Preferred_date) & Preferred_date != "",
          paste0('="', Preferred_date, '"'),
          Preferred_date
        )
      )
  }
  
  assign(df_name, df)
}


# ============================================================
# FILL IN DATE SOURCE
# ============================================================

fill_date_source <- function(df) {
  
  df %>%
    mutate(
      Date_source = case_when(
        is.na(Preferred_date) | Preferred_date == "" ~ NA_character_,
        is.na(Date_source) | Date_source == "" ~ "date_collected",
        TRUE ~ Date_source
      )
    )
}

phylo_meta <- fill_date_source(phylo_meta)

phylo_meta_corrected <- fill_date_source(
  phylo_meta_corrected
)

phylo_meta_corrected2 <- fill_date_source(
  phylo_meta_corrected2
)


# -----------------------------
# Check date sources
# -----------------------------

table(
  phylo_meta_corrected2$Source,
  phylo_meta_corrected2$Date_source,
  useNA = "ifany"
)


# ============================================================
# STANDARDISE HOST COLUMN
# ============================================================

phylo_meta <- standardise_hosts(phylo_meta)

phylo_meta_corrected <- standardise_hosts(
  phylo_meta_corrected
)

phylo_meta_corrected2 <- standardise_hosts(
  phylo_meta_corrected2
)


# ============================================================
# FINAL VALIDATION
# ============================================================


# -----------------------------
# Check workshop accessions
# -----------------------------

workshop_accession_check <- phylo_meta %>%
  filter(Source == "2018_workshop") %>%
  summarise(
    records = n(),
    with_accession = sum(
      !is.na(Accession) & Accession != ""
    ),
    without_accession = sum(
      is.na(Accession) | Accession == ""
    )
  )

print(workshop_accession_check)


# -----------------------------
# Check duplicate Sample_IDs
# -----------------------------

dup_rows <- phylo_meta %>%
  filter(
    !is.na(Sample_ID),
    Sample_ID %in% Sample_ID[
      duplicated(Sample_ID) |
        duplicated(Sample_ID, fromLast = TRUE)
    ]
  ) %>%
  arrange(Sample_ID)

if (nrow(dup_rows) > 0) {
  message("Duplicate Sample_IDs remain. Inspect dup_rows.")
}


# -----------------------------
# Check metadata dimensions
# -----------------------------

dim(phylo_meta)
dim(phylo_meta_corrected)
dim(phylo_meta_corrected2)

head(phylo_meta)


# ============================================================
# WRITE RESULTS TO FILE
# ============================================================

# Create timestamp
timestamp <- format(Sys.time(), "%d%b%y")

records <- nrow(phylo_meta)

# Output paths
outfile <- file.path(
  cfg$outputs$gathered_metadata_dir,
  paste0(
    timestamp,
    cfg$filenames$stage1$file_prefix,
    records,
    ".csv"
  )
)

outfile2 <- file.path(
  cfg$outputs$gathered_metadata_dir,
  paste0(
    timestamp,
    cfg$filenames$stage1$file_prefix,
    records,
    cfg$filenames$stage1$output2
  )
)

outfile3 <- file.path(
  cfg$outputs$final_dir,
  paste0(
    timestamp,
    cfg$filenames$stage1$file_prefix,
    records,
    cfg$filenames$stage1$output3
  )
)

# Write files
write.csv(
  phylo_meta,
  outfile,
  row.names = FALSE
)

write.csv(
  phylo_meta_corrected,
  outfile2,
  row.names = FALSE
)

write.csv(
  phylo_meta_corrected2,
  outfile3,
  row.names = FALSE
)

message("Metadata files successfully written:")
message(outfile)
message(outfile2)
message(outfile3)
