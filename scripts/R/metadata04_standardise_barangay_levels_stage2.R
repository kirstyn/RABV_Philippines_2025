library(dplyr)
library(tidyr)
library(stringr)

cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")

# outputs from first round of barangay standardisation (automated assignments before any manual corrections)
folder <- cfg$outputs$final_dir
files <- list.files(folder, pattern = cfg$filenames$stage3$std_bgy_1_suffix, full.names = TRUE)
# Extract date portion (first 6 characters like 21Jan26)
file_dates <- sub(".*?(\\d{2}[A-Za-z]{3}\\d{2}).*", "\\1", basename(files))
# Convert to actual date
file_dates <- as.Date(file_dates, format = "%d%b%y")
# Choose latest
latest_bgy_file <- files[which.max(file_dates)]
meta_stage1 <- read.csv(
latest_bgy_file,
  stringsAsFactors = FALSE
)

centroids <- read.csv( 
cfg$paths$gis$centroids,
  stringsAsFactors = FALSE
)

barangay_aliases <- read.csv(
cfg$manual_corrections$barangay_aliases,
  stringsAsFactors = FALSE
)

# prepare aliases
barangay_aliases_clean <- barangay_aliases %>%
  mutate(
    raw_name_clean = str_to_lower(raw_name) %>%
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_trim(),
    
    barangay_std_clean = str_to_lower(barangay_std) %>%
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_trim(),
    
    municipality_std = str_trim(municipality_std),
    province_std     = str_trim(province_std)
  )

# apply aliases
meta_stage2 <- meta_stage1 %>%
  left_join(
    barangay_aliases_clean,
    by = c(
      "Barangay"          = "raw_name",
      "Municipality_std" = "municipality_std",
      "Province_std"         = "province_std"
    )
  ) %>%
  mutate(
    Barangay_std_stage2 = if_else(
      !is.na(barangay_std),
      barangay_std,
      Barangay_std_stage1
    ),
    
    Barangay_clean_stage2 = str_to_lower(Barangay_std_stage2) %>%
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_trim()
  )

# rerun centroids clean

centroids_clean <- centroids %>%
  filter(Type == "Village") %>%
  separate(
    Loc_ID,
    into = c("Province_std", "Municipality_std", "Barangay_std"),
    sep = "-", extra = "merge", fill = "right"
  ) %>%
  mutate(
    Barangay_clean = str_to_lower(Barangay_std) %>%
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_trim()
  )

meta_stage2 <- meta_stage2 %>%
  left_join(
    centroids_clean,
    by = c(
      "Province"              = "Province_std",
      "Municipality_std"      = "Municipality_std",
      "Barangay_std_stage2" = "Barangay_clean"
    )
  )

# add provenance flag

meta_stage2 <- meta_stage2 %>%
  mutate(
    geo_standardisation_stage = case_when(
      is.na(Barangay_std_stage1) & !is.na(Barangay_std_stage2) ~ "stage2_alias",
      # existing auto assignments
      !is.na(Barangay_std_stage1) ~ "stage1_auto",
      # fallback
      TRUE ~ "unmatched"
    )
  )

meta_stage2_trimmed <- meta_stage2 %>%
  dplyr::select(
    -Type,
    -Barangay_std,
    -Latitude.y,
    -Longitude.y,
    -Barangay_clean_stage2,
    -barangay_std_clean,
    -raw_name_clean,
    -barangay_std
  ) %>%
  # Reorder bgy 2
  dplyr::relocate(Barangay_std_stage2, .after = Barangay_std_stage1)

out_file_stage4 <- file.path(
  cfg$outputs$final_dir,
  paste0(tools::file_path_sans_ext(basename(latest_stdgeo_file)),
         cfg$filenames$stage4$std_bgy_2_suffix)
)

write.csv(meta_stage2_trimmed, out_file_stage4, row.names = FALSE)


