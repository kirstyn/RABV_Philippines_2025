library(dplyr)
library(tidyr)
library(stringr)

cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")
source(cfg$scripts$metadata_functions)


# -------------------------------
# 1. Load data
# -------------------------------

# Gathered metadata file to add geo standardisations to
folder <- cfg$outputs$final_dir
files <- list.files(folder, pattern = cfg$filenames$stage2$stdgeo_suffix, full.names = TRUE)
# Extract date portion (first 6 characters like 21Jan26)
file_dates <- sub(".*?(\\d{2}[A-Za-z]{3}\\d{2}).*", "\\1", basename(files))
# Convert to actual date
file_dates <- as.Date(file_dates, format = "%d%b%y")
# Choose latest
latest_stdgeo_file <- files[which.max(file_dates)]

meta <- read.csv(
  latest_stdgeo_file,
  stringsAsFactors = FALSE
)

centroids <- read.csv(cfg$paths$gis$centroids)

# -------------------------------
# 2. Clean metadata for matching
# -------------------------------
meta_fixed <- meta %>%
  mutate(Municipality_orig = Municipality_std) %>% # keep original
  separate(
    Municipality_std,
    into = c("Province_from_meta", "Municipality_from_meta"),
    sep = "-", extra = "merge", fill = "right"
  ) %>%
  mutate(
    Province_from_meta = str_trim(Province_from_meta),
    Municipality_from_meta = str_trim(Municipality_from_meta),
    # Clean barangay for matching
    Barangay_clean = str_to_lower(Barangay) %>%
      # Remove anything in parentheses including the parentheses
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_replace_all("barangay 1", "barangay i") %>%
      str_replace_all("barangay 2", "barangay ii") %>%
      str_replace_all("barangay 3", "barangay iii") %>%
      str_trim(),
    
    # -------------------------------
    # Special case: Puan in Davao City
    # -------------------------------
    is_puan = coalesce(
      Barangay_clean == "puan" &
        str_to_lower(Municipality_from_meta) == "davao city",
      FALSE
    ),
    Latitude  = if_else(is_puan, 7.051715187080398,  as.numeric(Latitude)),
    Longitude = if_else(is_puan, 125.53981360550348, as.numeric(Longitude))
)

# -------------------------------
# 3. Clean centroids for matching
# -------------------------------
centroids_clean <- centroids %>%
  filter(Type == "Village") %>% # only villages
  # Split Loc_ID into Province, Municipality, Barangay
  separate(Loc_ID,
           into = c("Province_std", "Municipality_std", "Barangay_std"),
           sep = "-", extra = "merge", fill = "right") %>%
  mutate(
    Province_std = str_trim(Province_std),
    Municipality_std = str_trim(Municipality_std),
    Barangay_std = str_trim(Barangay_std),
    # create a cleaned lowercase version for matching
    Barangay_clean = str_to_lower(Barangay_std) %>%
      str_remove("\\s*\\([^\\)]+\\)") %>%
      str_replace_all("-", " ") %>%
      str_replace_all("  ", " ") %>%
      str_trim()
  )
# -------------------------------
# 4. Join metadata to centroids
# -------------------------------
# drop barangay names that point to more than one centroid
centroids_clean <- centroids_clean %>%
  distinct() %>%
  group_by(Barangay_clean, Municipality_std, Province_std) %>%
  filter(n() == 1) %>%
  ungroup()

meta_linked <- meta_fixed %>%
  left_join(
    centroids_clean,
    by = c(
      "Barangay_clean" = "Barangay_clean",
      "Municipality_from_meta" = "Municipality_std",
      "Province_from_meta" = "Province_std"
    ),
    relationship = "many-to-one"
  )

stopifnot(nrow(meta_linked) == nrow(meta_fixed))
# -------------------------------
# 5. Separate matched and unmatched rows
# -------------------------------
matched   <- meta_linked %>% filter(!is.na(Longitude.y))
unmatched <- meta_linked %>% filter(is.na(Longitude.y))

dim(matched); dim(unmatched)

# -------------------------------
# 6. Create alias table from unmatched
# -------------------------------
barangay_aliases <- unmatched %>%
  dplyr::select(
    raw_name = Barangay,
    municipality_std = Municipality_orig,
    province_std = Province
  ) %>%
  # Remove rows where barangay is NA, blank, or just "-"
  filter(!is.na(raw_name) & !raw_name %in% c("", "-")) %>%
  distinct() %>%
  mutate(barangay_std = NA) %>%
  dplyr::select(raw_name, barangay_std, municipality_std, province_std)

write.csv(
  barangay_aliases,
  cfg$manual_corrections$barangay_template,
  row.names = FALSE
)

# -------------------------------
# 7. Create standardized barangay lookup table
# -------------------------------
barangay_lookup_final <- matched %>%
  dplyr::select(
    Province_from_meta, Municipality_from_meta, Barangay_clean, Longitude.y, Latitude.y
  ) %>%
  distinct() %>%
  arrange(Province_from_meta, Municipality_from_meta, Barangay_clean) %>%
  mutate(
    Province_from_meta = str_to_title(Province_from_meta),
    Municipality_from_meta = str_to_title(Municipality_from_meta),
    Barangay_clean = str_to_title(Barangay_clean),
    Barangay_std = paste(Province_from_meta, Municipality_from_meta, Barangay_clean, sep = "-"),
    Barangay_centroid_long = Longitude.y,
    Barangay_centroid_lat  = Latitude.y
  ) %>%
  dplyr::select(
    Province_from_meta, Municipality_from_meta, Barangay_clean,
    Barangay_std, Barangay_centroid_long, Barangay_centroid_lat
  )

write.csv(
  barangay_lookup_final,
  cfg$outputs$barangay_lookup,
  row.names = FALSE
)

# -------------------------------
# 8. Update original metadata with new columns
# -------------------------------
meta_updated <- meta_linked %>%
  dplyr::select(
    -is_puan,
    -Province_from_meta,
    -Municipality_from_meta,
    -Barangay_clean,
    -Type
  ) %>%
  dplyr::rename(
    Latitude = Latitude.x,
    Longitude = Longitude.x,
    Barangay_centroid_long = Longitude.y,
    Barangay_centroid_lat  = Latitude.y,
    Municipality_std = Municipality_orig,
    Barangay_std_stage1= Barangay_std
  ) %>%
  # Reorder so Municipality_std is right after Municipality
  dplyr::relocate(Municipality_std, .after = Municipality)%>%
  # Reorder so Barangay_std is right after Barangay
  dplyr::relocate(Barangay_std_stage1, .after = Barangay)

head(meta_updated)

# add provenance flag

meta_updated <- meta_updated %>%
  mutate(
    geo_standardisation_stage = case_when(
      !is.na(Barangay_std_stage1) ~ "stage1_auto",
      TRUE ~ "unmatched"
    )
  )

# write.csv(
#   meta_updated,
#   "processed_data/processed_metadata/gathered_metadata/final/21Jan26_gathered_metadata_n811_raddl_and_manual_Corrected_stdGeo_stdBgy.csv",
#   row.names = FALSE
# )


out_file_stage3 <- file.path(
  cfg$outputs$final_dir,
  paste0(tools::file_path_sans_ext(basename(latest_stdgeo_file)),
         cfg$filenames$stage3$std_bgy_1_suffix)
)

write.csv(meta_updated, out_file_stage3, row.names = FALSE)
