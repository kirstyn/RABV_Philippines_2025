
# ============================================================
# Tidy location data in Philippines metadata
# Stage 1: Geographic standardisation
# ============================================================

library(dplyr)
library(stringdist)
library(stringr)
library(tidyr)
library(sf)

cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")
source(cfg$scripts$metadata_functions)

# ============================================================
# 1. Load input files
# ============================================================

# Province-to-region mapping
map_province <- read.csv(cfg$paths$gis$province_region_map)

# Administrative centroids
adm <- read.csv(cfg$paths$gis$centroids)

# Region data
phl_region_simp <- readRDS("processed_data/gis_data/phl_region_simp.rds")

# Latest gathered metadata file
folder <- cfg$outputs$final_dir

files <- list.files(
  folder,
  pattern = "gathered_metadata_.*_raddl_and_manual_Corrected*\\.csv$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No gathered metadata files found. Check cfg$outputs$final_dir and the file pattern.")
}

# Extract date portion
file_dates <- sub(
  ".*?(\\d{2}[A-Za-z]{3}\\d{2}).*",
  "\\1",
  basename(files)
)

file_dates <- as.Date(file_dates, format = "%d%b%y")

if (all(is.na(file_dates))) {
  stop("Could not extract dates from the gathered metadata filenames.")
}

# Choose latest file
latest_file <- files[which.max(file_dates)]

message("Using input file: ", latest_file)

data_all <- read.csv(latest_file)

# Clean double white spaces in character columns
data_all <- data_all %>%
  mutate(across(where(is.character), clean_ws))

map_province <- map_province %>%
  mutate(across(where(is.character), clean_ws))

adm <- adm %>%
  mutate(across(where(is.character), clean_ws))


# ============================================================
# 2. Standardise municipality names for matching
# ============================================================

# Remove bracketed qualifiers and harmonise City of X / X City.
#
# Examples:
# City of Calapan (Capital) -> Calapan City
# Calapan City             -> Calapan City
# Santa Maria (Imelda)     -> Santa Maria
# Boac (Capital)           -> Boac

clean_municipality_name <- function(x) {
  
  x <- as.character(x)
  x <- trimws(x)
  
  # Remove bracketed qualifiers
  x <- gsub("\\s*\\([^)]*\\)", "", x)
  
  x <- trimws(x)
  
  # Convert "City of Calapan" to "Calapan City"
  x <- sub(
    "^City of\\s+(.+)$",
    "\\1 City",
    x,
    ignore.case = TRUE
  )
  
  trimws(x)
}


# Create a matching key for NCR municipalities.
#
# This deliberately removes:
# - "City of" prefixes
# - "City" suffixes
# - spaces and punctuation
# - encoding differences affecting ñ
#
# It also handles the known alternative spelling
# Kalookan -> Caloocan.

normalise_municipality_key <- function(x) {
  
  x <- as.character(x)
  
  # Correct source-file encoding variants
  x <- stringr::str_replace_all(
    x,
    stringr::fixed("√±"),
    "n"
  )
  
  x <- stringr::str_replace_all(
    x,
    stringr::fixed("ñ"),
    "n"
  )
  
  x <- stringr::str_replace_all(
    x,
    stringr::fixed("Ñ"),
    "n"
  )
  
  x <- stringr::str_to_lower(x)
  x <- stringr::str_trim(x)
  
  # Remove bracketed qualifiers
  x <- stringr::str_remove(
    x,
    "\\s*\\([^)]*\\)$"
  )
  
  # Remove common city naming variations
  x <- stringr::str_remove(
    x,
    "^city of\\s*"
  )
  
  x <- stringr::str_remove(
    x,
    "\\s+city$"
  )
  
  # Remove spaces and punctuation
  x <- stringr::str_replace_all(
    x,
    "[^a-z0-9]",
    ""
  )
  
  # Known alternative spelling
  x <- dplyr::recode(
    x,
    "kalookan" = "caloocan",
    .default = x
  )
  
  x
}


# ============================================================
# 3. Create NCR municipality-to-district lookup
#    Directly from the administrative centroid data
# ============================================================

# Extract NCR municipality records from the centroid file.
# The municipality name is the final component of Loc_ID.
#
# Example:
# Metropolitan Manila Fourth District-Makati City
#   -> Makati City
#
# The district is stored in ADM2_EN.

ncr_centroids <- adm %>%
  filter(
    Type == "Municipality",
    str_detect(
      ADM1_EN,
      regex(
        "National Capital Region|Metropolitan Manila",
        ignore_case = TRUE
      )
    )
  ) %>%
  mutate(
    Municipality_canonical = str_extract(
      Loc_ID,
      "[^-]+$"
    ),
    District_canonical = ADM2_EN
  )

if (nrow(ncr_centroids) == 0) {
  stop(
    "NCR municipality records were not found in adm. ",
    "Check the Type and ADM1_EN fields."
  )
}


# Build lookup entries using both:
# 1. The canonical municipality name from Loc_ID
# 2. Original_Loc_Name from the centroid file
#
# This allows matching against alternative source naming
# conventions, including City of X and encoding variants.

ncr_lookup_raw <- bind_rows(
  
  ncr_centroids %>%
    transmute(
      Municipality_key = normalise_municipality_key(
        Municipality_canonical
      ),
      Municipality_canonical,
      District_canonical,
      Loc_ID
    ),
  
  ncr_centroids %>%
    filter(
      !is.na(Original_Loc_Name),
      Original_Loc_Name != ""
    ) %>%
    transmute(
      Municipality_key = normalise_municipality_key(
        Original_Loc_Name
      ),
      Municipality_canonical,
      District_canonical,
      Loc_ID
    )
  
) %>%
  filter(
    !is.na(Municipality_key),
    Municipality_key != ""
  )


# Check whether any matching key maps to more than one
# canonical municipality. Stop rather than silently choosing
# an ambiguous match.

ncr_duplicate_keys <- ncr_lookup_raw %>%
  group_by(Municipality_key) %>%
  summarise(
    n_municipalities = n_distinct(Loc_ID),
    municipalities = paste(
      unique(Loc_ID),
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  filter(n_municipalities > 1)

if (nrow(ncr_duplicate_keys) > 0) {
  
  print(ncr_duplicate_keys)
  
  stop(
    "Some NCR municipality matching keys map to multiple ",
    "canonical municipalities. Resolve these before proceeding."
  )
}


# Remove duplicate aliases for the same municipality
ncr_lookup <- ncr_lookup_raw %>%
  distinct(
    Municipality_key,
    .keep_all = TRUE
  ) %>%
  select(
    Municipality_key,
    Municipality_canonical,
    District_canonical
  )


# Check lookup
message("NCR municipality lookup:")
print(ncr_lookup)

message(
  "Number of NCR municipalities in lookup: ",
  nrow(ncr_lookup)
)


# ============================================================
# 4. Identify NCR records and assign the correct district
#    BEFORE geographic standardisation
# ============================================================

# Identify NCR records using the original Region or Province.
# Only these records are matched against the NCR lookup.

data_all <- data_all %>%
  mutate(
    Is_NCR = str_detect(
      coalesce(Region, ""),
      regex(
        "Metropolitan Manila|Metro Manila|National Capital Region|\\bNCR\\b",
        ignore_case = TRUE
      )
    ) |
      str_detect(
        coalesce(Province, ""),
        regex(
          "Metropolitan Manila|Metro Manila|National Capital Region|\\bNCR\\b",
          ignore_case = TRUE
        )
      ),
    
    # Generate a matching key from the original municipality
    NCR_Municipality_key = if_else(
      Is_NCR,
      normalise_municipality_key(Municipality),
      NA_character_
    )
  ) %>%
  left_join(
    ncr_lookup,
    by = c("NCR_Municipality_key" = "Municipality_key")
  ) %>%
  mutate(
    
    # Record whether the municipality was successfully matched
    NCR_District_matched = Is_NCR &
      !is.na(District_canonical),
    
    # Replace the municipality with the canonical centroid name
    # for successfully matched NCR records
    Municipality = if_else(
      NCR_District_matched,
      Municipality_canonical,
      Municipality
    ),
    
    # Set the raw region to the exact name used in the centroid file
    Region = if_else(
      Is_NCR,
      "Metropolitan Manila",
      Region
    ),
    
    # Assign the correct district as Province.
    # For unmatched NCR records, set Province to NA rather than
    # allowing a generic Metropolitan Manila value to be
    # incorrectly matched to another administrative area.
    Province = case_when(
      NCR_District_matched ~ District_canonical,
      Is_NCR ~ NA_character_,
      TRUE ~ Province
    )
  ) %>%
  select(
    -NCR_Municipality_key,
    -Municipality_canonical,
    -District_canonical
  )


# Check NCR records that did not match a district
ncr_unmatched <- data_all %>%
  filter(
    Is_NCR,
    !NCR_District_matched
  ) %>%
  distinct(
    Region,
    Province,
    Municipality
  )

if (nrow(ncr_unmatched) > 0) {
  
  message(
    "WARNING: The following NCR records could not be assigned a district:"
  )
  
  print(ncr_unmatched)
  
} else {
  
  message("All identified NCR municipalities were assigned a district.")
  
}


# Inspect successful NCR assignments
message("NCR municipality-to-district assignments:")

data_all %>%
  filter(
    Is_NCR,
    NCR_District_matched
  ) %>%
  distinct(
    Municipality,
    Province
  ) %>%
  arrange(
    Province,
    Municipality
  ) %>%
  print()


# ============================================================
# 5. Manual fixes for unusual data instances
# ============================================================
data_all <- data_all %>%
  mutate(
    Province = as.character(Province),
    Province = if_else(
      str_to_lower(str_trim(Province)) == "north cotabato",
      "Cotabato (North Cotabato)", Province, missing = Province
    ),
    # repair mis-encoded ñ, then build lowercase keys
    Municipality = str_trim(str_replace_all(as.character(Municipality), fixed("√±"), "ñ")),
    m = str_to_lower(Municipality),
    p = str_to_lower(str_trim(coalesce(Province, ""))),
    
    Municipality = case_when(
      # names found in more than one province
      m == "san francisco" & p == "cavite"          ~ "General Trias City",
      m == "tanauan"       & p == "batangas"        ~ "Tanauan City",
      m == "san carlos"    & p %in% c("pangasinan", "negros occidental") ~ "San Carlos City",
      m == "santiago"      & p == "isabela"         ~ "Santiago City",
      m %in% c("samal city", "igacos") | (m == "samal" & p == "davao del norte") ~
        "Island Garden City of Samal",
      m %in% c("general trias", "general trias-", "gen. trias") ~ "General Trias City",
      m == "butuan"          ~ "Butuan City",
      m == "imus"            ~ "Imus City",
      m == "bacoor"          ~ "Bacoor City",
      m == "vicenzo sagun"   ~ "Vincenzo A. Sagun",
      m == "mabalacat"       ~ "Mabalacat City",
      m == "tabaco"          ~ "Tabaco City",
      m == "calbayog"        ~ "Calbayog City",
      m == "malaybalay"      ~ "Malaybalay City",
      m == "city of maasin"  ~ "Maasin City",
      m == "san pedro"  ~ "San Pedro City",
      m %in% c("tacurong", "city of tacurong") ~ "Tacurong City",
      m == "panabo"          ~ "Panabo City",
      m == "tagum"           ~ "Tagum City",
      m == "davao"           ~ "Davao City",
      m == "digos"           ~ "Digos City",
      m == "iligan"          ~ "Iligan City",
      m == "caloocan city"   ~ "Caloocan City",
      m == "taguig city"     ~ "Taguig City",
      m == "lucena"          ~ "Lucena City",
      m %in% c("binan", "biñan") ~ "Biñan City",
      m == "ligao"           ~ "Ligao City",
      m == "calamba"         ~ "Calamba City",
      m == "tayabas"         ~ "Tayabas City",
      m == "lipa"            ~ "Lipa City",
      m == "cabuyao"         ~ "Cabuyao City",
      m == "dasmariñas"      ~ "Dasmariñas City",
      m == "sta. rosa city"  ~ "Santa Rosa City",
      m == "el salvador"     ~ "El Salvador City",
      m == "general mariano alvarez" ~ "Gen. Mariano Alvarez",
      m == "samal city" ~ "Island Garden City of Samal",
      m %in% c("santo tomas", "sto. tomas") & p == "batangas" ~ "Sto. Tomas City",
      m == "compostela valley" ~ "Compostela",
      m == "unknown"         ~ NA_character_,
      TRUE ~ Municipality
    ),
    
    # sample-specific fix
    Province = if_else(Sample_ID == "R11-21-61", "North Cotabato",
                       Province, missing = Province),
    # Zamboanga City
    Province = if_else(str_to_lower(Municipality) == "zamboanga city",
                       "Zamboanga del Sur", Province, missing = Province)
  ) %>%
  select(-m, -p)
# ============================================================
# 6. Ensure NCR region labels are consistent
# ============================================================

# Do not reset NCR Province to "Metropolitan Manila" here.
# The Province column contains the specific NCR district for
# successfully matched records.

data_all <- data_all %>%
  mutate(
    
    # Standardise case for specific provinces
    Province = if_else(
      Province %in% c(
        "Sultan kudarat",
        "South cotabato",
        "Misamis oriental",
        "La union",
        "Ilocos sur"
      ),
      str_to_title(Province),
      Province
    ),
    
    # Ensure NCR retains the exact raw region name
    Region = if_else(
      Is_NCR,
      "Metropolitan Manila",
      Region
    )
  )


# ============================================================
# 7. Fill missing regions using province-to-region mapping
# ============================================================

na_region_idx <- which(is.na(data_all$Region))

if (length(na_region_idx) > 0) {
  
  data_all$Region[na_region_idx] <- map_province$ADM1_EN[
    match(
      tolower(trimws(data_all$Province[na_region_idx])),
      tolower(trimws(map_province$ADM2_EN))
    )
  ]
  
}


# Check which provinces still have missing Region
remaining_unmatched <- data_all %>%
  filter(is.na(Region)) %>%
  distinct(Province)

print(remaining_unmatched)


# ============================================================
# 8. Standardise regions
# ============================================================

# Initialise Region_std
data_all$Region_std <- NA_character_

# Apply fuzzy standardisation ONLY to non-NCR records
non_ncr <- which(!data_all$Is_NCR)

data_all$Region_std[non_ncr] <- standardise_region(
  data_all$Region[non_ncr],
  adm
)

# Explicitly retain NCR assignment
data_all$Region_std[data_all$Is_NCR] <- "National Capital Region (NCR)"


# Check unmatched regions
table(is.na(data_all$Region_std))

unmatched_regions <- data_all %>%
  filter(is.na(Region_std)) %>%
  select(Province, Region, Region_std, everything())

print(unique(unmatched_regions$Province))

# Inspect first 50 results
head(data_all$Region_std, 50)


# Check NCR assignments
data_all %>%
  filter(Is_NCR) %>%
  distinct(
    Region,
    Province,
    Municipality,
    Region_std,
    NCR_District_matched
  ) %>%
  arrange(
    Province,
    Municipality
  ) %>%
  print()

# ============================================================
# Correct known locality / subdivision entries
# ============================================================

data_all <- data_all %>%
  mutate(
    
    # Tierra Nevada is a subdivision in Barangay San Francisco,
    # General Trias, Cavite
    Barangay = if_else(
      Sample_ID == "Z-07-07",
      "San Francisco",
      Barangay
    ),
    
    Municipality = if_else(
      Sample_ID == "Z-07-07",
      "General Trias City",
      Municipality
    ),
    
    # Tejero, General Trias
    Barangay = if_else(
      Sample_ID %in% c("Z-98-1061", "Z-98-823"),
      "Tejero",
      Barangay
    ),
    
    Municipality = if_else(
      Sample_ID %in% c("Z-98-1061", "Z-98-823"),
      "General Trias City",
      Municipality
    ),
    
    # Parklane, San Francisco, General Trias
    Barangay = if_else(
      Sample_ID == "Z-14-136",
      "San Francisco",
      Barangay
    ),
    
    Municipality = if_else(
      Sample_ID == "Z-14-136",
      "General Trias City",
      Municipality
    )
  )
# ============================================================
# 9. Standardise provinces and municipalities
# ============================================================

data_std <- hierarchical_standardise_adm_simple(
  data_all,
  adm
)

data_std <- data_std %>%
  mutate(
    Province_std = case_when(
      str_to_lower(str_trim(Province)) %in%
        c("north cotabato", "cotabato (north cotabato)") ~
        "Cotabato (North Cotabato)",
      
      str_to_lower(str_trim(Province)) %in%
        c("south cotabato", "cotabato (south cotabato)") ~
        "South Cotabato",
      
      TRUE ~ Province_std
    )
  )

# For unmatched NCR records, explicitly prevent the
# hierarchical standardisation function from assigning a
# potentially incorrect province or municipality.
#
# These records can be reviewed and resolved separately.

data_std <- data_std %>%
  mutate(
    Province_std = if_else(
      Is_NCR & !NCR_District_matched,
      NA_character_,
      Province_std
    ),
    
    Municipality_std = if_else(
      Is_NCR & !NCR_District_matched,
      NA_character_,
      Municipality_std
    )
  )


# ============================================================
# 10. Reorder columns
# ============================================================

cols_order <- unlist(lapply(names(data_std), function(col) {
  
  if (grepl("_std$", col)) return(NULL)
  
  c(
    col,
    paste0(col, "_std")[
      paste0(col, "_std") %in% names(data_std)
    ]
  )
}))

# Ensure no columns are lost
cols_order <- unique(
  c(
    cols_order,
    names(data_std)[!names(data_std) %in% cols_order]
  )
)

data_std <- data_std[, cols_order]


# ============================================================
# 11. Correct specific Region_std entries
# ============================================================

data_std <- data_std %>%
  mutate(
    Region_std = case_when(
      Region_std == "Southwestern Tagalog Region" ~ "Mimaropa Region",
      Region_std == "Calabarzon (IV-A)" ~ "Region IV-A (Calabarzon)",
      TRUE ~ Region_std
    )
  )

length(unique(data_std$Region_std))


# ============================================================
# 12. Assign Major Island Group
# ============================================================

data_std <- data_std %>%
  mutate(
    Major_Island = case_when(
      
      Region_std %in% c(
        "Region I (Ilocos Region)",
        "Region II (Cagayan Valley)",
        "Region III (Central Luzon)",
        "Region IV-A (Calabarzon)",
        "Mimaropa Region",
        "National Capital Region (NCR)",
        "Cordillera Administrative Region (CAR)",
        "Region V (Bicol Region)"
      ) ~ "Luzon",
      
      Region_std %in% c(
        "Region VI (Western Visayas)",
        "Region VII (Central Visayas)",
        "Region VIII (Eastern Visayas)"
      ) ~ "Visayas",
      
      Region_std %in% c(
        "Region IX (Zamboanga Peninsula)",
        "Region X (Northern Mindanao)",
        "Region XI (Davao Region)",
        "Region XII (Soccsksargen)",
        "Region XIII (Caraga)",
        "Bangsamoro Autonomous Region In Muslim Mindanao (BARMM)"
      ) ~ "Mindanao",
      
      TRUE ~ NA_character_
    )
  )


# ============================================================
# 13. Inspect standardised administrative names
# ============================================================

head(
  data_std[, grep("Province|Municipality", names(data_std))]
)


# ============================================================
# 14. Add abbreviated region names
# ============================================================

region_lookup <- phl_region_simp %>%
  st_drop_geometry() %>%
  distinct(ADM1_EN) %>%
  mutate(
    Region_short = str_extract(ADM1_EN, "\\((.*?)\\)") %>%
      str_remove_all("[()]"),
    
    Region_short = ifelse(
      is.na(Region_short),
      case_when(
        ADM1_EN == "Mimaropa Region" ~ "Mimaropa",
        TRUE ~ gsub(" Region", "", ADM1_EN)
      ),
      Region_short
    )
  )

data_std <- data_std %>%
  left_join(
    region_lookup,
    by = c("Region_std" = "ADM1_EN")
  ) %>%
  mutate(
    Region_short = ifelse(
      is.na(Region_short),
      Region_std,
      Region_short
    )
  )


# Remove temporary NCR flags
data_std <- data_std %>%
  select(
    -any_of(c("Is_NCR", "NCR_District_matched"))
  )


# ============================================================
# 15. Save standardised data
# ============================================================

out_file_stage2 <- file.path(
  cfg$outputs$final_dir,
  paste0(
    tools::file_path_sans_ext(basename(latest_file)),
    cfg$filenames$stage2$stdgeo_suffix
  )
)

write.csv(
  data_std,
  out_file_stage2,
  row.names = FALSE
)

cat(
  "\nStage 1 geographic standardisation complete.\n",
  "Output: ", out_file_stage2, "\n"
)
