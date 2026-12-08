library(sf)
library(dplyr)
library(readr)

# ============================================================
# 1. Prepare administrative boundary data
# ============================================================

# The adm1, adm2, adm3 and adm4 shapefiles should already be
# loaded as sf objects.

# Check that the expected fields are present
stopifnot(
  all(c("adm1_name", "adm1_pcode", "center_lat", "center_lon") %in% names(adm1)),
  all(c("adm2_name", "adm2_pcode", "adm1_name", "adm1_pcode",
        "center_lat", "center_lon") %in% names(adm2)),
  all(c("adm3_name", "adm3_pcode", "adm2_name", "adm2_pcode",
        "adm1_name", "adm1_pcode", "center_lat", "center_lon") %in% names(adm3)),
  all(c("adm4_name", "adm4_pcode", "adm3_name", "adm3_pcode",
        "adm2_name", "adm2_pcode", "adm1_name", "adm1_pcode",
        "center_lat", "center_lon") %in% names(adm4))
)


# ============================================================
# Standardise municipality names for metadata matching
# ============================================================

clean_municipality_name <- function(x) {
  
  x <- trimws(x)
  
  # Remove bracketed qualifiers, e.g. (Capital), (Imelda)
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

# ============================================================
# Metropolitan Manila: municipality-to-district lookup
# ============================================================

ncr_district_lookup <- adm3 %>%
  st_drop_geometry() %>%
  filter(adm1_name == "Metropolitan Manila") %>%
  mutate(
    Municipality_clean = clean_municipality_name(adm3_name)
  ) %>%
  select(
    Municipality_clean,
    District = adm2_name,
    District_PCODE = adm2_pcode
  ) %>%
  distinct()

# Inspect the municipality-to-district assignments
ncr_district_lookup %>%
  arrange(District, Municipality_clean)

# 2. Create centroid records for each administrative level
# ============================================================

# ADM1 = Region
centroids_adm1 <- adm1 %>%
  st_drop_geometry() %>%
  transmute(
    Longitude = center_lon,
    Latitude  = center_lat,
    Loc_ID    = adm1_name,
    Type      = "Region",
    ADM1_EN   = adm1_name,
    ADM2_EN   = NA_character_,
    Loc_Code  = adm1_pcode
  )


# ADM2 = Province
# Loc_ID is the province name only, matching the existing
# hierarchical naming convention.
centroids_adm2 <- adm2 %>%
  st_drop_geometry() %>%
  transmute(
    Longitude = center_lon,
    Latitude  = center_lat,
    Loc_ID    = adm2_name,
    Type      = "Province",
    ADM1_EN   = adm1_name,
    ADM2_EN   = adm2_name,
    Loc_Code  = adm2_pcode
  )


# ADM3 = Municipality / City
# Loc_ID follows the province-municipality structure.
# ADM3 = Municipality / City
# Remove bracketed text from municipality names for matching.

# ADM3 = Municipality / City

centroids_adm3 <- adm3 %>%
  st_drop_geometry() %>%
  mutate(
    adm3_name_clean = clean_municipality_name(adm3_name)
  ) %>%
  transmute(
    Longitude = center_lon,
    Latitude = center_lat,
    Loc_ID = paste(adm2_name, clean_municipality_name(adm3_name), sep = "-"),
    Type = "Municipality",
    ADM1_EN = adm1_name,
    ADM2_EN = adm2_name,
    Loc_Code = adm3_pcode,
    Original_Loc_Name = adm3_name
  )

# ADM4 = Barangay
# Retain the legacy Type label "Village", as required by
# the existing automated and manual barangay matching code.
# Loc_ID follows the province-municipality-barangay structure.
# ADM4 = Barangay

centroids_adm4 <- adm4 %>%
  st_drop_geometry() %>%
  mutate(
    adm3_name_clean = clean_municipality_name(adm3_name)
  ) %>%
  transmute(
    Longitude = center_lon,
    Latitude = center_lat,
    Loc_ID = paste(
      adm2_name,
      clean_municipality_name(adm3_name),
      adm4_name,
      sep = "-"
    ),
    Type = "Village",
    ADM1_EN = adm1_name,
    ADM2_EN = adm2_name,
    Loc_Code = adm4_pcode,
    Original_Loc_Name = adm4_name,
    Original_Municipality_Name = adm3_name
  )

# ============================================================
# 3. Combine all administrative levels
# ============================================================

PHL_all_centroids_v2_compatible <- bind_rows(
  centroids_adm1,
  centroids_adm2,
  centroids_adm3,
  centroids_adm4
) %>%
  mutate(
    across(c(Loc_ID, Type, ADM1_EN, ADM2_EN, Loc_Code), as.character)
  )


# ============================================================
# 4. Create province-to-region mapping
# ============================================================

# This preserves the column names expected by the existing
# province-region matching code.

PHL_provinceTo_region_mapping_v2_compatible <- adm2 %>%
  st_drop_geometry() %>%
  transmute(
    ADM2_EN = adm2_name,
    ADM1_EN = adm1_name,
    ADM2_PCODE = adm2_pcode,
    ADM1_PCODE = adm1_pcode
  ) %>%
  distinct()


# ============================================================
# 5. Basic checks
# ============================================================

# Number of records at each administrative level
PHL_all_centroids_v2_compatible %>%
  dplyr::count(Type)

# Check for missing coordinates
PHL_all_centroids_v2_compatible %>%
  summarise(
    missing_longitude = sum(is.na(Longitude)),
    missing_latitude  = sum(is.na(Latitude))
  )

# Check for duplicate hierarchical identifiers within each type
PHL_all_centroids_v2_compatible %>%
  dplyr::count(Type, Loc_ID) %>%
  filter(n > 1)

# Check examples of the hierarchical Loc_ID structure
PHL_all_centroids_v2_compatible %>%
  group_by(Type) %>%
  slice_head(n = 5) %>%
  select(Type, Loc_ID, ADM1_EN, ADM2_EN, Longitude, Latitude)


# ============================================================
# 6. Save compatibility files
# ============================================================

write_csv(
  PHL_all_centroids_v2_compatible,
  "raw_data/gis_data/PHL_all_centroids_v2_compatible.csv"
)

write_csv(
  PHL_provinceTo_region_mapping_v2_compatible,
  "raw_data/gis_data/PHL_provinceTo_region_mapping_v2_compatible.csv"
)


# ============================================================
# 7. Confirmation
# ============================================================

cat(
  "\nCompatibility files created:\n",
  "1. raw_data/gis_data/PHL_all_centroids_v2_compatible.csv\n",
  "2. raw_data/gis_data/PHL_provinceTo_region_mapping_v2_compatible.csv\n"
)
