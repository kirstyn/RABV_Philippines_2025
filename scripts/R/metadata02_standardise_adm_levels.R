# Tidy location data in Philippines metadata
library(dplyr)
library(stringdist)
library(stringr)
library(tidyr)
library(sf)

cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")
source(cfg$scripts$metadata_functions)

# Input data files
# Province to region mapping data:
map_province=read.csv(cfg$paths$gis$province_region_map)

# Pull in adm centroids (generated prev by speedier, with adm1 added by kb) and use as reference table
adm <- read.csv(cfg$paths$gis$centroids)

# region data
phl_region_simp <- readRDS("processed_data/gis_data/phl_region_simp.rds")


# Gathered metadata file to add geo standardisations to
folder <- cfg$outputs$final_dir
files <- list.files(folder, pattern = "gathered_metadata_.*_raddl_and_manual_Corrected*\\.csv$", full.names = TRUE)
# Extract date portion (first 6 characters like 21Jan26)
file_dates <- sub(".*?(\\d{2}[A-Za-z]{3}\\d{2}).*", "\\1", basename(files))
# Convert to actual date
file_dates <- as.Date(file_dates, format = "%d%b%y")
# Choose latest
latest_file <- files[which.max(file_dates)]

#input_file="processed_data/processed_metadata/gathered_metadata/final/21Jan26_gathered_metadata_n811_raddl_and_manual_Corrected.csv"

data_all=read.csv(latest_file)

# remove double white spaces in data
data_all <- data_all %>%
  mutate(across(where(is.character), clean_ws))
map_province <- map_province %>%
  mutate(across(where(is.character), clean_ws))
adm <- adm %>%
  mutate(across(where(is.character), clean_ws))

# Notes: barangays are named "village" in centroid file, municipality and village entries are hierarchical (contain province-municipality-village)


# First, make corrections related to Metro Manila/NCR
# Technically metro manila has no provinces, but keeping Metropolitan Manila as province label 
data_all <- data_all %>%
  mutate(
    # Standardise Manila variants
    Province = if_else(
      Province %in% c("Metro Manila", "Metropolitan Manila"),
      "Metropolitan Manila",
      Province
    ),
    # Fix case for specific provinces
    Province = if_else(
      Province %in% c("Sultan kudarat", "South cotabato","Misamis oriental","La union","Ilocos sur"),
      str_to_title(Province),
      Province
    ),
    # Add NCR region label for Metropolitan Manila
    Region = if_else(
      Province == "Metropolitan Manila",
      "National Capital Region (NCR)",
      Region
    )
  )

# ---- Manual fixes for unusual data instances ----
data_all <- data_all %>%
  mutate(
    Province = as.character(Province),  # ensure character (prevents factor/NA coercion)
    Municipality = as.character(Municipality),
    
    # ---- City correctios ----
    Municipality = case_when(
      str_trim(str_to_lower(Municipality)) == "butuan" ~ "Butuan City",
      str_trim(str_to_lower(Municipality)) == "tabaco" ~ "Tabaco City",
      str_trim(str_to_lower(Municipality)) == "calbayog" ~ "Calbayog City",
      str_trim(str_to_lower(Municipality)) == "malaybalay" ~ "Malaybalay City",
      str_trim(str_to_lower(Municipality)) == "city of maasin" ~ "Maasin City",
      str_trim(str_to_lower(Municipality)) == "tacurong" ~ "Tacurong City",
      str_trim(str_to_lower(Municipality)) == "city of tacurong" ~ "Tacurong City",
      str_trim(str_to_lower(Municipality)) == "tanauan" ~ "Tanauan City",
      str_trim(str_to_lower(Municipality)) == "igacos" ~ "Samal City",
      str_trim(str_to_lower(Municipality)) == "samal" ~ "Samal City",
      str_trim(str_to_lower(Municipality)) == "panabo" ~ "Panabo City",
      str_trim(str_to_lower(Municipality)) == "tagum" ~ "Tagum City",
      str_trim(str_to_lower(Municipality)) == "davao" ~ "Davao City",
      str_trim(str_to_lower(Municipality)) == "digos" ~ "Digos City",
      str_trim(str_to_lower(Municipality)) == "santiago" ~ "Santiago City",
      str_trim(str_to_lower(Municipality)) == "iligan" ~ "Iligan City",
      str_trim(str_to_lower(Municipality)) == "caloocan city" ~ "Kalookan City",
      str_trim(str_to_lower(Municipality)) == "taguig city" ~ "Taguig",
      str_trim(str_to_lower(Municipality)) == "lucena" ~ "Lucena City",
      str_trim(str_to_lower(Municipality)) == "binan" ~ "Biñan",
      str_trim(str_to_lower(Municipality)) == "ligao" ~ "Ligao City",
      str_trim(str_to_lower(Municipality)) == "calamba" ~ "Calamba City",
      str_trim(str_to_lower(Municipality)) == "tayabas" ~ "Tayabas City",
      str_trim(str_to_lower(Municipality)) == "lipa" ~ "Lipa City",
      str_trim(str_to_lower(Municipality)) == "unknown" ~ NA_character_,
      TRUE ~ Municipality
    ),
    
    # Fix specific sample
    Province = if_else(
      Sample_ID == "R11-21-61",
      "North Cotabato",
      Province,
      missing = Province  # keep existing values if NA encountered
    ),
    
    # Fix province when municipality is Zamboanga City
    Province = if_else(
      str_to_lower(Municipality) == "zamboanga city",
      "Zamboanga del Sur",
      Province,
      missing = Province
    )
  )

# Identify rows to update: 
rows_to_update <- which(is.na(data_all$Region))

# Update Region from map_province
na_region_idx <- rows_to_update[is.na(data_all$Region[rows_to_update])]

data_all$Region[na_region_idx] <- map_province$ADM1_EN[
  match(
    tolower(trimws(data_all$Province[na_region_idx])),
    tolower(trimws(map_province$ADM2_EN))
  )
]

# Optional: check which provinces still have NA Region
remaining_unmatched <- data_all$Province[na_region_idx][
  is.na(data_all$Region[na_region_idx])
]
unique(remaining_unmatched)


# Apply functions
data_all$Region_std <- standardise_region(data_all$Region, adm)
table(is.na(data_all$Region_std))  # check unmatched
# 3. Extract unmatched rows
unmatched_regions <- data_all %>%
  filter(is.na(Region_std)) %>%
  select(Province, Region, Region_std, everything()) 
# Optional: get unique unmatched regions
# Check what Province is unmatched - all that is left should be "", which are for old ncbi sequences (Troupin paper)
 unique(unmatched_regions$Province)
 # Extract all unmatched rows
 unmatched_regions <- data_all %>%
   filter(is.na(Region_std)) %>%
   select(everything()); unmatched_regions
 

data_all$Region_std[1:50]          # inspect results

# now apply function to standardise provinces and municipality
data_std <- hierarchical_standardise_adm_simple(data_all, adm)

# Reorder columns so that *_std columns come next to originals
cols_order <- unlist(lapply(names(data_std), function(col) {
  if(grepl("_std$", col)) return(NULL)  # skip for now
  c(col, paste0(col, "_std")[paste0(col, "_std") %in% names(data_std)])  # add original then std if exists
}))

# Ensure we don’t lose any columns
cols_order <- unique(c(cols_order, names(data_std)[!names(data_std) %in% cols_order]))

data_std <- data_std[, cols_order]

# ---- Correct specific Region_std entries ----
data_std <- data_std %>%
  mutate(
    Region_std = case_when(
      Region_std == "Southwestern Tagalog Region" ~ "Mimaropa Region",
      Region_std == "Calabarzon (IV-A)" ~ "Region IV-A (Calabarzon)",
      TRUE ~ Region_std
    )
  )

length(unique(data_std$Region_std))

# ---- Assign Major Island Group  ----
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

# Inspect
head(data_std[, grep("Province|Municipality", names(data_std))])

# Add an abbreviated region name to the dataframe- useful for plots
region_lookup <- phl_region_simp %>%
  st_drop_geometry() %>%
  distinct(ADM1_EN) %>%
  mutate(
    Region_short = str_extract(ADM1_EN, "\\((.*?)\\)") %>% str_remove_all("[()]"),
    Region_short = ifelse(is.na(Region_short),  
                          case_when(
                            ADM1_EN == "Mimaropa Region" ~ "Mimaropa",
                            TRUE ~ gsub(" Region", "", ADM1_EN)
                          ),
                          Region_short)
  )

data_std<- data_std %>%
  left_join(region_lookup, by = c("Region_std" = "ADM1_EN")) %>%
  mutate(Region_short = ifelse(is.na(Region_short), Region_std, Region_short))

## write the standardised data to file. 
## Note this is just a stepping stone code, will still need manually checked and enhanced

out_file_stage2 <- file.path(
  cfg$outputs$final_dir,
  paste0(tools::file_path_sans_ext(basename(latest_file)),
         cfg$filenames$stage2$stdgeo_suffix)
)

write.csv(data_std, out_file_stage2, row.names = FALSE)
