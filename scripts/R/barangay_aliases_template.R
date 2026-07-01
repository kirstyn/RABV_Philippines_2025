library(dplyr)
  
meta <- read.csv("processed_data/processed_metadata/gathered_metadata/final/05Jan26_gathered_metadata_n811_raddl_and_manual_Corrected_stdGeo.csv", stringsAsFactors = FALSE)
barangay_lookup <- read.csv("processed_data/gis_data/psgc_barangay_municipality_province_lookup_05Jan26.csv", stringsAsFactors = FALSE)

# Try exact match on Barangay + Municipality + Province
meta_linked <- meta %>%
  left_join(barangay_lookup, 
            by = c("Barangay" = "barangay_std",
                   "Municipality_std" = "municipality_std",
                   "Province_std" = "province_std"))
unmatched <- meta_linked %>% filter(is.na(barangay_id))
unique(unmatched$Barangay)
unique(meta$Barangay)

# Create alias table template from unmatched rows
barangay_aliases <- unmatched %>%
  select(raw_name = Barangay, municipality_std = Municipality_std, province_std = Province_std) %>%
  # Add empty column for the standardised barangay
  mutate(barangay_std = NA) %>%
  select(raw_name, barangay_std, municipality_std, province_std)

write.csv(barangay_aliases, "processed_data/gis_data/barangay_aliases.csv")
