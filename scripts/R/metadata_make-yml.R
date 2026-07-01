#install.packages("yaml")
library(yaml)

cfg <- list(
  paths = list(
    gis = list(
      province_region_map = "raw_data/gis_data/PHL_provinceTo_region_mapping.csv",
      centroids = "raw_data/gis_data/PHL_all_centroids.csv",
      phl_region_simp = "processed_data/gis_data/phl_region_simp.rds"
    )
  ),
  raw_epi = list(
    essel = "raw_data/gathered_epi_metadata/ph_redcap_2024.v1.csv",
    zhang = "raw_data/gathered_epi_metadata/zhang2025/Supplementary Table 3.csv",
    workshop = "raw_data/gathered_epi_metadata/2018_workshop/2018_sequenced_collated_epi.csv",
    vgtk = "processed_data/processed_metadata/150725_metadata_coverage_90_country_Philippines_filtered.csv"
  ),
  outputs = list(
    gathered_metadata_dir = "processed_data/processed_metadata/gathered_metadata/intermediate",
    final_dir = "processed_data/processed_metadata/gathered_metadata/final"
  ),
  manual_corrections = list(
    location = "processed_data/processed_metadata/LocationManualCorrections_05Jan26.csv"
  ),
  barangay_aliases_template = "processed_data/gis_data/barangay_aliases_template.csv",
  google_sheets = list(
    speedier = "https://docs.google.com/spreadsheets/d/1o9Ykf__3YTs33tqczZahjwmcnOEve90uw-AkduzDWXU/edit?gid=469362849#gid=469362849",
    raddl = "https://docs.google.com/spreadsheets/d/1h9fdNvgfcmA02QDT3M9drNqsC2Zr9RlCYnklGqhiR4o/edit?usp=sharing"
  ),
  scripts = list(
    metadata_functions = "scripts/R/metadata_functions.R"
  ),
  parameters = list(
    date_orders = c("d-b-y", "d b Y", "d-b-Y", "mdy", "ymd", "Y")
  ),
  stringdist = list(
    region_max = 6,
    adm_max = 2
  ),
  gathered_filename_pattern = "gathered_metadata_n.*_raddl_and_manual_Corrected.*\\.csv",
  output = list(
    stage1 = list(
      file_prefix = "gathered_metadata"
    ),
    stage2 = list(
      std_geo_suffix = "_stdGeo.csv",
      std_bgy_suffix = "_stdGeo_stdBgy.csv",
      stage2_suffix = "_stdGeo_stdBgy_stage2.csv"
    )
  )
)

write_yaml(cfg, "scripts/R/metadata_config.yml")
