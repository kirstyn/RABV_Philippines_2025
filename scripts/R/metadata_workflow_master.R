# master_workflow.R
library(yaml)

cfg <- yaml::read_yaml("scripts/R/metadata_config.yml")

source("scripts/R/data_prep/metadata01_gather-epi-metadata.R")
source("scripts/R/data_prep/metadata02_standardise_adm_levels.R")
source("scripts/R/data_prep/metadata03_standardise_barangay_levels_stage1.R")
source("scripts/R/data_prep/metadata04_standardise_barangay_levels_stage2.R")  # if needed

cat("Pipeline complete.\n")
