# master_workflow.R
library(yaml)

cfg <- yaml::read_yaml("config.yml")

source("01_standardise_regions.R")
source("02_barangay_match_stage1.R")
source("03_stage2_aliases.R")
# source("04_other_script.R")  # if needed

cat("Pipeline complete.\n")
cat("Stage 1 output:", cfg$paths$stage1, "\n")
cat("Stage 2 output:", cfg$paths$stage2, "\n")
cat("Stage 3 output:", cfg$paths$stage3, "\n")