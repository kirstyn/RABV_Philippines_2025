
project_root <- path.expand("~/GitHub/RABV_Philippines_2025")

report_dir <- file.path(
  project_root,
  "reports",
  "rabies_genomic_context"
)

dir.create(
  report_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Render from rmd
rmd_file <- "scripts/R/phl_rabies_report.Rmd"

rmarkdown::render(
  input = rmd_file,
  output_file = "phl_rabies_report.html",
  output_dir = report_dir,
  envir = new.env(),
  knit_root_dir = project_root
)
