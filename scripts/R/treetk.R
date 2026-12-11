library(dplyr)
library(lubridate)
library(readr)
library(stringr)

# -----------------------------
# Prepare TreeTime dates
# -----------------------------

treetime_dates <- metadata %>%
  transmute(
    seq_name = as.character(seq_name),
    date_original = as.character(Preferred_date)
  ) %>%
  mutate(
    date_parsed = dmy(date_original, quiet = TRUE),
    
    # Identify dates that may be year-only placeholders
    year_only = str_detect(
      date_original,
      "^01-Jan-[0-9]{4}$"
    ),
    
    # Exact dates retain their original sampling date
    date_lower = if_else(
      year_only,
      as.Date(paste0(year(date_parsed), "-01-01")),
      date_parsed
    ),
    
    date_upper = if_else(
      year_only,
      as.Date(paste0(year(date_parsed), "-12-31")),
      date_parsed
    ),
    
    # Midpoint of sampling interval
    date = date_lower + as.integer(date_upper - date_lower) / 2
  ) %>%
  filter(
    !is.na(seq_name),
    !is.na(date_parsed)
  ) %>%
  mutate(
    date = format(date, "%Y-%m-%d"),
    date_lower = format(date_lower, "%Y-%m-%d"),
    date_upper = format(date_upper, "%Y-%m-%d")
  ) %>%
  select(seq_name, date, date_lower, date_upper)

# Check duplicate sequence names
if (anyDuplicated(treetime_dates$seq_name)) {
  stop("Duplicate sequence names found.")
}

# Save
write_csv(
  treetime_dates,
  "analysis/treetime/input/PHL_rabies_treetime_dates.csv"
)

# Inspect uncertain dates
treetime_dates %>%
  filter(date_lower != date_upper) %>%
  print(n = 30)