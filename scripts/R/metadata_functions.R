# -----------------------------
# Standardise host data
# -----------------------------

# Function to standardise host columns
standardise_hosts <- function(df) {
  
  df <- df %>%
    mutate(
      Host_scientific = case_when(
        str_to_lower(Host) %in% str_to_lower(c("Canis familiaris", "Canis lupus familiaris", "Dog", "Canine")) ~ "Canis lupus familiaris",
        str_to_lower(Host) %in% str_to_lower(c("Pig", "Sus scrofa")) ~ "Sus scrofa domesticus",
        str_to_lower(Host) %in% str_to_lower(c("Human")) ~ "Homo sapiens",
        str_to_lower(Host) %in% str_to_lower(c("Goat")) ~ "Capra hircus",
        str_to_lower(Host) %in% str_to_lower(c("Cow", "Bos taurus")) ~ "Bos taurus",
        str_to_lower(Host) %in% str_to_lower(c("Feline", "Felis catus")) ~ "Felis catus",
        TRUE ~ Host
      ),
      Host_common = case_when(
        Host_scientific == "Canis lupus familiaris" ~ "Dog",
        Host_scientific == "Sus scrofa domesticus"  ~ "Pig",
        Host_scientific == "Capra hircus"           ~ "Goat",
        Host_scientific == "Bos taurus"             ~ "Cow",
        Host_scientific == "Homo sapiens"           ~ "Human",
        Host_scientific == "Felis catus"            ~ "Cat",
        TRUE                                        ~ Host_scientific
      ),
      Host_type = case_when(
        Host_scientific %in% c("Canis lupus familiaris", "Felis catus") ~ "Domestic",
        Host_scientific %in% c("Sus scrofa domesticus", "Capra hircus", "Bos taurus") ~ "Livestock",
        Host_scientific == "Homo sapiens" ~ "Human",
        is.na(Host_scientific) | Host_scientific == "" ~ NA_character_,
        TRUE ~ "Wildlife"
    )
    )
  
  return(df)
}

# -----------------------------
# Helper function: map, clean, align
# -----------------------------
map_and_clean <- function(df, col_map, template = phylo_meta) {
  
  # Keep only columns that exist in df
  existing_cols <- names(col_map)[names(col_map) %in% names(df)]
  col_map_filtered <- col_map[existing_cols]
  
  # Select and dplyr::rename
  df_clean <- df %>%
    select(all_of(names(col_map_filtered))) %>%
    dplyr::rename_with(~ col_map_filtered[.x], .cols = everything())
  
  # Parse and format date as dd-MMM-yyyy
  if ("Preferred_date" %in% names(df_clean)) {
    df_clean <- df_clean %>%
      mutate(
        Preferred_date = parse_date_time(
          Preferred_date,
          orders = c("d-b-y", "d b Y", "d-b-Y", "mdy", "ymd", "Y"), 
          locale = "C",
          quiet = TRUE
        ),
        Preferred_date = format(Preferred_date, "%d-%b-%Y")
      )
  }
  
  # Add missing columns as NA
  missing_cols <- setdiff(names(template), names(df_clean))
  if (length(missing_cols) > 0) {
    df_clean <- bind_cols(
      df_clean,
      as_tibble(setNames(replicate(length(missing_cols), NA, simplify = FALSE), missing_cols))
    )
  }
  
  # Reorder columns to match template
  df_clean <- df_clean %>% select(all_of(names(template)))
  
  return(df_clean)
}

# remove double white spaces in data
clean_ws <- function(x) {
  ifelse(is.na(x), NA_character_, str_squish(as.character(x)))
}




## Function to standardise Region information. Considers the different names used like Region I and Illocus. 

# improved standardise_region: handles "Central Luzon (III)", "Region III", "III (Central Luzon)", etc.
standardise_region <- function(region_col, adm, max_dist = 6) {
  
  adm_regions <- adm %>%
    filter(Type == "Region") %>%
    mutate(Loc_ID = str_squish(Loc_ID)) %>%
    pull(Loc_ID)
  adm_regions_lower <- tolower(adm_regions)
  
  special_cases <- c(
    "mimiropa" = "Mimaropa Region",
    "mimaropa" = "Mimaropa Region",
    "ncr" = "National Capital Region (NCR)",
    "car" = "Cordillera Administrative Region (CAR)",
    "barmm" = "Bangsamoro Autonomous Region In Muslim Mindanao (BARMM)"
  )
  
  extract_roman <- function(s) {
    s2 <- gsub("[\\(\\)\\.]"," ", s) %>% str_squish()
    m <- str_match(s2, "\\b([IVXLCDM]+(?:-[A-Z])?)\\b")
    if (!is.na(m[1,2])) return(m[1,2]) else return(NA_character_)
  }
  
  sapply(region_col, function(x) {
    if (is.na(x) || x == "") return(NA_character_)
    x_clean <- str_squish(as.character(x))
    x_lower <- tolower(x_clean)
    
    # special cases
    if (x_lower %in% names(special_cases)) return(special_cases[[x_lower]])
    
    # exact match
    idx_exact <- which(adm_regions_lower == x_lower)
    if (length(idx_exact) > 0) return(adm_regions[idx_exact[1]])
    
    # --- improved Roman numeral logic ---
    roman_token <- extract_roman(x_clean)
    if (!is.na(roman_token)) {
      idx_roman <- which(
        str_detect(tolower(adm_regions), paste0("\\(", tolower(roman_token), "\\)")) |
          str_detect(tolower(adm_regions), paste0("\\bregion\\s+", tolower(roman_token), "\\b"))
      )
      if (length(idx_roman) > 0) return(adm_regions[idx_roman[1]])
    }
    
    # partial substring matches (non-roman)
    idx_partial <- which(
      str_detect(adm_regions_lower, fixed(x_lower)) |
        str_detect(x_lower, fixed(adm_regions_lower))
    )
    if (length(idx_partial) > 0) return(adm_regions[idx_partial[1]])
    
    # fuzzy fallback (skip if string has Roman numeral — prevents Bicol(V)→II)
    if (is.na(roman_token)) {
      dists <- stringdist(tolower(x_clean), adm_regions_lower, method = "lv")
      best_idx <- which.min(dists)
      if (!is.infinite(dists[best_idx]) && dists[best_idx] <= max_dist)
        return(adm_regions[best_idx])
    }
    
    # remove roman token and retry partial
    if (!is.na(roman_token)) {
      no_roman <- gsub(roman_token, "", x_clean, ignore.case = TRUE)
      no_roman <- gsub("[\\(\\)\\-]", " ", no_roman) %>% str_squish()
      idx_partial2 <- which(
        str_detect(adm_regions_lower, fixed(tolower(no_roman))) |
          str_detect(tolower(no_roman), fixed(adm_regions_lower))
      )
      if (length(idx_partial2) > 0) return(adm_regions[idx_partial2[1]])
    }
    
    return(x_clean)
  }, USE.NAMES = FALSE)
}


# ----------------------------------------------------------
# Helper function: clean NCR municipality names
# ----------------------------------------------------------

clean_ncr_municipality_name <- function(x) {
  
  x <- clean_municipality_name(x)
  
  if (is.na(x) || x == "") {
    return(NA_character_)
  }
  
  # NCR municipalities are cities, except Pateros
  if (!str_detect(tolower(x), " city$") &&
      tolower(x) != "pateros") {
    x <- paste(x, "City")
  }
  
  x
}


# ----------------------------------------------------------
# Hierarchical ADM standardisation
# ----------------------------------------------------------

hierarchical_standardise_adm_simple <- function(df, adm, max_dist = 2) {
  
  df_std <- df
  
  # Generic NCR aliases
  ncr_generic_pattern <- regex(
    "^(Metropolitan Manila|Metro Manila|National Capital Region( \\(NCR\\))?|NCR)$",
    ignore_case = TRUE
  )
  
  # ----------------------------------------------------------
  # Identify NCR records
  # ----------------------------------------------------------
  
  is_ncr_record <- function(i) {
    
    if ("Is_NCR" %in% names(df_std) &&
        isTRUE(df_std$Is_NCR[i])) {
      return(TRUE)
    }
    
    region <- if ("Region" %in% names(df_std)) {
      as.character(df_std$Region[i])
    } else {
      NA_character_
    }
    
    province <- as.character(df_std$Province[i])
    
    (!is.na(region) &&
        str_detect(region, ncr_generic_pattern)) ||
      
      (!is.na(province) &&
         str_detect(
           province,
           regex(
             "^Metropolitan Manila .* District$",
             ignore_case = TRUE
           )
         )) ||
      
      (!is.na(province) &&
         str_detect(province, ncr_generic_pattern))
  }
  
  
  # ----------------------------------------------------------
  # Province standardisation
  # ----------------------------------------------------------
  
  province_candidates <- adm %>%
    filter(Type == "Province") %>%
    pull(Loc_ID) %>%
    unique()
  
  df_std$Province_std <- vapply(seq_len(nrow(df_std)), function(i) {
    
    prov <- as.character(df_std$Province[i])
    
    # Missing province: retain generic NCR if applicable
    if (is.na(prov) || trimws(prov) == "") {
      
      if (is_ncr_record(i)) {
        return("Metropolitan Manila")
      }
      
      return(NA_character_)
    }
    
    prov <- trimws(prov)
    
    # Never fuzzy-match generic NCR to another province
    if (str_detect(prov, ncr_generic_pattern)) {
      return("Metropolitan Manila")
    }
    
    if (length(province_candidates) == 0) {
      return(NA_character_)
    }
    
    distances <- stringdist(
      tolower(prov),
      tolower(province_candidates),
      method = "lv"
    )
    
    best_index <- which.min(distances)
    
    if (distances[best_index] > max_dist) {
      return(NA_character_)
    }
    
    province_candidates[best_index]
    
  }, character(1))
  
  
  # ----------------------------------------------------------
  # Municipality standardisation
  # ----------------------------------------------------------
  
  df_std$Municipality_std <- vapply(seq_len(nrow(df_std)), function(i) {
    
    prov <- as.character(df_std$Province[i])
    prov_std <- as.character(df_std$Province_std[i])
    mun <- as.character(df_std$Municipality[i])
    
    if (is.na(mun) || trimws(mun) == "") {
      return(NA_character_)
    }
    
    if (is.na(prov_std) || prov_std == "") {
      return(NA_character_)
    }
    
    # Clean input municipality name
    mun_clean <- if (is_ncr_record(i)) {
      clean_ncr_municipality_name(mun)
    } else {
      clean_municipality_name(mun)
    }
    
    # Do not guess an NCR district if only generic NCR
    # information is available
    if (
      is_ncr_record(i) &&
      (
        is.na(prov) ||
        trimws(prov) == "" ||
        str_detect(prov, ncr_generic_pattern)
      )
    ) {
      return(NA_character_)
    }
    
    # Find municipalities within the assigned province/district
    candidates <- adm %>%
      filter(
        Type == "Municipality",
        startsWith(
          tolower(Loc_ID),
          paste0(tolower(prov_std), "-")
        )
      ) %>%
      mutate(
        Municipality_only = substring(
          Loc_ID,
          nchar(prov_std) + 2
        ),
        Municipality_only = if (is_ncr_record(i)) {
          vapply(
            Municipality_only,
            clean_ncr_municipality_name,
            character(1)
          )
        } else {
          vapply(
            Municipality_only,
            clean_municipality_name,
            character(1)
          )
        }
      )
    
    if (nrow(candidates) == 0) {
      return(NA_character_)
    }
    
    # Match against cleaned municipality names
    distances <- stringdist(
      tolower(mun_clean),
      tolower(candidates$Municipality_only),
      method = "lv"
    )
    
    best_index <- which.min(distances)
    
    if (distances[best_index] > max_dist) {
      return(NA_character_)
    }
    
    # Return canonical centroid Loc_ID
    candidates$Loc_ID[best_index]
    
  }, character(1))
  
  return(df_std)
}
