
# ============================================================
# LINEAGE COLOUR MANAGEMENT
# ============================================================

# Persistent project-wide lineage colour assignments.
# Existing assignments are retained when new lineages appear.


# ------------------------------------------------------------
# 1. File location
# ------------------------------------------------------------

lineage_colour_file <- file.path(
  "reports",
  "lineage_diversity",
  "lineage_colour_key.csv"
)


# ------------------------------------------------------------
# 2. Generate candidate colours
# ------------------------------------------------------------

generate_candidate_colours <- function() {
  
  candidates <- expand.grid(
    h = seq(0, 355, by = 5),
    c = c(65, 85, 100),
    l = c(45, 55, 65, 75)
  )
  
  unique(
    grDevices::hcl(
      h = candidates$h,
      c = candidates$c,
      l = candidates$l
    )
  )
}


# ------------------------------------------------------------
# 3. Choose a contrasting colour
# ------------------------------------------------------------

choose_new_colour <- function(existing_colours) {
  
  candidates <- generate_candidate_colours()
  
  if (length(existing_colours) == 0) {
    return(candidates[1])
  }
  
  # Convert colours to CIELAB using farver
  existing_lab <- farver::decode_colour(
    existing_colours,
    to = "lab"
  )
  
  candidate_lab <- farver::decode_colour(
    candidates,
    to = "lab"
  )
  
  # Calculate Euclidean colour distances
  distances <- vapply(
    seq_len(nrow(candidate_lab)),
    function(i) {
      
      delta <- sweep(
        existing_lab,
        2,
        candidate_lab[i, ],
        "-"
      )
      
      sqrt(rowSums(delta^2)) |> min()
      
    },
    numeric(1)
  )
  
  candidates[which.max(distances)]
}


# ------------------------------------------------------------
# 4. Main function
# ------------------------------------------------------------

get_lineage_colours <- function(
    lineages,
    colour_file = lineage_colour_file
) {
  
  lineages <- unique(
    trimws(as.character(lineages))
  )
  
  lineages <- sort(
    lineages[
      !is.na(lineages) &
        lineages != ""
    ]
  )
  
  if (length(lineages) == 0) {
    stop("No valid lineage names supplied.")
  }
  
  # Check farver is installed
  if (!requireNamespace("farver", quietly = TRUE)) {
    stop("Please install farver using install.packages('farver').")
  }
  
  # Create output directory
  dir.create(
    dirname(colour_file),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # ----------------------------------------------------------
  # Read existing colour key
  # ----------------------------------------------------------
  
  if (file.exists(colour_file)) {
    
    colour_key <- readr::read_csv(
      colour_file,
      show_col_types = FALSE
    )
    
    if (!all(c("lineage", "colour") %in% names(colour_key))) {
      stop("Colour key must contain lineage and colour columns.")
    }
    
    colour_key <- colour_key %>%
      dplyr::select(lineage, colour) %>%
      dplyr::mutate(
        lineage = as.character(lineage),
        colour = as.character(colour)
      )
    
  } else {
    
    message("No existing lineage colour key found. Creating one.")
    
    colour_key <- data.frame(
      lineage = character(),
      colour = character()
    )
  }
  
  # Check duplicate assignments
  if (anyDuplicated(colour_key$lineage)) {
    stop("Duplicate lineage names found in colour key.")
  }
  
  # Check colour validity
  valid_colours <- vapply(
    colour_key$colour,
    function(x) {
      tryCatch({
        farver::decode_colour(x)
        TRUE
      }, error = function(e) FALSE)
    },
    logical(1)
  )
  
  if (!all(valid_colours)) {
    stop("Invalid colour values found in colour key.")
  }
  
  # ----------------------------------------------------------
  # Identify new lineages
  # ----------------------------------------------------------
  
  new_lineages <- sort(
    setdiff(
      lineages,
      colour_key$lineage
    )
  )
  
  # ----------------------------------------------------------
  # Assign new colours
  # ----------------------------------------------------------
  
  if (length(new_lineages) > 0) {
    
    message(
      "Assigning colours to ",
      length(new_lineages),
      " new lineage(s): ",
      paste(new_lineages, collapse = ", ")
    )
    
    for (new_lineage in new_lineages) {
      
      new_colour <- choose_new_colour(
        colour_key$colour
      )
      
      colour_key <- dplyr::bind_rows(
        colour_key,
        data.frame(
          lineage = new_lineage,
          colour = new_colour
        )
      )
    }
    
    # Save updated key
    readr::write_csv(
      colour_key,
      colour_file
    )
    
    message("Updated lineage colour key saved.")
    
  } else {
    
    message("No new lineages detected. Existing colours retained.")
  }
  
  # ----------------------------------------------------------
  # Return named colour vector
  # ----------------------------------------------------------
  
  colour_vector <- stats::setNames(
    colour_key$colour,
    colour_key$lineage
  )
  
  colour_vector[lineages]
}


# ============================================================
# END
# ============================================================
