plot_timetree_interactive <- function(metadata, region_palette, tree_path = NULL,
                                      n_tip_sample = NULL, colour_by = "Region_short") {
  
  library(ggtree)
  library(treeio)
  library(ggplot2)
  library(dplyr)
  library(plotly)
  library(ape)
  library(stringr)
  
  # ------------------------------------------------------------
  # 1. Read tree
  # ------------------------------------------------------------
  
  if (is.null(tree_path)) {
    tree_path <- here::here(
      "processed_data", "trees", "timetree.nexus"
    )
  }
  
  timetree <- ape::read.nexus(tree_path)
  
  # ------------------------------------------------------------
  # 2. Extract ancestral node dates from TreeTime annotations
  # ------------------------------------------------------------
  
  nexus_text <- paste(
    readLines(tree_path, warn = FALSE),
    collapse = ""
  )
  
  node_dates <- stringr::str_match_all(
    nexus_text,
    "(NODE_[0-9]+):[^,\\)]+\\[&[^\\]]*?date=([0-9]+\\.?[0-9]*)"
  )[[1]]
  
  node_annotations <- data.frame(
    label = node_dates[, 2],
    node_date = as.numeric(node_dates[, 3])
  )
  
  # ------------------------------------------------------------
  # 3. Match metadata to tree tips
  # ------------------------------------------------------------
  
  metadata <- metadata %>%
    filter(seq_name %in% timetree$tip.label) %>%
    mutate(Preferred_date = as.Date(Preferred_date))
  
  if (!is.null(n_tip_sample)) {
    
    keep_tips <- head(
      intersect(timetree$tip.label, metadata$seq_name),
      n_tip_sample
    )
    
    metadata <- metadata %>%
      filter(seq_name %in% keep_tips)
    
    timetree <- ape::drop.tip(
      timetree,
      setdiff(timetree$tip.label, keep_tips)
    )
  }
  
  # ------------------------------------------------------------
  # 4. Build tree using ggtree
  # ------------------------------------------------------------
  
  tree_plot <- ggtree::ggtree(timetree) +
    geom_tree(
      colour = "grey35",
      linewidth = 0.3
    )
  
  tree_data <- tree_plot$data
  
  # Tip data
  tip_data <- tree_data %>%
    filter(isTip) %>%
    left_join(metadata, by = c("label" = "seq_name"))
  
  # Internal node data
  internal_data <- tree_data %>%
    filter(!isTip) %>%
    left_join(node_annotations, by = "label")
  
  # ------------------------------------------------------------
  # 5. Convert decimal years to calendar dates
  # ------------------------------------------------------------
  
  decimal_to_date <- function(x) {
    
    result <- rep("Unavailable", length(x))
    
    valid <- !is.na(x)
    
    result[valid] <- vapply(x[valid], function(y) {
      
      year <- floor(y)
      fraction <- y - year
      
      date <- as.Date(paste0(year, "-01-01")) +
        round(fraction * 365.25)
      
      format(date, "%d %B %Y")
      
    }, character(1))
    
    result
  }
  
  # ------------------------------------------------------------
  # 6. Tip hover information
  # ------------------------------------------------------------
  
  tip_data <- tip_data %>%
    mutate(
      hover_text = paste0(
        "<b>Sample:</b> ", label,
        "<br><b>Collection date:</b> ",
        ifelse(
          is.na(Preferred_date),
          "Unknown",
          format(Preferred_date, "%d %B %Y")
        ),
        "<br><b>Barangay:</b> ",
        ifelse(is.na(Barangay), "Unknown", Barangay),
        "<br><b>Province:</b> ",
        ifelse(is.na(Province_std), "Unknown", Province_std),
        "<br><b>Region:</b> ",
        ifelse(is.na(Region_short), "Unknown", Region_short), 
        "<br><b>lineage:</b> ",
        ifelse(is.na(lineage), "Unknown", lineage)
      )
    )
  
  # ------------------------------------------------------------
  # 7. Internal node hover information
  # ------------------------------------------------------------
  
  internal_data <- internal_data %>%
    mutate(
      estimated_date = decimal_to_date(node_date),
      
      hover_text = paste0(
        "<b>Ancestral node:</b> ", label,
        "<br><b>Estimated date:</b> ", estimated_date,
        "<br><b>Decimal year:</b> ",
        ifelse(
          is.na(node_date),
          "Unavailable",
          round(node_date, 3)
        )
      )
    )
  
  # ------------------------------------------------------------
  # 8. Set tip colours
  # ------------------------------------------------------------
  
  if (!is.null(region_palette) &&
      length(region_palette) > 0 &&
      colour_by %in% names(tip_data)) {
    
    tip_data[[colour_by]] <- factor(
      tip_data[[colour_by]],
      levels = names(region_palette)
    )
  }
  
  # ------------------------------------------------------------
  # 9. Build plot
  # ------------------------------------------------------------
  
  range_x <- range(tree_data$x, na.rm = TRUE)
  
  max_date <- max(metadata$Preferred_date, na.rm = TRUE)
  
  p <- tree_plot +
    
    # Invisible hover points for internal nodes
    geom_point(
      data = internal_data,
      aes(
        x = x,
        y = y,
        text = hover_text
      ),
      inherit.aes = FALSE,
      colour = "black",
      alpha = 0.001,
      size = 5
    ) +
    
    # Visible coloured tip points
    geom_point(
      data = tip_data,
      aes(
        x = x,
        y = y,
        colour = .data[[colour_by]],
        text = hover_text
      ),
      inherit.aes = FALSE,
      size = 2,
      na.rm = TRUE
    ) +
    
    scale_colour_manual(
      values = region_palette,
      na.value = alpha("grey70", 0.7)
    ) +
    
    theme_tree2() +
    
    labs(colour = colour_by) +
    
    scale_x_continuous(
      name = "Year",
      breaks = seq(
        floor(range_x[1]),
        ceiling(range_x[2]),
        by = 5
      ),
      labels = rev(
        round(
          as.numeric(format(max_date, "%Y")) -
            seq(
              floor(range_x[1]),
              ceiling(range_x[2]),
              by = 5
            )
        )
      )
    ) +
    
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  # ------------------------------------------------------------
  # 10. Make tree branches compatible with Plotly
  # ------------------------------------------------------------
  
  p$layers <- lapply(p$layers, function(layer) {
    
    if (inherits(layer$geom, "GeomInteractiveSegment")) {
      layer$geom <- ggplot2::GeomSegment
    }
    
    layer
  })
  
  # ------------------------------------------------------------
  # 11. Convert to interactive Plotly
  # ------------------------------------------------------------
  
  plotly::ggplotly(
    p,
    tooltip = "text"
  ) %>%
    layout(
      legend = list(
        title = list(text = colour_by)
      )
    )
}