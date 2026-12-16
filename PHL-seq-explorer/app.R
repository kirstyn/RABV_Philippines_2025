# =============================================================================
# Philippines RABV Sequence Explorer
# Static choropleth maps; interactive phylogenetic spatial map and tree.
# =============================================================================

library(shiny)
library(dplyr)
library(ggplot2)
library(janitor)
library(lubridate)
library(viridis)
library(sf)
library(Biostrings)
library(leaflet)
library(stringr)
library(pals)
library(plotly)
library(forcats)
library(ape)
library(ggtree)
library(treeio)
library(ggraph)
library(here)
library(RColorBrewer)
library(tidyr)

# -----------------------------------------------------------------------------
# Generic helpers
# -----------------------------------------------------------------------------

ensure_cols <- function(df, cols) {
  for (col in setdiff(cols, names(df))) df[[col]] <- NA_character_
  df
}

clean_empty <- function(df) {
  df %>%
    mutate(across(where(is.character), ~ na_if(str_trim(.x), ""))) %>%
    mutate(across(where(is.character), ~ na_if(.x, "NA")))
}

safe_levels <- function(x) {
  sort(unique(as.character(stats::na.omit(x))))
}

colour_df <- function(df, var) {
  df[[var]] <- dplyr::coalesce(as.character(df[[var]]), "Unknown")
  df
}

# -----------------------------------------------------------------------------
# Palettes
# -----------------------------------------------------------------------------

.brewer_pool <- local({
  
  qual <- brewer.pal.info[
    brewer.pal.info$category == "qual",
  ]
  
  unique(unlist(Map(
    function(p, k) brewer.pal(k, p),
    rownames(qual),
    qual$maxcolors
  )))
})

make_palette <- function(levels_vec) {
  
  lv <- setdiff(safe_levels(levels_vec), "Unknown")
  n  <- length(lv)
  
  cols <- if (n == 0) {
    
    character(0)
    
  } else if (n <= 20) {
    
    as.character(pals::kelly(n + 2))[-c(1, 2)]
    
  } else if (n <= length(.brewer_pool)) {
    
    .brewer_pool[seq_len(n)]
    
  } else {
    
    grDevices::colorRampPalette(
      viridisLite::viridis(10)
    )(n)
    
  }
  
  cols <- cols[seq_len(n)]
  names(cols) <- lv
  
  c(cols, Unknown = "grey70")
}

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

filter_fields <- c(
  "Host"   = "Host_common",
  "Region" = "Region_short",
  "Island" = "Major_Island"
)

colour_fields <- c(
  "Region"                = "Region_short",
  "Province"              = "Province_std",
  "Municipality"          = "Municipality_std",
  "Host"                  = "Host_common",
  "Island group"          = "Major_Island",
  "Phylogenetic_clade"    = "phylogenetic_clade",
  "Phylogenetic_lineage"  = "lineage"
)

needed_cols <- unique(c(
  filter_fields,
  colour_fields,
  "seq_name",
  "Barangay",
  "Preferred_date",
  "Source",
  "Sample_ID",
  "Region_std",
  "Province_std",
  "Region_short",
  "major_minor_clade",
  "Barangay_centroid_long",
  "Barangay_centroid_lat"
))

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------

full_data <- read.csv(
  "processed_data/metadata/PHL_metadata_matchedToSeq_2026-12-16_n839.csv",
  stringsAsFactors = FALSE
) %>%
  clean_empty() %>%
  ensure_cols(needed_cols)

full_data$Preferred_date <- suppressWarnings(
  lubridate::dmy(full_data$Preferred_date)
)

phl_prov_simp <- readRDS(
  "processed_data/gis/phl_prov_simp.rds"
)

phl_region_simp <- readRDS(
  "processed_data/gis/phl_region_simp.rds"
)

all_seqs_fasta <- "processed_data/sequences/20261215_updated_alignment_shortnames.fasta"

fasta_seqs <- readDNAStringSet(all_seqs_fasta)

source("functions/plot-timetree-interactive.R")
source("functions/lineage_colours.R")

# -----------------------------------------------------------------------------
# Fixed lineage palette
# -----------------------------------------------------------------------------

lineage_cols <- tryCatch(
  
  get_lineage_colours(
    safe_levels(full_data$lineage)
  ),
  
  error = function(e) {
    
    message(
      "get_lineage_colours failed: ",
      conditionMessage(e)
    )
    
    character(0)
  }
)

# -----------------------------------------------------------------------------
# Overview palettes
# -----------------------------------------------------------------------------

region_levels <- safe_levels(full_data$Region_short)

region_cols <- make_palette(region_levels)

host_cols <- make_palette(full_data$Host_common)

# -----------------------------------------------------------------------------
# Available colour choices
# -----------------------------------------------------------------------------

colour_choices <- colour_fields[vapply(
  colour_fields,
  function(col) any(!is.na(full_data[[col]])),
  logical(1)
)]

if (length(colour_choices) == 0) {
  colour_choices <- colour_fields["Region"]
}

# -----------------------------------------------------------------------------
# Year slider
# -----------------------------------------------------------------------------

all_years <- year(full_data$Preferred_date)

all_years <- all_years[!is.na(all_years)]

yr_min <- if (length(all_years)) {
  min(all_years)
} else {
  2000L
}

yr_max <- if (length(all_years)) {
  max(all_years)
} else {
  year(Sys.Date())
}

# =============================================================================
# UI
# =============================================================================

# -----------------------------------------------------------------------------
# Sidebar filters
# -----------------------------------------------------------------------------

filter_inputs <- lapply(names(filter_fields), function(lbl) {
  
  col <- filter_fields[[lbl]]
  
  vals <- safe_levels(full_data[[col]])
  
  has_na <- any(is.na(full_data[[col]]))
  
  choices <- c(
    "All" = "All",
    vals
  )
  
  if (has_na) {
    choices <- c(
      choices,
      "Unknown" = "Unknown"
    )
  }
  
  selectInput(
    inputId = paste0("filter_", col),
    label = paste0(lbl, ":"),
    choices = choices,
    selected = "All"
  )
})

# -----------------------------------------------------------------------------
# Main UI
# -----------------------------------------------------------------------------

ui <- fluidPage(
  
  titlePanel("Philippines RABV Sequence Explorer"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      filter_inputs,
      
      sliderInput(
        "year_range",
        "Year Range:",
        min = yr_min,
        max = yr_max,
        value = c(yr_min, yr_max),
        sep = ""
      )
      
    ),
    
    mainPanel(
      
      tabsetPanel(
        
        # =====================================================================
        # OVERVIEW
        # =====================================================================
        
        tabPanel(
          "Overview",
          
          wellPanel(
            style = "background-color: #f0f8ff;",
            
            h3("Overview of Available Sequences"),
            
            br(),
            
            h4("Total Sequences Available"),
            textOutput("total_seq"),
            
            br(),
            
            h4("Generated by SPEEDIER / PhD Study"),
            textOutput("study_seq"),
            
            br(),
            
            h4("Publicly Available Sequences"),
            textOutput("public_seq")
          ),
          
          hr(),
          
          h3("Host distribution and temporal trends"),
          
          hr(),
          
          fluidRow(
            
            column(
              width = 8,
              plotlyOutput("host_plot", height = "400px")
            ),
            
            column(
              width = 4,
              tableOutput("host_table")
            )
            
          ),
          
          br(),
          hr(),
          
          plotlyOutput(
            "temporal_region_plot",
            height = "600px"
          )
        ),
        
        # =====================================================================
        # GEOGRAPHIC COVERAGE
        # =====================================================================
        
        tabPanel(
          "Geographic Coverage",
          
          h3(
            "Geographic Distribution of Available Sequences by Administrative Divisions"
          ),
          
          br(),
          
          plotlyOutput(
            "region_plot",
            height = "400px"
          ),
          
          br(),
          hr(),
          
          plotlyOutput(
            "province_plot",
            height = "1100px"
          )
        ),
        
        # =====================================================================
        # STATIC SPATIAL DISTRIBUTION MAPS
        # =====================================================================
        
        tabPanel(
          "Mapped Spatial Distribution of Sequences",
          
          h3(
            "Number of RABV sequences across administrative regions and provinces in the Philippines."
            ),
          
          fluidRow(
            
            column(
              width = 6,
              
              plotOutput(
                "region_map_static",
                height = "700px"
              )
            ),
            
            column(
              width = 6,
              
              plotOutput(
                "province_map_static",
                height = "700px"
              )
            )
            
          )
        ),
        
        # =====================================================================
        # PHYLOGENETIC TREE AND INTERACTIVE SPATIAL MAP
        # =====================================================================
        
        tabPanel(
          "Phylogenetic tree",
          
          h3(
            "Time-scaled phylogeny and spatial distribution of sequences"
          ),
          
          p(
            "This view integrates genomic and geographic data.
            Please note sequence locations have been resolved to the finest possible resolution, some of these are gps points whereas others are adm level centroids. Sequences with no location data are absent on the map."
          ),
          
          selectInput(
            "colour_by",
            "Colour tree tips by:",
            choices = colour_choices,
            selected = colour_choices[[1]]
          ),
          
          fluidRow(
            
            column(
              width = 6,
              
              leafletOutput(
                "map_points_leaflet",
                height = "800px"
              )
            ),
            
            column(
              width = 6,
              
              plotlyOutput(
                "timetree_plotly",
                height = "800px"
              )
            )
            
          )
        )
      )
    )
  )
)

# =============================================================================
# SERVER
# =============================================================================

server <- function(input, output, session) {
  
  no_data_msg <- "No sequences match the current filters."
  
  # ===========================================================================
  # FILTERED DATA
  # ===========================================================================
  
  filtered_data <- reactive({
    
    df <- full_data
    
    for (col in filter_fields) {
      
      val <- input[[paste0("filter_", col)]]
      
      if (!is.null(val) && !identical(val, "All")) {
        
        df <- if (identical(val, "Unknown")) {
          
          df[is.na(df[[col]]), , drop = FALSE]
          
        } else {
          
          df[
            !is.na(df[[col]]) & df[[col]] == val,
            ,
            drop = FALSE
          ]
          
        }
      }
    }
    
    # Keep rows without dates
    if (!is.null(input$year_range)) {
      
      yr <- year(df$Preferred_date)
      
      keep <- is.na(yr) |
        (
          yr >= input$year_range[1] &
            yr <= input$year_range[2]
        )
      
      df <- df[keep, , drop = FALSE]
    }
    
    df
  })
  
  # ===========================================================================
  # SHARED PALETTE FOR PHYLOGENETIC TREE AND INTERACTIVE POINTS MAP
  # ===========================================================================
  
  palette_info <- reactive({
    
    var <- input$colour_by
    
    req(
      var,
      var %in% names(full_data)
    )
    
    domain <- safe_levels(full_data[[var]])
    
    cols <- make_palette(domain)
    
    # Preserve fixed lineage colours
    if (var == "lineage") {
      
      known <- intersect(
        domain,
        names(lineage_cols)
      )
      
      cols[known] <- lineage_cols[known]
    }
    
    list(
      colours = cols,
      domain = names(cols),
      var = var
    )
  })
  
  # ===========================================================================
  # OVERVIEW
  # ===========================================================================
  
  # ---------------------------------------------------------------------------
  # Total sequences
  # ---------------------------------------------------------------------------
  
  output$total_seq <- renderText({
    
    nrow(full_data)
    
  })
  
  # ---------------------------------------------------------------------------
  # Study sequences
  # ---------------------------------------------------------------------------
  
  output$study_seq <- renderText({
    
    sum(
      grepl(
        "speedier|phd|workshop",
        full_data$Source,
        ignore.case = TRUE
      ),
      na.rm = TRUE
    )
    
  })
  
  # ---------------------------------------------------------------------------
  # Public sequences
  # ---------------------------------------------------------------------------
  
  output$public_seq <- renderText({
    
    sum(
      !grepl(
        "speedier|phd|workshop",
        full_data$Source,
        ignore.case = TRUE
      ),
      na.rm = TRUE
    )
    
  })
  
  # ---------------------------------------------------------------------------
  # Host table
  # ---------------------------------------------------------------------------
  
  output$host_table <- renderTable({
    
    df <- filtered_data()
    
    validate(
      need(nrow(df) > 0, no_data_msg)
    )
    
    colour_df(df, "Host_common") %>%
      tabyl(Host_common) %>%
      adorn_pct_formatting(digits = 1) %>%
      mutate(n = as.integer(n))
    
  })
  
  # ---------------------------------------------------------------------------
  # Host plot
  # ---------------------------------------------------------------------------
  
  output$host_plot <- renderPlotly({
    
    df <- filtered_data()
    
    validate(
      need(nrow(df) > 0, no_data_msg)
    )
    
    df <- colour_df(
      df,
      "Host_common"
    )
    
    p <- ggplot(
      df,
      aes(
        x = Host_common,
        fill = Host_common
      )
    ) +
      
      geom_bar() +
      
      scale_fill_manual(
        values = host_cols,
        na.value = "grey70"
      ) +
      
      theme_minimal() +
      
      labs(
        title = "Sequences by Host",
        x = "Host",
        y = "Count"
      ) +
      
      theme(
        legend.position = "none"
      )
    
    ggplotly(p)
    
  })
  
  # ---------------------------------------------------------------------------
  # Temporal trends
  # ---------------------------------------------------------------------------
  
  output$temporal_region_plot <- renderPlotly({
    
    df <- filtered_data() %>%
      
      filter(
        !is.na(Preferred_date),
        !is.na(Region_short)
      ) %>%
      
      mutate(
        Year = year(Preferred_date)
      ) %>%
      
      group_by(
        Year,
        Region_short
      ) %>%
      
      summarise(
        n = n(),
        .groups = "drop"
      ) %>%
      
      arrange(Year)
    
    validate(
      need(
        nrow(df) > 0,
        "No dated sequences with a region for the current filters."
      )
    )
    
    df$Region_short <- factor(
      df$Region_short,
      levels = region_levels
    )
    
    p <- ggplot(
      df,
      aes(
        x = factor(Year),
        y = n,
        fill = Region_short
      )
    ) +
      
      geom_col() +
      
      scale_fill_manual(
        values = region_cols,
        na.value = "grey70"
      ) +
      
      theme_minimal() +
      
      labs(
        title = "Sequences per Year by Region",
        x = "Year",
        y = "Count",
        fill = "Region"
      ) +
      
      theme(
        axis.text.x = element_text(
          angle = 45,
          hjust = 1
        )
      )
    
    ggplotly(p) %>%
      
      layout(
        legend = list(
          orientation = "v",
          x = 1.05
        )
      )
    
  })
  
  # ===========================================================================
  # GEOGRAPHIC COVERAGE
  # ===========================================================================
  
  # ---------------------------------------------------------------------------
  # Region bar plot
  # ---------------------------------------------------------------------------
  
  output$region_plot <- renderPlotly({
    
    df_region <- filtered_data() %>%
      
      filter(
        !is.na(Region_short)
      ) %>%
      
      group_by(
        Region_short
      ) %>%
      
      summarise(
        n = n(),
        .groups = "drop"
      ) %>%
      
      arrange(n)
    
    validate(
      need(
        nrow(df_region) > 0,
        "No region information for the current filters."
      )
    )
    
    df_region$Region_short <- factor(
      df_region$Region_short,
      levels = df_region$Region_short
    )
    
    p <- ggplot(
      df_region,
      aes(
        x = Region_short,
        y = n,
        fill = Region_short
      )
    ) +
      
      geom_col() +
      
      scale_fill_manual(
        values = region_cols,
        na.value = "grey70"
      ) +
      
      coord_flip() +
      
      theme_minimal(base_size = 14) +
      
      labs(
        title = "By Region",
        x = "Region",
        y = "Number of sequences",
        fill = "Region"
      ) +
      
      theme(
        legend.position = "none"
      )
    
    ggplotly(p)
    
  })
  
  # ---------------------------------------------------------------------------
  # Province bar plot
  # ---------------------------------------------------------------------------
  
  output$province_plot <- renderPlotly({
    
    df_stacked <- filtered_data() %>%
      
      filter(
        !is.na(Province_std),
        !is.na(Region_short)
      ) %>%
      
      group_by(
        Province_std,
        Region_short
      ) %>%
      
      summarise(
        n = n(),
        .groups = "drop"
      )
    
    validate(
      need(
        nrow(df_stacked) > 0,
        "No province information for the current filters."
      )
    )
    
    province_totals <- df_stacked %>%
      
      group_by(
        Province_std
      ) %>%
      
      summarise(
        total = sum(n),
        .groups = "drop"
      ) %>%
      
      arrange(total)
    
    df_stacked$Province_std <- factor(
      df_stacked$Province_std,
      levels = province_totals$Province_std
    )
    
    df_stacked$Region_short <- factor(
      df_stacked$Region_short,
      levels = region_levels
    )
    
    p <- ggplot(
      df_stacked,
      aes(
        x = Province_std,
        y = n,
        fill = Region_short
      )
    ) +
      
      geom_col() +
      
      scale_fill_manual(
        values = region_cols,
        na.value = "grey70"
      ) +
      
      coord_flip() +
      
      theme_minimal(base_size = 14) +
      
      labs(
        title = "By Province (coloured by Region)",
        x = "Province",
        y = "Number of sequences",
        fill = "Region"
      ) +
      
      theme(
        legend.position = "none",
        plot.title = element_text(
          size = 15,
          face = "bold",
          margin = margin(b = 15)
        ),
        plot.margin = margin(
          t = 15,
          r = 20,
          b = 15,
          l = 15
        )
      )
    
    ggplotly(
      p,
      tooltip = c("x", "y", "fill")
    ) %>%
      
      layout(
        
        # Put legend below the plot
        showlegend = TRUE,
        
        legend = list(
          orientation = "h",
          x = 0.5,
          xanchor = "center",
          y = -0.12,
          yanchor = "top",
          title = list(
            text = "Region"
          ),
          font = list(
            size = 11
          )
        ),
        
        # Add breathing room
        margin = list(
          t = 70,
          b = 100,
          l = 100,
          r = 30
        ),
        
        # Improve axis labels
        xaxis = list(
          title = "Number of sequences"
        ),
        
        yaxis = list(
          title = "Province",
          automargin = TRUE
        )
        
      )
    
  })
  
  # ===========================================================================
  # STATIC CHOROPLETH MAPS
  # ===========================================================================
  
  # ---------------------------------------------------------------------------
  # Calculate region and province counts together
  # ---------------------------------------------------------------------------
  
  map_counts <- reactive({
    
    df <- filtered_data()
    
    list(
      
      region = df %>%
        filter(
          !is.na(Region_std)
        ) %>%
        count(
          Region_std,
          name = "n"
        ),
      
      province = df %>%
        filter(
          !is.na(Province_std)
        ) %>%
        count(
          Province_std,
          name = "n"
        )
      
    )
    
  })
  
  # ---------------------------------------------------------------------------
  # Generic static choropleth helper
  # ---------------------------------------------------------------------------
  
  count_map_static <- function(
    shape,
    shape_col,
    counts,
    title
  ) {
    
    m <- shape %>%
      
      left_join(
        counts,
        by = setNames(
          if (shape_col == "ADM1_EN") {
            "Region_std"
          } else {
            "Province_std"
          },
          shape_col
        )
      ) %>%
      
      mutate(
        n = tidyr::replace_na(n, 0L)
      )
    
    ggplot(m) +
      
      geom_sf(
        aes(fill = n),
        colour = "white",
        linewidth = 0.15
      ) +
      
      scale_fill_distiller(
        palette = "YlOrRd",
        direction = 1,
        trans = "sqrt",
        name = "Sequences",
        labels = scales::comma
      ) +
      
      theme_void() +
      
      labs(
        title = title
      ) +
      
      theme(
        
        plot.title = element_text(
          size = 15,
          face = "bold",
          hjust = 0.5
        ),
        
        legend.position = "right",
        
        legend.title = element_text(
          size = 10
        ),
        
        legend.text = element_text(
          size = 9
        ),
        
        plot.margin = margin(
          5,
          5,
          5,
          5
        )
        
      )
  }
  
  # ---------------------------------------------------------------------------
  # Region choropleth
  # ---------------------------------------------------------------------------
  
  output$region_map_static <- renderPlot({
    
    counts <- map_counts()
    
    count_map_static(
      shape = phl_region_simp,
      shape_col = "ADM1_EN",
      counts = counts$region,
      title = "By region"
    )
    
  }, res = 100) %>%
    
    bindCache(
      filtered_data()
    )
  
  # ---------------------------------------------------------------------------
  # Province choropleth
  # ---------------------------------------------------------------------------
  
  output$province_map_static <- renderPlot({
    
    counts <- map_counts()
    
    count_map_static(
      shape = phl_prov_simp,
      shape_col = "ADM2_EN",
      counts = counts$province,
      title = "By province"
    )
    
  }, res = 100) %>%
    
    bindCache(
      filtered_data()
    )
  
  # ===========================================================================
  # PHYLOGENETIC TREE
  # ===========================================================================
  
  output$timetree_plotly <- renderPlotly({
    
    pal <- palette_info()
    
    df <- filtered_data()
    
    validate(
      need(
        nrow(df) > 0,
        no_data_msg
      )
    )
    
    df <- colour_df(
      df,
      pal$var
    )
    
    err <- NULL
    
    p <- tryCatch(
      
      plot_timetree_interactive(
        metadata = df,
        region_palette = pal$colours,
        tree_path = NULL,
        n_tip_sample = NULL,
        colour_by = pal$var
      ),
      
      error = function(e) {
        
        err <<- conditionMessage(e)
        
        message(
          "plot_timetree_interactive failed: ",
          err
        )
        
        NULL
      }
    )
    
    validate(
      need(
        !is.null(p),
        paste(
          "The tree can't be drawn:",
          err
        )
      )
    )
    
    p
    
  })
  
  # ===========================================================================
  # INTERACTIVE LEAFLET MAP FOR PHYLOGENETIC TREE
  # ===========================================================================
  
  # ---------------------------------------------------------------------------
  # Base map
  # ---------------------------------------------------------------------------
  
  output$map_points_leaflet <- renderLeaflet({
    
    leaflet() %>%
      
      addTiles() %>%
      
      setView(
        lng = 122,
        lat = 12,
        zoom = 5
      )
    
  })
  
  # ---------------------------------------------------------------------------
  # Prepare spatial data
  # ---------------------------------------------------------------------------
  
  map_points_data <- reactive({
    
    pal <- palette_info()
    
    pts <- colour_df(
      filtered_data(),
      pal$var
    ) %>%
      
      mutate(
        
        lng = suppressWarnings(
          as.numeric(Barangay_centroid_long)
        ),
        
        lat = suppressWarnings(
          as.numeric(Barangay_centroid_lat)
        ),
        
        .val = as.character(.data[[pal$var]])
        
      ) %>%
      
      filter(
        !is.na(lng),
        !is.na(lat)
      )
    
    pts
    
  })
  
  # ---------------------------------------------------------------------------
  # Update markers whenever filters or colour selection change
  # ---------------------------------------------------------------------------
  
  observe({
    
    pal <- palette_info()
    
    pts <- map_points_data()
    
    req(input$colour_by)
    
    # Wait until Leaflet has initialised
    req(input$map_points_leaflet_bounds)
    
    proxy <- leafletProxy(
      "map_points_leaflet",
      session = session
    ) %>%
      
      clearMarkers()
    
    if (nrow(pts) > 0) {
      
      pal_fun <- colorFactor(
        palette = unname(pal$colours),
        domain = pal$domain,
        na.color = "grey70"
      )
      
      proxy %>%
        
        addCircleMarkers(
          
          data = pts,
          
          lng = ~lng,
          lat = ~lat,
          
          color = ~pal_fun(.val),
          fillColor = ~pal_fun(.val),
          
          radius = 4,
          
          stroke = TRUE,
          weight = 1,
          
          fillOpacity = 0.8,
          
          label = ~paste0(
            seq_name,
            " (",
            lineage,
            ")"
          )
          
        )
    }
    
  })
  
  # ===========================================================================
  # DOWNLOADS
  # ===========================================================================
  
  output$download_csv <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "filtered_metadata_",
        Sys.Date(),
        ".csv"
      )
      
    },
    
    content = function(file) {
      
      write.csv(
        filtered_data(),
        file,
        row.names = FALSE
      )
      
    }
  )
  
  output$download_ids <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "sequence_ids_",
        Sys.Date(),
        ".txt"
      )
      
    },
    
    content = function(file) {
      
      writeLines(
        na.omit(filtered_data()$Sample_ID),
        con = file
      )
      
    }
  )
  
  output$download_fasta <- downloadHandler(
    
    filename = function() {
      
      paste0(
        "filtered_sequences_",
        Sys.Date(),
        ".fasta"
      )
      
    },
    
    content = function(file) {
      
      selected_seqs <- fasta_seqs[
        names(fasta_seqs) %in% filtered_data()$Sample_ID
      ]
      
      writeXStringSet(
        selected_seqs,
        filepath = file
      )
      
    }
  )
  
}

# =============================================================================
# RUN APP
# =============================================================================

shinyApp(
  ui = ui,
  server = server
)