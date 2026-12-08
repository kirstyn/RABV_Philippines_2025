# ============================================================
# Plot FastTree phylogeny with metadata
# ============================================================

library(tidyverse)
library(ape)
library(ggtree)
library(phangorn)

# ------------------------------------------------------------
# 1. Input files
# ------------------------------------------------------------
# tree_file <- "September2026/20260923_phl_combined_sequences.fasttree"
tree_file <- "processed_data/processed_sequences/20261204_updated_alignment.ft.tre"
# metadata_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-09-23_n1099.csv"
metadata_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-09-23_n1099.csv"

tree <- read.tree(tree_file)
metadata <- read_csv(metadata_file, show_col_types = FALSE)

# ------------------------------------------------------------
# 2. Clean tree tip labels
# ------------------------------------------------------------

tree$tip.label <- tree$tip.label %>%
  gsub("__.*", "", .) %>%
  trimws()


# Clean metadata sequence names
metadata <- metadata %>%
  mutate(
    seq_name = trimws(seq_name)
  )

# ------------------------------------------------------------
# 3. Make comparison tables
# ------------------------------------------------------------

tree_tips <- tibble(
  seq_name = tree$tip.label
)

metadata_names <- metadata %>%
  select(seq_name) %>%
  distinct()

str(tree_tips)
# ------------------------------------------------------------
# 4. Check number of matches
# ------------------------------------------------------------

sum(tree_tips$seq_name %in% metadata_names$seq_name)

length(tree_tips$seq_name)

nrow(metadata_names)

# Percentage of tree tips with metadata
mean(tree_tips$seq_name %in% metadata_names$seq_name) * 100

# ------------------------------------------------------------
# 5. Tree tips NOT found in metadata
# ------------------------------------------------------------

missing_metadata <- tree_tips %>%
  anti_join(metadata_names, by = "seq_name")

missing_metadata

# ------------------------------------------------------------
# 6. Metadata sequences NOT found in tree
# ------------------------------------------------------------

missing_tree <- metadata_names %>%
  anti_join(tree_tips, by = "seq_name")

missing_tree

# ------------------------------------------------------------
# 7. Midpoint root and ladderise tree
# ------------------------------------------------------------

tree_rooted <- midpoint(tree)

tree_rooted <- ladderize(
  tree_rooted,
  right = FALSE
)

# ------------------------------------------------------------
# 8. Prepare ONLY the metadata needed for plotting
# ------------------------------------------------------------

tree_metadata <- metadata %>%
  select(
    seq_name,
    Region_std,
    Province_std,
    decimal_date, 
    Preferred_date
  ) %>%
  distinct(seq_name, .keep_all = TRUE)

# ------------------------------------------------------------
# 9. Build ggtree object
# ------------------------------------------------------------

tree_plot <- ggtree(tree_rooted)

# ------------------------------------------------------------
# 10. Attach metadata ONCE
# ------------------------------------------------------------

tree_plot$data <- tree_plot$data %>%
  left_join(
    tree_metadata,
    by = c("label" = "seq_name")
  ) %>%
  mutate(
    Year = lubridate::year(lubridate::dmy(Preferred_date))  )
tree_metadata <- metadata %>%
  select(
    seq_name,
    Region_std,
    Province_std,
    Preferred_date, 
    Major_Island
  ) %>%
  distinct(seq_name, .keep_all = TRUE) %>%
  mutate(
    Year = lubridate::year(
      lubridate::dmy(Preferred_date)
    )
  )

tree_plot <- ggtree(tree_rooted, size = 0.25)

tree_plot$data <- tree_plot$data %>%
  left_join(
    tree_metadata,
    by = c("label" = "seq_name")
  )

year_shapes <- c(
  "2012" = 16,
  "2013" = 17,
  "2017" = 15,
  "2021" = 18,
  "2022" = 3,
  "2023" = 7,
  "2024" = 8,
  "2025" = 4,
  "2026" = 1
)

tree_plot +
  geom_tippoint(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Region_std == "Mimaropa Region",
          !is.na(Year)
        )
    },
    aes(
      colour = Province_std,
      shape = factor(Year)
    ),
    size = 2
  ) +
  scale_shape_manual(values = year_shapes) +
  theme_tree2() +
  labs(
    colour = "Province",
    shape = "Year"
  )



# label with sample name 
tree_plot +
  geom_tippoint(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Region_std == "Mimaropa Region",
          !is.na(Year)
        )
    },
    aes(
      colour = Province_std,
      shape = factor(Year)
    ),
    size = 2
  ) +
  geom_tiplab(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Region_std == "Mimaropa Region",
          !is.na(Year)
        )
    },
    aes(label = label),
    size = 1.8,
    offset = 0.01,
    linesize = 0.2
  )+
  scale_shape_manual(values = year_shapes) +
  theme_tree2() +
  labs(
    colour = "Province",
    shape = "Year"
  )


# highlight 5 most recent 
recent_5 <- tree_plot$data %>%
  filter(
    isTip,
    Region_std == "Mimaropa Region",
    !is.na(Preferred_date)
  ) %>%
  mutate(
    parsed_date = lubridate::dmy(Preferred_date)
  ) %>%
  arrange(desc(parsed_date)) %>%
  slice_head(n = 5)

recent_5 %>%
  select(label, Preferred_date, Province_std, Year)

recent_5_labels <- recent_5 %>%
  arrange(y) %>%
  mutate(
    label_y = y + c(-0.6, -0.1, 0.1, 0.6, 0.2)
  )
  

tree_plot +
  # All Mimaropa cases
  geom_tippoint(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Region_std == "Mimaropa Region",
          !is.na(Year)
        )
    },
    aes(
      colour = Province_std,
      shape = factor(Year)
    ),
    size = 3
  ) +
  
  # Highlight the 5 most recent
  geom_tippoint(
    data = recent_5,
    shape = 21,
    size = 4,
    fill = NA,
    colour = "black",
    stroke = 1
  ) +
  
  # Label ONLY the 5 most recent
  geom_segment(
    data = recent_5_labels,
    aes(
      x = x,
      xend = x,
      y = y,
      yend = label_y
    ),
    linewidth = 0.3
  ) +
geom_text(
  data = recent_5_labels,
  aes(
    x = x,
    y = label_y,
    label = label
  ),
  size = 2.5,
  hjust = -0.5, 
  vjust=-0.1
)+
  
  scale_shape_manual(values = year_shapes) +
 # theme_tree2() +
  labs(
    colour = "Province",
    shape = "Year"
  )+
  
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13)
  )+
  geom_text2(
    aes(
      label = label
    ),
    hjust = -0.3,
    size = 0.4
  ) +


geom_tippoint(
  data = function(x) {
    x %>%
      filter(
        isTip,
        !is.na(Province_std)
      )
  },
  aes(
    colour = Province_std,
    shape = factor(Year)
  ),
  size = 3
)

############################
## Plot with region coloured
############################

#### Colour palette for region 
library(Polychrome)

# Get the regions actually present
regions <- sort(unique(
  tree_plot$data$Region_std[
    tree_plot$data$isTip &
      !tree_plot$data$isTip == FALSE
  ]
))

regions <- regions[!is.na(regions)]

# Generate 15 maximally distinct colours
region_palette <- createPalette(
  N = length(regions),
  seedcolors = c(
    "#E41A1C",
    "#377EB8",
    "#4DAF4A",
    "#984EA3",
    "#FF7F00"
  )
)

names(region_palette) <- regions

region_palette
region_palette <- c(
  region_palette,
  "Unknown" = "grey70"
)

# then all tips coloured by region 
tree_plot +
  
  # ==================================================
# NON-MIMAROPA: colour by Region
# ==================================================
geom_tippoint(
  data = function(x) {
    x %>%
      filter(
        isTip,
        Region_std != "Mimaropa Region",
        !is.na(Region_std)
      )
  },
  aes(colour =Region_std ),
  size = 1.5
) +
  scale_colour_manual(
    values = region_palette,
    name = "Region"
  )+
  
  # scale_colour_viridis_d(
  #   name = "Region"
  # ) +
  
  # Start a completely new colour scale
  ggnewscale::new_scale_colour() +
  
  # ==================================================
# MIMAROPA: colour by Province + shape by Year
# ==================================================
geom_tippoint(
  data = function(x) {
    x %>%
      filter(
        isTip,
        Region_std == "Mimaropa Region",
        !is.na(Year)
      )
  },
  aes(
    colour = Province_std,
    shape = factor(Year)
  ),
  size = 3
) +
  new_scale_colour()+
  scale_colour_viridis_d(
    name = "Mimaropa Province"
  ) +
  scale_shape_manual(
    values = year_shapes,
    name = "Year"
  ) +
  scale_colour_viridis_d(
    name = "Region",
    option = "D"
  )+
  
  # ==================================================
# Highlight the 5 most recent Mimaropa cases
# ==================================================
geom_tippoint(
  data = recent_5,
  shape = 21,
  size = 4,
  fill = NA,
  colour = "black",
  stroke = 1
) +
  
  # ==================================================
# Labels for the 5 most recent
# ==================================================
geom_segment(
  data = recent_5_labels,
  aes(
    x = x,
    xend = x,
    y = y,
    yend = label_y
  ),
  linewidth = 0.3
) +
  
  geom_text(
    data = recent_5_labels,
    aes(
      x = x,
      y = label_y,
      label = label
    ),
    size = 2.5,
    hjust = -0.5,
    vjust = -0.1
  ) +
  
  labs(
    shape = "Year"
  ) +
  
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13)
  )


# marinduque
# Get all Marinduque tip labels
marinduque_ids <- tree_plot$data %>%
  filter(
    isTip,
    Province_std == "Romblon"
  ) %>%
  pull(label)

length(marinduque_ids)

marinduque_mrca <- ape::getMRCA(
  tree_rooted,
  marinduque_ids
)

marinduque_mrca

marinduque_subtree <- ape::extract.clade(
  tree_rooted,
  node = marinduque_mrca
)
marinduque_plot <- ggtree(
  marinduque_subtree,
  size = 0.3
)

marinduque_plot$data <- marinduque_plot$data %>%
  left_join(
    tree_metadata,
    by = c("label" = "seq_name")
  )
marinduque_plot +
  geom_tippoint(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Province_std == "Romblon"
        )
    },
    colour = "red",
    size = 3
  ) +
  geom_tippoint(
    data = function(x) {
      x %>%
        filter(
          isTip,
          Province_std != "Romblon"
        )
    },
    colour = "grey60",
    size = 1.5
  )+  geom_text2(
    aes(
      label = label
    ),
    hjust = -0.3,
    size = 0.4
  ) 
  
