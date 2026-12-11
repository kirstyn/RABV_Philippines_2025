# ============================================================
# Plot FastTree phylogeny with metadata
# ============================================================

library(tidyverse)
library(ape)
library(ggtree)
library(phangorn)
library(ggnewscale)

# ------------------------------------------------------------
# 1. Input files
# ------------------------------------------------------------
# tree_file <- "September2026/20260923_phl_combined_sequences.fasttree"
tree_file <- "processed_data/processed_sequences/20261209_updated_alignment_wOutgroups.ft.tre"
# metadata_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-09-23_n1099.csv"
metadata_file <- "processed_data/processed_metadata/gathered_metadata/final/PHL_metadata_matchedToSeq_2026-12-09_n825.csv"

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

# tree_rooted <- midpoint(tree)
# 
# tree_rooted <- ladderize(
#   tree_rooted,
#   right = FALSE
# )
# ------------------------------------------------------------
# 7. Root on outgroups (tip labels containing "sea2") and ladderise tree
# ------------------------------------------------------------

outgroup_tips <- grep("sea2", tree$tip.label, ignore.case = TRUE, value = TRUE)

if (length(outgroup_tips) == 0) {
  stop("No tips contain 'sea2'. Check tip labels with head(tree$tip.label).")
}
message("Outgroup tips (", length(outgroup_tips), "): ",
        paste(outgroup_tips, collapse = ", "))

# Unroot first so root() starts from a clean state
tree_unrooted <- ape::unroot(tree)

# Warn if the outgroup isn't a single clade; the root will then sit on the
# branch nearest the outgroup tips, but they may not form a clean basal group
if (!ape::is.monophyletic(tree_unrooted, outgroup_tips)) {
  warning("The 'sea2' tips are not monophyletic in this tree. ",
          "Check the rooted tree before using it.")
}

tree_rooted <- ape::root(tree, outgroup = outgroup_tips[1], resolve.root = TRUE)
tree_rooted <- ape::ladderize(tree_rooted, right = FALSE)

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
 # layout_dendrogram() +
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
  
  # theme(
  #   legend.text = element_text(size = 12),
  #   legend.title = element_text(size = 13)
  # )+
  geom_text2(
    aes(
      label = label
    ),
    hjust = -0.3,
    size = 0.4
  )
#+
# 
# 
# geom_tippoint(
#   data = function(x) {
#     x %>%
#       filter(
#         isTip,
#         !is.na(Province_std)
#       )
#   },
#   aes(
#     colour = Province_std,
#     shape = factor(Year)
#   ),
#   size = 3
# )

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


# ============================================================
# A. Flag sequences from the last N days
# ============================================================
cutoff_date <- Sys.Date() - 360     # defined BEFORE it's used

tree_metadata <- metadata %>%
  select(
    seq_name,
    Case_no,
    Region_std,
    Province_std,
    Municipality_std,
    Barangay_std_stage2,
    Preferred_date,
    Major_Island,
    lineage
  ) %>%
  distinct(seq_name, .keep_all = TRUE) %>%
  mutate(
    parsed_date = lubridate::dmy(Preferred_date),
    Year = lubridate::year(parsed_date),
    recent = !is.na(parsed_date) & parsed_date >= cutoff_date,
    lineage_plot = coalesce(
      na_if(str_trim(as.character(lineage)), ""),
      "Unassigned"
    ),
    tip_label = paste0(
      Case_no, " | ",
      Municipality_std, " | ",
      Barangay_std_stage2, " | ",
      format(parsed_date, "%d %b %Y")
    )
  )

# ============================================================
# Lineage colour palette
# ============================================================

lineage_levels <- sort(unique(tree_metadata$lineage_plot))

lineage_palette <- scales::hue_pal()(length(lineage_levels))
names(lineage_palette) <- lineage_levels

lineage_palette

recent_tips <- tree_metadata %>%
  filter(recent, seq_name %in% tree_rooted$tip.label) %>%
  pull(seq_name)

message(length(recent_tips), " sequences since ", cutoff_date)

# ============================================================
# Rebuild tree with metadata
# ============================================================

tree_plot <- ggtree(tree_rooted, size = 0.25)

tree_plot$data <- tree_plot$data %>%
  left_join(
    tree_metadata,
    by = c("label" = "seq_name")
  ) %>%
  mutate(
    recent = replace_na(recent, FALSE),
    tip_label = coalesce(tip_label, label),
    lineage_plot = coalesce(lineage_plot, "Unassigned")
  )

# ============================================================
# Lineage palette (consistent across all provinces)
# ============================================================

lineage_levels <- sort(unique(tree_metadata$lineage_plot))

lineage_palette <- scales::hue_pal()(length(lineage_levels))
names(lineage_palette) <- lineage_levels

# ============================================================
# Lineage through time: individual province
# ============================================================

plot_province_lineage_timeline <- function(province) {
  
  d <- tree_metadata %>%
    filter(
      Province_std == province,
      !is.na(parsed_date)
    ) %>%
    mutate(
      lineage_plot = factor(
        lineage_plot,
        levels = lineage_levels
      )
    )
  
  if (nrow(d) == 0) {
    warning("No dated sequences found for ", province)
    return(NULL)
  }
  
  # Keep the same jitter for the points and recent-sequence outlines
  jit <- position_jitter(
    width = 0,
    height = 0.12,
    seed = 1
  )
  
  ggplot(
    d,
    aes(
      x = parsed_date,
      y = lineage_plot
    )
  ) +
    
    # All sequences, coloured by lineage
    geom_point(
      aes(fill = lineage_plot),
      shape = 21,
      colour = "grey30",
      size = 2.5,
      alpha = 0.8,
      stroke = 0.3,
      position = jit
    ) +
    
    # Outline recent sequences
    geom_point(
      data = filter(d, recent),
      shape = 21,
      fill = NA,
      colour = "black",
      size = 3.5,
      stroke = 1,
      position = jit
    ) +
    
    scale_fill_manual(
      values = lineage_palette,
      name = "Lineage",
      drop = FALSE
    ) +
    
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y",
      expand = expansion(mult = c(0.02, 0.05))
    ) +
    
    labs(
      title = province,
      subtitle = paste0(
        nrow(d), " sequences with sample dates; ",
        sum(d$recent, na.rm = TRUE), " recent"
      ),
      x = "Sample date",
      y = "Lineage",
      caption = paste(
        "Each point represents one sequence.",
        "Outlined points represent sequences sampled within the recent time window.",
        "Sequence counts reflect available sampling, not incidence or prevalence."
      )
    ) +
    
    theme_minimal(base_size = 11) +
    
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom",
      axis.text.y = element_text(size = 9),
      panel.grid.minor = element_blank()
    )
}
# ============================================================
# B. Highlight recent sequences on the full tree
# (needs region_palette from your earlier palette section)
# ============================================================
p_full <- tree_plot +
  geom_tippoint(
    data = ~ filter(.x, isTip, !is.na(Region_std)),
    aes(colour = Region_std), size = 1, alpha = 0.5
  ) +
  scale_colour_manual(values = region_palette, name = "Region", na.value = "grey70") +
  ggnewscale::new_scale_colour() +
  geom_tippoint(
    data = ~ filter(.x, isTip, recent),
    shape = 21, size = 3.5, fill = "red", colour = "black", stroke = 0.6
  ) +
  geom_tiplab(
    data = ~ filter(.x, isTip, recent),
    aes(label = tip_label),
    size = 2, offset = 0.002, colour = "red"
  ) +
  theme_tree2()

p_full

# ============================================================
# C. Group recent sequences into clusters
# ============================================================
cluster_h <- 0.01

if (length(recent_tips) > 1) {
  d  <- cophenetic.phylo(tree_rooted)[recent_tips, recent_tips]
  hc <- hclust(as.dist(d), method = "single")
  clusters <- cutree(hc, h = cluster_h)
} else {
  clusters <- setNames(1, recent_tips)
}

table(clusters)

# ============================================================
# D. Find a node to zoom on for each cluster
# ============================================================
n_up <- 3

get_zoom_node <- function(tips, tree, n_up = 2) {
  node <- if (length(tips) == 1) {
    match(tips, tree$tip.label)
  } else {
    ape::getMRCA(tree, tips)
  }
  anc <- phangorn::Ancestors(tree, node, type = "all")
  anc <- anc[anc != (length(tree$tip.label) + 1)]   # don't climb to the root
  if (length(anc) == 0) return(node)
  anc[min(n_up, length(anc))]
}

cluster_nodes <- map(
  split(names(clusters), clusters),
  get_zoom_node, tree = tree_rooted, n_up = n_up
)

# ============================================================
# E. Plot one subtree per cluster
# ============================================================
plot_cluster_subtree <- function(node, cluster_id) {
  sub <- ape::extract.clade(tree_rooted, node = node)
  
  p <- ggtree(sub, size = 0.4)
  p$data <- p$data %>%
    left_join(tree_metadata, by = c("label" = "seq_name")) %>%
    mutate(
      recent    = replace_na(recent, FALSE),
      tip_label = coalesce(tip_label, label)
    )
  
  p +
    geom_tippoint(
      data = ~ filter(.x, isTip, !recent),
      aes(colour = Province_std), size = 2
    ) +
    geom_tippoint(
      data = ~ filter(.x, isTip, recent),
      aes(colour = Province_std),
      shape = 21, size = 4, stroke = 1, fill = "black"
    ) +
    geom_tiplab(
      data = ~ filter(.x, isTip),
      aes(label = tip_label, fontface = ifelse(recent, "bold", "plain")),
      size = 2.2, offset = 0.001
    ) +
    theme_tree2() +
    labs(
      title  = paste0("Cluster ", cluster_id, " (", Ntip(sub), " tips)"),
      colour = "Province"
    ) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(10, 80, 10, 10))
}

subtree_plots <- imap(cluster_nodes, ~ plot_cluster_subtree(.x, .y))   # was missing

subtree_plots[[1]]
subtree_plots[[2]]

# ============================================================
# Plot phylogeny highlighting one province by lineage
# ============================================================

plot_province_lineages <- function(province, labels = FALSE) {
  
  # Get tips belonging to this province
  province_tips <- tree_plot$data %>%
    filter(
      isTip,
      Province_std == province
    )
  
  if (nrow(province_tips) == 0) {
    warning("No tree tips found for ", province)
    return(NULL)
  }
  
  # Plot the full tree
  p <- tree_plot +
    
    # All tips in grey for phylogenetic context
    geom_tippoint(
      data = tree_plot$data %>% filter(isTip),
      colour = "grey80",
      size = 1
    ) +
    
    # Focal province coloured by lineage
    geom_tippoint(
      data = province_tips,
      aes(colour = lineage_plot),
      size = 2.5
    ) +
    
    scale_colour_manual(
      values = lineage_palette,
      name = "Lineage",
      na.value = "grey50",
      drop = FALSE
    ) +
    
    theme_tree2() +
    
    labs(
      title = province,
      subtitle = paste0(
        nrow(province_tips),
        " sequences from ",
        province
      )
    ) +
    
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold"),
      plot.margin = margin(5, 100, 5, 5)
    ) +
    
    coord_cartesian(clip = "off")
  
  # Optionally label sequences from the focal province
  if (labels) {
    p <- p +
      geom_tiplab(
        data = province_tips,
        aes(label = tip_label),
        size = 1.8,
        offset = 0.002
      )
  }
  
  return(p)
}

# ============================================================
# Generate one plot per province
# ============================================================

provinces <- tree_plot$data %>%
  filter(isTip, !is.na(Province_std)) %>%
  pull(Province_std) %>%
  unique() %>%
  sort()

province_plots <- setNames(
  map(
    provinces,
    ~ plot_province_lineages(.x, labels = FALSE)
  ),
  provinces
)

# View individual plots
province_plots[["Romblon"]]
province_plots[["Palawan"]]

walk(province_plots, print)

# ============================================================
# Save province plots
# ============================================================

province_plot_dir <- "reports/province_lineage_plots"

dir.create(
  province_plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

walk2(
  province_plots,
  names(province_plots),
  ~ ggsave(
    filename = file.path(
      province_plot_dir,
      paste0(
        str_replace_all(.y, "[^A-Za-z0-9_-]", "_"),
        "_lineage_tree.png"
      )
    ),
    plot = .x,
    width = 12,
    height = 8,
    dpi = 300,
    limitsize = FALSE
  )
)

# ============================================================
# Generate lineage timelines for all provinces
# ============================================================

provinces <- tree_metadata %>%
  filter(!is.na(Province_std)) %>%
  distinct(Province_std) %>%
  arrange(Province_std) %>%
  pull(Province_std)

province_lineage_plots <- setNames(
  map(
    provinces,
    plot_province_lineage_timeline
  ),
  provinces
)

# View an individual plot
province_lineage_plots[["Romblon"]]

# Print all plots
walk(province_lineage_plots, print)

# ============================================================
# Lineage diversity through time
# ============================================================

library(tidyverse)
library(lubridate)

diversity_data <- tree_metadata %>%
  filter(
    !is.na(Province_std),
    !is.na(parsed_date),
    !is.na(lineage_plot),
    lineage_plot != "Unassigned"
  ) %>%
  mutate(
    Year = year(parsed_date)
  ) %>%
  group_by(Province_std, Year, lineage_plot) %>%
  summarise(
    n = n(),
    .groups = "drop"
  )

# ============================================================
# Calculate diversity metrics
# ============================================================

lineage_diversity <- diversity_data %>%
  group_by(Province_std, Year) %>%
  summarise(
    n_sequences = sum(n),
    n_lineages = n_distinct(lineage_plot),
    
    # Shannon diversity index
    shannon = {
      proportions <- n / sum(n)
      -sum(proportions * log(proportions))
    },
    
    # Effective number of lineages (exponential Shannon)
    effective_lineages = exp(shannon),
    
    .groups = "drop"
  )

lineage_diversity

# ============================================================
# Plot: observed lineage richness
# ============================================================

p_richness <- ggplot(
  lineage_diversity,
  aes(
    x = Year,
    y = n_lineages
  )
) +
  geom_line(
    aes(group = Province_std),
    colour = "grey60",
    linewidth = 0.5
  ) +
  geom_point(
    aes(colour = Province_std, size = n_sequences)
  ) +
  scale_x_continuous(
    breaks = scales::pretty_breaks()
  ) +
  labs(
    title = "Observed rabies virus lineage richness through time",
    x = "Year",
    y = "Number of lineages detected",
    colour = "Province",
    size = "Sequences",
    caption = paste(
      "Each point represents one province-year combination.",
      "Richness is the number of distinct lineages among sampled sequences.",
      "Values are influenced by sampling effort."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_richness

# ============================================================
# Plot: Shannon lineage diversity
# ============================================================

p_shannon <- ggplot(
  lineage_diversity,
  aes(
    x = Year,
    y = shannon,
    colour = Province_std
  )
) +
  geom_line(
    aes(group = Province_std),
    linewidth = 0.6
  ) +
  geom_point(
    aes(size = n_sequences)
  ) +
  scale_x_continuous(
    breaks = scales::pretty_breaks()
  ) +
  labs(
    title = "Rabies virus lineage diversity through time",
    x = "Year",
    y = "Shannon diversity index",
    colour = "Province",
    size = "Sequences",
    caption = paste(
      "Higher Shannon values indicate greater lineage diversity.",
      "Values are influenced by sampling effort and lineage assignment."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_shannon

# ============================================================
# Plot: effective number of lineages
# ============================================================

p_effective <- ggplot(
  lineage_diversity,
  aes(
    x = Year,
    y = effective_lineages,
    colour = Province_std
  )
) +
  geom_line(
    aes(group = Province_std),
    linewidth = 0.6
  ) +
  geom_point(
    aes(size = n_sequences)
  ) +
  scale_x_continuous(
    breaks = scales::pretty_breaks()
  ) +
  labs(
    title = "Effective number of rabies virus lineages through time",
    x = "Year",
    y = "Effective number of lineages",
    colour = "Province",
    size = "Sequences",
    caption = paste(
      "Effective number of lineages = exp(Shannon diversity).",
      "This represents the number of equally abundant lineages",
      "that would produce the observed diversity."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_effective

