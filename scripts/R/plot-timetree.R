plot_timetree <- function(metadata, region_palette) {
  library(ggtree)
  library(treeio)
  library(ggplot2)
  library(dplyr)
  library(here)
  
  # Load tree
  timetree_path <- "analysis/treetime/output/PHL_rabies_dated_tree/timetree.nexus"
  timetree <- read.nexus(timetree_path)
  
  # Ensure seq_name is first column
  metadata <- metadata %>% select(seq_name, everything())
  
  # Convert dates
  metadata$Preferred_date <- as.Date(metadata$Preferred_date, format = "%d-%b-%Y")
  max_date <- max(metadata$Preferred_date, na.rm = TRUE)
  
  # Ensure Region_short exists and is factor with consistent levels
  metadata$Region_short <- factor(metadata$Region_short, levels = names(region_palette))
  
  # Filter metadata to only tips present in tree
  metadata <- metadata %>% filter(seq_name %in% timetree$tip.label)
  
  # Dummy plot to extract x range
  dummy_plot <- ggtree(timetree)
  range_x <- range(dummy_plot$data$x)
  
  # Plot tree
  p <- ggtree(timetree) %<+% metadata +
    geom_tippoint(aes(colour = Region_short), size = 2) +
    theme_tree2() +
    scale_x_continuous(
      name = "Year",
      breaks = seq(floor(range_x[1]), ceiling(range_x[2]), by = 5),
      labels = rev(round(as.numeric(format(max_date, "%Y")) -
                           seq(floor(range_x[1]), ceiling(range_x[2]), by = 5)))
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    scale_colour_manual(values = region_palette,na.value = alpha("grey", 0.5))
  
  return(p)
}
