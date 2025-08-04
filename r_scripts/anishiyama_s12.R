######################
### INITIALIZATION ###
######################

library(cowplot)
library(tidyverse)

# Set working directory #
setwd("~/Desktop/general/projects/clients/2025/001_akiko_nishiyama/figures/doublet_removal/")

# Assign data to variables #
cb.singlets <- read.table("../../data/quality_control/doublets/anishiyama_cellbender_singlets.tsv", sep = "\t")
cr.singlets <- read.table("../../data/quality_control/doublets/anishiyama_cellranger_singlets.tsv", sep = "\t")

cb.doublets <- read.table("../../data/quality_control/doublets/anishiyama_cellbender_doublets.tsv", sep = "\t")
cr.doublets <- read.table("../../data/quality_control/doublets/anishiyama_cellranger_doublets.tsv", sep = "\t")

# Assign statuses to the data #
cb.singlets$Status <- "Singlets"
cr.singlets$Status <- "Singlets"
cb.doublets$Status <- "Doublets"
cr.doublets$Status <- "Doublets"

# Merge singlets and doublets #
cellbender <- rbind(cb.singlets, cb.doublets)
cellranger <- rbind(cr.singlets, cr.doublets)

# Create a list of for easier processing #
merged.data <- list(cellbender, cellranger)
merged.name <- c("CellBender Filtered", "CellRanger Filtered")

# Remove all but list and Seurat objects to save memory #
rm(cb.singlets, cr.singlets, cb.doublets, cr.doublets) & gc(verbose = TRUE, full = TRUE)

##########################
### QUALITY ASSESSMENT ###
##########################

##############################################
# UMI / Expression Distribution Violin Plots #
##############################################

# Visualize UMI counts and general gene expression distributions #

for ( i in seq_along(merged.data) ) {
  
  obj <- merged.data[[i]]
  
  all.title <- paste0(merged.name[[i]], " Features & Counts Distributions")
  
  # All cells & all genes #
  features <- ggplot(obj, aes(x = Status, y = nFeature_RNA, fill = Status)) +
    geom_violin() + ggtitle("Unique Features") + ylab("Number") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank()) + guides(fill = "none")
  
  counts <- ggplot(obj, aes(x = Status, y = nCount_RNA, fill = Status)) +
    geom_violin() + ggtitle("Counts per Gene") + ylab("") + labs(fill = "Samples") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank())
  
  all.filename <- paste0(merged.name[[i]], " Data - Features & Counts Violin.png")
  
  png(all.filename, width = 12, height = 6, units = "in", res = 500)
  print(cowplot::plot_grid(features, counts))
  dev.off()
}

#
# NOTE: All R scripts are ran interactively.
#

