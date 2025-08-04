######################
### INITIALIZATION ###
######################

# Load libraries #
library(tidyverse)
library(ggridges)
library(DOSE)
library(clusterProfiler)
library(cowplot)

# Set working directory #
setwd("~/Desktop/general/projects/clients/2025/001_akiko_nishiyama/figures/differential_expression/gsea/")

# Import some plotting themes and functions #
gsea.data <- readRDS("../../../data/differential_expression/GSEA_results/rds_files/anishiyama_cellbender_GSEA.rds")

counts <- readRDS("../../../data/differential_expression/all_DGE_results/rds_files/anishiyama_cellbender_filtered_dds.rds")

# Set seed for reproducibility #
set.seed(123)

############################
# DEFINE TERMS OF INTEREST #
############################

# Define all GO terms of interest (comma-delimited; spelling and case-sensitive) #
terms <- list("regulation of neurogenesis",
              "voltage-gated channel activity",
              "modulation of chemical synaptic transmission",
              "myelination",
              "axonogenesis"
              )

# Also, define our contrasts #
types <- names(gsea.data)

##################
# RIDGELINE PLOT #
##################

# Create an empty data frame to append results to #
rdg.df <- data.frame()

# For each GO description... #
for (term in terms) {
  
  # For each contrast ... #
  for (type in types) {
    
    # Don't process Vend2 (vascular endothelial) cells #
    if (type == "Vend2") {
      next
    }
    
    enrich.er <- gsea.data[[type]]

    # If the description can be found in said contrasts' GSEA results object #
    if ( term %in% enrich.er@result$Description ) {
      
      # Obtain the relevant GO Category ID #
      term.ids <- filter(enrich.er, Description == term)$ID
      
      # Gather all genes associated with said ID #
      gene.ids <- geneInCategory(enrich.er)[term.ids][[1]]
      
      # Gather all genes and their logFC values based on the aforementnoned set of genes #
      genes.logfc <- enrich.er@geneList[names(enrich.er@geneList) %in% gene.ids]
      
      # Create a data frame from the above data and nullify the rows #
      tmp.df <- data.frame(Symbol = gene.ids, CellType = type, Category = term.ids, log2FC = genes.logfc)
      rownames(tmp.df) <- NULL
      
      # Append to data frame rdg.df #
      rdg.df <- rbind(rdg.df, tmp.df)
    }
  }
  
  # Create a ridgeline plot #
  rdg.plot <- ggplot(rdg.df, aes(x = log2FC, y = CellType, fill = CellType)) +
    geom_density_ridges(alpha = 0.7) +
    theme(plot.title = element_text(size = 15, hjust = 0.5),
          axis.title = element_text(size = 14),
          axis.text = element_text(size = 12),
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 10),
          legend.position = "bottom") +
    guides(fill = guide_legend(nrow = 1),
           fill = "none", color = "none")

  plot_title <- ggdraw() + draw_label(term, size = 15)
  
  # Display the ridgeline plot with its title #
  rdg.plot <- plot_grid(plot_title,
                        plot_grid(rdg.plot, ncol = 1),
                        nrow = 2, rel_heights=c(0.1, 1))
  
  # Create file names #
  filename <- paste0(term, " (GSEA).pdf")
  
  # Save the plot to a PDF #
  ggsave(filename, plot = rdg.plot, device = "pdf",
         path = ".", width = 7, height = 5, units = "in", dpi = 500)
  
  # Clear the "rdf.df" data frame #
  rdg.df <- data.frame()
}

#
# NOTE: All R scripts are ran interactively.
#

