######################
### INITIALIZATION ###
######################

library(clusterProfiler, lib.loc = "~/software/rlibs/v4.3.3/")
library(DESeq2)
library(org.Mm.eg.db, lib.loc = "~/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/08_differential_expression/")

# Set a seed for reproducibility #
set.seed(123)

#############
# Read Data #
#############

# Read our raw counts data #
#
# NOTE
# Datasets 1 and 3 did not work particularly well. We will only use dataset 2 here. This script #
# will work for any of the three; only the integer in the counts RDS files needs to be changed. # 
#

matrix <- readRDS("rds_files/anishiyama_cellbender_annotated_pseudobulk_counts_2.rds")

# Create a list of cell types to analyze #
types <- colnames(matrix) %>% gsub(".*_","",.) %>% gsub("-.*","",.) %>% unique

# Create several lists to store results #
dds <- filtered.dds <- list()
results <- sig.results <- list()
gene.vectors <- gsea.results <- list()

# For each cell type ... #
for ( type in types ) {

  # Extract the counts data for that cell type in each sample #
  cell.mat <- matrix[,grepl(type, colnames(matrix))]

  # Create a colNames dataframe with sample and variable information #
  colNames <- data.frame(colnames(cell.mat), stringr::str_split(colnames(cell.mat), "_", simplify = TRUE))

  # Clean up the colNames dataframe #
  colNames$X4 <- gsub(".*-", "", colNames$X3)
  colNames$X3 <- gsub("-.*", "", colNames$X3)

  # Add clearer column names to colNames #
  colnames(colNames) <- c("Combined", "Sample", "Sex", "CellType", "Condition")

  # If the cell type of interest is present in all samples and all colName columns are properly present #
  if ( dim(colNames)[1] == 5 & dim(colNames)[2] == 5 ) {

    # Print a message to describe the cell type we are analyzing #
    cat("Now analyzing cell type:", type, "\n")
    
    # Create a DESeq dataset from the raw counts data using a ~sex+condition design #
    dds[[type]] <- DESeqDataSetFromMatrix(countData = cell.mat, colData = colNames, design = ~Sex + Condition)

    # Filter out genes with very low expression across samples #
    keep <- rowSums(counts(dds[[type]]) > 20) >= 2
    filtered.dds[[type]] <- dds[[type]][keep,]
    
    # Run DESeq #
    filtered.dds[[type]] <- DESeq(filtered.dds[[type]])

    # Plot dispersion estimates for each cell type #
    fig.title <- paste0("dsp_plots/", type, "_Dispersion_Plot.png")
    png(fig.title, width = 8, height = 8, units = "in", res = 400)
      plotDispEsts(filtered.dds[[type]])
      title(type)
    dev.off()
    
    # Extract "Vehicle vs. Control" DGE results and sort by rowname #
    results[[type]] <- results(filtered.dds[[type]], name = "Condition_Vehicle_vs_Control")
    results[[type]] <- results[[type]][order(rownames(results[[type]])),]

    # Merge the DGE results with counts to allow for easier downstream data explortation #
    results[[type]] <- merge(results[[type]], counts(filtered.dds[[type]]), by = "row.names")
    rownames(results[[type]]) <- results[[type]]$Row.names
    results[[type]]$Row.names <- NULL
    
    # Sort results by adjusted p-value and extract only significant results #
    results[[type]] <- results[[type]][order(results[[type]]$padj),]
    sig.results[[type]] <- results[[type]][which(results[[type]]$padj < 0.1 & abs(results[[type]]$log2FoldChange) > 1),]

  } else {

    # If the cell type is not present in all five samples or if colNames is malformed, print a warning #
    warning(paste("NOT analyzing cell type:", type, "\n"),
      paste("Cell type is not found in all samples or its colNames dataframe is malformed.\n"))
    
  }
  
  # Create a sorted vector of logFC values with gene names #
  gene.vectors[[type]] <- results[[type]]$log2FoldChange
  names(gene.vectors[[type]]) <- rownames(results[[type]])
  gene.vectors[[type]] <- sort(gene.vectors[[type]], decreasing = TRUE)
  
  # Perform Gene Set Enrichment analyses #
  gsea.results[[type]] <- gseGO(gene.vectors[[type]], ont = "ALL", OrgDb = org.Mm.eg.db, keyType = "SYMBOL")
  
}

# Write data to RDS files to save progress #
saveRDS(filtered.dds, "rds_files/anishiyama_cellbender_filtered_dds.rds")
saveRDS(results, "rds_files/anishiyama_cellbender_DGE_results.rds")
saveRDS(sig.results, "rds_files/anishiyama_cellbender_sigDGE_results.rds")
saveRDS(gsea.results, "rds_files/anishiyama_cellbender_GSEA.rds")

# Write results to tables for easier parsing #
for (type in types) {
  
  # Create filenames #
  results.fname <- paste0("tsv_files/anishiyama_cellbender_", type, "_DGE_results.tsv")
  sig.results.fname <- paste0("tsv_files/anishiyama_cellbender_", type, "_sigDGE_results.tsv")
  gsea.results.fname <- paste0("tsv_files/anishiyama_cellbender_", type, "_GSEA_results.tsv")
  
  # Write files #
  write.table(results[[type]], results.fname)
  write.table(sig.results[[type]], sig.results.fname)
  write.table(gsea.results[[type]], gsea.results.fname)

}

#
# NOTE: All R scripts are ran interactively.
#

