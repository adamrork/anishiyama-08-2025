######################
### INITIALIZATION ###
######################

library(hdf5r)
library(Seurat)
library(tidyseurat, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/03_merging/")

#####################
### PREPROCESSING ###
#####################

#############
# Read Data #
#############

# Create lists to store file paths #
rw.paths <- list()
cr.paths <- list()
cb.paths <- list()

# Assign data directory paths to variables #
rw.dir <- "/core/cbc/core_projects/2025/anishiyama2025/counts_matrices/cellranger_raw/h5_files/"
cr.dir <- "/core/cbc/core_projects/2025/anishiyama2025/counts_matrices/cellranger_filtered/h5_files/"
cb.dir <- "/core/cbc/core_projects/2025/anishiyama2025/counts_matrices/cellbender_filtered/h5_files/"

# Create a vector of sample names to complete file paths #
samples <- c("SC2400734_29-2-2", "SC2400735_29-2-5", "SC2400840_29-2-1", "SC2400841_28-4-2", "SC2400842_28-5-5")

# Generate lists of file paths #
for ( sample in samples ) {

    rw.paths[[sample]] <- paste0(rw.dir, sample, "_raw_matrix.h5")
    cr.paths[[sample]] <- paste0(cr.dir, sample, "_filtered_matrix.h5")
    cb.paths[[sample]] <- paste0(cb.dir, sample, "_cellbender_filtered_reformatted.h5")
}

# Write data to lists #
rw.data <- lapply(rw.paths, Read10X_h5)
cr.data <- lapply(cr.paths, Read10X_h5)
cb.data <- lapply(cb.paths, Read10X_h5)

#########################
# Create Seurat Objects #
#########################

# Write (minimally filtered) Seurat objects to lists #
rw.so <- mapply(CreateSeuratObject, counts = rw.data, project = names(rw.data),
	             min.cells = 3, min.features = 100, SIMPLIFY = FALSE)
cr.so <- mapply(CreateSeuratObject, counts = cr.data, project = names(cr.data),
	             min.cells = 3, min.features = 100, SIMPLIFY = FALSE)
cb.so <- mapply(CreateSeuratObject, counts = cb.data, project = names(cb.data),
	             min.cells = 3, min.features = 100, SIMPLIFY = FALSE)

##############
# Merge Data #
##############

# Merge raw counts data #
rw.merged <- merge(x = rw.so[[1]], y = rw.so[2:5],
                   add.cell.ids = names(rw.so), project = "raw.counts")
cr.merged <- merge(x = cr.so[[1]], y = cr.so[2:5],
                   add.cell.ids = names(cr.so), project = "cellranger.counts")
cb.merged <- merge(x = cb.so[[1]], y = cb.so[2:5],
                   add.cell.ids = names(cb.so), project = "cellbender.counts")

# Calculate the proportion of each cell's counts that are mitochondrial #
rw.merged[["percent.mito"]] <- PercentageFeatureSet(rw.merged, pattern = "^mt-")
cr.merged[["percent.mito"]] <- PercentageFeatureSet(cr.merged, pattern = "^mt-")
cb.merged[["percent.mito"]] <- PercentageFeatureSet(cb.merged, pattern = "^mt-")

# Calculate the proportion of each cell's counts that are ribosomal #
rw.merged[["percent.ribo"]] <- PercentageFeatureSet(rw.merged, pattern = "^Rp")
cr.merged[["percent.ribo"]] <- PercentageFeatureSet(cr.merged, pattern = "^Rp")
cb.merged[["percent.ribo"]] <- PercentageFeatureSet(cb.merged, pattern = "^Rp")

# Calculate the proportion of each cell's counts that are Malat1 #
rw.merged[["percent.malat1"]] <- PercentageFeatureSet(rw.merged, pattern = "Malat1")
cr.merged[["percent.malat1"]] <- PercentageFeatureSet(cr.merged, pattern = "Malat1")
cb.merged[["percent.malat1"]] <- PercentageFeatureSet(cb.merged, pattern = "Malat1")

# Create a list to make operations easier going forward #
pre.qc.data <- list(rw.merged, cr.merged, cb.merged)
names(pre.qc.data) <- c("raw.counts", "cellranger.counts", "cellbender.counts")

# Remove all but merged objects and call garbage collector to save memory #
rm(rw.dir, rw.paths, rw.data, rw.so, rw.merged,
   cr.dir, cr.paths, cr.data, cr.so, cr.merged,
   cb.dir, cb.paths, cb.data, cb.so, cb.merged,
   samples) ; gc(verbose = TRUE, full = TRUE)

# Write data to TSV files for export #
write.table(as_tibble(pre.qc.data[[1]]), "tsv_files/anishiyama_raw_counts_pre-qc.tsv", sep = "\t")
write.table(as_tibble(pre.qc.data[[2]]), "tsv_files/anishiyama_cellranger_pre-qc.tsv", sep = "\t")
write.table(as_tibble(pre.qc.data[[3]]), "tsv_files/anishiyama_cellbender_pre-qc.tsv", sep = "\t")

# Write data to RDS files to save progress #
saveRDS(pre.qc.data[[1]], "rds_files/anishiyama_raw_counts_pre-qc.rds")
saveRDS(pre.qc.data[[2]], "rds_files/anishiyama_cellranger_pre-qc.rds")
saveRDS(pre.qc.data[[3]], "rds_files/anishiyama_cellbender_pre-qc.rds")

##########################
### QUALITY ASSESSMENT ###
##########################

#
# All of this has been done locally, as it's almost entirely data visualization. This
# is much easier to do this with our local installation of R/RStudio where we already
# have a multitude of aesthetics functions and themes set up and libraries installed.
#
# NOTE: All R scripts are ran interactively.
#

