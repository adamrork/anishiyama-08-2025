######################
### INITIALIZATION ###
######################

library(DoubletFinder, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(hdf5r)
library(Seurat)
library(tidyseurat, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/04_quality_control/")

#####################
### PREPROCESSING ###
#####################

# Going forward, we will not include the raw data - it's inclusion 
# prior to now has been entirely for comparative purposes.

#############
# Read Data #
#############

# Assign Seurat objects to variables. #
cb.pre.qc <- readRDS("../03_merging/rds_files/anishiyama_cellbender_pre-qc.rds")
cr.pre.qc <- readRDS("../03_merging/rds_files/anishiyama_cellranger_pre-qc.rds")

#######################
### QUALITY CONTROL ###
#######################

##############################
# UMI & Expression Filtering #
##############################

# Filter data by removing cells with too few or many UMIs, too much mito or Malat1 expr, and too much or little ribo expr #
cr.filtered <- subset(cr.pre.qc, subset = nFeature_RNA > 200 & percent.mito < 1 &
                      percent.ribo > 0.01 & percent.ribo < 5 & percent.malat1 < 20)

cb.filtered <- subset(cb.pre.qc, subset = nFeature_RNA > 200 & percent.mito < 1 &
                      percent.ribo > 0.01 & percent.ribo < 5 & percent.malat1 < 20)

#######################
# Normalization & PCA #
#######################

# Normalize raw counts, identify highly-variable genes, and scale counts #
crf.normalized <- SCTransform(cr.filtered)
cbf.normalized <- SCTransform(cb.filtered)

# Dimensionality reduction w/ PCA #
crf.normalized <- RunPCA(crf.normalized)
cbf.normalized <- RunPCA(cbf.normalized)

# Write data to TSV files to save progress #
write.table(as_tibble(cr.filtered), "tsv_files/anishiyama_cellranger_filtered.tsv", sep = "\t")
write.table(as_tibble(cb.filtered), "tsv_files/anishiyama_cellbender_filtered.tsv", sep = "\t")
write.table(as_tibble(crf.normalized), "tsv_files/anishiyama_cellranger_filtered_normalized.tsv", sep = "\t")
write.table(as_tibble(cbf.normalized), "tsv_files/anishiyama_cellbender_filtered_normalized.tsv", sep = "\t")

# Write data to RDS files to save progress #
saveRDS(cr.filtered, "rds_files/anishiyama_cellranger_filtered.rds")
saveRDS(cb.filtered, "rds_files/anishiyama_cellbender_filtered.rds")
saveRDS(crf.normalized, "rds_files/anishiyama_cellranger_filtered_normalized.rds")
saveRDS(cbf.normalized, "rds_files/anishiyama_cellbender_filtered_normalized.rds")

#########################
### QUALITY ASSESMENT ###
#########################

#
# All of this has been done locally, as it's almost entirely data visualization. This
# is much easier to do this with our local installation of R/RStudio where we already
# have a multitude of aesthetics functions and themes set up and libraries installed.
#
# NOTE: All R scripts are ran interactively.
#

