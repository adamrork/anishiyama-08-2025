######################
### INITIALIZATION ###
######################

library(BiocParallel)
library(parallel)
library(scRNAseq)
library(Seurat)
library(SingleCellExperiment)
library(SingleR)

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/07_annotation/")

# Set a seed for reproducibility #
set.seed(123)

# Read our annotations data #
mbd <- MarquesBrainData()
zbd <- ZeiselBrainData()

# Gather assay data #
mbd.assay <- assay(mbd)
zbd.assay <- assay(zbd)

# Gather annotations data
mbd.annot.fin <- mbd$`inferred cell type`
zbd.annot.gen <- zbd$level1class
zbd.annot.fin <- zbd$level2class

# Create lists of annotation data to provide SingleR with #
assay.data <- list(mbd.assay, zbd.assay, zbd.assay)
annotation.data <- list(mbd.annot.fin, zbd.annot.gen, zbd.annot.fin)

# Read our integrated datasets #
cb.r20.lou <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r20_Lou.rds"), assay="SCT")
cb.r15.lou <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r15_Lou.rds"), assay="SCT")
cr.r20.lou <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r20_Lou.rds"), assay="SCT")
cr.r15.lou <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r15_Lou.rds"), assay="SCT")

cb.r20.lei <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r20_Lei.rds"), assay="SCT")
cb.r15.lei <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r15_Lei.rds"), assay="SCT")
cr.r20.lei <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r20_Lei.rds"), assay="SCT")
cr.r15.lei <- as.SingleCellExperiment(readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r15_Lei.rds"), assay="SCT")

# Assign data to a list #
datasets <- list(cb.r20.lou, cb.r15.lou, cr.r20.lou, cr.r15.lou, cb.r20.lei, cb.r15.lei, cr.r20.lei, cr.r15.lei)
names(datasets) <- c("cb.r20.lou", "cb.r15.lou", "cr.r20.lou", "cr.r15.lou", "cb.r20.lei", "cb.r15.lei", "cr.r20.lei", "cr.r15.lei")

# Remove all but list to save memory #
rm(mbd, zbd, mbd.assay, zbd.assay, mbd.annot.fin, zbd.annot.gen, zbd.annot.fin, 
   cb.r20.lou, cb.r15.lou, cr.r20.lou, cr.r15.lou, cb.r20.lei, cb.r15.lei,
   cr.r20.lei, cr.r15.lei) & gc(verbose = TRUE, full = TRUE)

# Annotate our datasets at the cluster level #
cluster.annots <- list()
for ( i in names(datasets) ) {
  cluster.annots[[i]] <- SingleR(test = datasets[[i]], clusters = datasets[[i]]$seurat_clusters,
    assay.type.test = 1, ref = assay.data, labels = annotation.data, BPPARAM = MulticoreParam(8))
}

# Annotate our datasets at the cell level #
cell.annots <- list()
cell.annots <- mclapply(datasets, SingleR, assay.type.test = 1, ref = assay.data, labels = annotation.data,
  BPPARAM = MulticoreParam(8), mc.cores = 8)

# Write data to RDS files #
saveRDS(cell.annots, "rds_files/anishiyama_all_cell_annotations.rds")
saveRDS(cluster.annots, "rds_files/anishiyama_all_cluster_annotations.rds")

#
# NOTE: All R scripts are ran interactively.
#

