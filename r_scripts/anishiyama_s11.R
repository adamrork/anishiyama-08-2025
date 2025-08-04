######################
### INITIALIZATION ###
######################

library(DoubletFinder, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(hdf5r)
library(Seurat)
library(tidyseurat, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/05_doublet_removal/")

# Set a seed for reproducibility from here on out #
set.seed(123)

#############
# Read Data #
#############

# Assign Seurat objects to variables. #
cb.filtered <- readRDS("../04_quality_control/rds_files/anishiyama_cellbender_filtered.rds")
cr.filtered <- readRDS("../04_quality_control/rds_files/anishiyama_cellranger_filtered.rds")

# Split the object prior to running SCTransform #
cb.filtered <- SplitObject(cb.filtered, split.by = "orig.ident")
cr.filtered <- SplitObject(cr.filtered, split.by = "orig.ident")

##########################
# Doublet Identification #
##########################

# Note: We performed data normalization and dimensionality reduction in the previous script. We #
# do not need to do so again, but it is included to demonstrate that it is generally necessary. #

cbf.normalized <- crf.normalized <- list()

# Normalize raw counts, identify highly-variable genes, and scale counts #
crf.normalized <- lapply(cr.filtered, SCTransform)
cbf.normalized <- lapply(cb.filtered, SCTransform)

# Gather variable features before Seurat's merge function wipes them #
crf.features <- SelectIntegrationFeatures(crf.normalized)
cbf.features <- SelectIntegrationFeatures(cbf.normalized)

# Create merged Seurat objects #
crf.normalized <- merge(x = crf.normalized[[1]], y = crf.normalized[2:5],
  add.cell.ids = names(crf.normalized), project = "cellranger.counts")

cbf.normalized <- merge(x = cbf.normalized[[1]], y = cbf.normalized[2:5],
  add.cell.ids = names(cbf.normalized), project = "cellbender.counts")

# Gather residuals #
crf.normalized <- GetResidual(crf.normalized, features = crf.features)
cbf.normalized <- GetResidual(cbf.normalized, features = cbf.features)

# Assign variable features to Seurat object #
VariableFeatures(crf.normalized) <- crf.features
VariableFeatures(cbf.normalized) <- cbf.features

# Dimensionality reduction w/ PCA #
crf.normalized <- RunPCA(crf.normalized, assay = "SCT")
cbf.normalized <- RunPCA(cbf.normalized, assay = "SCT")

# Clustering (for visualization) w/ UMAP #
crf.normalized <- RunUMAP(crf.normalized, dims = 1:40)
cbf.normalized <- RunUMAP(cbf.normalized, dims = 1:40)

# Find cells' neighbors #
crf.normalized <- FindNeighbors(crf.normalized, dims = 1:40, reduction = "pca")
cbf.normalized <- FindNeighbors(cbf.normalized, dims = 1:40, reduction = "pca")

# Identify cell clusters #
crf.normalized <- FindClusters(crf.normalized, resolution = 1.75, cluster.name = "clusters")
cbf.normalized <- FindClusters(cbf.normalized, resolution = 1.75, cluster.name = "clusters")

##########################
# Doublet Identification #
##########################

# These data were sequenced with 3′ v4 chemistry, which has advertised multiplet rates described at the link below (pages 19-20). #
# See: https://cdn.10xgenomics.com/image/upload/v1710230393/support-documents/CG000731_ChromiumGEM-X_SingleCell3_ReagentKits_v4_UserGuide_RevA.pdf

# Split the Seurat objects into lists (DoubletFinder doesn't support layered objects; this is just a bit easier) #
crf.normalized.split <- SplitObject(crf.normalized, split.by = "orig.ident")
cbf.normalized.split <- SplitObject(cbf.normalized, split.by = "orig.ident")

## pK (neighborhood size) Identification (no ground truth) ##
crf.normalized.sweep.res <- lapply(crf.normalized.split, paramSweep, PCs = 1:40, sct = TRUE)
cbf.normalized.sweep.res <- lapply(cbf.normalized.split, paramSweep, PCs = 1:40, sct = TRUE)

crf.normalized.sweep.sts <- lapply(crf.normalized.sweep.res, summarizeSweep, GT = FALSE)
cbf.normalized.sweep.sts <- lapply(cbf.normalized.sweep.res, summarizeSweep, GT = FALSE)

crf.normalized.bcmvn <- lapply(crf.normalized.sweep.sts, find.pK)
cbf.normalized.bcmvn <- lapply(cbf.normalized.sweep.sts, find.pK)

## Doublet Proportion Estimation ##
cbf.annotations <- crf.annotations <- list()
cbf.dbl.prop <- crf.dbl.prop <- list()
cbf.nExp_poi <- crf.nExp_poi <- list()
cbf.nExp_poi.adj <- crf.nExp_poi.adj <- list()
cbf.dblfndr <- crf.dblfndr <- list()
cbf.doublet.cells <- crf.doublet.cells <- list()
cbf.doublets <- crf.doublets <- list()
cbf.singlets <- crf.singlets <- list()
cbs.normalized <- crs.normalized <- list()

# Set the expected doublet proportions. These values correspond to the number of cells found by CellRanger #
# and CellBender, averaged. pK will be set to 0.005, as it is the most common/reasonable CellBender value #
multiplet.proportion <- c(0.073, 0.079, 0.058, 0.073, 0.066)

# Model the proportion of doublets #
for ( i in 1:5 ) {

  crf.annotations[[i]] <- crf.normalized.split[[i]]@meta.data$clusters
  cbf.annotations[[i]] <- cbf.normalized.split[[i]]@meta.data$clusters

  crf.dbl.prop[[i]] <- lapply(crf.annotations, modelHomotypic)
  cbf.dbl.prop[[i]] <- lapply(cbf.annotations, modelHomotypic)

  crf.nExp_poi[[i]] <- round(multiplet.proportion[i] * nrow(crf.normalized.split[[i]]@meta.data))
  cbf.nExp_poi[[i]] <- round(multiplet.proportion[i] * nrow(crf.normalized.split[[i]]@meta.data))

  crf.nExp_poi.adj[[i]] <- round(crf.nExp_poi[[i]] * (1 - crf.dbl.prop[[i]][[i]]))
  cbf.nExp_poi.adj[[i]] <- round(cbf.nExp_poi[[i]] * (1 - cbf.dbl.prop[[i]][[i]]))

  # Identify doublets via Doublet Finder #
  crf.dblfndr[[i]] <- doubletFinder(crf.normalized.split[[i]],
    PCs = 1:40, pN = 0.25, pK = 0.001,
    nExp = crf.nExp_poi.adj[[i]], reuse.pANN = NULL,
    sct = TRUE)
  
  cbf.dblfndr[[i]] <- doubletFinder(cbf.normalized.split[[i]],
    PCs = 1:40, pN = 0.25, pK = 0.005,
    nExp = cbf.nExp_poi.adj[[i]], reuse.pANN = NULL,
    sct = TRUE)

  # Rename the doublet classification column to be consistent across samples #
  colnames(crf.dblfndr[[i]]@meta.data)[grepl('DF.classifications.*',
    colnames(crf.dblfndr[[i]]@meta.data))] <- "dblfndr_results"
  
  colnames(cbf.dblfndr[[i]]@meta.data)[grepl('DF.classifications.*',
    colnames(cbf.dblfndr[[i]]@meta.data))] <- "dblfndr_results"
  
  # Gather likely doublet "cells" into a list #
  crf.doublet.cells[[i]] <- names(crf.dblfndr[[i]]$dblfndr_results[crf.dblfndr[[i]]$dblfndr_results == "Doublet"])
  cbf.doublet.cells[[i]] <- names(cbf.dblfndr[[i]]$dblfndr_results[cbf.dblfndr[[i]]$dblfndr_results == "Doublet"])

  # Remove likely doublets #
  crf.singlets[[i]] <- subset(crf.normalized.split[[i]], cells = crf.doublet.cells[[i]], invert = TRUE)
  cbf.singlets[[i]] <- subset(cbf.normalized.split[[i]], cells = crf.doublet.cells[[i]], invert = TRUE)

  # Remove likely singlets #
  crf.doublets[[i]] <- subset(crf.normalized.split[[i]], cells = crf.doublet.cells[[i]], invert = FALSE)
  cbf.doublets[[i]] <- subset(cbf.normalized.split[[i]], cells = crf.doublet.cells[[i]], invert = FALSE)
}

# Renormalize raw counts, identify highly-variable genes, and scale counts #
crs.normalized <- lapply(crf.singlets, SCTransform)
cbs.normalized <- lapply(cbf.singlets, SCTransform)

# Gather variable features before Seurat's merge function wipes them #
crs.features <- SelectIntegrationFeatures(crs.normalized)
cbs.features <- SelectIntegrationFeatures(cbs.normalized)

# Create merged Seurat objects #
crs.normalized <- merge(x = crs.normalized[[1]], y = crs.normalized[2:5],
  add.cell.ids = names(crs.normalized), project = "cellranger.counts")

cbs.normalized <- merge(x = cbs.normalized[[1]], y = cbs.normalized[2:5],
  add.cell.ids = names(cbs.normalized), project = "cellbender.counts")

crf.singlets <- merge(x = crf.singlets[[1]], y = crf.singlets[2:5],
  add.cell.ids = names(crf.singlets), project = "cellranger.counts")

cbf.singlets <- merge(x = cbf.singlets[[1]], y = cbf.singlets[2:5],
  add.cell.ids = names(cbf.singlets), project = "cellbender.counts")

crf.doublets <- merge(x = crf.doublets[[1]], y = crf.doublets[2:5],
  add.cell.ids = names(crf.doublets), project = "cellranger.counts")

cbf.doublets <- merge(x = cbf.doublets[[1]], y = cbf.doublets[2:5],
  add.cell.ids = names(cbf.doublets), project = "cellbender.counts")

# Gather residuals #
crs.normalized <- GetResidual(crs.normalized, features = crs.features)
cbs.normalized <- GetResidual(cbs.normalized, features = cbs.features)

# Assign variable features to Seurat object #
VariableFeatures(crs.normalized) <- crs.features
VariableFeatures(cbs.normalized) <- cbs.features

# Dimensionality reduction w/ PCA #
crs.normalized <- RunPCA(crs.normalized, assay = "SCT")
cbs.normalized <- RunPCA(cbs.normalized, assay = "SCT")

# Clustering (for visualization) w/ UMAP #
crs.normalized <- RunUMAP(crs.normalized, dims = 1:40)
cbs.normalized <- RunUMAP(cbs.normalized, dims = 1:40)

# Write data to TSV files for export #
write.table(as_tibble(crf.singlets), "tsv_files/anishiyama_cellranger_singlets.tsv", sep = "\t")
write.table(as_tibble(cbf.singlets), "tsv_files/anishiyama_cellbender_singlets.tsv", sep = "\t")
write.table(as_tibble(crf.doublets), "tsv_files/anishiyama_cellranger_doublets.tsv", sep = "\t")
write.table(as_tibble(cbf.doublets), "tsv_files/anishiyama_cellbender_doublets.tsv", sep = "\t")

# Write data to RDS files to save progress #
saveRDS(crf.singlets, "rds_files/anishiyama_cellranger_singlets.rds")
saveRDS(cbf.singlets, "rds_files/anishiyama_cellbender_singlets.rds")
saveRDS(crs.normalized, "rds_files/anishiyama_cellranger_singlets_normalized.rds")
saveRDS(cbs.normalized, "rds_files/anishiyama_cellbender_singlets_normalized.rds")

#
# NOTE: All R scripts are ran interactively.
#

