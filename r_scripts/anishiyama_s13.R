######################
### INITIALIZATION ###
######################

library(ggplot2, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(patchwork, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(harmony, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(hdf5r)
library(RhpcBLASctl, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")
library(Seurat)
library(tidyseurat, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/06_integration/")

# Set a seed for reproducibility from here on out #
set.seed(123)

#############
# Read Data #
#############

# Assign Seurat objects to variables. #
cbs.normalized <- readRDS("../05_doublet_removal/rds_files/anishiyama_cellbender_singlets_normalized.rds")
crs.normalized <- readRDS("../05_doublet_removal/rds_files/anishiyama_cellranger_singlets_normalized.rds")

# Find cells' neighbors #
cbs.normalized <- FindNeighbors(cbs.normalized, reduction = "pca", dims = 1:40)
crs.normalized <- FindNeighbors(crs.normalized, reduction = "pca", dims = 1:40)

# Identify clusters using a couple different levels of inclusion and two algorithms #

# Louvain #
cbs.norm.r20.Lou <- FindClusters(cbs.normalized, resolution = 2.0, algorithm = 1) # Fewer clusters
cbs.norm.r15.Lou <- FindClusters(cbs.normalized, resolution = 1.5, algorithm = 1) # More clusters

crs.norm.r20.Lou <- FindClusters(crs.normalized, resolution = 2.0, algorithm = 1) # Fewer clusters
crs.norm.r15.Lou <- FindClusters(crs.normalized, resolution = 1.5, algorithm = 1) # More clusters

# Leiden #
cbs.norm.r20.Lei <- FindClusters(cbs.normalized, resolution = 2.0, algorithm = 4) # Fewer clusters
cbs.norm.r15.Lei <- FindClusters(cbs.normalized, resolution = 1.5, algorithm = 4) # More clusters

crs.norm.r20.Lei <- FindClusters(crs.normalized, resolution = 2.0, algorithm = 4) # Fewer clusters
crs.norm.r15.Lei <- FindClusters(crs.normalized, resolution = 1.5, algorithm = 4) # More clusters

# Integrate the datasets #

# Louvain #
cbs.norm.r20.Lou <- IntegrateLayers(object = cbs.norm.r20.Lou, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

cbs.norm.r15.Lou <- IntegrateLayers(object = cbs.norm.r15.Lou, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

crs.norm.r20.Lou <- IntegrateLayers(object = crs.norm.r20.Lou, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

crs.norm.r15.Lou <- IntegrateLayers(object = crs.norm.r15.Lou, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

# Leiden #
cbs.norm.r20.Lei <- IntegrateLayers(object = cbs.norm.r20.Lei, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

cbs.norm.r15.Lei <- IntegrateLayers(object = cbs.norm.r15.Lei, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

crs.norm.r20.Lei <- IntegrateLayers(object = crs.norm.r20.Lei, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

crs.norm.r15.Lei <- IntegrateLayers(object = crs.norm.r15.Lei, method = HarmonyIntegration,
  normalization.method = "SCT", orig.reduction = "pca", new.reduction = "harmony")

# Find cells' neighbors #

# Louvain
cbs.norm.r20.Lou <- FindNeighbors(cbs.norm.r20.Lou, reduction = "harmony", dims = 1:40)
cbs.norm.r15.Lou <- FindNeighbors(cbs.norm.r15.Lou, reduction = "harmony", dims = 1:40)
crs.norm.r20.Lou <- FindNeighbors(crs.norm.r20.Lou, reduction = "harmony", dims = 1:40)
crs.norm.r15.Lou <- FindNeighbors(crs.norm.r15.Lou, reduction = "harmony", dims = 1:40)

# Leiden #
cbs.norm.r20.Lei <- FindNeighbors(cbs.norm.r20.Lei, reduction = "harmony", dims = 1:40)
cbs.norm.r15.Lei <- FindNeighbors(cbs.norm.r15.Lei, reduction = "harmony", dims = 1:40)
crs.norm.r20.Lei <- FindNeighbors(crs.norm.r20.Lei, reduction = "harmony", dims = 1:40)
crs.norm.r15.Lei <- FindNeighbors(crs.norm.r15.Lei, reduction = "harmony", dims = 1:40)

# Identify clusters using a couple different levels of inclusion and two algorithms #

# Louvain #
cbs.norm.r20.Lou <- FindClusters(cbs.norm.r20.Lou, resolution = 2.0, algorithm = 1) # Fewer clusters
cbs.norm.r15.Lou <- FindClusters(cbs.norm.r15.Lou, resolution = 1.5, algorithm = 1) # More clusters

crs.norm.r20.Lou <- FindClusters(crs.norm.r20.Lou, resolution = 2.0, algorithm = 1) # Fewer clusters
crs.norm.r15.Lou <- FindClusters(crs.norm.r15.Lou, resolution = 1.5, algorithm = 1) # More clusters

# Leiden #
cbs.norm.r20.Lei <- FindClusters(cbs.norm.r20.Lei, resolution = 2.0, algorithm = 4) # Fewer clusters
cbs.norm.r15.Lei <- FindClusters(cbs.norm.r15.Lei, resolution = 1.5, algorithm = 4) # More clusters

crs.norm.r20.Lei <- FindClusters(crs.norm.r20.Lei, resolution = 2.0, algorithm = 4) # Fewer clusters
crs.norm.r15.Lei <- FindClusters(crs.norm.r15.Lei, resolution = 1.5, algorithm = 4) # More clusters

# Generate UMAP data for each integrated dataset #

# Louvain #
cbs.norm.r20.Lou <- RunUMAP(cbs.norm.r20.Lou, reduction = "harmony", dims = 1:40, reduction.name = "harmony")
cbs.norm.r15.Lou <- RunUMAP(cbs.norm.r15.Lou, reduction = "harmony", dims = 1:40, reduction.name = "harmony")

crs.norm.r20.Lou <- RunUMAP(crs.norm.r20.Lou, reduction = "harmony", dims = 1:40, reduction.name = "harmony")
crs.norm.r15.Lou <- RunUMAP(crs.norm.r15.Lou, reduction = "harmony", dims = 1:40, reduction.name = "harmony")

# Leiden #
cbs.norm.r20.Lei <- RunUMAP(cbs.norm.r20.Lei, reduction = "harmony", dims = 1:40, reduction.name = "harmony")
cbs.norm.r15.Lei <- RunUMAP(cbs.norm.r15.Lei, reduction = "harmony", dims = 1:40, reduction.name = "harmony")

crs.norm.r20.Lei <- RunUMAP(crs.norm.r20.Lei, reduction = "harmony", dims = 1:40, reduction.name = "harmony")
crs.norm.r15.Lei <- RunUMAP(crs.norm.r15.Lei, reduction = "harmony", dims = 1:40, reduction.name = "harmony")

# Write UMAPs to inspect quality

# Louvain #
png("dim_plots/cbs_norm_r20_Lou_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r20.Lou, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/cbs_norm_r20_Lou_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r20.Lou, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/cbs_norm_r15_Lou_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r15.Lou, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/cbs_norm_r15_Lou_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r15.Lou, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/crs_norm_r20_Lou_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r20.Lou, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/crs_norm_r20_Lou_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r20.Lou, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/crs_norm_r15_Lou_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r15.Lou, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/crs_norm_r15_Lou_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r15.Lou, reduction = "harmony", group.by = "orig.ident")
dev.off()

# Leiden #
png("dim_plots/cbs_norm_r20_Lei_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r20.Lei, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/cbs_norm_r20_Lei_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r20.Lei, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/cbs_norm_r15_Lei_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r15.Lei, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/cbs_norm_r15_Lei_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(cbs.norm.r15.Lei, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/crs_norm_r20_Lei_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r20.Lei, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/crs_norm_r20_Lei_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r20.Lei, reduction = "harmony", group.by = "orig.ident")
dev.off()

png("dim_plots/crs_norm_r15_Lei_sc.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r15.Lei, reduction = "harmony", group.by = "seurat_clusters")
dev.off()
png("dim_plots/crs_norm_r15_Lei_oi.png", width = 10, height = 10, units = "in", res = 500)
  DimPlot(crs.norm.r15.Lei, reduction = "harmony", group.by = "orig.ident")
dev.off()

# Write data to RDS files to save progress #
saveRDS(cbs.norm.r20.Lou, "rds_files/anishiyama_cellbender_integrated_r20_Lou.rds")
saveRDS(cbs.norm.r15.Lou, "rds_files/anishiyama_cellbender_integrated_r15_Lou.rds")

saveRDS(crs.norm.r20.Lou, "rds_files/anishiyama_cellranger_integrated_r20_Lou.rds")
saveRDS(crs.norm.r15.Lou, "rds_files/anishiyama_cellranger_integrated_r15_Lou.rds")

saveRDS(cbs.norm.r20.Lei, "rds_files/anishiyama_cellbender_integrated_r20_Lei.rds")
saveRDS(cbs.norm.r15.Lei, "rds_files/anishiyama_cellbender_integrated_r15_Lei.rds")

saveRDS(crs.norm.r20.Lei, "rds_files/anishiyama_cellranger_integrated_r20_Lei.rds")
saveRDS(crs.norm.r15.Lei, "rds_files/anishiyama_cellranger_integrated_r15_Lei.rds")

#
# NOTE: All R scripts are ran interactively.
#

