######################
### INITIALIZATION ###
######################

library(BiocGenerics)
library(Seurat)
library(S4Vectors)
library(tidyseurat, lib.loc = "/home/FCAM/arork/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/07_annotation/")

# Set a seed for reproducibility #
set.seed(123)

#############
# Read Data #
#############

# Read our datasets #
cb.r20.lou <- readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r20_Lou.rds")
cb.r15.lou <- readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r15_Lou.rds")
cr.r20.lou <- readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r20_Lou.rds")
cr.r15.lou <- readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r15_Lou.rds")

cb.r20.lei <- readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r20_Lei.rds")
cb.r15.lei <- readRDS("../06_integration/rds_files/anishiyama_cellbender_integrated_r15_Lei.rds")
cr.r20.lei <- readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r20_Lei.rds")
cr.r15.lei <- readRDS("../06_integration/rds_files/anishiyama_cellranger_integrated_r15_Lei.rds")

# Read our annotations data #
cell.annotations <- readRDS("rds_files/anishiyama_all_cell_annotations.rds")
cluster.annotations  <- readRDS("rds_files/anishiyama_all_cluster_annotations.rds")

# Assign data to lists #
datasets <- list(cb.r20.lou, cb.r15.lou, cr.r20.lou, cr.r15.lou, cb.r20.lei, cb.r15.lei, cr.r20.lei, cr.r15.lei)
names(datasets) <- c("cb.r20.lou", "cb.r15.lou", "cr.r20.lou", "cr.r15.lou", "cb.r20.lei", "cb.r15.lei", "cr.r20.lei", "cr.r15.lei")

# Remove all but lists to save memory #
rm(cb.r20.lou, cb.r15.lou, cr.r20.lou, cr.r15.lou, cb.r20.lei, cb.r15.lei, cr.r20.lei, cr.r15.lei) & gc(verbose = TRUE, full = TRUE)

# Add cell and cluster annotations to our datasets #
for (i in names(datasets)) {
  cells.tmp <- table(cell.annotations[[i]]$labels) > 10
  datasets[[i]]$cell.annots <- ifelse(cells.tmp[cell.annotations[[i]]$labels], cell.annotations[[i]]$labels, "Other")

  cluster.tmp <- data.frame(rownames(cluster.annotations[[i]]))
  cluster.tmp$cluster.annots <- data.frame(cluster.annotations[[i]]$labels)

  colnames(cluster.tmp) <- c("seurat_clusters", "cluster.annots")

  datasets[[i]] <- left_join(datasets[[i]], cluster.tmp, by = "seurat_clusters")
}

# Generate several DimPlots (UMAP) with cell-level annotations #

# ORIGINAL CLUSTERS #

# Louvain #
png("dim_plots/cb_norm_r20_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cb_norm_r15_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r20_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r15_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()

# Leiden #
png("dim_plots/cb_norm_r20_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cb_norm_r15_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r20_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r15_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()

# CELL-TYPE AT THE CELL LEVEL #

# Louvain #
png("dim_plots/cb_norm_r20_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cb_norm_r15_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r20_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r15_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()

# Leiden #
png("dim_plots/cb_norm_r20_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cb_norm_r15_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r20_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()
png("dim_plots/cr_norm_r15_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE)
dev.off()

# Write data to RDS files to save progress #
saveRDS(datasets[["cb.r20.lou"]], "rds_files/anishiyama_cellbender.r20.lou_annotations.rds")
saveRDS(datasets[["cb.r15.lou"]], "rds_files/anishiyama_cellbender.r15.lou_annotations.rds")
saveRDS(datasets[["cr.r20.lou"]], "rds_files/anishiyama_cellranger.r20.lou_annotations.rds")
saveRDS(datasets[["cr.r15.lou"]], "rds_files/anishiyama_cellranger.r15.lou_annotations.rds")

saveRDS(datasets[["cb.r20.lei"]], "rds_files/anishiyama_cellbender.r20.lei_annotations.rds")
saveRDS(datasets[["cb.r15.lei"]], "rds_files/anishiyama_cellbender.r15.lei_annotations.rds")
saveRDS(datasets[["cr.r20.lei"]], "rds_files/anishiyama_cellranger.r20.lei_annotations.rds")
saveRDS(datasets[["cr.r15.lei"]], "rds_files/anishiyama_cellranger.r15.lei_annotations.rds")

#
# NOTE: All R scripts are ran interactively.
#

