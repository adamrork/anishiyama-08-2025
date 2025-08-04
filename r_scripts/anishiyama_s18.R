######################
### INITIALIZATION ###
######################

library(Seurat)
library(tidyseurat, lib.loc = "~/software/rlibs/v4.3.3/")

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/07_annotation/")

#############
# READ DATA #
#############

# Read data #
datasets <- list()

datasets[["cb.r20.lou"]] <- readRDS("rds_files/anishiyama_cellbender.r20.lou_annotations.rds")
datasets[["cb.r15.lou"]] <- readRDS("rds_files/anishiyama_cellbender.r15.lou_annotations.rds")
datasets[["cr.r20.lou"]] <- readRDS("rds_files/anishiyama_cellranger.r20.lou_annotations.rds")
datasets[["cr.r15.lou"]] <- readRDS("rds_files/anishiyama_cellranger.r15.lou_annotations.rds")

datasets[["cb.r20.lei"]] <- readRDS("rds_files/anishiyama_cellbender.r20.lei_annotations.rds")
datasets[["cb.r15.lei"]] <- readRDS("rds_files/anishiyama_cellbender.r15.lei_annotations.rds")
datasets[["cr.r20.lei"]] <- readRDS("rds_files/anishiyama_cellranger.r20.lei_annotations.rds")
datasets[["cr.r15.lei"]] <- readRDS("rds_files/anishiyama_cellranger.r15.lei_annotations.rds")

# Having discovered that the cluster-level annotations are stored as a vector instead of #
# a character, with some sort of modal alias attached, it makes sense why DimPlot was #
# struggling to write plots. We fix that here. This has not impacted any other analysis. #

for ( i in 1:8 ) {
  datasets[[i]]$cluster.annots <- datasets[[i]]$cluster.annots
}

# Also, let's increase the label sizes and add some boxes for clarity. #

# ORIGINAL CLUSTERS #

# Louvain #
png("dim_plots/cb_norm_r20_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lou_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lou"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

# Leiden #
png("dim_plots/cb_norm_r20_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lei_seurat.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lei"]], reduction = "harmony", group.by = "seurat_clusters", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

# CELL-TYPE AT THE CELL LEVEL #

# Louvain #
png("dim_plots/cb_norm_r20_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lou_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lou"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

# Leiden #
png("dim_plots/cb_norm_r20_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lei_cell.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lei"]], reduction = "harmony", group.by = "cell.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

# CELL-TYPE AT THE CLUSTER LEVEL #

# Louvain #
png("dim_plots/cb_norm_r20_lou_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lou"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lou_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lou"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lou_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lou"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lou_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lou"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

# Leiden #
png("dim_plots/cb_norm_r20_lei_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r20.lei"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cb_norm_r15_lei_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cb.r15.lei"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r20_lei_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r20.lei"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()
png("dim_plots/cr_norm_r15_lei_cluster.png", width = 20, height = 12, units = "in", res = 400)
  DimPlot(datasets[["cr.r15.lei"]], reduction = "harmony", group.by = "cluster.annots", label = TRUE, repel = TRUE, raster = FALSE, label.box = TRUE, label.size = 5)
dev.off()

#
# NOTE: All R scripts are ran interactively.
#

