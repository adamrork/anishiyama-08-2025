######################
### INITIALIZATION ###
######################

library(cowplot)
library(ggpmisc)
library(Seurat)
library(tidyverse)
library(viridis)

setwd("~/Desktop/general/projects/clients/2025/001_akiko_nishiyama/figures/final_qa/")

# Assign data to variables #
cb.filtered <- read.table("../../data/quality_control/filtered/anishiyama_cellbender_filtered.tsv", sep = "\t")
cr.filtered <- read.table("../../data/quality_control/filtered/anishiyama_cellranger_filtered.tsv", sep = "\t")

cbf.normalized <- readRDS("../../data/quality_control/filtered/anishiyama_cellbender_filtered_normalized.rds")
crf.normalized <- readRDS("../../data/quality_control/filtered/anishiyama_cellranger_filtered_normalized.rds")

# Create a list of for easier processing #
merged.data <- list(cb.filtered, cr.filtered)
merged.name <- c("CellBender Filtered", "CellRanger Filtered")

# Remove all but list and Seurat objects to save memory #
rm(cb.filtered, cr.filtered) & gc(verbose = TRUE, full = TRUE)

##########################
### QUALITY ASSESSMENT ###
##########################

##############################################
# UMI / Expression Distribution Violin Plots #
##############################################

# Visualize UMI counts, general gene expression, and mito/ribo/malat1 gene expression distributions #

for ( i in seq_along(merged.data) ) {
  
  obj <- merged.data[[i]]
  
  all.title <- paste0(merged.name[[i]], " Features & Counts Distributions")
  spc.title <- paste0(merged.name[[i]], " Mito, Ribo, & Malat1 Expression Distributions")
  
  # All cells & all genes #
  all.violin <- ggplot(obj, aes(x = orig.ident, y = nFeature_RNA, fill = orig.ident)) +
    geom_violin() + ggtitle("Unique Features") + ylab("Number") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank()) + guides(fill = "none") +
    
    ggplot(obj, aes(x = orig.ident, y = nCount_RNA, fill = orig.ident)) +
    geom_violin() + ggtitle("Counts per Gene") + ylab("") + labs(fill = "Samples") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank())
  
  # All cells & specific genes #
  spc.violin <- ggplot(obj, aes(x = orig.ident, y = percent.mito, fill = orig.ident)) +
    geom_violin() + ggtitle("Percent Counts Mitochondrial") + ylab("Percent") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank()) + guides(fill = "none") +
    
    ggplot(obj, aes(x = orig.ident, y = percent.ribo, fill = orig.ident)) +
    geom_violin() + ggtitle("Percent Counts Ribosomal") + ylab("") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank()) + guides(fill = "none") +
    
    ggplot(obj, aes(x = orig.ident, y = percent.malat1, fill = orig.ident)) +
    geom_violin() + ggtitle("Percent Counts Malat1") + ylab("") + labs(fill = "Samples") +
    theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 345),
          axis.title.x = element_blank())
  
  all.filename <- paste0(merged.name[[i]], " Data - Features & Counts Violin.png")
  spc.filename <- paste0(merged.name[[i]], " Data - Mito, Ribo, & Malat1 Violin.png")
  
  ggsave(all.filename, plot = all.violin, device = "png", path = "all_violins/", width = 12, height = 6, units = "in")
  ggsave(spc.filename, plot = spc.violin, device = "png", path = "spc_violins/", width = 15, height = 6, units = "in")
  
}

######################################
# Feature / Expression Scatter Plots #
######################################

# Visualize the relationships between UMI counts and gene expression w/ mito/ribo/malat1 percentage colorization #
for ( i in seq_along(merged.data) ) {
  
  obj <- merged.data[[i]]
  
  mito.title <- paste0(merged.name[[i]], " Data - nCounts v nFeatures (Mito)")
  ribo.title <- paste0(merged.name[[i]], " Data - nCounts v nFeatures (Ribo)")
  malat1.title <- paste0(merged.name[[i]], " Data - nCounts v nFeatures (Malat1)")
  
  scatter.mito <- as_tibble(obj) %>% arrange(desc(percent.mito)) %>%
    ggplot(aes(x = nCount_RNA, y = nFeature_RNA, colour = percent.mito)) + geom_point(alpha = 0.8) +
    ggtitle(mito.title) + xlab("log10(Counts)") + ylab("log10(Features)") + labs(colour = "Percent Mitochondrial") +
    scale_color_viridis() + scale_x_log10() + scale_y_log10() +
    theme(plot.title = element_text(hjust = 0.5)) + facet_grid(orig.ident ~ .)
  
  scatter.ribo <- as_tibble(obj) %>% arrange(desc(percent.ribo)) %>%
    ggplot(aes(x = nCount_RNA, y = nFeature_RNA, colour = percent.ribo)) + geom_point(alpha = 0.8) +
    ggtitle(ribo.title) + xlab("log10(Counts)") + ylab("log10(Features)") + labs(colour = "Percent Ribosomal") +
    scale_color_viridis() + scale_x_log10() + scale_y_log10() +
    theme(plot.title = element_text(hjust = 0.5)) + facet_grid(orig.ident ~ . )
  
  scatter.malat1 <- as_tibble(obj) %>% arrange(desc(percent.malat1)) %>%
    ggplot(aes(x = nCount_RNA, y = nFeature_RNA, colour = percent.malat1)) + geom_point(alpha = 0.8) +
    ggtitle(malat1.title) + xlab("log10(Counts)") + ylab("log10(Features)") + labs(colour = "Percent Malat1") +
    scale_color_viridis() + scale_x_log10() + scale_y_log10() +
    theme(plot.title = element_text(hjust = 0.5)) + facet_grid(orig.ident ~ .)
  
  mito.filename <- paste0(merged.name[i], " Mito Scatter.png")
  ribo.filename <- paste0(merged.name[i], " Ribo Scatter.png")
  malat1.filename <- paste0(merged.name[i], " Malat1 Scatter.png")
  
  ggsave(mito.filename, plot = scatter.mito, device = "png", path = "scatter/", width = 8, height = 10, units = "in")
  ggsave(ribo.filename, plot = scatter.ribo, device = "png", path = "scatter/", width = 8, height = 10, units = "in")
  ggsave(malat1.filename, plot = scatter.malat1, device = "png", path = "scatter/", width = 8, height = 10, units = "in")
}

#####################################
## Sample Complexity Scatter Plots ##
#####################################

# Analysis adapted from Babraham Bioinformatics' Seurat Workflow #

for ( i in seq_along(merged.data) ) {
  
  obj <- merged.data[[i]]
  
  plot.title <- paste0(merged.name[[i]], " Data Complexity")
  
  # Visualize complexity of each sample #
  sample.complexity <- as_tibble(obj) %>% mutate(complexity = log10(nFeature_RNA) / log10(nCount_RNA))
  sample.complexity.lm <- lm(log10(sample.complexity$nFeature_RNA) ~ log10(sample.complexity$nCount_RNA))
  
  obsr <- log10(sample.complexity$nFeature_RNA)
  expc <- sample.complexity.lm$coefficients[1] + (log10(sample.complexity$nCount_RNA) * sample.complexity.lm$coefficients[2])
  sample.complexity <- mutate(sample.complexity, complexity.diff = obsr - expc)
  
  sample.complexity.scl <- min(c(max(sample.complexity$complexity.diff), 0 - min(sample.complexity$complexity.diff)))
  
  sample.complexity <- mutate(sample.complexity, complexity.diff = replace(complexity.diff, complexity.diff < -0.1, -0.1))
  
  complexity.plot <- ggplot(sample.complexity, aes(x = log10(nCount_RNA), y = log10(nFeature_RNA), colour = complexity.diff)) +
    geom_point() + ggtitle(plot.title) + xlab("log10(Counts)") + ylab("log10(Features)") + labs(colour = "Complexity (Obsr - Expc)") +
    geom_abline(slope = sample.complexity.lm$coefficients[2], intercept = sample.complexity.lm$coefficients[1]) +
    scale_colour_gradient2(low = "blue2", mid = "grey", high = "red2") +
    theme(plot.title = element_text(hjust = 0.5))
  
  cplx.filename <- paste0(merged.name[[i]], " Data - Complexity.png")
  
  ggsave(cplx.filename, plot = complexity.plot, device = "png", path = "complexity/", width = 8, height = 8, units = "in")
}

######################################
# Expression Distribution Histograms #
######################################

for ( i in seq_along(merged.data) ) {
  
  obj <- merged.data[[i]]
  
  mito.title <- paste0(merged.name[[i]], " Data - Mitochondrial Percentage Distribution")
  ribo.title <- paste0(merged.name[[i]], " Data - Ribosomal Percentage Distribution")
  malat1.title <- paste0(merged.name[[i]], " Data - Malat1 Percentage Distribution")
  
  mito.distrib <- ggplot(obj, aes(x = percent.mito, fill = orig.ident)) +
    geom_density(alpha = 0.7, position = "identity") +
    scale_fill_brewer(palette = "Dark2") + xlim(0, 5) +
    ggtitle(mito.title) + xlab("Percent Mitochondrial") + ylab("Density") +
    labs(fill = "Sample") + theme(plot.title = element_text(hjust = 0.5))
  
  ribo.distrib <- ggplot(obj, aes(x = percent.ribo, fill = orig.ident)) +
    geom_density(alpha = 0.7, position = "identity") +
    scale_fill_brewer(palette = "Dark2") + xlim(0, 5) +
    ggtitle(ribo.title) + xlab("Percent Ribosomal") + ylab("Density") +
    labs(fill = "Sample") + theme(plot.title = element_text(hjust = 0.5))
  
  malat1.distrib <- ggplot(obj, aes(x = percent.malat1, fill = orig.ident)) +
    geom_density(alpha = 0.7, position = "identity") +
    scale_fill_brewer(palette = "Dark2") + xlim(0, 50) +
    ggtitle(malat1.title) + xlab("Percent Malat1") + ylab("Density") +
    labs(fill = "Sample") + theme(plot.title = element_text(hjust = 0.5))
  
  mito.filename <- paste0(merged.name[[i]], " Data - Mito Percentage Distribution.png")
  ribo.filename <- paste0(merged.name[[i]], " Data - Ribo Percentage Distribution.png")
  malat1.filename <- paste0(merged.name[[i]], " Data - Malat1 Percentage Distribution.png")
  
  ggsave(mito.filename, plot = mito.distrib, device = "png", path = "distrib/", width = 8, height = 8, units = "in")
  ggsave(ribo.filename, plot = ribo.distrib, device = "png", path = "distrib/", width = 8, height = 8, units = "in")
  ggsave(malat1.filename, plot = malat1.distrib, device = "png", path = "distrib/", width = 8, height = 8, units = "in")
}

# Generate elbow plots and heatmaps to visualize PCs # 
png("elbows/CellBender Elbow Plot.png", , width = 10, height = 10, units = "in", res = 500)
  ElbowPlot(cbf.normalized, ndims = 50)
dev.off()

png("elbows/CellRanger Elbow Plot.png", width = 10, height = 10, units = "in", res = 500)
  ElbowPlot(crf.normalized, ndims = 50)
dev.off()

png("heatmaps/CellBender PCA Heatmap.png", width = 50, height = 50, units = "in", res = 500)
  DimHeatmap(cbf.normalized, dims = 1:50, cells = 500)
dev.off()

# This can be a bit challenging to create locally due to memory constaints #
png("heatmaps/CellRanger PCA Heatmap.png", width = 50, height = 50, units = "in", res = 500)
  DimHeatmap(crf.normalized, dims = 1:50, cells = 500)
dev.off()

#
# NOTE: All R scripts are ran interactively.
#

