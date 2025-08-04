######################
### INITIALIZATION ###
######################

library(Seurat)

# Set working directory #
setwd("/core/cbc/core_projects/2025/anishiyama2025/08_differential_expression/")

# Set a seed for reproducibility #
set.seed(123)

# Post-annotation, it is clear that the dataset not filtered with CellBender is unideal #
# for downstream analyses. We will only use the CellBender-filtered dataset going forward. # 

#############
# Read Data #
#############

# Read our integrated datasets #
cb.annotated <- readRDS("../07_annotation/rds_files/anishiyama_cellbender.r15.lou_annotations.rds")

# Reset the default assay to "RNA" #
DefaultAssay(cb.annotated) <- "RNA"

# Remove the assays and reductions. We won't need them going forward and removing them will reduce file size. #
cb.annotated[["SCT"]] <- NULL
cb.annotated[["pca"]] <- NULL
cb.annotated[["umap"]] <- NULL
cb.annotated[["harmony"]] <- NULL

# Join layers #
cb.annotated <- JoinLayers(cb.annotated)

# Append some group information to each cell to facilitate pseudobulking and DGE analyses #
cb.annotated$condition <- ifelse(cb.annotated$orig.ident == "SC2400734_29-2-2" | cb.annotated$orig.ident == "SC2400841_28-4-2", "Vehicle", "Control")
cb.annotated$sex <- ifelse(cb.annotated$orig.ident == "SC2400734_29-2-2" | cb.annotated$orig.ident == "SC2400735_29-2-5", "Female", "Male")

# Create three new datasets #
# cb.annotated.1 = Cells annotated with cell-level label regardless of cluster membership.
# cb.annotated.2 = Cells annotated with cluster-level label only.
# cb.annotated.3 = Cells annotated with cell-level label only if it matched cluster-level label.

cb.annotated.1 <- cb.annotated
cb.annotated.2 <- cb.annotated
cb.annotated.3 <- cb.annotated

# Annotate the cells with their cell type according to three levels of stringency #
cb.annotated.1$group <- paste(cb.annotated.1$cell.annots, cb.annotated.1$condition, sep = "_")
cb.annotated.2$group <- paste(cb.annotated.2$cluster.annots, cb.annotated.2$condition, sep = "_")
cb.annotated.3$group <- ifelse(cb.annotated.3$cell.annots == cb.annotated.3$cluster.annots,
  paste(cb.annotated.3$cell.annots, cb.annotated.3$condition, sep = "_"),
  paste("IA", cb.annotated.3$condition, sep = "_")) # IA = Inconsistent Annotation

# Set the primary identity of each dataset #
Idents(cb.annotated.1) <- "group"
Idents(cb.annotated.2) <- "group"
Idents(cb.annotated.3) <- "group"

# Generate pseudobulk counts for each gene (aggregated based on sample + celltype, which here == sample + celltype + sex + group) #
cb.pseudobulk.1 <- AggregateExpression(cb.annotated.1, return.seurat = FALSE, group.by = c("orig.ident", "sex", "group"))
cb.pseudobulk.2 <- AggregateExpression(cb.annotated.2, return.seurat = FALSE, group.by = c("orig.ident", "sex", "group"))
cb.pseudobulk.3 <- AggregateExpression(cb.annotated.3, return.seurat = FALSE, group.by = c("orig.ident", "sex", "group"))

# Tidy up the sparse matrix for DESeq by converting . to 0, etc. #
cb.matrix.1 <- as.matrix(cb.pseudobulk.1$RNA)
cb.matrix.2 <- as.matrix(cb.pseudobulk.2$RNA)
cb.matrix.3 <- as.matrix(cb.pseudobulk.3$RNA)

# Write data to RDS files to save progress #
saveRDS(cb.annotated.1, "rds_files/anishiyama_cellbender_annotated_1.rds")
saveRDS(cb.annotated.2, "rds_files/anishiyama_cellbender_annotated_2.rds")
saveRDS(cb.annotated.3, "rds_files/anishiyama_cellbender_annotated_3.rds")

saveRDS(cb.pseudobulk.1, "rds_files/anishiyama_cellbender_annotated_pseudobulk_1.rds")
saveRDS(cb.pseudobulk.2, "rds_files/anishiyama_cellbender_annotated_pseudobulk_2.rds")
saveRDS(cb.pseudobulk.3, "rds_files/anishiyama_cellbender_annotated_pseudobulk_3.rds")

saveRDS(cb.matrix.1, "rds_files/anishiyama_cellbender_annotated_pseudobulk_counts_1.rds")
saveRDS(cb.matrix.2, "rds_files/anishiyama_cellbender_annotated_pseudobulk_counts_2.rds")
saveRDS(cb.matrix.3, "rds_files/anishiyama_cellbender_annotated_pseudobulk_counts_3.rds")

#
# NOTE: All R scripts are ran interactively.
#

