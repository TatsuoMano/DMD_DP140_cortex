#!/usr/bin/env Rscript
# Export the organoid UMAP embedding + final cell-type call so Figure 2A can be
# redrawn locally in Arial (matching every other panel) instead of shipping the
# R-rendered PNG.  Run on ncnp-linux; the object lives on ${SERVER_MNT}/HDD1.
suppressPackageStartupMessages(library(Seurat))
IN  <- paste0(Sys.getenv("ORGANOID_LR_ROOT"), "/F2_annotation_20260428/combined_seurat_FINAL.rds")
OUT <- paste0(Sys.getenv("ORGANOID_LR_ROOT"), "/F2_annotation_20260428/F2_UMAP_coords_for_python.csv")
so <- readRDS(IN)
emb <- Embeddings(so, "umap")
md  <- so@meta.data
cat("cells:", nrow(emb), "\n")
cat("meta columns:", paste(colnames(md), collapse=", "), "\n")
ct_col <- intersect(c("final_celltype","celltype_final","celltype","CellType"), colnames(md))
cat("celltype column candidates:", paste(ct_col, collapse=", "), "\n")
ct <- if (length(ct_col)) as.character(md[[ct_col[1]]]) else as.character(Idents(so))
df <- data.frame(barcode = rownames(emb), UMAP_1 = emb[,1], UMAP_2 = emb[,2],
                 celltype = ct, seurat_clusters = as.character(md$seurat_clusters),
                 stringsAsFactors = FALSE)
if ("orig.ident" %in% colnames(md)) df$sample <- as.character(md$orig.ident)
df$days <- as.character(md$days)
df$cell_category <- as.character(md$cell_category)
df$DP140_label <- as.character(md$DP140_label)
write.csv(df, OUT, row.names = FALSE, quote = TRUE)
cat("wrote", OUT, nrow(df), "rows\n")
print(table(df$celltype))
