# Per-mouse pseudobulk CPM of the 12 top PB genes (by padj) in PN_L6_Htr2c, for Figure 3C.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
setwd("~/projects/DMD-research/reaudit_2026-09-03")
o <- readRDS(paste0(Sys.getenv("SERVER_MNT"), "/", "NAS/tmp/R_output/seurat_object_withCelltype.rds"))
c2c <- read.csv("Cluster2Celltype.csv"); m <- setNames(as.character(c2c[[2]]), as.character(c2c[[1]]))
o$celltype42 <- unname(m[as.character(o$seurat_clusters)])
pn <- subset(o, cells = colnames(o)[o$celltype42 == "PN_L6_Htr2c"])
genes <- readLines("genesets/PB_top12_by_padj.txt"); genes <- intersect(genes, rownames(pn))
cnt <- GetAssayData(pn, assay = "RNA", layer = "counts")[genes, , drop = FALSE]
meta <- pn@meta.data; samples <- sort(unique(meta$Sample))
rows <- lapply(samples, function(s) { cells <- rownames(meta)[meta$Sample == s]
  cpm <- Matrix::rowSums(cnt[, cells, drop = FALSE]) / sum(meta$nCount_RNA[meta$Sample == s]) * 1e6
  data.frame(Sample = s, Condition = meta$Condition[meta$Sample == s][1], n_cells = length(cells), gene = names(cpm), cpm = as.numeric(cpm)) })
out <- do.call(rbind, rows); write.csv(out, "PB_top12_per_mouse_cpm.csv", row.names = FALSE); cat("done", nrow(out), "\n")
