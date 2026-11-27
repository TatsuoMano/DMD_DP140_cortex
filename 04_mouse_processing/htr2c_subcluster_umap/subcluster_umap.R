#!/usr/bin/env Rscript
# PN_L6_Htr2c sub-cluster UMAP (2026-10-05, author's request, revision round 5).
# Re-derives the sub-clustering exactly as Analysis/2026-09-03_full_reaudit/K_pb_modules/server_scripts/pb_modules.R
# (subset of PN_L6_Htr2c, 2,000 HVG, 30 PCs, neighbours on 20 dims, resolution 0.4) and adds a UMAP on the same 20 PCs.
# Output: PN_L6_Htr2c_subcluster_umap.csv (cell, UMAP_1, UMAP_2, subcluster_rederived, Sample, Condition).
# The sub-cluster labels used in the figure are joined locally from K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv.
suppressMessages(library(Seurat))
W <- "~/projects/DMD-research/subcluster_umap_2026-10-05"; dir.create(W, showWarnings = FALSE, recursive = TRUE); setwd(W)
cat("start", format(Sys.time()), "\n")
o <- readRDS(paste0(Sys.getenv("SERVER_MNT"), "/", "NAS/tmp/R_output/seurat_object_withCelltype.rds"))
# the 42-cluster -> cell-type mapping is not in the object; same file and rule as pb_modules.R (clusters 14/18/40 = PN_L6_Htr2c)
c2c <- read.csv("~/projects/DMD-research/reaudit_2026-09-03/Cluster2Celltype.csv", header = TRUE)
colnames(c2c)[1:2] <- c("cluster", "celltype")
ct <- setNames(as.character(c2c$celltype), as.character(c2c$cluster))
o$celltype42 <- unname(ct[as.character(o$seurat_clusters)])
stopifnot(sum(o$celltype42 == "PN_L6_Htr2c", na.rm = TRUE) == 3482)
pn <- subset(o, cells = colnames(o)[!is.na(o$celltype42) & o$celltype42 == "PN_L6_Htr2c"])
cat("PN_L6_Htr2c nuclei:", ncol(pn), "\n")
pn <- NormalizeData(pn, verbose = FALSE); pn <- FindVariableFeatures(pn, nfeatures = 2000, verbose = FALSE)
pn <- ScaleData(pn, verbose = FALSE); pn <- RunPCA(pn, npcs = 30, verbose = FALSE)
pn <- FindNeighbors(pn, dims = 1:20, verbose = FALSE); pn <- FindClusters(pn, resolution = 0.4, verbose = FALSE)
pn <- RunUMAP(pn, dims = 1:20, seed.use = 42, verbose = FALSE)
emb <- Embeddings(pn, "umap")
out <- data.frame(cell = colnames(pn), UMAP_1 = emb[, 1], UMAP_2 = emb[, 2], subcluster_rederived = as.character(pn$seurat_clusters), Sample = pn$Sample, Condition = pn$Condition)
write.csv(out, "PN_L6_Htr2c_subcluster_umap.csv", row.names = FALSE)
print(table(out$subcluster_rederived, out$Condition))
cat("Seurat", as.character(packageVersion("Seurat")), "uwot", as.character(packageVersion("uwot")), "\n")
cat("done", format(Sys.time()), "\n")
