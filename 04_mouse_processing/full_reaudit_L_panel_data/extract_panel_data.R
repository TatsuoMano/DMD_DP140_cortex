# Extract lightweight per-cell tables on ncnp-trx40 so that Fig 1B (FCtx UMAP / HTR2C), Fig S2 (mouse UMAPs)
# and Fig S6B (Velmeshev HTR2C+ module) can be drawn locally in Arial with figprov.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
W <- "~/projects/DMD-research/reaudit_2026-09-03/panel_data"; dir.create(W, showWarnings = FALSE); setwd(W)
# ---- 1. FCtx (human) ----
o <- readRDS(paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/short-read/output/033_seurat_obj_annotated.obj"))
cat("FCtx cells", ncol(o), "assays", paste(names(o@assays), collapse=","), "reductions", paste(names(o@reductions), collapse=","), "\n")
cat("meta:", paste(colnames(o@meta.data), collapse=","), "\n")
um <- Embeddings(o, "umap"); DefaultAssay(o) <- "RNA"
X <- GetAssayData(o, assay = "RNA", layer = "data")
h <- if ("HTR2C" %in% rownames(X)) X["HTR2C", ] else NA
ct <- if ("celltype" %in% colnames(o@meta.data)) o$celltype else if ("cell_type" %in% colnames(o@meta.data)) o$cell_type else o$seurat_clusters
df <- data.frame(cell = colnames(o), sample = o$orig.ident, UMAP_1 = um[, 1], UMAP_2 = um[, 2], HTR2C = as.numeric(h), celltype = ct, nCount = o$nCount_RNA)
write.csv(df, "fctx_umap_htr2c.csv", row.names = FALSE); cat("wrote fctx_umap_htr2c.csv", nrow(df), "\n")
rm(o, X); gc()
# ---- 2. mouse (NAS object) ----
m <- readRDS(paste0(Sys.getenv("SERVER_MNT"), "/", "NAS/tmp/R_output/seurat_object_withCelltype.rds"))
c2c <- read.csv("../Cluster2Celltype.csv"); mp <- setNames(as.character(c2c[[2]]), as.character(c2c[[1]]))
um <- Embeddings(m, "umap")
dm <- data.frame(cell = colnames(m), Sample = m$Sample, Condition = m$Condition, UMAP_1 = um[, 1], UMAP_2 = um[, 2], cluster = as.character(m$seurat_clusters), celltype = unname(mp[as.character(m$seurat_clusters)]))
write.csv(dm, "mouse_umap.csv", row.names = FALSE); cat("wrote mouse_umap.csv", nrow(dm), "\n")
rm(m); gc()
# ---- 3. Velmeshev L5/6 subset: HTR2C+ cluster cells, module of the PB sets ----
v <- readRDS(paste0(Sys.getenv("AUCELL_ROOT"), "/autism_Science_2019/output001_subset_L56_obj_clustered.obj"))
cat("Velmeshev L56 cells", ncol(v), "meta:", paste(colnames(v@meta.data), collapse=","), "\n")
print(table(v$seurat_clusters))
Xv <- GetAssayData(v, assay = "RNA", layer = "data")
sets <- list(); for (f in list.files("../genesets", full.names = TRUE)) sets[[sub(".txt$", "", basename(f))]] <- toupper(readLines(f))
sc <- function(g) { g <- intersect(g, rownames(Xv)); cat(length(g), "genes present\n"); Matrix::colMeans(Xv[g, , drop = FALSE]) }
dv <- v@meta.data; dv$cell <- rownames(dv)
for (n in names(sets)) dv[[n]] <- sc(sets[[n]])
dv$HTR2C <- if ("HTR2C" %in% rownames(Xv)) as.numeric(Xv["HTR2C", ]) else NA
write.csv(dv, "velmeshev_L56_modules.csv", row.names = FALSE); cat("wrote velmeshev_L56_modules.csv", nrow(dv), "\n")
