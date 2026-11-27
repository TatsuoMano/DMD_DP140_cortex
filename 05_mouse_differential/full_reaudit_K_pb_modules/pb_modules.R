# Per-cell and per-animal module scores for pseudobulk-derived gene sets, every cell type,
# plus PN_L6_Htr2c re-clustering with NP / ET / CT marker scores.
# Runs on ncnp-trx40 against the NAS copy of the annotated object (83,364 cells, 21,823 genes).
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
W <- "~/projects/DMD-research/reaudit_2026-09-03"; setwd(W)
o <- readRDS(paste0(Sys.getenv("SERVER_MNT"), "/", "NAS/tmp/R_output/seurat_object_withCelltype.rds"))
c2c <- read.csv("Cluster2Celltype.csv", header = TRUE)          # local 42-cluster mapping (14/18/40 = PN_L6_Htr2c)
colnames(c2c)[1:2] <- c("cluster", "celltype")
ct <- setNames(as.character(c2c$celltype), as.character(c2c$cluster))
o$celltype42 <- unname(ct[as.character(o$seurat_clusters)])
stopifnot(sum(o$celltype42 == "PN_L6_Htr2c", na.rm = TRUE) == 3482)
sets <- list(); for (f in list.files("genesets", full.names = TRUE)) sets[[sub(".txt$", "", basename(f))]] <- readLines(f)
X <- GetAssayData(o, assay = "RNA", layer = "data")
score <- function(g) { g <- intersect(g, rownames(X)); Matrix::colMeans(X[g, , drop = FALSE]) }
md <- o@meta.data[, c("Sample", "Condition", "nCount_RNA", "nFeature_RNA", "percent.mt", "seurat_clusters")]
md$celltype42 <- o$celltype42
for (n in names(sets)) { md[[n]] <- score(sets[[n]]); cat(n, "genes present", length(intersect(sets[[n]], rownames(X))), "of", length(sets[[n]]), "\n") }
IEG <- c("Fos","Fosb","Jun","Junb","Egr1","Egr2","Egr3","Arc","Npas4","Nr4a1","Ier2")
md$IEG <- score(IEG)
md$cell <- rownames(md)
write.csv(md, "per_cell_modules_all_celltypes.csv", row.names = FALSE)
# per animal x cell type means
agg <- aggregate(md[, c(names(sets), "IEG", "nCount_RNA", "percent.mt")], by = list(Sample = md$Sample, Condition = md$Condition, celltype = md$celltype42), FUN = mean)
n <- aggregate(list(n_cells = rep(1, nrow(md))), by = list(Sample = md$Sample, Condition = md$Condition, celltype = md$celltype42), FUN = sum)
agg <- merge(agg, n); write.csv(agg, "per_animal_celltype_modules.csv", row.names = FALSE)
# ---- PN_L6_Htr2c subclustering, as in Methods (2,000 HVG, 30 PCs, neighbours on 20, resolution 0.4) ----
pn <- subset(o, cells = rownames(md)[md$celltype42 == "PN_L6_Htr2c"])
pn <- NormalizeData(pn, verbose = FALSE); pn <- FindVariableFeatures(pn, nfeatures = 2000, verbose = FALSE)
pn <- ScaleData(pn, verbose = FALSE); pn <- RunPCA(pn, npcs = 30, verbose = FALSE)
pn <- FindNeighbors(pn, dims = 1:20, verbose = FALSE); pn <- FindClusters(pn, resolution = 0.4, verbose = FALSE)
Xp <- GetAssayData(pn, assay = "RNA", layer = "data")
sc <- function(g) { g <- intersect(g, rownames(Xp)); Matrix::colMeans(Xp[g, , drop = FALSE]) }
markers <- list(NP = c("Tshz2","Nxph1","Slc17a8","Trhr","Cpne7","Nxph3"), ET_PT = c("Fezf2","Bcl11b","Crym","Fam84b","Pcp4","Npr3","Bhlhe22"), CT = c("Syt6","Foxp2","Tle4","Nxph4"), IT = c("Cux2","Satb2","Rorb","Lmo7"),
                corticofugal_paper = c("Fezf2","Bcl11b","Crym","Pcp4","Foxp2","Bhlhe22","Slc30a3","Tle4","Hcn1"))
pm <- data.frame(cell = colnames(pn), subcluster = as.character(pn$seurat_clusters), Sample = pn$Sample, Condition = pn$Condition)
for (n in names(markers)) pm[[n]] <- sc(markers[[n]])
for (g in unique(unlist(markers))) if (g %in% rownames(Xp)) pm[[paste0("g_", g)]] <- Xp[g, ]
for (n in names(sets)) pm[[n]] <- sc(sets[[n]])
write.csv(pm, "PN_L6_Htr2c_subclusters_markers_modules.csv", row.names = FALSE)
print(table(pm$subcluster, pm$Condition))
cat("done\n")
