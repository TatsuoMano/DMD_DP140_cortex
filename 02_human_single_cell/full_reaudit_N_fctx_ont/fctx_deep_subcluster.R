# Sub-structure of the deep-layer excitatory neurons of FCtx1/FCtx2, for the question
# "within L5/6, which sub-population carries DP140?".
#
# Two exports, deliberately independent of HTR2C so the answer can be checked without it:
#  1. de novo sub-clustering of the Ex_Neuron_L56 nuclei (the route by which HTR2C was originally found),
#     with FindAllMarkers so the sub-clusters can be named from their own markers;
#  2. per-nucleus expression of a curated panel of reference deep-layer subclass markers (NP, ET, CT, IT,
#     Car3), so each nucleus can be scored against the reference taxonomy without using HTR2C at all.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
OBJ <- paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/short-read/output/033_seurat_obj_annotated.obj")
OUT <- paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/deep_subcluster"); dir.create(OUT, showWarnings = FALSE)
o <- readRDS(OBJ)
DefaultAssay(o) <- "RNA"; o <- NormalizeData(o, verbose = FALSE)
ct <- if ("celltype" %in% colnames(o@meta.data)) o$celltype else Idents(o)
o$celltype <- as.character(ct)
cat("cells", ncol(o), "| Ex_Neuron_L56", sum(o$celltype == "Ex_Neuron_L56"), "\n")

# marker panel for the deep-layer subclasses of the human reference taxonomy; HTR2C is excluded on purpose
PANEL <- list(
  NP    = c("TSHZ2","NXPH1","SLC17A8","TRHR","LINC00507"),
  ET    = c("FEZF2","BCL11B","POU3F1","CRYM","FAM84B","ADRA1A"),
  CT    = c("SYT6","FOXP2","TLE4","HS3ST4","SEMA3E"),
  IT    = c("SLC30A3","CUX2","RORB","THEMIS","CBLN2"),
  Car3  = c("NR4A2","POSTN","OPRK1"))
allg <- unique(unlist(PANEL)); allg <- allg[allg %in% rownames(o)]
cat("panel genes present:", length(allg), "of", length(unique(unlist(PANEL))), "\n")

sub <- subset(o, subset = celltype == "Ex_Neuron_L56")
sub <- FindVariableFeatures(sub, nfeatures = 2000, verbose = FALSE)
sub <- ScaleData(sub, verbose = FALSE); sub <- RunPCA(sub, npcs = 20, verbose = FALSE)
sub <- FindNeighbors(sub, dims = 1:15, verbose = FALSE)
sub <- FindClusters(sub, resolution = 0.4, verbose = FALSE)
sub <- RunUMAP(sub, dims = 1:15, verbose = FALSE)
cat("sub-clusters:\n"); print(table(sub$seurat_clusters, sub$sample))

md <- sub@meta.data[, intersect(c("sample","celltype","seurat_clusters","nCount_RNA","nFeature_RNA"), colnames(sub@meta.data))]
md$cell <- rownames(md)
emb <- Embeddings(sub, "umap"); md$sub_UMAP_1 <- emb[,1]; md$sub_UMAP_2 <- emb[,2]
X <- GetAssayData(sub, assay = "RNA", layer = "data")
for (g in c(allg, "HTR2C", "DMD")) if (g %in% rownames(X)) md[[paste0("g_", g)]] <- as.numeric(X[g, ])
write.csv(md, file.path(OUT, "FCtx_L56_subclusters.csv"), row.names = FALSE)

mk <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(mk, file.path(OUT, "FCtx_L56_subcluster_markers.csv"), row.names = FALSE)
cat("top markers per sub-cluster:\n")
for (cl in levels(sub$seurat_clusters)) {
  m <- mk[mk$cluster == cl, ]; m <- m[order(-m$avg_log2FC), ]
  cat(" ", cl, ":", paste(head(m$gene, 12), collapse = ", "), "\n")
}
# the same panel across every excitatory nucleus, so the deep-layer result can be put in context
exc <- subset(o, subset = celltype %in% c("Ex_Neuron_L23","Ex_Neuron_L4","Ex_Neuron_L56"))
Xe <- GetAssayData(exc, assay = "RNA", layer = "data")
me <- exc@meta.data[, intersect(c("sample","celltype"), colnames(exc@meta.data))]; me$cell <- rownames(me)
for (g in c(allg, "HTR2C", "DMD")) if (g %in% rownames(Xe)) me[[paste0("g_", g)]] <- as.numeric(Xe[g, ])
write.csv(me, file.path(OUT, "FCtx_excitatory_markers.csv"), row.names = FALSE)
cat("DONE\n")
