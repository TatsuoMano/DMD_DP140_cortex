#!/usr/bin/env Rscript
# Step 1 of the organoid analysis without 28126_D84 (SRR23933209; not telencephalic). The other three organoids, 21792_D89
# (SRR25656343), 19101_D137 (SRR23933210) and 21792_D145 (SRR25656344), are processed with the procedure of the earlier
# four-run analysis, 03_development_organoids/organoid_longread/030_long-read_organoid.Rmd (quality control at 300 < detected genes < 5,000 and a
# mitochondrial fraction below 5%, 2,000 variable genes by vst, CCA integration, 30 principal components, Louvain clustering
# at resolution 0.7, UMAP with 30 neighbours), and scored with the marker panels of F2_annotation_script.R
# (03_development_organoids/results_inventory_F2_organoid_annotation/). Added to that procedure: the detection of regional
# markers per cluster (FOXG1, EMX2, LHX2 and cerebellar and hindbrain markers) and the share of cells that project_to_braun.py
# projected to the forebrain.
# The DP140 call of each cell (the long-read tag of the scISOrSeqR step) is carried over from the DP140 column of the earlier
# object, ${ORGANOID_LR_ROOT}/F2_annotation_20260428/combined_seurat_FINAL.rds, by stage and barcode.
# Outputs in ${ORGANOID_LR_ROOT}/2026-12-07_D84_regional/F2_noD84/: combined_noD84_step1.rds, F2_noD84_cluster_review.csv,
# F2_avgexpr_per_cluster.csv and F2_cluster_celltype_scores.csv, from which the cluster labels of step 2 were written.
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
set.seed(0)
base <- paste0(Sys.getenv("ORGANOID_LR_ROOT"))
wd   <- file.path(base, "2026-12-07_D84_regional")
out  <- file.path(wd, "F2_noD84")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

meta <- data.frame(sample_id = c("SRR23933210", "SRR25656343", "SRR25656344"), days = c(137, 89, 145))
lst <- lapply(seq_len(nrow(meta)), function(i) {
  o <- CreateSeuratObject(Read10X(file.path(base, "cellranger_output", meta$sample_id[i], "outs/filtered_feature_bc_matrix")))
  o$sample_id <- meta$sample_id[i]; o$days <- meta$days[i]
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^MT-")
  o <- subset(o, subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & percent.mt < 5)
  o <- NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000)
  o <- FindVariableFeatures(o, selection.method = "vst", nfeatures = 2000)
  o
})
cat("cells per sample after QC:", sapply(lst, ncol), "\n")
anchors <- FindIntegrationAnchors(object.list = lst)
comb <- IntegrateData(anchorset = anchors)
DefaultAssay(comb) <- "integrated"
comb <- ScaleData(comb); comb <- RunPCA(comb, npcs = 30)
comb <- FindNeighbors(comb, dims = 1:30); comb <- FindClusters(comb, resolution = 0.7)
comb <- RunUMAP(comb, dims = 1:30, n.neighbors = 30)
DefaultAssay(comb) <- "RNA"
comb$bc <- sub("_[0-9]+$", "", colnames(comb))
comb$key <- paste(comb$days, comb$bc)

# DP140 from the original object (same Cell Ranger barcodes, same QC)
old <- readRDS(file.path(base, "F2_annotation_20260428/combined_seurat_FINAL.rds"))
okey <- paste(old$days, sub("_[0-9]+$", "", colnames(old)))
m <- match(comb$key, okey)
cat("cells matched to the original object:", sum(!is.na(m)), "of", ncol(comb), "\n")
comb$DP140 <- unname(old$DP140)[m]
oct <- if ("final_celltype" %in% colnames(old@meta.data)) old$final_celltype else old$celltype
cat("original cell-type column:", if ("final_celltype" %in% colnames(old@meta.data)) "final_celltype" else "celltype", "\n")
comb$old_celltype <- unname(oct)[m]
comb$isoseq <- comb$days != 89
rm(old); gc()

# Braun 2023 projection (method A) and the regional category of the joint processing of the six runs, per cell
pj <- read.delim(gzfile(file.path(wd, "results/projection/query_cells_projection.tsv.gz")), check.names = FALSE)
colnames(pj)[1] <- "cell"
pj$key <- paste(sub(".*_D", "", pj$sample), sub("^SRR[0-9]+_", "", pj$cell))
mp <- match(comb$key, pj$key)
cat("cells matched to the projection:", sum(!is.na(mp)), "\n")
comb$A_region <- pj$A_region[mp]
comb$region_category <- pj$region_category[mp]
comb$anterior <- comb$A_region %in% c("telencephalon", "forebrain (not split)", "diencephalon")

saveRDS(comb, file.path(out, "combined_noD84_step1.rds"))

# marker panel scores (same as F2_annotation_script.R)
markers_panel <- list(
  "RadialGlia" = c("HES1","HES5","FABP7","SOX2","VIM","PAX6","NES","SLC1A3"), "outerRG" = c("HOPX","MOXD1","TNC","PTPRZ1"),
  "Cycling" = c("ASPM","MKI67","TOP2A","CENPF"), "IPC" = c("EOMES","NEUROG2","PPP1R17","NEUROG1"),
  "NewbornN" = c("NEUROD2","NEUROD6","NEUROD4"), "UpperPN_L23" = c("CUX1","CUX2","SATB2","POU3F2","LHX2"),
  "MidPN_L4" = c("RORB","FOXP1"), "DeepPN_L5" = c("FEZF2","BCL11B","ETV1","CRYM"), "DeepPN_L6" = c("FOXP2","TBR1","TLE4","NR4A2"),
  "InhibitoryN" = c("GAD1","GAD2","DLX1","DLX2","SLC32A1"), "Astrocyte" = c("GFAP","AQP4","S100B","AGT","ALDH1L1","SLC1A2"),
  "Oligo" = c("OLIG1","OLIG2","MBP","MOG","PLP1"), "OPC" = c("PDGFRA","CSPG4"), "Endothelial" = c("CLDN5","PECAM1"),
  "Pericyte" = c("PDGFRB","RGS5"), "Microglia" = c("CX3CR1","P2RY12","AIF1","C1QC"), "ChoroidPlexus" = c("TTR","CLIC6"),
  "CajalRetzius" = c("RELN","NHLH2"))
present <- intersect(unique(unlist(markers_panel)), rownames(comb))
Idents(comb) <- "seurat_clusters"
ae <- as.data.frame(as.matrix(AverageExpression(comb, features = present, group.by = "seurat_clusters")$RNA))
write.csv(ae, file.path(out, "F2_avgexpr_per_cluster.csv"))
sm <- sapply(names(markers_panel), function(ct) colMeans(as.matrix(ae[intersect(markers_panel[[ct]], present), , drop = FALSE])))
rownames(sm) <- colnames(ae)
top <- t(apply(sm, 1, function(x) { o <- order(x, decreasing = TRUE)[1:3]; c(names(x)[o], round(x[o], 3)) }))
top5 <- sapply(colnames(ae), function(cl) { v <- sort(setNames(ae[, cl], rownames(ae)), decreasing = TRUE)[1:5]; paste(names(v), sprintf("%.2f", v), sep = "=", collapse = ", ") })

# regional detection per cluster
reg_genes <- c("FOXG1","EMX2","LHX2","NEUROD6","BCL11B","FOXP2","LHX1","CA8","SKOR2","TFAP2B","PAX2","EN2","HOXB2","TTR","RELN","GAD2")
cnt <- GetAssayData(comb, assay = "RNA", slot = "counts")[intersect(reg_genes, rownames(comb)), ]
det <- as.data.frame(t(as.matrix(cnt > 0)))
det$cluster <- comb$seurat_clusters
reg <- det %>% group_by(cluster) %>% summarise(across(everything(), ~ round(mean(.x), 3)))
md <- comb@meta.data
cl <- md %>% group_by(seurat_clusters) %>% summarise(
  n = n(), n_D89 = sum(days == 89), n_D137 = sum(days == 137), n_D145 = sum(days == 145),
  pct_anterior = round(100 * mean(anterior, na.rm = TRUE), 1), pct_telencephalon = round(100 * mean(A_region == "telencephalon", na.rm = TRUE), 1),
  n_isoseq = sum(isoseq), n_DP140 = sum(DP140 == "Yes" & isoseq, na.rm = TRUE),
  top_old_celltype = { t <- table(old_celltype); if (length(t)) names(sort(t, decreasing = TRUE))[1] else NA_character_ },
  top_region_category = { t <- table(region_category); if (length(t)) names(sort(t, decreasing = TRUE))[1] else NA_character_ }, .groups = "drop") %>%
  rename(cluster = seurat_clusters)
cl$top1 <- top[as.character(cl$cluster), 1]; cl$top1_score <- top[as.character(cl$cluster), 4]
cl$top2 <- top[as.character(cl$cluster), 2]; cl$top2_score <- top[as.character(cl$cluster), 5]
cl$top3 <- top[as.character(cl$cluster), 3]; cl$top3_score <- top[as.character(cl$cluster), 6]
cl$top5_markers <- top5[as.character(cl$cluster)]
cl <- left_join(cl, reg, by = "cluster")
write.csv(cl, file.path(out, "F2_noD84_cluster_review.csv"), row.names = FALSE)
write.csv(as.data.frame(sm), file.path(out, "F2_cluster_celltype_scores.csv"))
print(as.data.frame(cl[, c("cluster","n","n_D89","n_D137","n_D145","pct_anterior","n_DP140","top_old_celltype","top1","top2","FOXG1","LHX1","CA8","TFAP2B","top5_markers")]), width = 250)
saveRDS(comb, file.path(out, "combined_noD84_step1.rds"))
cat("DONE step1\n")
