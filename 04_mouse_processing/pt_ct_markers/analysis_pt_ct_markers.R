# Review comment [24]: the PN_L6_Htr2c sub-clusters carry no pyramidal-tract or
# corticothalamic markers (Figure 7A). That is only informative if those markers
# are detectable elsewhere in the same libraries. This computes the same
# quantity Figure 7A plots -- fraction of cells with at least one count -- for
# every cell type in the dataset, so a compositional absence can be told apart
# from a detection floor.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

OBJ  <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
OUT  <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/analysis_2026-09-15_pt_ct_markers")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MARKERS <- list(
  NP  = c("Tshz2", "Cpne7", "Etv1"),
  IT  = c("Rorb", "Satb2", "Cux2"),
  PT  = c("Fezf2", "Bcl11b", "Crym", "Npr3", "Bcl6"),
  CT  = c("Syt6", "Foxp2", "Tle4", "Ntng2"),
  HT  = c("Htr2c"))

so <- readRDS(OBJ)
DefaultAssay(so) <- "RNA"
cts <- as.character(so@meta.data[["cell_type"]])
if (all(is.na(cts))) stop("cell_type not found in metadata")
cnt <- GetAssayData(so, slot = "counts")

genes <- unlist(MARKERS, use.names = FALSE)
missing <- setdiff(genes, rownames(cnt))
if (length(missing)) message("absent from the matrix: ", paste(missing, collapse = ", "))
genes <- intersect(genes, rownames(cnt))

rows <- do.call(rbind, lapply(sort(unique(cts)), function(ct) {
  k <- which(cts == ct)
  frac <- sapply(genes, function(g) mean(cnt[g, k] > 0))
  data.frame(cell_type = ct, n_cells = length(k), t(frac), check.names = FALSE)
}))
write.csv(rows, file.path(OUT, "marker_detection_by_celltype.csv"), row.names = FALSE)

# Detection scales with depth, so report median UMI per type alongside: a type
# with markers absent AND low depth is not evidence of absence.
depth <- sapply(sort(unique(cts)), function(ct) median(so$nCount_RNA[cts == ct]))
write.csv(data.frame(cell_type = names(depth), median_umi = as.numeric(depth)),
          file.path(OUT, "median_umi_by_celltype.csv"), row.names = FALSE)

cat("\n== fraction of cells with >=1 count, by cell type ==\n")
print(format(rows, digits = 3), row.names = FALSE)
cat("\n== median UMI ==\n"); print(depth)
