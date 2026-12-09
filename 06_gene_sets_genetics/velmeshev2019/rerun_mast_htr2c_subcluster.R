# Re-run of the MAST test of the ASD-reference HTR2C+ sub-cluster (Velmeshev et al. 2019 L5/6 re-clustering, cluster "1"),
# as in autism_scRNA.Rmd (ncnp-trx40, 2024-11-19): FindMarkers(Control vs ASD, group.by = "diagnosis", test.use = "MAST"),
# significant = p_val_adj < 0.05 & |avg_log2FC| > 0.5. Compares with the 2024 output significant_genes.csv.
# The list reported in the article (p_val_adj < 0.05, |avg_log2FC| > 0.25, MT- genes excluded; 63 genes) is written from the full table
# markers_all_rerun.csv by filter_significant_noMT.R in this folder (added 2026-12-09, after the run; the code below is unchanged).
suppressMessages({library(Seurat); library(MAST)})
args <- commandArgs(trailingOnly = TRUE); obj_path <- args[1]; ref_csv <- args[2]; out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
x <- readRDS(obj_path)
cat("object version:", as.character(x@version), " cells:", ncol(x), " features:", nrow(x), "\n")
c1 <- subset(x, idents = "1")
cat("cluster 1 cells:", ncol(c1), " by diagnosis:", paste(names(table(c1$diagnosis)), table(c1$diagnosis), collapse = "; "), "\n")
set.seed(1)
m <- FindMarkers(c1, ident.1 = "Control", ident.2 = "ASD", group.by = "diagnosis", test.use = "MAST")
m$significant <- m$p_val_adj < 0.05 & abs(m$avg_log2FC) > 0.5
sig <- subset(m, significant)
write.csv(m, file.path(out_dir, "markers_all_rerun.csv"), row.names = TRUE)
write.csv(sig, file.path(out_dir, "significant_genes_rerun.csv"), row.names = TRUE)
ref <- read.csv(ref_csv, row.names = 1, check.names = FALSE)
cat("significant: rerun", nrow(sig), " reference", nrow(ref), "\n")
cat("same gene set:", setequal(rownames(sig), rownames(ref)), " only rerun:", paste(setdiff(rownames(sig), rownames(ref)), collapse = ","), " only ref:", paste(setdiff(rownames(ref), rownames(sig)), collapse = ","), "\n")
common <- intersect(rownames(sig), rownames(ref))
d_p <- max(abs(log10(sig[common, "p_val"]) - log10(ref[common, "p_val"]))); d_fc <- max(abs(sig[common, "avg_log2FC"] - ref[common, "avg_log2FC"]))
cat(sprintf("max |delta log10 p| = %.3g ; max |delta avg_log2FC| = %.3g over %d genes\n", d_p, d_fc, length(common)))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_rerun.txt"))
cat("sessionInfo written; R:", R.version.string, "; Seurat", as.character(packageVersion("Seurat")), "; SeuratObject", as.character(packageVersion("SeuratObject")), "; MAST", as.character(packageVersion("MAST")), "\n")
