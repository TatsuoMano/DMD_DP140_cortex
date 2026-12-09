#!/usr/bin/env Rscript
# Significant genes of the re-run MAST test (Velmeshev 2019 HTR2C+ sub-cluster, Control vs ASD), with the thresholds
# stated in the Methods: Bonferroni-adjusted p < 0.05 and |avg_log2FC| > 0.25, mitochondrial genes (MT-) excluded.
# Input: results/markers_all_rerun.csv written by rerun_mast_htr2c_subcluster.R (ncnp-linux, R 4.3.2, Seurat 4.3.0.1,
# MAST 1.28.0). Output: results/velmeshev_2019_HTR2C_subcluster_significant_rerun_R432_MAST1280_noMT.csv (63 genes),
# which is the gene list used by the manuscript (Supplementary Fig. 16a, Supplementary Data 16). 2026-12-09.
args <- commandArgs(trailingOnly = TRUE)
in_csv <- if (length(args) >= 1) args[1] else "results/markers_all_rerun.csv"
out_csv <- if (length(args) >= 2) args[2] else "results/velmeshev_2019_HTR2C_subcluster_significant_rerun_R432_MAST1280_noMT.csv"
m <- read.csv(in_csv, row.names = 1, check.names = FALSE)
keep <- m$p_val_adj < 0.05 & abs(m$avg_log2FC) > 0.25 & !grepl("^MT-", rownames(m), ignore.case = TRUE)
sig <- m[keep, , drop = FALSE]
sig$significant <- TRUE
cat(sprintf("%d of %d genes kept (Bonferroni p < 0.05, |avg_log2FC| > 0.25, MT- excluded; %d MT- genes dropped)\n",
            nrow(sig), nrow(m), sum(m$p_val_adj < 0.05 & abs(m$avg_log2FC) > 0.25 & grepl("^MT-", rownames(m), ignore.case = TRUE))))
write.csv(sig, out_csv, row.names = TRUE)
