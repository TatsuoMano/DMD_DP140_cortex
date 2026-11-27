#!/usr/bin/env Rscript
# L02w: writes the re-derived cell-wise signature in the format of the frozen old 136 file (RERUN_PLAN.md 5-1 L02w).
# New script (stage 2, 2026-10-21); replaces the missing writer of F3_v5_DP140_effect_136.csv (GAPS 7).
#
# Input: DR_CW_DIR/cw_full_mdx23_vs_mdx52.csv (L02, sv1: Wilcoxon on all genes, min.pct 0, logfc.threshold 0).
# Definition (D1; _common.R apply_def, unchanged): Bonferroni p_val_adj < 0.05, |avg_log2FC| > 0.25 and
# max(pct.1, pct.2) >= 0.1; avg_log2FC > 0 (higher in mdx23) = DP140_loss_Down, < 0 = DP140_loss_Up, otherwise NS.
# Rows: the genes that FindMarkers would have returned at its defaults (min.pct 0.1, logfc.threshold 0.25), i.e.
# max(pct.1, pct.2) >= 0.1 and |avg_log2FC| >= 0.25 (Seurat 4.3 FindMarkers.default filters), which is how the frozen old
# file was made (F3_repro_check.R: FindMarkers with defaults, 321 rows). The p-values do not depend on these filters, and
# p_val_adj is p x all 21,823 features in both runs. Columns and order as the old file: gene, avg_log2FC, p_val,
# p_val_adj, pct.1, pct.2, dp140_effect; rows ordered as FindMarkers orders them (p_val, then -avg_log2FC).
# Name (addendum 1 A6, D-d): F3_dr_DP140_effect.csv, without a count; the counts go to signature_summary.json, from which
# the later steps take their assertions.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
cw_dir <- dr_env("DR_CW_DIR")
f_in <- file.path(cw_dir, "cw_full_mdx23_vs_mdx52.csv")
dr_check(file.exists(f_in), "L02 output not found: ", f_in)
d <- read.csv(f_in, stringsAsFactors = FALSE)
dr_check(all(c("gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "ident.1", "ident.2") %in% colnames(d)), "unexpected columns in ", f_in)
dr_check(all(d$ident.1 == "mdx23") && all(d$ident.2 == "mdx52"), "the contrast is not mdx23 (ident.1) vs mdx52 (ident.2)")
dr_check(anyDuplicated(d$gene) == 0 && !anyNA(d$p_val) && !anyNA(d$avg_log2FC), "duplicated genes or NA values in ", f_in)
dr_log("L02 table:", nrow(d), "genes, md5", dr_md5(f_in))

apply_def <- function(d) {   # identical to _common.R (2026-09-29)
  sig <- d$p_val_adj < 0.05 & abs(d$avg_log2FC) > 0.25 & pmax(d$pct.1, d$pct.2) >= 0.1
  ifelse(sig & d$avg_log2FC > 0, "DP140_loss_Down", ifelse(sig & d$avg_log2FC < 0, "DP140_loss_Up", "NS"))
}
rows <- pmax(d$pct.1, d$pct.2) >= 0.1 & abs(d$avg_log2FC) >= 0.25
s <- d[rows, ]
s <- s[order(s$p_val, -s$avg_log2FC), ]
s$dp140_effect <- apply_def(s)
out <- s[, c("gene", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "dp140_effect")]
dr_check(all(apply_def(d)[!rows] == "NS"), "a called gene lies outside the FindMarkers default rows")
f <- dr_write_csv(out, "F3_dr_DP140_effect.csv")
summ <- list(signature_file = f, signature_md5 = dr_md5(f), source_table = f_in, source_md5 = dr_md5(f_in),
             n_rows = nrow(out), n_down = sum(out$dp140_effect == "DP140_loss_Down"), n_up = sum(out$dp140_effect == "DP140_loss_Up"),
             n_called = sum(out$dp140_effect != "NS"),
             definition = "Bonferroni p_val_adj < 0.05 (x 21,823), |avg_log2FC| > 0.25, max(pct.1, pct.2) >= 0.1; mdx23 vs mdx52 in PN_L6_Htr2c",
             rows = "max(pct.1, pct.2) >= 0.1 and |avg_log2FC| >= 0.25 (FindMarkers defaults)",
             variant = DR$variant, mode = DR$mode)
dr_write_json(summ, "signature_summary.json")
dr_session()
dr_log(sprintf("L02w COMPLETE: %d rows, %d Down, %d Up", summ$n_rows, summ$n_down, summ$n_up))
