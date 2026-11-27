#!/usr/bin/env Rscript
# SV1 (G1): PN_L6_Htr2c cell-wise Wilcoxon over all genes (min.pct 0, logfc.threshold 0),
# 3 contrasts; then re-apply the 136 definition to mdx23 vs mdx52 and compare to the canonical csv.
# The canonical 136 came from F3_repro_check.R (server_analysis_2026-06-19): FindMarkers wilcox with
# defaults (min.pct 0.1, logfc.threshold 0.25) on the RNA data slot (LogNormalize; verified identical
# to NormalizeData on the subset). Bonferroni n = nrow(object) = 21,823 is independent of min.pct.
# DR (doublet reanalysis, stage 2, 2026-10-21): retargeted copy of the server original (md5 23affd9e7c81ff0490c1e6935bf83312);
# edits: _common.R is the retargeted copy next to this file; the object read is checked for NA in cell_type (2-1).
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_common.R"))  # DR
set.seed(42)
main_wrap("SV1/5: PN_L6_Htr2c cell-wise full 3 contrasts", function() {
  o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
  assert_analysis_object(o)   # DR
  pn <- subset(o, cell_type == "PN_L6_Htr2c"); rm(o); gc()
  logm("PN_L6_Htr2c %d nuclei: %s", ncol(pn), paste(names(table(pn$Condition)), table(pn$Condition), collapse = " "))
  cons <- list(mdx23_vs_mdx52 = c("mdx23", "mdx52"), mdx23_vs_WT = c("mdx23", "WT"), mdx52_vs_WT = c("mdx52", "WT"))
  for (nm in names(cons)) {
    d <- run_fm(pn, cons[[nm]][1], cons[[nm]][2])
    d <- d[order(d$p_val, -abs(d$avg_log2FC)), ]
    write.csv(d, file.path(RES, sprintf("cw_full_%s.csv", nm)), row.names = FALSE)
    logm("%s: %d genes returned", nm, nrow(d))
    if (nm == "mdx23_vs_mdx52") d23 <- d
  }
  # reproduction check
  can <- read.csv(CANON, stringsAsFactors = FALSE)
  d23$def136 <- apply_def(d23)
  m <- merge(d23, can[, c("gene", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "dp140_effect")],
             by = "gene", all = TRUE, suffixes = c("", ".canon"))
  m$dp140_effect[is.na(m$dp140_effect)] <- "absent_from_canon_321"
  m$canon_sig <- m$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up")
  m$new_sig <- m$def136 %in% c("DP140_loss_Down", "DP140_loss_Up")
  m$match <- ifelse(m$canon_sig | m$new_sig, m$def136 == m$dp140_effect, NA)
  diffs <- m[which(m$canon_sig | m$new_sig), ]
  write.csv(diffs[, c("gene", "def136", "dp140_effect", "match", "avg_log2FC", "avg_log2FC.canon", "p_val", "p_val.canon",
                      "p_val_adj", "p_val_adj.canon", "pct.1", "pct.1.canon", "pct.2", "pct.2.canon")],
            file.path(RES, "sv1_repro_136_genewise.csv"), row.names = FALSE)
  cm <- m[!is.na(m$avg_log2FC.canon) & !is.na(m$avg_log2FC), ]
  logm("canon 321 overlap %d; max |dLFC| %.3g; max |dlog10p| %.3g; max |dpct1| %.3g",
       nrow(cm), max(abs(cm$avg_log2FC - cm$avg_log2FC.canon)), max(abs(log10(cm$p_val) - log10(cm$p_val.canon))),
       max(abs(cm$pct.1 - cm$pct.1.canon)))
  s <- data.frame(new_down = sum(d23$def136 == "DP140_loss_Down"), new_up = sum(d23$def136 == "DP140_loss_Up"),
                  canon_down = sum(can$dp140_effect == "DP140_loss_Down"), canon_up = sum(can$dp140_effect == "DP140_loss_Up"),
                  identical_calls = sum(diffs$match, na.rm = TRUE), mismatched = sum(!diffs$match, na.rm = TRUE),
                  canon_overlap_rows = nrow(cm), max_abs_dLFC = max(abs(cm$avg_log2FC - cm$avg_log2FC.canon)),
                  max_abs_dlog10p = max(abs(log10(cm$p_val) - log10(cm$p_val.canon))),
                  max_abs_dpct = max(abs(c(cm$pct.1 - cm$pct.1.canon, cm$pct.2 - cm$pct.2.canon))))
  t5 <- top5_down(d23, can$gene[can$dp140_effect == "DP140_loss_Down"])
  s$n_universe_detected <- t5$n_universe; s$top5_k <- t5$k; s$down113_in_top5 <- t5$n_down_in_top5
  s$n_genes_returned <- nrow(d23)
  write.csv(s, file.path(RES, "sv1_repro_summary.csv"), row.names = FALSE)
  print(s)
})
