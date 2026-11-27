#!/usr/bin/env Rscript
# SV2 (G8): leave-one-mouse-out (8 mdx23/mdx52 mice) re-run of the SV1 mdx23 vs mdx52 test
# (wilcox, min.pct 0, logfc.threshold 0) in PN_L6_Htr2c, scored against the canonical 136.
source(file.path(path.expand("~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary"), "_common.R"))
set.seed(42)
main_wrap("SV2/5: leave-one-mouse-out x8", function() {
  can <- canon136(); down <- can$gene[can$dp140_effect == "DP140_loss_Down"]
  exp_sign <- setNames(ifelse(can$dp140_effect == "DP140_loss_Down", 1, -1), can$gene)
  o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
  pn <- subset(o, cell_type == "PN_L6_Htr2c" & Condition %in% c("mdx23", "mdx52")); rm(o); gc()
  mice <- sort(unique(pn$Sample)); stopifnot(length(mice) == 8)
  summ <- list(); long <- list()
  for (m in mice) {
    sub <- subset(pn, Sample != m)
    d <- run_fm(sub, "mdx23", "mdx52")
    d$def136 <- apply_def(d)
    x <- d[match(can$gene, d$gene), ]; x$gene <- can$gene
    x$canon_dir <- can$dp140_effect; x$excluded_mouse <- m
    kept <- x$def136 == x$canon_dir
    t5 <- top5_down(d, down)
    summ[[m]] <- data.frame(excluded_mouse = m, genotype_excluded = sub("_.*", "", m),
      n_mdx23 = unique(d$n_ident.1), n_mdx52 = unique(d$n_ident.2),
      kept_136_same_def = sum(kept, na.rm = TRUE), kept_down113 = sum(kept & x$canon_dir == "DP140_loss_Down", na.rm = TRUE),
      kept_up23 = sum(kept & x$canon_dir == "DP140_loss_Up", na.rm = TRUE),
      sign_preserved_136 = sum(sign(x$avg_log2FC) == exp_sign[x$gene], na.rm = TRUE),
      new_sig_total_down = sum(d$def136 == "DP140_loss_Down"), new_sig_total_up = sum(d$def136 == "DP140_loss_Up"),
      n_universe_detected = t5$n_universe, top5_k = t5$k, down113_in_top5 = t5$n_down_in_top5)
    long[[m]] <- x[, c("excluded_mouse", "gene", "canon_dir", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "def136")]
    logm("excluded %s: kept %d/136, sign %d/136, top5 %d/113", m, summ[[m]]$kept_136_same_def, summ[[m]]$sign_preserved_136, t5$n_down_in_top5)
  }
  write.csv(do.call(rbind, summ), file.path(RES, "cw_loo_by_mouse.csv"), row.names = FALSE)
  write.csv(do.call(rbind, long), file.path(RES, "cw_loo_by_mouse_long.csv"), row.names = FALSE)
})
