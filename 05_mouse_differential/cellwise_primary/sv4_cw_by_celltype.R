#!/usr/bin/env Rscript
# SV4 (G12): cell-wise mdx23 vs mdx52 DE in every cell_type with >= 20 nuclei in each of mdx23 and
# mdx52, using the 136 settings (FindMarkers wilcox, min.pct 0.1, logfc.threshold 0.25, then
# Bonferroni p_val_adj < 0.05 and |avg_log2FC| > 0.25), and overlap with the canonical 136.
source(file.path(path.expand("~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary"), "_common.R"))
set.seed(42)
main_wrap("SV4/5: per-cell-type cell-wise DE vs 136", function() {
  can <- canon136()
  o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
  tab <- table(o$cell_type, o$Condition)
  print(tab)
  cts <- rownames(tab)[tab[, "mdx23"] >= 20 & tab[, "mdx52"] >= 20]
  skipped <- setdiff(rownames(tab), cts)
  logm("cell types tested %d; skipped (<20 nuclei in mdx23 or mdx52): %s", length(cts), paste(skipped, collapse = ","))
  summ <- list(); genes <- list()
  for (ct in cts) {
    sub <- subset(o, cells = colnames(o)[o$cell_type == ct & o$Condition %in% c("mdx23", "mdx52")])
    d <- run_fm(sub, "mdx23", "mdx52", min.pct = 0.1, logfc = 0.25)
    d$def136 <- apply_def(d)
    s <- d[d$def136 != "NS", ]
    s$cell_type <- ct
    s$canon_dir <- can$dp140_effect[match(s$gene, can$gene)]
    s$in136_same_dir <- !is.na(s$canon_dir) & s$canon_dir == s$def136
    genes[[ct]] <- s
    summ[[ct]] <- data.frame(cell_type = ct, n_total = sum(o$cell_type == ct), n_WT = tab[ct, "WT"],
      n_mdx23 = tab[ct, "mdx23"], n_mdx52 = tab[ct, "mdx52"], n_tested_genes = nrow(d),
      n_DE = nrow(s), n_down_lower_in_mdx52 = sum(s$def136 == "DP140_loss_Down"), n_up_higher_in_mdx52 = sum(s$def136 == "DP140_loss_Up"),
      overlap136_same_dir = sum(s$in136_same_dir), overlap_down113_same_dir = sum(s$in136_same_dir & s$def136 == "DP140_loss_Down"),
      overlap_up23_same_dir = sum(s$in136_same_dir & s$def136 == "DP140_loss_Up"),
      overlap136_opposite_dir = sum(!is.na(s$canon_dir) & s$canon_dir != s$def136))
    logm("%s: %d nuclei (mdx23 %d, mdx52 %d) DE %d (down %d / up %d), 136 same-dir %d", ct, summ[[ct]]$n_total,
         summ[[ct]]$n_mdx23, summ[[ct]]$n_mdx52, nrow(s), summ[[ct]]$n_down_lower_in_mdx52, summ[[ct]]$n_up_higher_in_mdx52, summ[[ct]]$overlap136_same_dir)
  }
  sm <- do.call(rbind, summ); sm <- sm[order(-sm$n_DE), ]
  write.csv(sm, file.path(RES, "cw_by_celltype_overlap.csv"), row.names = FALSE)
  gl <- do.call(rbind, genes)
  write.csv(gl[, c("cell_type", "gene", "def136", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "n_ident.1", "n_ident.2", "canon_dir", "in136_same_dir")],
            file.path(RES, "cw_by_celltype_DE_genes.csv"), row.names = FALSE)
})
