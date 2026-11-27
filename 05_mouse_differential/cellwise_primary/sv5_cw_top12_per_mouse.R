#!/usr/bin/env Rscript
# SV5 (G7): per-mouse pseudo-bulk CPM (12 mice) for the 12 genes of the 136 with the smallest
# p_val in the SV1 mdx23 vs mdx52 table. CPM follows pb_top12_per_mouse.R
# (Analysis/2026-09-03_full_reaudit/K_pb_modules/server_scripts/): per mouse, sum of the gene's raw
# counts over PN_L6_Htr2c nuclei / sum of nCount_RNA over the same nuclei * 1e6.
# Cell type here is the object's cell_type column (the reaudit script mapped seurat_clusters through
# Cluster2Celltype.csv; nuclei counts per mouse are compared against its output below).
source(file.path(path.expand("~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary"), "_common.R"))
main_wrap("SV5/5: top-12 cell-wise genes per-mouse PB CPM", function() {
  can <- canon136()
  d <- read.csv(file.path(RES, "cw_full_mdx23_vs_mdx52.csv"), stringsAsFactors = FALSE)
  d <- d[d$gene %in% can$gene, ]
  d <- d[order(d$p_val, -abs(d$avg_log2FC)), ]
  top <- d$gene[1:12]
  logm("top12: %s (12th p %.3g, 13th p %.3g)", paste(top, collapse = ","), d$p_val[12], d$p_val[13])
  o <- readRDS(OBJ)
  pn <- subset(o, cell_type == "PN_L6_Htr2c"); rm(o); gc()
  cnt <- GetAssayData(pn, slot = "counts")[top, , drop = FALSE]
  meta <- pn@meta.data; samples <- sort(unique(meta$Sample))
  rows <- lapply(samples, function(s) { cells <- rownames(meta)[meta$Sample == s]
    cpm <- Matrix::rowSums(cnt[, cells, drop = FALSE]) / sum(meta$nCount_RNA[meta$Sample == s]) * 1e6
    data.frame(Sample = s, Condition = meta$Condition[meta$Sample == s][1], n_cells = length(cells), gene = names(cpm),
               cpm = as.numeric(cpm), cw_rank = match(names(cpm), top), cw_p_val = d$p_val[match(names(cpm), d$gene)],
               cw_avg_log2FC = d$avg_log2FC[match(names(cpm), d$gene)], canon_dir = can$dp140_effect[match(names(cpm), can$gene)]) })
  out <- do.call(rbind, rows)
  write.csv(out, file.path(RES, "cw_top12_per_mouse_cpm.csv"), row.names = FALSE)
  logm("wrote %d rows", nrow(out))
})
