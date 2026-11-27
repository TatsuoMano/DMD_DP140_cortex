#!/usr/bin/env Rscript
# SV5 (G7): per-mouse pseudo-bulk CPM (12 mice) for the 12 genes of the 136 with the smallest
# p_val in the SV1 mdx23 vs mdx52 table. CPM follows pb_top12_per_mouse.R
# (Analysis/2026-09-03_full_reaudit/K_pb_modules/server_scripts/): per mouse, sum of the gene's raw
# counts over PN_L6_Htr2c nuclei / sum of nCount_RNA over the same nuclei * 1e6.
# Cell type here is the object's cell_type column (the reaudit script mapped seurat_clusters through
# Cluster2Celltype.csv; nuclei counts per mouse are compared against its output below).
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-1 L05d): retargeted copy of the server original
# ~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary/sv5_cw_top12_per_mouse.R (md5 1d8f186641745349d0547d1dd8abe8dc).
# Edits, each marked "# DR": the retargeted _common.R and _w2_extras.R next to this file (object DR_OBJ, output
# DR_STEP_OUT, gene set from DR_SET_FILE or the L02w signature); the SV1 table is read from the L02 step folder
# (DR_CW_DIR; it used to sit in the same results folder) and must be listed in its outputs.sha256, as must the
# signature in L02w; NA in cell_type refused; the 12 animals are checked; when the set holds fewer than 12 genes, all of
# them are taken and the shortfall is logged and recorded (an empty set stops); L05_set_used.json records the set.
# CPM, ranking and columns unchanged. Frozen-136 tracking: sv5_cw_top12_per_mouse_old136.R (the 12 old-136 genes with
# the smallest p in the variant's SV1 table).
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_common.R"))  # DR
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_w2_extras.R"))  # DR
main_wrap("SV5/5: top-12 cell-wise genes per-mouse PB CPM", function() {
  can <- canon136()
  if (!nzchar(Sys.getenv("DR_SET_FILE"))) w2_listed_input(Sys.getenv("DR_SIGNATURE")); rec <- w2_set_record(can)   # DR
  cwf <- file.path(.dr_need("DR_CW_DIR"), "cw_full_mdx23_vs_mdx52.csv"); w2_listed_input(cwf)   # DR: the L02 table
  d <- read.csv(cwf, stringsAsFactors = FALSE)   # DR
  d <- d[d$gene %in% can$gene, ]
  d <- d[order(d$p_val, -abs(d$avg_log2FC)), ]
  if (nrow(d) == 0) stop("no gene of the set is in the SV1 table: top-12 not defined")   # DR
  if (nrow(d) < 12) logm("NOTE: the set has %d genes in the SV1 table, fewer than 12: all are taken", nrow(d))   # DR
  top <- d$gene[seq_len(min(12, nrow(d)))]   # DR: was d$gene[1:12]
  logm("top12: %s (12th p %.3g, 13th p %.3g)", paste(top, collapse = ","), d$p_val[12], d$p_val[13])
  o <- readRDS(OBJ)
  assert_analysis_object(o)   # DR
  pn <- subset(o, cell_type == "PN_L6_Htr2c"); rm(o); gc()
  cnt <- GetAssayData(pn, slot = "counts")[top, , drop = FALSE]
  meta <- pn@meta.data; samples <- sort(unique(meta$Sample))
  if (!setequal(samples, c(paste0("WT_", 1:4), paste0("mdx23_", 1:4), paste0("mdx52_", 1:4)))) stop("PN_L6_Htr2c does not hold the 12 animals: ", paste(samples, collapse = ","))   # DR
  rows <- lapply(samples, function(s) { cells <- rownames(meta)[meta$Sample == s]
    cpm <- Matrix::rowSums(cnt[, cells, drop = FALSE]) / sum(meta$nCount_RNA[meta$Sample == s]) * 1e6
    data.frame(Sample = s, Condition = meta$Condition[meta$Sample == s][1], n_cells = length(cells), gene = names(cpm),
               cpm = as.numeric(cpm), cw_rank = match(names(cpm), top), cw_p_val = d$p_val[match(names(cpm), d$gene)],
               cw_avg_log2FC = d$avg_log2FC[match(names(cpm), d$gene)], canon_dir = can$dp140_effect[match(names(cpm), can$gene)]) })
  out <- do.call(rbind, rows)
  write.csv(out, file.path(RES, "cw_top12_per_mouse_cpm.csv"), row.names = FALSE)
  logm("wrote %d rows", nrow(out))
})
