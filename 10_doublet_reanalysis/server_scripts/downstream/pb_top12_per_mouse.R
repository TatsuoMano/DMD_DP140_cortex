#!/usr/bin/env Rscript
# L08: per-mouse pseudo-bulk CPM of the PB top-12 genes in PN_L6_Htr2c (Supplementary Fig. 11a; RERUN_PLAN.md 5-1 L08).
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): retargeted copy of code release
#   05_mouse_differential/full_reaudit_K_pb_modules/pb_top12_per_mouse.R (ncnp-trx40 ~/projects/DMD-research/reaudit_2026-09-03/
#   pb_top12_per_mouse.R, sha256 c5cd6a9d..., run 2026-09-04 with Seurat 5.3.1 on the NAS copy of the old object).
# Edits (each marked "# DR"):
#   1. object: DR_OBJ (the analysis object; NA in cell_type refused) instead of the NAS copy; output: DR_STEP_OUT (no setwd)
#   2. cell type: cell_type instead of Cluster2Celltype[seurat_clusters] (the reinstated nuclei have no cluster; in the old
#      object both are the same, L00 replay check)
#   3. gene sets from L06 (DR_GENESETS, listed in the outputs.sha256 of L06, sizes from L06_set_sizes.tsv):
#        PB_top12.txt               -> PB_top12_per_mouse_cpm.csv       (the old name; the new set of the variant)
#        PB_top12_by_padj_old.txt   -> PB_top12_per_mouse_cpm_old.csv   (the frozen old 12 genes scored on the variant, tracking)
#      A new set that L06 wrote empty is "not scorable: empty set" (audit F02). Its table is written with the five columns
#      and no row (audit recheck R01, 2026-10-22), so that the driver and M00 can require both tables; they accept the zero-row
#      table only when L06 recorded the set with size 0 and the sha256 of the set file agrees with L06's outputs.sha256.
#      L08_set_status.tsv records per set the file, its sha256, the genes, the genes in the matrix, the output, the status
#      and the number of rows written (rows, since R01).
#   4. Seurat 4 API on ncnp-linux: GetAssayData(slot = "counts"). The old call layer = "counts" is silently ignored by
#      SeuratObject 4.1.3 there (it returns the data slot); on ncnp-trx40 (Seurat 5) it was honoured, so the old file holds counts.
#   5. checks: the PN_L6_Htr2c count equals the run manifest (L00), the 12 animals with one genotype each.
# CPM and columns unchanged: per mouse, sum of the gene's raw counts over its PN_L6_Htr2c nuclei / sum of nCount_RNA x 1e6.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))  # DR
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
rm_ <- dr_run_manifest()                                                                              # DR 5
gs_dir <- dr_env("DR_GENESETS")                                                                       # DR 3
sha256_listed <- function(p) {   # DR 3: the file must be listed with the same sha256 in the outputs.sha256 of its step
  p <- normalizePath(p); d <- dirname(p)
  while (!file.exists(file.path(d, "outputs.sha256"))) { dr_check(dirname(d) != d, "no outputs.sha256 above ", p); d <- dirname(d) }
  l <- readLines(file.path(d, "outputs.sha256")); rel <- paste0("./", substring(p, nchar(d) + 2))
  hit <- l[sub("^[0-9a-f]+ [ *]?", "", l) == rel]
  dr_check(length(hit) == 1, rel, " is not listed in ", d, "/outputs.sha256")
  h <- sub(" .*$", "", system2("sha256sum", shQuote(p), stdout = TRUE))
  dr_check(identical(sub(" .*$", "", hit), h), p, " differs from its line in ", d, "/outputs.sha256")
  h
}
sz <- read.delim(file.path(dirname(gs_dir), "L06_set_sizes.tsv"), stringsAsFactors = FALSE)           # DR 3
SETS <- c(PB_top12 = "PB_top12_per_mouse_cpm.csv", PB_top12_by_padj_old = "PB_top12_per_mouse_cpm_old.csv")
o <- dr_read_obj(DR$obj)                                                                              # DR 1
dr_assert_no_na_types(o, "the analysis object")                                                       # DR 1
o$celltype42 <- dr_celltype(o)                                                                        # DR 2
pn <- subset(o, cells = colnames(o)[o$celltype42 == "PN_L6_Htr2c"])
rm(o); invisible(gc())
dr_check(ncol(pn) == rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c holds ", ncol(pn), " nuclei, the run manifest ", rm_$PN_L6_Htr2c$total)   # DR 5
dr_check_animals(pn$Sample, pn$Condition, "PN_L6_Htr2c")                                              # DR 5
status <- list()
COLS <- c("Sample", "Condition", "n_cells", "gene", "cpm")   # DR (R01): the table schema, also of the zero-row table
for (k in names(SETS)) {
  f <- file.path(gs_dir, paste0(k, ".txt")); dr_check(file.exists(f), "gene set not found: ", f)
  h <- sha256_listed(f)
  genes <- readLines(f); genes <- genes[nzchar(genes)]
  dr_check(k %in% sz$set && sz$n_genes[sz$set == k] == length(genes), "set ", k, " differs from L06_set_sizes.tsv")
  n_all <- length(genes)
  genes <- intersect(genes, rownames(pn))
  st <- if (n_all == 0) "not scorable: empty set" else "written"
  dr_check(n_all == 0 || length(genes) > 0, "set ", k, ": none of its genes is in the matrix")
  if (n_all == 0) {   # DR (R01): the zero-row table with the schema, never a missing file
    out <- data.frame(Sample = character(0), Condition = character(0), n_cells = integer(0), gene = character(0), cpm = numeric(0))
    write.csv(out, dr_out(SETS[[k]]), row.names = FALSE)
    status[[k]] <- data.frame(set = k, file = f, sha256 = h, n_genes = n_all, n_in_matrix = 0L, output = SETS[[k]], status = st, rows = 0L)
    dr_log("set", k, "is empty (L06): not scorable,", SETS[[k]], "written with no row"); next
  }
  cnt <- GetAssayData(pn, assay = "RNA", slot = "counts")[genes, , drop = FALSE]                     # DR 4
  meta <- pn@meta.data; samples <- sort(unique(meta$Sample))
  rows <- lapply(samples, function(s) { cells <- rownames(meta)[meta$Sample == s]
    cpm <- Matrix::rowSums(cnt[, cells, drop = FALSE]) / sum(meta$nCount_RNA[meta$Sample == s]) * 1e6
    data.frame(Sample = s, Condition = meta$Condition[meta$Sample == s][1], n_cells = length(cells), gene = names(cpm), cpm = as.numeric(cpm)) })
  out <- do.call(rbind, rows)
  dr_check(identical(colnames(out), COLS) && nrow(out) == length(samples) * length(genes), "set ", k, ": table shape")   # DR (R01)
  write.csv(out, dr_out(SETS[[k]]), row.names = FALSE); cat("done", k, nrow(out), "\n")   # DR 1
  status[[k]] <- data.frame(set = k, file = f, sha256 = h, n_genes = n_all, n_in_matrix = length(genes), output = SETS[[k]], status = st, rows = nrow(out))
}
dr_write_tsv(do.call(rbind, status), "L08_set_status.tsv")                                            # DR 3
dr_session()
