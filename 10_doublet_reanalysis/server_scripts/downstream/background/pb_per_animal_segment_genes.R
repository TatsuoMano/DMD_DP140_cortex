# (2026-10-15) Per-animal pseudo-bulk counts (all nuclei, and PN_L6_Htr2c) for every gene, written as a gene x animal matrix,
# so that genes inside the non-C57BL/6J segments found from the animals' reads (analysis_snp_segments.py) can be compared
# with each animal's segment genotype rather than with its line.
# DR (stage 2 wave 2, 2026-10-21): retargeted copy of 04_mouse_processing/mouse_genetic_background/pb_per_animal_segment_genes.R
# for L14 (RERUN_PLAN.md 5-1). Changes, marked "# DR": the object is DR_OBJ (the all-nuclei object of the variant); "all" is
# every nucleus of it (main: all of S, unassigned and pending included); the PN_L6_Htr2c pseudo-bulk takes the nuclei whose
# cell_type (the column the downstream steps read, 2-1) is PN_L6_Htr2c, never the first column matching "celltype|cell_type"
# (in the 06 objects that would be cell_type_stage1); NA cell types are not PN; the output folder is the argument given by
# L14_allele_pileup.sh (inside DR_STEP_OUT), never overwritten.
suppressMessages({library(Seurat); library(Matrix); library(data.table)})
args <- commandArgs(TRUE); out <- args[1]
stopifnot(length(args) == 1, startsWith(normalizePath(out), normalizePath(Sys.getenv("DR_STEP_OUT"))))   # DR
o <- readRDS(Sys.getenv("DR_OBJ"))                                                                 # DR
cnt <- GetAssayData(o, assay = "RNA", slot = "counts"); m <- o@meta.data
ctcol <- Sys.getenv("DR_CELLTYPE_COL", "cell_type"); stopifnot(ctcol %in% colnames(m))            # DR
animals <- sort(unique(m$Sample))
for (s in c("all", "PN_L6_Htr2c")) {
  sel <- if (s == "all") rep(TRUE, nrow(m)) else m[[ctcol]] %in% s                                # DR: %in% (NA is not PN)
  pb <- sapply(animals, function(a) Matrix::rowSums(cnt[, sel & m$Sample == a, drop = FALSE]))
  n <- sapply(animals, function(a) sum(sel & m$Sample == a))
  d <- data.table(gene = rownames(pb), pb)
  f <- file.path(out, sprintf("pb_counts_%s.tsv.gz", s)); stopifnot(!file.exists(f))             # DR: never overwrite
  fwrite(d, f, sep = "\t")
  cat(s, ": nuclei per animal", paste(animals, n, collapse = ", "), "\n")
}
