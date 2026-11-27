# (2026-10-15) Per-animal pseudo-bulk counts (all nuclei, and PN_L6_Htr2c) for every gene, written as a gene x animal matrix,
# so that genes inside the non-C57BL/6J segments found from the animals' reads (analysis_snp_segments.py) can be compared
# with each animal's segment genotype rather than with its line.
suppressMessages({library(Seurat); library(Matrix); library(data.table)})
args <- commandArgs(TRUE); out <- if (length(args)) args[1] else "."
o <- readRDS(paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds"))
cnt <- GetAssayData(o, assay = "RNA", slot = "counts"); m <- o@meta.data
ctcol <- grep("celltype|cell_type", colnames(m), value = TRUE, ignore.case = TRUE)[1]
animals <- sort(unique(m$Sample))
for (s in c("all", "PN_L6_Htr2c")) {
  sel <- if (s == "all") rep(TRUE, nrow(m)) else m[[ctcol]] == s
  pb <- sapply(animals, function(a) Matrix::rowSums(cnt[, sel & m$Sample == a, drop = FALSE]))
  n <- sapply(animals, function(a) sum(sel & m$Sample == a))
  d <- data.table(gene = rownames(pb), pb)
  fwrite(d, file.path(out, sprintf("pb_counts_%s.tsv.gz", s)), sep = "\t")
  cat(s, ": nuclei per animal", paste(animals, n, collapse = ", "), "\n")
}
