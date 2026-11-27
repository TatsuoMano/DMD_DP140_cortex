# (2026-10-15) Per-animal pseudo-bulk over ALL nuclei (12 animals) with DESeq2, three contrasts, for a positional test of
# background (cis) effects: a congenic interval carried by one line would show differentially expressed genes clustered in a
# genomic region, in every cell type, in both contrasts involving that line. Output: full DESeq2 tables with gene coordinates.
# DR (stage 2 wave 2, 2026-10-21): retargeted copy of 04_mouse_processing/mouse_genetic_background/pb_all_nuclei_positions.R
# for L14 (RERUN_PLAN.md 5-1). Changes, marked "# DR": the object is DR_OBJ (the all-nuclei object of the variant: main = all
# of S, unassigned and pending nuclei included, since the pseudo-bulk is by animal and never by type; C06-02), the output
# folder and the GENCODE table are the arguments given by L14_allele_pileup.sh (inside DR_STEP_OUT), the run is refused
# outside DR_STEP_OUT. DESeq2 settings unchanged.
suppressMessages({library(Seurat); library(Matrix); library(DESeq2); library(data.table)})
args <- commandArgs(TRUE); out <- args[1]; gencode <- args[2]                                    # DR
stopifnot(length(args) == 2, startsWith(normalizePath(out), normalizePath(Sys.getenv("DR_STEP_OUT"))))   # DR
o <- readRDS(Sys.getenv("DR_OBJ"))                                                                 # DR
cat("object", Sys.getenv("DR_OBJ"), ncol(o), "nuclei\n")                                           # DR
cnt <- GetAssayData(o, assay = "RNA", slot = "counts"); m <- o@meta.data
animals <- sort(unique(m$Sample))
pb <- sapply(animals, function(a) Matrix::rowSums(cnt[, m$Sample == a, drop = FALSE]))
cond <- factor(m$Condition[match(animals, m$Sample)], levels = c("WT", "mdx23", "mdx52"))
cd <- data.frame(row.names = animals, condition = cond)
keep <- rowSums(pb >= 10) >= 4
dds <- DESeqDataSetFromMatrix(round(pb[keep, ]), cd, ~ condition)
dds <- DESeq(dds, quiet = TRUE)
g <- fread(gencode)[!duplicated(gene_name)]                                                         # DR
for (ct in list(c("mdx52", "mdx23"), c("mdx23", "WT"), c("mdx52", "WT"))) {
  r <- as.data.frame(results(dds, contrast = c("condition", ct[1], ct[2])))
  r$gene <- rownames(r)
  r <- merge(r, g[, .(gene = gene_name, chr, start, end)], by = "gene", all.x = TRUE)
  f <- file.path(out, sprintf("pb_all_%s_vs_%s.tsv", ct[1], ct[2])); stopifnot(!file.exists(f))   # DR: never overwrite
  fwrite(r, f, sep = "\t")
  cat(ct[1], "vs", ct[2], ": genes", nrow(r), " padj<0.05:", sum(r$padj < 0.05, na.rm = TRUE), "\n")
}
