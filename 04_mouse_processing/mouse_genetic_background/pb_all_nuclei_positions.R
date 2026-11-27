# (2026-10-15) Per-animal pseudo-bulk over ALL nuclei (12 animals) with DESeq2, three contrasts, for a positional test of
# background (cis) effects: a congenic interval carried by one line would show differentially expressed genes clustered in a
# genomic region, in every cell type, in both contrasts involving that line. Output: full DESeq2 tables with gene coordinates.
suppressMessages({library(Seurat); library(Matrix); library(DESeq2); library(data.table)})
args <- commandArgs(TRUE); out <- if (length(args)) args[1] else "."
o <- readRDS(paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds"))
cnt <- GetAssayData(o, assay = "RNA", slot = "counts"); m <- o@meta.data
animals <- sort(unique(m$Sample))
pb <- sapply(animals, function(a) Matrix::rowSums(cnt[, m$Sample == a, drop = FALSE]))
cond <- factor(m$Condition[match(animals, m$Sample)], levels = c("WT", "mdx23", "mdx52"))
cd <- data.frame(row.names = animals, condition = cond)
keep <- rowSums(pb >= 10) >= 4
dds <- DESeqDataSetFromMatrix(round(pb[keep, ]), cd, ~ condition)
dds <- DESeq(dds, quiet = TRUE)
g <- fread(file.path(out, "gencode_vM23_genes.tsv"))[!duplicated(gene_name)]
for (ct in list(c("mdx52", "mdx23"), c("mdx23", "WT"), c("mdx52", "WT"))) {
  r <- as.data.frame(results(dds, contrast = c("condition", ct[1], ct[2])))
  r$gene <- rownames(r)
  r <- merge(r, g[, .(gene = gene_name, chr, start, end)], by = "gene", all.x = TRUE)
  fwrite(r, file.path(out, sprintf("pb_all_%s_vs_%s.tsv", ct[1], ct[2])), sep = "\t")
  cat(ct[1], "vs", ct[2], ": genes", nrow(r), " padj<0.05:", sum(r$padj < 0.05, na.rm = TRUE), "\n")
}
