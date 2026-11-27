#!/usr/bin/env Rscript
# Doublet reanalysis (2026-10-20), step 05 (DESeq2): pipeline.R step 1 rerun on a given object.
#
# Source: code release 05_mouse_differential/server_analysis_2026_06_12/pipeline.R, lines 50-88.
# The DESeq2 model is unchanged: per-animal pseudo-bulk of PN_L6_Htr2c raw counts for all 12
# animals, no gene pre-filter, design ~condition with levels WT/mdx23/mdx52, DESeq() at defaults,
# results() with default independent filtering and unshrunken LFC for the three contrasts, and the
# vst + plotPCA coordinates. Only the input path and the output directory are arguments.
# The log line counts genes at padj < 0.05 and |LFC| > 0.25, the threshold the manuscript states
# (Methods). The old pipeline.R logged the count at |LFC| > 0.5 (line 87); the CSV values do not depend
# on this threshold, so only the logged count differs from the old log (audit F12).
# File names are pipeline.R's, so the downstream readers can point at the new directory.
# Existing files are never overwritten.
#
# Checks that stop the run (audit F10): after the PN_L6_Htr2c subset, exactly the 12 expected animals
# (WT_1-4, mdx23_1-4, mdx52_1-4), one genotype per animal matching its name, 4 animals per genotype,
# a nonzero library for every animal, and count columns aligned with the coldata rows. A missing
# animal is never filled with zeros. --out must lie under the fixed root of the reanalysis (realpath -m).
#
# Notifications (audit F16): through the shared helper _notify.sh in this folder (held 23:00-06:00 JST
# and sent at 06:00 by an independent sender, progress every 30 min, errors at once). The driver passes
# --notify=FALSE and notifies itself.
#
# Usage: Rscript 05_pseudobulk_deseq2_12animals.R --obj=<seurat.rds> --out=<dir> [--celltype=PN_L6_Htr2c]
#        [--celltype_col=cell_type] [--notify=TRUE] [--tag=main]

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(DESeq2); library(ggplot2); library(Matrix)
})
set.seed(42)

parse_args <- function(a) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a)); out <- list()
  for (x in kv) if (length(x) == 3) out[[x[2]]] <- x[3]
  out
}
A <- parse_args(commandArgs(trailingOnly = TRUE))
arg <- function(k, default = NULL) if (!is.null(A[[k]]) && nzchar(A[[k]])) A[[k]] else default
OBJ_PATH <- arg("obj"); OUT_DIR <- arg("out")
if (is.null(OBJ_PATH) || is.null(OUT_DIR)) stop("--obj and --out are required")
ct_focus <- arg("celltype", "PN_L6_Htr2c"); CT_COL <- arg("celltype_col", "cell_type")
DO_NOTE <- toupper(arg("notify", "TRUE")) == "TRUE"; TAG <- arg("tag", "main")
SELF_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
EXPECTED_ANIMALS <- c(paste0("WT_", 1:4), paste0("mdx23_", 1:4), paste0("mdx52_", 1:4))
LEVELS <- c("WT", "mdx23", "mdx52")

# output root (F19): the fixed root of this host, after realpath -m
real_path <- function(p) system2("realpath", c("-m", shQuote(path.expand(p))), stdout = TRUE)
host <- Sys.info()[["nodename"]]
FIXED_ROOT <- real_path(if (grepl("trx40", host)) "~/projects/DMD-research/doublet_reanalysis_2026-10-20"
                        else paste0(Sys.getenv("DMD_SCI3_ROOT"), "/doublet_reanalysis_2026-10-20"))
OUT_DIR <- real_path(OUT_DIR)
if (!startsWith(OUT_DIR, paste0(FIXED_ROOT, "/"))) stop("--out must lie under ", FIXED_ROOT, ": ", OUT_DIR)
if (grepl("/R_output(/|$)", OUT_DIR)) stop("refusing to write under R_output/ (read-only)")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
out_file <- function(name) { f <- file.path(OUT_DIR, name); if (file.exists(f)) stop("output exists, not overwriting: ", f); f }

# notifications through the shared helper (same code as the drivers)
helper <- file.path(SELF_DIR, "_notify.sh")
nt <- function(kind, msg) if (DO_NOTE) {
  st <- system2("bash", c(shQuote(helper), kind, shQuote(paste0("[DMD-research] doublet reanalysis 05 DESeq2 (", TAG, "): ", msg))))
  if (st != 0) message("notify helper returned ", st)
}
NOTIFY <- function(msg) nt("notify", msg)
if (DO_NOTE) {
  if (!file.exists(helper)) stop("notification helper not found: ", helper)
  options(error = function() { nt("error", paste("FAILED:", gsub("[\r\n]+", " ", geterrmessage()))); quit(save = "no", status = 1) })
  system2("bash", c(shQuote(helper), "watch", shQuote(paste0("[DMD-research] doublet reanalysis 05 DESeq2 (", TAG, ")")), Sys.getpid()), wait = FALSE)
}
log_msg <- function(msg) { cat(format(Sys.time(), "%H:%M:%S"), "|", msg, "\n"); flush.console() }

NOTIFY("DESeq2 PB 12 animals START")
obj <- readRDS(OBJ_PATH)
log_msg(sprintf("Loaded %s: %d cells x %d genes (md5 %s)", OBJ_PATH, ncol(obj), nrow(obj), unname(tools::md5sum(OBJ_PATH))))

# ---- pipeline.R step 1, unchanged except paths and the assertions ----
ctv <- obj@meta.data[[CT_COL]]
sub <- subset(obj, cells = colnames(obj)[!is.na(ctv) & ctv == ct_focus])
rm(obj); invisible(gc())
log_msg(sprintf("%s subset: %d cells", ct_focus, ncol(sub)))

# the 12-animal design (F10)
s2c <- unique(data.frame(Sample = as.character(sub$Sample), Condition = as.character(sub$Condition), stringsAsFactors = FALSE))
if (!setequal(s2c$Sample, EXPECTED_ANIMALS) || nrow(s2c) != 12)
  stop("the ", ct_focus, " subset does not hold exactly the 12 expected animals: ", paste(sort(s2c$Sample), collapse = ","))
if (anyDuplicated(s2c$Sample)) stop("an animal maps to more than one genotype")
if (any(sub("_[0-9]+$", "", s2c$Sample) != s2c$Condition)) stop("genotype does not match the animal name")
if (any(table(factor(s2c$Condition, LEVELS)) != 4)) stop("not 4 animals per genotype")

counts_mat <- GetAssayData(sub, slot="counts")
samples <- unique(as.character(sub$Sample))   # pipeline.R's column order (order of first appearance), kept for the replay
pb <- sapply(samples, function(s) Matrix::rowSums(counts_mat[, sub$Sample==s, drop=FALSE]))
colnames(pb) <- samples
pb <- as.matrix(pb)
if (any(colSums(pb) <= 0)) stop("an animal has an empty library: ", paste(samples[colSums(pb) <= 0], collapse = ","))
log_msg(sprintf("Pseudobulk matrix: %d genes x %d samples; library sizes %s", nrow(pb), ncol(pb),
                paste(samples, colSums(pb), sep = "=", collapse = " ")))

coldata <- data.frame(
  sample = colnames(pb),
  condition = s2c$Condition[match(colnames(pb), s2c$Sample)]
)
rownames(coldata) <- coldata$sample
coldata$condition <- factor(coldata$condition, levels=LEVELS)
if (!identical(rownames(coldata), colnames(pb)) || anyNA(coldata$condition)) stop("count columns and coldata rows are not aligned")

dds <- DESeqDataSetFromMatrix(countData=pb, colData=coldata, design=~condition)
dds <- DESeq(dds)
res_23vs52 <- results(dds, contrast=c("condition","mdx23","mdx52"))
res_52vsWT <- results(dds, contrast=c("condition","mdx52","WT"))
res_23vsWT <- results(dds, contrast=c("condition","mdx23","WT"))

write.csv(as.data.frame(res_23vs52) %>% tibble::rownames_to_column("gene"),
          out_file("01_DESeq2_PB_mdx23_vs_mdx52.csv"), row.names=FALSE)
write.csv(as.data.frame(res_52vsWT) %>% tibble::rownames_to_column("gene"),
          out_file("01_DESeq2_PB_mdx52_vs_WT.csv"), row.names=FALSE)
write.csv(as.data.frame(res_23vsWT) %>% tibble::rownames_to_column("gene"),
          out_file("01_DESeq2_PB_mdx23_vs_WT.csv"), row.names=FALSE)

n_sig <- function(r) sum(r$padj < 0.05 & abs(r$log2FoldChange) > 0.25, na.rm=TRUE)
log_msg(sprintf("padj<0.05 & |LFC|>0.25: mdx23 vs mdx52 %d, mdx23 vs WT %d, mdx52 vs WT %d; padj non-NA %d / %d / %d",
                n_sig(res_23vs52), n_sig(res_23vsWT), n_sig(res_52vsWT),
                sum(!is.na(res_23vs52$padj)), sum(!is.na(res_23vsWT$padj)), sum(!is.na(res_52vsWT$padj))))

vsd <- vst(dds, blind=TRUE)
pcadata <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
write.csv(pcadata, out_file("01_PB_PCA_coords.csv"), row.names=TRUE)
tryCatch({
  p <- ggplot(pcadata, aes(PC1, PC2, color=condition, label=name)) +
    geom_point(size=4) +
    scale_color_manual(values=c(WT="#7a7a7a", mdx23="#3b6db5", mdx52="#c0392b")) +
    ggrepel::geom_text_repel(size=3) + theme_bw() +
    ggtitle("PN_L6_Htr2c per-mouse pseudobulk PCA")
  ggsave(out_file("01_PB_PCA.pdf"), p, width=6, height=5)
  ggsave(out_file("01_PB_PCA.png"), p, width=6, height=5, dpi=150)
}, error = function(e) log_msg(paste("PCA plot skipped:", conditionMessage(e))))
writeLines(capture.output(sessionInfo()), out_file("sessionInfo_05_deseq2.txt"))
NOTIFY(sprintf("DESeq2 PB 12 animals DONE: mdx23 vs mdx52 %d sig (padj<0.05, |LFC|>0.25)", n_sig(res_23vs52)))
log_msg("05 DESeq2 COMPLETE")
