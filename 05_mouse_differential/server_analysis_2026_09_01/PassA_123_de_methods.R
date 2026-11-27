#!/usr/bin/env Rscript
# Pass A steps 1-3: the alternative differential-expression analyses that STAR Methods
# describes but for which no saved output exists anywhere in the project.
#
#   A1  edgeR-QLF pseudo-bulk DE, mdx23 vs mdx52, PN_L6_Htr2c
#   A2  NEBULA mixed-model DE with the animal as a subject random effect
#   A3  ranked-list GSEA (fgsea) on the A1 ranking
#
# Conventions follow F3_cellwise_full_DEG.R: ident.1 = mdx23, so a POSITIVE log-fold change
# means higher in mdx23, i.e. DOWN on DP140 loss. Significance for the primary set is
# FDR < 0.05 and |log2FC| > 0.25.

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(edgeR); library(dplyr)
})
set.seed(42)

OBJ  <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
SET  <- "~/projects/DMD-research/server_analysis_2026-09-01/F3_v5_DP140_effect_136.csv"
OUT  <- path.expand("~/projects/DMD-research/server_analysis_2026-09-01/passA")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

NOTIFY <- function(m) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research] Pass A: ", m, "\"")), silent = TRUE)
log <- function(m) { cat(format(Sys.time(), "%H:%M:%S"), "|", m, "\n"); flush.console() }

NOTIFY("step 1/3 edgeR-QLF START")
log("loading Seurat object")
o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
sub <- subset(o, cell_type == "PN_L6_Htr2c" & Condition %in% c("mdx23", "mdx52"))
log(sprintf("PN_L6_Htr2c mdx23+mdx52: %d cells over %d animals",
            ncol(sub), length(unique(sub$Sample))))

# the published 136-gene cell-wise set, for the recovery comparison
ref <- read.csv(path.expand(SET), stringsAsFactors = FALSE)
set136 <- ref$gene[ref$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up")]
log(sprintf("reference cell-wise set: %d genes", length(set136)))

counts <- GetAssayData(sub, assay = "RNA", layer = "counts")
meta   <- sub@meta.data

## ---- A1  edgeR-QLF on per-animal pseudo-bulk ----------------------------------
log("A1: building per-animal pseudo-bulk")
samples <- sort(unique(meta$Sample))
pb <- sapply(samples, function(s) Matrix::rowSums(counts[, rownames(meta)[meta$Sample == s], drop = FALSE]))
pb <- as.matrix(pb)
grp <- factor(sub("_[0-9]+$", "", samples), levels = c("mdx23", "mdx52"))
log(sprintf("pseudo-bulk matrix: %d genes x %d animals (%s)",
            nrow(pb), ncol(pb), paste(table(grp), collapse = "/")))

y <- DGEList(counts = pb, group = grp)
keep <- filterByExpr(y, group = grp)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
log(sprintf("after filterByExpr: %d genes retained", nrow(y)))

design <- model.matrix(~ grp)                 # coefficient 2 = mdx52 vs mdx23
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
tt  <- topTags(qlf, n = Inf)$table
tt$gene <- rownames(tt)
# flip sign so positive = higher in mdx23 = DOWN on DP140 loss, matching the Seurat convention
tt$log2FC_mdx23_vs_mdx52 <- -tt$logFC
tt$in_set136 <- tt$gene %in% set136
tt$dp140_dir <- ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 >  0.25, "DP140_loss_Down",
                ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 < -0.25, "DP140_loss_Up", "NS"))
write.csv(tt, file.path(OUT, "A1_edgeR_QLF_mdx23_vs_mdx52.csv"), row.names = FALSE)

n_sig      <- sum(tt$dp140_dir != "NS")
n_recover  <- sum(tt$dp140_dir != "NS" & tt$in_set136)
n_sig_fdr  <- sum(tt$FDR < 0.05)
log(sprintf("A1 DONE: %d genes FDR<0.05; %d also |LFC|>0.25; of those %d are in the 136-gene set",
            n_sig_fdr, n_sig, n_recover))
NOTIFY(sprintf("step 1/3 edgeR-QLF DONE: %d sig (FDR<0.05,|LFC|>0.25), %d of them in the 136 set",
               n_sig, n_recover))

## ---- A2  NEBULA mixed-model DE ------------------------------------------------
NOTIFY("step 2/3 NEBULA START")
log("A2: NEBULA with Sample as subject")
ok <- requireNamespace("nebula", quietly = TRUE)
if (!ok) {
  log("A2 SKIPPED: nebula not installed")
} else {
  library(nebula)
  keep_g <- Matrix::rowSums(counts > 0) >= 20          # nebula needs reasonably expressed genes
  cnt <- counts[keep_g, , drop = FALSE]
  log(sprintf("A2 input: %d genes x %d cells", nrow(cnt), ncol(cnt)))
  sid <- meta$Sample
  ord <- order(sid)
  cnt <- cnt[, ord, drop = FALSE]; m2 <- meta[ord, ]
  pred <- model.matrix(~ factor(m2$Condition, levels = c("mdx23", "mdx52")))
  colnames(pred) <- c("intercept", "mdx52_vs_mdx23")
  res <- tryCatch(
    nebula(count = cnt, id = m2$Sample, pred = pred, offset = m2$nCount_RNA),
    error = function(e) { log(paste("A2 ERROR:", conditionMessage(e))); NULL })
  if (is.null(res)) {
    NOTIFY("step 2/3 NEBULA FAILED (see log)")
  } else {
    s <- res$summary
    s$gene <- s$gene
    s$FDR  <- p.adjust(s$`p_mdx52_vs_mdx23`, method = "BH")
    # nebula reports the mdx52-vs-mdx23 effect; flip to the manuscript's orientation
    s$log2FC_mdx23_vs_mdx52 <- -s$`logFC_mdx52_vs_mdx23` / log(2)
    s$in_set136 <- s$gene %in% set136
    s$convergence <- res$convergence
    write.csv(s, file.path(OUT, "A2_NEBULA_mdx23_vs_mdx52.csv"), row.names = FALSE)
    conv_tab <- table(res$convergence)
    log(paste("A2 convergence codes:", paste(names(conv_tab), conv_tab, sep = "=", collapse = " ")))
    n2 <- sum(s$FDR < 0.05, na.rm = TRUE)
    n2r <- sum(s$FDR < 0.05 & s$in_set136, na.rm = TRUE)
    log(sprintf("A2 DONE: %d genes FDR<0.05; %d of them in the 136-gene set", n2, n2r))
    NOTIFY(sprintf("step 2/3 NEBULA DONE: %d sig at FDR<0.05, %d in the 136 set; convergence %s",
                   n2, n2r, paste(names(conv_tab), conv_tab, sep = "=", collapse = " ")))
  }
}

## ---- A3  ranked-list GSEA on the A1 ranking -----------------------------------
NOTIFY("step 3/3 fgsea START")
log("A3: fgsea on the edgeR-QLF ranking")
suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
# rank by signed -log10(PValue), oriented as the DP140-loss effect
rk <- tt$log2FC_mdx23_vs_mdx52 * -log10(pmax(tt$PValue, .Machine$double.xmin))
names(rk) <- tt$gene
rk <- sort(rk[is.finite(rk)], decreasing = TRUE)
log(sprintf("A3 ranked list: %d genes", length(rk)))

msig <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
paths <- split(msig$gene_symbol, msig$gs_name)
paths <- paths[sapply(paths, length) >= 15 & sapply(paths, length) <= 500]
log(sprintf("A3 gene sets: %d GO:BP sets (15-500 genes)", length(paths)))

fg <- fgsea(pathways = paths, stats = rk, minSize = 15, maxSize = 500, nPermSimple = 10000)
fg <- fg[order(fg$padj), ]
fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse = ";")
write.csv(fg, file.path(OUT, "A3_fgsea_GOBP.csv"), row.names = FALSE)
n3 <- sum(fg$padj < 0.05, na.rm = TRUE)
log(sprintf("A3 DONE: %d GO:BP sets at padj<0.05 (top: %s, padj=%.3g)",
            n3, fg$pathway[1], fg$padj[1]))
NOTIFY(sprintf("step 3/3 fgsea DONE: %d GO:BP sets padj<0.05 (top %s padj=%.2g)",
               n3, fg$pathway[1], fg$padj[1]))

log("Pass A steps 1-3 COMPLETE")
NOTIFY("steps 1-3 COMPLETE")
