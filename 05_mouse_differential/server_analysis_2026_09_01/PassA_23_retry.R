#!/usr/bin/env Rscript
# Pass A steps 2-3, retry. The first attempt ran NEBULA successfully but the post-processing
# assumed column names that nebula does not use, so the summary was never written. This version
# discovers the effect and p-value columns at run time instead of hardcoding them.
#
# A2  NEBULA mixed-model DE, animal as subject random effect, mdx23 vs mdx52, PN_L6_Htr2c
# A3  ranked-list GSEA (fgsea) on the A1 edgeR-QLF ranking
#
# Orientation matches the rest of the project: POSITIVE log2FC = higher in mdx23 = DOWN on DP140 loss.

suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr) })
set.seed(42)

OBJ <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
DIR <- path.expand("~/projects/DMD-research/server_analysis_2026-09-01")
OUT <- file.path(DIR, "passA")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

NOTIFY <- function(m) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research] Pass A: ", m, "\"")), silent = TRUE)
say <- function(m) { cat(format(Sys.time(), "%H:%M:%S"), "|", m, "\n"); flush.console() }

ref <- read.csv(file.path(DIR, "F3_v5_DP140_effect_136.csv"), stringsAsFactors = FALSE)
set136 <- ref$gene[ref$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up")]

## ---- A2  NEBULA ---------------------------------------------------------------
NOTIFY("step 2/3 NEBULA retry START")
suppressPackageStartupMessages(library(nebula))
o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
sub <- subset(o, cell_type == "PN_L6_Htr2c" & Condition %in% c("mdx23", "mdx52"))
counts <- GetAssayData(sub, assay = "RNA", layer = "counts")
meta <- sub@meta.data
keep_g <- Matrix::rowSums(counts > 0) >= 20
cnt <- counts[keep_g, , drop = FALSE]
ord <- order(meta$Sample)
cnt <- cnt[, ord, drop = FALSE]; m2 <- meta[ord, ]
say(sprintf("A2 input: %d genes x %d cells, %d animals", nrow(cnt), ncol(cnt), length(unique(m2$Sample))))

pred <- model.matrix(~ factor(m2$Condition, levels = c("mdx23", "mdx52")))
colnames(pred) <- c("intercept", "mdx52")
res <- nebula(count = cnt, id = m2$Sample, pred = pred, offset = m2$nCount_RNA)

s <- as.data.frame(res$summary)
say(paste("A2 summary columns:", paste(colnames(s), collapse = ", ")))

# discover the effect and p columns for the mdx52 term rather than assuming their spelling
eff_col <- grep("^logFC.*mdx52", colnames(s), value = TRUE)[1]
p_col   <- grep("^p_.*mdx52",    colnames(s), value = TRUE)[1]
if (is.na(eff_col)) eff_col <- grep("^logFC", colnames(s), value = TRUE)[2]
if (is.na(p_col))   p_col   <- grep("^p_",    colnames(s), value = TRUE)[2]
say(sprintf("A2 using effect column '%s' and p column '%s'", eff_col, p_col))

s$gene <- if ("gene" %in% colnames(s)) s$gene else rownames(cnt)
s$FDR  <- p.adjust(s[[p_col]], method = "BH")
# nebula's coefficient is on the natural-log scale for the mdx52 term; flip to mdx23-vs-mdx52
s$log2FC_mdx23_vs_mdx52 <- -s[[eff_col]] / log(2)
s$in_set136  <- s$gene %in% set136
s$convergence <- res$convergence
s$overdispersion_subject <- res$overdispersion[, 1]
s$overdispersion_cell    <- res$overdispersion[, 2]
write.csv(s, file.path(OUT, "A2_NEBULA_mdx23_vs_mdx52.csv"), row.names = FALSE)

conv <- table(res$convergence)
n2  <- sum(s$FDR < 0.05, na.rm = TRUE)
n2s <- sum(s$FDR < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25, na.rm = TRUE)
n2r <- sum(s$FDR < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25 & s$in_set136, na.rm = TRUE)
say(sprintf("A2 DONE: %d genes tested; %d FDR<0.05; %d also |log2FC|>0.25; %d of those in the 136 set",
            nrow(s), n2, n2s, n2r))
say(paste("A2 convergence codes:", paste(names(conv), conv, sep = "=", collapse = " ")))
NOTIFY(sprintf("step 2/3 NEBULA DONE: %d sig (FDR<0.05,|LFC|>0.25), %d in the 136 set; convergence %s",
               n2s, n2r, paste(names(conv), conv, sep = "=", collapse = " ")))

## ---- A3  fgsea on the A1 ranking ----------------------------------------------
NOTIFY("step 3/3 fgsea START")
suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
tt <- read.csv(file.path(OUT, "A1_edgeR_QLF_mdx23_vs_mdx52.csv"), stringsAsFactors = FALSE)
rk <- tt$log2FC_mdx23_vs_mdx52 * -log10(pmax(tt$PValue, .Machine$double.xmin))
names(rk) <- tt$gene
rk <- sort(rk[is.finite(rk)], decreasing = TRUE)
say(sprintf("A3 ranked list from edgeR-QLF: %d genes", length(rk)))

msig <- msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP")
sym <- if ("gene_symbol" %in% colnames(msig)) msig$gene_symbol else msig$symbol
gs  <- if ("gs_name" %in% colnames(msig)) msig$gs_name else msig$gs_id
paths <- split(sym, gs)
paths <- paths[sapply(paths, length) >= 15 & sapply(paths, length) <= 500]
say(sprintf("A3 gene sets: %d GO:BP sets (15-500 genes)", length(paths)))

fg <- fgsea(pathways = paths, stats = rk, minSize = 15, maxSize = 500, nPermSimple = 10000)
fg <- fg[order(fg$padj), ]
fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse = ";")
write.csv(fg, file.path(OUT, "A3_fgsea_GOBP.csv"), row.names = FALSE)
n3 <- sum(fg$padj < 0.05, na.rm = TRUE)
say(sprintf("A3 DONE: %d of %d GO:BP sets at padj<0.05; top = %s (padj=%.3g, NES=%.2f)",
            n3, nrow(fg), fg$pathway[1], fg$padj[1], fg$NES[1]))
NOTIFY(sprintf("step 3/3 fgsea DONE: %d/%d sets padj<0.05; top %s padj=%.2g",
               n3, nrow(fg), fg$pathway[1], fg$padj[1]))
say("Pass A steps 2-3 COMPLETE")
