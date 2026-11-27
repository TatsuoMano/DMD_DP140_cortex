#!/usr/bin/env Rscript
# Reproducibility check: does STANDARD Seurat FindMarkers reproduce the published 87
# (43 Down + 44 Up) for PN_L6_Htr2c mdx23-vs-mdx52? Earlier quick run (no NormalizeData,
# min.pct=0.05) gave a skewed 118+25 — likely a normalization artifact. Test proper settings.
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
set.seed(42)
OBJ <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
OUT <- "~/projects/DMD-research/server_analysis_2026-06-19/results_F3repro"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
NOTIFY <- function(m) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research:F3repro] ", m, "\"")), silent=TRUE)
log <- function(m){ cat(format(Sys.time(),"%H:%M:%S"),"|",m,"\n"); flush.console() }
NOTIFY("F3 reproducibility check START")
o <- readRDS(OBJ)
cat("assays:", paste(Assays(o), collapse=","), "| default:", DefaultAssay(o), "\n")
# check whether RNA data layer is already normalized (max of a few cells)
rnacounts <- GetAssayData(o, assay="RNA", layer="counts")
hasdata <- tryCatch({ d<-GetAssayData(o, assay="RNA", layer="data"); max(d[,1])!=max(rnacounts[,1]) }, error=function(e) FALSE)
cat("RNA data-layer already normalized? ", hasdata, "\n")

sub0 <- subset(o, cell_type=="PN_L6_Htr2c")

run_fm <- function(seu, assay, lbl){
  DefaultAssay(seu) <- assay
  Idents(seu) <- "Condition"
  d <- FindMarkers(seu, ident.1="mdx23", ident.2="mdx52", test.use="wilcox") # defaults: min.pct=0.1, logfc.threshold=0.25
  d$gene <- rownames(d)
  # DP140-loss: ident.1=mdx23 positive LFC = higher in mdx23 = down on DP140 loss
  down <- sum(d$p_val_adj<0.05 & d$avg_log2FC>0.25)
  up   <- sum(d$p_val_adj<0.05 & d$avg_log2FC< -0.25)
  log(sprintf("[%s] tested=%d | sig(FDR<0.05,|LFC|>0.25): %d Down + %d Up = %d", lbl, nrow(d), down, up, down+up))
  write.csv(d, file.path(OUT, sprintf("F3repro_%s.csv", lbl)), row.names=FALSE)
  c(down=down, up=up)
}

# Variant 1: RNA assay, NormalizeData (LogNormalize), default params  <-- the proper standard
sub <- NormalizeData(sub0, assay="RNA", verbose=FALSE)
r1 <- run_fm(sub, "RNA", "RNA_norm_default")

# Variant 2: SCT assay if present (some pipelines use SCT for DE)
if ("SCT" %in% Assays(o)) {
  r2 <- tryCatch(run_fm(sub0, "SCT", "SCT_default"), error=function(e){log(paste("SCT failed:",conditionMessage(e))); c(NA,NA)})
} else log("no SCT assay")

# Variant 3: RNA normalized but looser min.pct=0.05 (to see effect of the param)
sub2 <- sub
d3 <- FindMarkers(sub2, ident.1="mdx23", ident.2="mdx52", test.use="wilcox", min.pct=0.05, logfc.threshold=0)
down3 <- sum(d3$p_val_adj<0.05 & d3$avg_log2FC>0.25); up3 <- sum(d3$p_val_adj<0.05 & d3$avg_log2FC< -0.25)
log(sprintf("[RNA_norm_minpct0.05] sig: %d Down + %d Up = %d", down3, up3, down3+up3))

NOTIFY(sprintf("F3repro DONE: RNA_norm_default = %d Down + %d Up (published target 43+44=87)", r1["down"], r1["up"]))
log("DONE")
