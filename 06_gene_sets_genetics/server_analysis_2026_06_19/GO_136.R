#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(clusterProfiler); library(org.Mm.eg.db)})
F5 <- "~/projects/DMD-research/server_analysis_2026-06-19/F3_v5_DP140_effect_136.csv"
OUT <- "~/projects/DMD-research/server_analysis_2026-06-19/results"
NOTIFY <- function(m) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research:GO136] ",m,"\"")),silent=TRUE)
NOTIFY("GO recompute on 136 START")
f <- read.csv(path.expand(F5))
go_for <- function(genes,tag){
  eg <- bitr(genes, "SYMBOL","ENTREZID", org.Mm.eg.db)$ENTREZID
  e <- enrichGO(eg, org.Mm.eg.db, ont="BP", pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
  if(!is.null(e)){ write.csv(as.data.frame(e), file.path(path.expand(OUT),sprintf("05_GO_DP140_%s_136.csv",tag)), row.names=FALSE)
    cat(tag,": ",nrow(as.data.frame(e))," terms\n") }
}
go_for(f$gene[f$dp140_effect=="DP140_loss_Down"],"Down")
go_for(f$gene[f$dp140_effect=="DP140_loss_Up"],"Up")
NOTIFY("GO recompute on 136 DONE")
