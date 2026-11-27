# A3 rerun with mouse-native MSigDB gene sets (the first run mapped human sets by orthology).
suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
set.seed(42)
DIR <- path.expand("~/projects/DMD-research/server_analysis_2026-09-01"); OUT <- file.path(DIR,"passA")
say <- function(m) cat(format(Sys.time(),"%H:%M:%S"),"|",m,"\n")
tt <- read.csv(file.path(OUT,"A1_edgeR_QLF_mdx23_vs_mdx52.csv"), stringsAsFactors=FALSE)
rk <- tt$log2FC_mdx23_vs_mdx52 * -log10(pmax(tt$PValue, .Machine$double.xmin))
names(rk) <- tt$gene; rk <- sort(rk[is.finite(rk)], decreasing=TRUE)
msig <- msigdbr(db_species="MM", species="Mus musculus", collection="M5", subcollection="GO:BP")
paths <- split(msig$gene_symbol, msig$gs_name)
paths <- paths[sapply(paths,length)>=15 & sapply(paths,length)<=500]
say(sprintf("mouse-native GO:BP sets: %d ; ranked genes: %d", length(paths), length(rk)))
fg <- fgsea(pathways=paths, stats=rk, minSize=15, maxSize=500, nPermSimple=10000)
fg <- fg[order(fg$padj),]; fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";")
write.csv(fg, file.path(OUT,"A3_fgsea_GOBP_mouse.csv"), row.names=FALSE)
say(sprintf("A3(mouse) DONE: %d of %d sets padj<0.05; top=%s padj=%.3g NES=%.2f",
    sum(fg$padj<0.05,na.rm=TRUE), nrow(fg), fg$pathway[1], fg$padj[1], fg$NES[1]))
