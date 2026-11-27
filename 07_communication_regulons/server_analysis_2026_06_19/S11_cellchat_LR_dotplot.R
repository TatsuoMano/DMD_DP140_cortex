#!/usr/bin/env Rscript
# DMD-research S11 (audit): raw ligand/receptor EXPRESSION underlying the CellChat
# DP140-specific signaling calls. Manual DotPlot (avoids Seurat::DotPlot facet_grid bug).
# Runs on ncnp-linux (TL0234 Seurat).

suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(dplyr); library(Matrix); library(tidyr) })
set.seed(42)
OBJ <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
OUT <- "~/projects/DMD-research/server_analysis_2026-06-19/results_S11"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
NOTIFY <- function(m) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research:S11] ", m, "\"")), silent=TRUE)
log_msg <- function(m){ cat(format(Sys.time(),"%H:%M:%S"),"|",m,"\n"); flush.console() }

NOTIFY("S11 START: CellChat raw LR DotPlot (manual)")
o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"; o <- NormalizeData(o, verbose=FALSE)
o$Condition <- factor(o$Condition, levels=c("WT","mdx23","mdx52"))
log_msg(sprintf("loaded %d cells", ncol(o)))

genes_order <- c("Cadm1","Nectin3","Adgrl1","Adgrl2","Adgrl3",
                 "Tenm1","Tenm2","Tenm3","Tenm4","Flrt2",
                 "Gria1","Gria3","Gria4","Grm5","Grm8",
                 "Nrxn1","Nrxn2","Nrxn3","Clstn2","Lrrtm3","Lrrtm4","Ptprs")
genes_order <- genes_order[genes_order %in% rownames(o)]

# manual dotplot data: per group x gene -> pct expressing + scaled mean expression
dotdata <- function(seu, group){
  dat <- GetAssayData(seu, assay="RNA", slot="data")[genes_order,,drop=FALSE]
  grp <- seu@meta.data[[group]]
  out <- lapply(levels(factor(grp)), function(g){
    m <- dat[, grp==g, drop=FALSE]
    data.frame(group=g, gene=genes_order,
               pct=Matrix::rowMeans(m>0)*100,
               avg=Matrix::rowMeans(expm1(m)))   # mean of de-logged then will scale
  })
  df <- do.call(rbind, out)
  # z-scale avg per gene across groups
  df <- df %>% group_by(gene) %>% mutate(avg_scaled = as.numeric(scale(log1p(avg)))) %>% ungroup()
  df$avg_scaled[is.na(df$avg_scaled)] <- 0
  df$gene <- factor(df$gene, levels=genes_order)
  df
}

mkplot <- function(df, glevels, title){
  df$group <- factor(df$group, levels=glevels)
  ggplot(df, aes(x=gene, y=group, size=pct, color=avg_scaled)) +
    geom_point() +
    scale_color_gradient2(low="#3b6db5", mid="lightgrey", high="#c0392b", midpoint=0, name="scaled\nexpr") +
    scale_size(range=c(0,6), name="% expr") +
    theme_bw(base_size=9) +
    theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=7),
          panel.grid.minor=element_blank(), plot.title=element_text(size=10)) +
    labs(x=NULL, y=NULL, title=title)
}

# (A) PN_L6_Htr2c by genotype
sub <- subset(o, cell_type=="PN_L6_Htr2c")
dfA <- dotdata(sub, "Condition")
write.csv(dfA, file.path(OUT,"S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv"), row.names=FALSE)
pA <- mkplot(dfA, c("WT","mdx23","mdx52"), "Ligand/receptor expression in PN_L6_Htr2c by genotype")
ggsave(file.path(OUT,"S11_LR_dotplot_PN_L6_Htr2c_by_genotype.pdf"), pA, width=10, height=2.8)
ggsave(file.path(OUT,"S11_LR_dotplot_PN_L6_Htr2c_by_genotype.png"), pA, width=10, height=2.8, dpi=300)
log_msg("wrote (A) genotype dotplot")

# (B) ligands across source cell types (WT)
ow <- subset(o, Condition=="WT")
ligs <- c("Cadm1","Tenm1","Tenm2","Tenm3","Tenm4","Flrt2","Nrxn1","Nrxn2","Nrxn3")
genes_order <- ligs[ligs %in% rownames(o)]
dfB <- dotdata(ow, "cell_type")
write.csv(dfB, file.path(OUT,"S11_ligand_dotdata_by_celltype.csv"), row.names=FALSE)
pB <- mkplot(dfB, sort(unique(as.character(ow$cell_type))), "Ligand expression across cortical cell types (WT)")
ggsave(file.path(OUT,"S11_ligand_dotplot_by_celltype.pdf"), pB, width=7.5, height=5)
ggsave(file.path(OUT,"S11_ligand_dotplot_by_celltype.png"), pB, width=7.5, height=5, dpi=300)

log_msg("S11 DONE"); NOTIFY("S11 DONE: LR DotPlots written")
