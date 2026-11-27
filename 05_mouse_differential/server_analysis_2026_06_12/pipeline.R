#!/usr/bin/env Rscript
# DMD-research comprehensive server-side pipeline (mdx23 vs mdx52 direct contrast)
# 2026-06-12. All audit HIGH/MEDIUM analyses on TL0234 dataset (n=12 mice).
#
# Output: ~/projects/DMD-research/server_analysis_2026-06-12/results/

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(DESeq2)
  library(ggplot2)
  library(stringr)
  library(Matrix)
})

set.seed(42)

OBJ_PATH <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
OUT_DIR  <- "~/projects/DMD-research/server_analysis_2026-06-12/results"
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
NOTIFY  <- function(msg) system(paste0("~/bin/notify_telegram.sh \"[DMD-research] ", msg, "\""))

log_msg <- function(msg) {
  cat(format(Sys.time(), "%H:%M:%S"), "|", msg, "\n")
  flush.console()
}

# ===========================================================================
# 0. Load & prepare object
# ===========================================================================
log_msg("Step 0/9: Loading Seurat object")
NOTIFY("Step 0/9: Loading Seurat object")
obj <- readRDS(OBJ_PATH)
log_msg(sprintf("Loaded %d cells x %d genes", ncol(obj), nrow(obj)))
log_msg(sprintf("Conditions: %s", paste(unique(obj$Condition), collapse=",")))
log_msg(sprintf("Cell types: %s", paste(unique(obj$cell_type), collapse=",")))

# Confirm mouse ids
obj$mouse_id <- paste(obj$Condition, obj$Sample, sep="_")
# Sample column already has WT_1..mdx52_4 format
obj$mouse_id <- obj$Sample  # use existing
print(table(obj$mouse_id, obj$Condition))

# Mark PN_L6_Htr2c group (clusters 14, 18, 40 per manuscript; check cell_type column)
log_msg(sprintf("PN_L6_Htr2c cells: %d", sum(obj$cell_type=="PN_L6_Htr2c", na.rm=TRUE)))

# ===========================================================================
# 1. Per-mouse pseudobulk PCA + DESeq2 (audit HIGH #1)
# ===========================================================================
log_msg("Step 1/9: Per-mouse pseudobulk PCA + DESeq2 (mdx23 vs mdx52)")
NOTIFY("Step 1/9 START: Per-mouse pseudobulk PCA + DESeq2")

ct_focus <- "PN_L6_Htr2c"
sub <- subset(obj, cell_type == ct_focus)
log_msg(sprintf("PN_L6_Htr2c subset: %d cells", ncol(sub)))

# Aggregate to pseudobulk per mouse
counts_mat <- GetAssayData(sub, slot="counts")
pb <- sapply(unique(sub$Sample), function(s) Matrix::rowSums(counts_mat[, sub$Sample==s, drop=FALSE]))
colnames(pb) <- unique(sub$Sample)
pb <- as.matrix(pb)
log_msg(sprintf("Pseudobulk matrix: %d genes x %d samples", nrow(pb), ncol(pb)))

coldata <- data.frame(
  sample = colnames(pb),
  condition = sapply(colnames(pb), function(s) unique(sub$Condition[sub$Sample==s]))
)
rownames(coldata) <- coldata$sample
coldata$condition <- factor(coldata$condition, levels=c("WT","mdx23","mdx52"))

# DESeq2 with full 3-level
dds <- DESeqDataSetFromMatrix(countData=pb, colData=coldata, design=~condition)
dds <- DESeq(dds)
res_23vs52 <- results(dds, contrast=c("condition","mdx23","mdx52"))
res_52vsWT <- results(dds, contrast=c("condition","mdx52","WT"))
res_23vsWT <- results(dds, contrast=c("condition","mdx23","WT"))

write.csv(as.data.frame(res_23vs52) %>% tibble::rownames_to_column("gene"),
          file.path(OUT_DIR, "01_DESeq2_PB_mdx23_vs_mdx52.csv"), row.names=FALSE)
write.csv(as.data.frame(res_52vsWT) %>% tibble::rownames_to_column("gene"),
          file.path(OUT_DIR, "01_DESeq2_PB_mdx52_vs_WT.csv"), row.names=FALSE)
write.csv(as.data.frame(res_23vsWT) %>% tibble::rownames_to_column("gene"),
          file.path(OUT_DIR, "01_DESeq2_PB_mdx23_vs_WT.csv"), row.names=FALSE)

n_sig_23v52 <- sum(res_23vs52$padj < 0.05 & abs(res_23vs52$log2FoldChange) > 0.5, na.rm=TRUE)
log_msg(sprintf("Pseudobulk mdx23 vs mdx52: %d significant (padj<0.05, |LFC|>0.5)", n_sig_23v52))

# PCA
vsd <- vst(dds, blind=TRUE)
pcadata <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
write.csv(pcadata, file.path(OUT_DIR, "01_PB_PCA_coords.csv"), row.names=TRUE)

p <- ggplot(pcadata, aes(PC1, PC2, color=condition, label=name)) +
  geom_point(size=4) +
  scale_color_manual(values=c(WT="#7a7a7a", mdx23="#3b6db5", mdx52="#c0392b")) +
  ggrepel::geom_text_repel(size=3) +
  theme_bw() +
  ggtitle("PN_L6_Htr2c per-mouse pseudobulk PCA")
ggsave(file.path(OUT_DIR, "01_PB_PCA.pdf"), p, width=6, height=5)
ggsave(file.path(OUT_DIR, "01_PB_PCA.png"), p, width=6, height=5, dpi=150)
NOTIFY(sprintf("Step 1/9 DONE: PB mdx23vs52 %d sig genes", n_sig_23v52))

# ===========================================================================
# 2. Per-mouse leave-one-out reproducibility (87-gene direction)
# ===========================================================================
log_msg("Step 2/9: Leave-one-mouse-out reproducibility")
NOTIFY("Step 2/9 START: Leave-one-mouse-out")

# Read 87-gene set from local (via scp). Use F3_v4 if available locally
F3_PATH <- "~/projects/DMD-research/server_analysis_2026-06-12/F3_v4_DP140_effect_cellwise.csv"
F3_PATH <- path.expand(F3_PATH)
if (!file.exists(F3_PATH)) {
  # Fallback
  F3_PATH <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/F3_DP140_effect_20260428/F3_leave_one_mouse_out.csv")
}
log_msg(sprintf("Using F3 source: %s", F3_PATH))
f3 <- read.csv(F3_PATH)
# Get DP140_loss set
if ("dp140_effect" %in% colnames(f3)) {
  set87 <- f3$gene[!is.na(f3$dp140_effect) & f3$dp140_effect!=""]
} else if ("gene" %in% colnames(f3)) {
  set87 <- unique(f3$gene)
}
log_msg(sprintf("87-gene set: %d genes", length(set87)))

# Leave-one-mouse-out: for each mouse exclusion, recompute log2FC mdx23 vs mdx52
loo_results <- list()
mice <- unique(sub$Sample)
for (m in mice) {
  sub_loo <- subset(sub, Sample != m)
  if (length(unique(sub_loo$Condition)) < 2) next
  Idents(sub_loo) <- "Condition"
  if (all(c("mdx23","mdx52") %in% unique(sub_loo$Condition))) {
    de <- tryCatch(
      FindMarkers(sub_loo, ident.1="mdx23", ident.2="mdx52",
                  logfc.threshold=0, min.pct=0.05, only.pos=FALSE, verbose=FALSE),
      error=function(e) NULL
    )
    if (!is.null(de)) {
      de$gene <- rownames(de)
      de <- de[de$gene %in% set87,]
      de$excluded_mouse <- m
      loo_results[[m]] <- de
    }
  }
}
loo_df <- do.call(rbind, loo_results)
write.csv(loo_df, file.path(OUT_DIR, "02_leave_one_out_mdx23_vs_mdx52.csv"), row.names=FALSE)
n_concordant <- sum(table(loo_df$gene) > 0)
log_msg(sprintf("LOO completed: %d gene-iteration entries", nrow(loo_df)))
NOTIFY(sprintf("Step 2/9 DONE: %d LOO entries", nrow(loo_df)))

# ===========================================================================
# 3. Cell-type specificity of 87-gene effect (audit HIGH #3)
# ===========================================================================
log_msg("Step 3/9: Cell-type specificity of 87-gene mdx23 vs mdx52 effect")
NOTIFY("Step 3/9 START: Cell-type specificity")

cts <- unique(obj$cell_type)
cts <- cts[!is.na(cts) & cts != "" & cts != "Doublet"]
log_msg(sprintf("Testing in %d cell types", length(cts)))

ct_specificity <- data.frame()
for (ct in cts) {
  sub_ct <- tryCatch(subset(obj, cell_type == ct), error=function(e) NULL)
  if (is.null(sub_ct) || ncol(sub_ct) < 100) next
  if (!all(c("mdx23","mdx52") %in% unique(sub_ct$Condition))) next
  Idents(sub_ct) <- "Condition"
  de <- tryCatch(
    FindMarkers(sub_ct, ident.1="mdx23", ident.2="mdx52",
                logfc.threshold=0.25, min.pct=0.1, only.pos=FALSE, verbose=FALSE),
    error=function(e) NULL
  )
  if (is.null(de)) next
  de_sig <- de[de$p_val_adj<0.05,]
  hits87 <- intersect(rownames(de_sig), set87)
  log_msg(sprintf("  %s: %d cells, %d sig DEG, %d/87 overlap", ct, ncol(sub_ct), nrow(de_sig), length(hits87)))
  ct_specificity <- rbind(ct_specificity, data.frame(
    cell_type=ct, n_cells=ncol(sub_ct), n_sig_DEG=nrow(de_sig),
    n_overlap_87=length(hits87),
    overlap_genes=paste(hits87, collapse=";"),
    n_up=sum(de_sig$avg_log2FC>0), n_down=sum(de_sig$avg_log2FC<0)
  ))
}
write.csv(ct_specificity, file.path(OUT_DIR, "03_cell_type_specificity.csv"), row.names=FALSE)
log_msg(sprintf("Cell-type specificity: %d cell types tested", nrow(ct_specificity)))
NOTIFY(sprintf("Step 3/9 DONE: %d cell types, %d hits in PN_L6_Htr2c",
               nrow(ct_specificity),
               ct_specificity$n_overlap_87[ct_specificity$cell_type=="PN_L6_Htr2c"]))

# ===========================================================================
# 4. PN_L6_Htr2c subclustering + 87-gene module score (audit HIGH #4)
# ===========================================================================
log_msg("Step 4/9: PN_L6_Htr2c subclustering + 87-gene module score")
NOTIFY("Step 4/9 START: Subclustering")

sub <- NormalizeData(sub, verbose=FALSE)
sub <- FindVariableFeatures(sub, nfeatures=2000, verbose=FALSE)
sub <- ScaleData(sub, verbose=FALSE)
sub <- RunPCA(sub, npcs=30, verbose=FALSE)
sub <- FindNeighbors(sub, dims=1:20, verbose=FALSE)
sub <- FindClusters(sub, resolution=0.4, verbose=FALSE)
sub <- RunUMAP(sub, dims=1:20, verbose=FALSE)
log_msg(sprintf("Subclusters: %s", paste(levels(sub$seurat_clusters), collapse=",")))

# Module score for 87-gene set (Down genes ↑ when DP140 present in mdx23)
set_down <- f3$gene[!is.na(f3$dp140_effect) & f3$dp140_effect=="DP140_loss_Down"]
set_up   <- f3$gene[!is.na(f3$dp140_effect) & f3$dp140_effect=="DP140_loss_Up"]
log_msg(sprintf("DP140-loss Down: %d, Up: %d", length(set_down), length(set_up)))

sub <- AddModuleScore(sub, features=list(set_down), name="DP140_Down_module", search=FALSE)
sub <- AddModuleScore(sub, features=list(set_up),   name="DP140_Up_module",   search=FALSE)

# Per-subcluster × condition
mod_summary <- sub@meta.data %>%
  dplyr::group_by(seurat_clusters, Condition) %>%
  dplyr::summarise(
    n=dplyr::n(),
    Down_mean=mean(DP140_Down_module1),
    Up_mean=mean(DP140_Up_module1),
    .groups="drop"
  )
write.csv(mod_summary, file.path(OUT_DIR, "04_subcluster_module_scores.csv"), row.names=FALSE)

# UMAP plot
p_umap <- DimPlot(sub, reduction="umap", group.by="Condition",
                  cols=c(WT="#7a7a7a", mdx23="#3b6db5", mdx52="#c0392b"))
ggsave(file.path(OUT_DIR, "04_PN_L6_Htr2c_UMAP_by_condition.pdf"), p_umap, width=6, height=5)
p_umap2 <- DimPlot(sub, reduction="umap", group.by="seurat_clusters", label=TRUE)
ggsave(file.path(OUT_DIR, "04_PN_L6_Htr2c_UMAP_subclusters.pdf"), p_umap2, width=6, height=5)
p_fp <- FeaturePlot(sub, features=c("DP140_Down_module1","DP140_Up_module1"), split.by="Condition", order=TRUE)
ggsave(file.path(OUT_DIR, "04_PN_L6_Htr2c_module_FeaturePlot.pdf"), p_fp, width=12, height=5)
NOTIFY(sprintf("Step 4/9 DONE: %d subclusters", length(unique(sub$seurat_clusters))))

# ===========================================================================
# 5. Anchoring/postsynaptic enrichment with broader gene sets (audit HIGH #5)
# ===========================================================================
log_msg("Step 5/9: GO/MSigDB enrichment on mdx23 vs mdx52 ranked DE")
NOTIFY("Step 5/9 START: Enrichment")
# This requires clusterProfiler or similar; if not available, skip with note
if (requireNamespace("clusterProfiler", quietly=TRUE) && requireNamespace("org.Mm.eg.db", quietly=TRUE)) {
  library(clusterProfiler)
  library(org.Mm.eg.db)
  log_msg("Running clusterProfiler::compareCluster on Down vs Up genes...")
  # GO BP/CC/MF enrichment for 87-set Down/Up
  go_down <- enrichGO(gene=set_down, OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="ALL",
                     pAdjustMethod="BH", qvalueCutoff=0.1)
  go_up   <- enrichGO(gene=set_up,   OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="ALL",
                     pAdjustMethod="BH", qvalueCutoff=0.1)
  if (!is.null(go_down)) write.csv(as.data.frame(go_down), file.path(OUT_DIR, "05_GO_DP140_Down.csv"), row.names=FALSE)
  if (!is.null(go_up))   write.csv(as.data.frame(go_up),   file.path(OUT_DIR, "05_GO_DP140_Up.csv"),   row.names=FALSE)
  NOTIFY("Step 5/9 DONE: GO enrichment")
} else {
  log_msg("clusterProfiler not installed; skipping GO enrichment")
  NOTIFY("Step 5/9 SKIP: clusterProfiler not installed")
}

# ===========================================================================
# 6. Cis-effect exclusion: chromosomal location of 87 genes (audit M-HIGH #7)
# ===========================================================================
log_msg("Step 6/9: Cis-effect chromosomal check")
NOTIFY("Step 6/9 START: Cis-effect")
if (requireNamespace("biomaRt", quietly=TRUE)) {
  library(biomaRt)
  mart <- tryCatch(useMart("ensembl", dataset="mmusculus_gene_ensembl"), error=function(e) NULL)
  if (!is.null(mart)) {
    chrom_info <- getBM(attributes=c("external_gene_name","chromosome_name","start_position","end_position"),
                        filters="external_gene_name", values=set87, mart=mart)
    chrom_info <- chrom_info[chrom_info$chromosome_name %in% c(as.character(1:19),"X","Y","MT"),]
    write.csv(chrom_info, file.path(OUT_DIR, "06_chrom_locations_87gene.csv"), row.names=FALSE)
    chrX_genes <- chrom_info$external_gene_name[chrom_info$chromosome_name=="X"]
    log_msg(sprintf("  chrX hit count: %d / %d. Dmd is on chrX.", length(chrX_genes), nrow(chrom_info)))
    log_msg(sprintf("  chrX genes: %s", paste(chrX_genes, collapse=",")))
    NOTIFY(sprintf("Step 6/9 DONE: chrX=%d/%d", length(chrX_genes), nrow(chrom_info)))
  } else {
    log_msg("biomaRt not reachable; skipping")
    NOTIFY("Step 6/9 SKIP: biomaRt unreachable")
  }
} else {
  log_msg("biomaRt not installed; skipping cis-effect")
  NOTIFY("Step 6/9 SKIP: biomaRt missing")
}

# ===========================================================================
# 7. Per-mouse 87-gene module score (cross-genotype comparison)
# ===========================================================================
log_msg("Step 7/9: Per-mouse 87-gene module score summary")
NOTIFY("Step 7/9 START: Per-mouse module")
per_mouse_mod <- sub@meta.data %>%
  dplyr::group_by(Sample, Condition) %>%
  dplyr::summarise(
    n=dplyr::n(),
    Down_mean=mean(DP140_Down_module1),
    Up_mean=mean(DP140_Up_module1),
    .groups="drop"
  )
write.csv(per_mouse_mod, file.path(OUT_DIR, "07_per_mouse_module_scores.csv"), row.names=FALSE)
log_msg("Per-mouse module scores written.")
NOTIFY("Step 7/9 DONE: Per-mouse module")

# ===========================================================================
# 8. SFARI overlap across cell types (specificity check, deepening Step 3)
# ===========================================================================
log_msg("Step 8/9: SFARI overlap specificity across cell types")
NOTIFY("Step 8/9 START: SFARI specificity")
# Load SFARI Score 1+2 list
SFARI_LIST <- c("CACNG2","CADPS2","CAMK2A","CAMK4","CNTN4","CTTNBP2","EGR3","GPC6","GRIA1",
                "HECW2","HIVEP2","HOMER1","KCND3","LRFN2","MEIS2","MYO16","NTRK3","RORB","ZBTB16")
# Mouse case conversion
sfari_mm <- sapply(SFARI_LIST, function(g) paste0(substr(g,1,1), tolower(substring(g,2))))

sfari_test <- data.frame()
for (ct in ct_specificity$cell_type) {
  hits <- ct_specificity$overlap_genes[ct_specificity$cell_type==ct]
  hit_genes <- if (nchar(hits)>0) strsplit(hits, ";")[[1]] else c()
  sfari_in_ct <- intersect(hit_genes, sfari_mm)
  sfari_test <- rbind(sfari_test, data.frame(
    cell_type=ct, n_87gene_hit=length(hit_genes),
    n_SFARI_hit=length(sfari_in_ct),
    SFARI_genes=paste(sfari_in_ct, collapse=";")
  ))
}
write.csv(sfari_test, file.path(OUT_DIR, "08_SFARI_overlap_by_celltype.csv"), row.names=FALSE)
log_msg("SFARI specificity by cell type written.")
NOTIFY("Step 8/9 DONE: SFARI specificity")

# ===========================================================================
# 9. Cortico-amygdalar projection marker scoring (audit MEDIUM #10)
# ===========================================================================
log_msg("Step 9/9: Cortico-amygdalar projection markers")
NOTIFY("Step 9/9 START: Cortico-amygdalar markers")
# Published BLA-projecting / corticofugal markers (heuristic)
projection_markers <- list(
  Corticofugal = c("Bcl11b","Fezf2","Tbr1","Sox5","Fog2","Crym","Otof","Tox","Crystal"),
  IT_subcortical = c("Slc17a7","Tle4","Nr4a2","Etv1","Rorb"),
  BLA_projecting = c("Adcyap1","Tac1","Calb1","Lpl","Reln","Gad1","Pvalb"),  # heuristic
  L5_PT = c("Bcl6","Fezf2","Tbr1","Crym","Tcf25"),
  L6_CT = c("Foxp2","Tle4","Syt6","Ctip2")
)
for (n in names(projection_markers)) {
  feats <- intersect(projection_markers[[n]], rownames(sub))
  if (length(feats) > 0) {
    sub <- AddModuleScore(sub, features=list(feats), name=paste0("proj_", n))
  }
}
proj_summary <- sub@meta.data %>%
  dplyr::group_by(seurat_clusters, Condition) %>%
  dplyr::summarise(across(starts_with("proj_"), mean, na.rm=TRUE), .groups="drop")
write.csv(proj_summary, file.path(OUT_DIR, "09_projection_marker_scores.csv"), row.names=FALSE)
NOTIFY("Step 9/9 DONE: Projection markers")

log_msg("All steps complete.")
NOTIFY("ALL 9 STEPS COMPLETE - results ready in server_analysis_2026-06-12/results/")
