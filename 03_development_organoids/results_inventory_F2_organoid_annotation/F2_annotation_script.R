#!/usr/bin/env Rscript
# F2 v2: クリーンな細胞型スコアリング + 完全な記録生成
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(tidyr); library(knitr)
})

base <- paste0(Sys.getenv("ORGANOID_LR_ROOT"))
out  <- file.path(base, "F2_annotation_20260428")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sobj <- readRDS(file.path(base, "combined_seurat.obj"))
cat("cells:", ncol(sobj), "clusters:", length(unique(sobj$seurat_clusters)), "\n")
cat("days:", paste(sort(unique(sobj$days)), collapse=","), "\n")

# === Cell-type marker panel (DMD は除外、別扱い) ===
markers_panel <- list(
  "RadialGlia"      = c("HES1","HES5","FABP7","SOX2","VIM","PAX6","NES","SLC1A3"),
  "outerRG"         = c("HOPX","MOXD1","TNC","PTPRZ1"),
  "Cycling"         = c("ASPM","MKI67","TOP2A","CENPF"),
  "IPC"             = c("EOMES","NEUROG2","PPP1R17","NEUROG1"),
  "NewbornN"        = c("NEUROD2","NEUROD6","NEUROD4"),
  "UpperPN_L23"     = c("CUX1","CUX2","SATB2","POU3F2","LHX2"),
  "MidPN_L4"        = c("RORB","FOXP1"),
  "DeepPN_L5"       = c("FEZF2","BCL11B","ETV1","CRYM"),
  "DeepPN_L6"       = c("FOXP2","TBR1","TLE4","NR4A2"),
  "InhibitoryN"     = c("GAD1","GAD2","DLX1","DLX2","SLC32A1"),
  "Astrocyte"       = c("GFAP","AQP4","S100B","AGT","ALDH1L1","SLC1A2"),
  "Oligo"           = c("OLIG1","OLIG2","MBP","MOG","PLP1"),
  "OPC"             = c("PDGFRA","CSPG4"),
  "Endothelial"     = c("CLDN5","PECAM1"),
  "Pericyte"        = c("PDGFRB","RGS5"),
  "Microglia"       = c("CX3CR1","P2RY12","AIF1","C1QC"),
  "ChoroidPlexus"   = c("TTR","CLIC6"),
  "CajalRetzius"    = c("RELN","NHLH2")
)
all_m <- unique(unlist(markers_panel))
present <- intersect(all_m, rownames(sobj))
absent  <- setdiff(all_m, rownames(sobj))
cat("Markers present:", length(present), "/", length(all_m), 
    "  absent:", paste(absent, collapse=","), "\n")

# === Per-cluster avg expression ===
Idents(sobj) <- "seurat_clusters"
ae <- as.data.frame(as.matrix(AverageExpression(sobj, features=present, group.by="seurat_clusters")$RNA))
write.csv(ae, file.path(out, "F2_avgexpr_per_cluster.csv"))

# === Score matrix ===
score_mat <- matrix(0, nrow=ncol(ae), ncol=length(markers_panel),
                    dimnames=list(colnames(ae), names(markers_panel)))
for (ct in names(markers_panel)) {
  feats <- intersect(markers_panel[[ct]], present)
  if (length(feats) > 0) score_mat[, ct] <- colMeans(as.matrix(ae[feats, , drop=FALSE]))
}
score_df <- as.data.frame(score_mat)
score_df$cluster <- as.integer(rownames(score_df))
score_df <- score_df %>% arrange(cluster)

# Top 3 cell type scores
score_df$top1 <- apply(score_mat, 1, function(x) names(sort(x, decreasing=TRUE))[1])
score_df$top1_score <- apply(score_mat, 1, function(x) round(sort(x, decreasing=TRUE)[1], 3))
score_df$top2 <- apply(score_mat, 1, function(x) names(sort(x, decreasing=TRUE))[2])
score_df$top2_score <- apply(score_mat, 1, function(x) round(sort(x, decreasing=TRUE)[2], 3))
score_df$top3 <- apply(score_mat, 1, function(x) names(sort(x, decreasing=TRUE))[3])
score_df$top3_score <- apply(score_mat, 1, function(x) round(sort(x, decreasing=TRUE)[3], 3))
write.csv(score_df, file.path(out, "F2_cluster_celltype_scores.csv"), row.names=FALSE)

# === Top markers per cluster (top 5 individual markers) ===
top5_markers <- list()
for (cl in colnames(ae)) {
  vec <- ae[, cl]; names(vec) <- rownames(ae)
  top5 <- sort(vec, decreasing=TRUE)[1:5]
  top5_markers[[cl]] <- paste(names(top5), sprintf("%.2f", top5), sep="=", collapse=", ")
}
top5_df <- data.frame(cluster=as.integer(names(top5_markers)), top5_markers=unlist(top5_markers))
top5_df <- top5_df %>% arrange(cluster)

# === Cluster-level metadata (cells, samples, time) ===
md <- sobj@meta.data
cluster_meta <- md %>% group_by(seurat_clusters) %>%
  summarise(
    n_cells = n(),
    days_dist = paste(sort(unique(days)), collapse=","),
    sample_dist = paste(sort(unique(sample_id)), collapse=",")
  ) %>% rename(cluster=seurat_clusters) %>%
  mutate(cluster=as.integer(as.character(cluster))) %>% arrange(cluster)

# === DP140+ × HTR2C+ overlap (using existing meta columns) ===
md$DP140_pos <- md$DP140 == "Yes"
htr2c_expr <- FetchData(sobj, "HTR2C")[,1]
md$HTR2C_pos <- htr2c_expr > 0
md$HTR2C_expr <- htr2c_expr

overlap <- md %>% group_by(seurat_clusters) %>%
  summarise(
    n_total = n(),
    n_DP140 = sum(DP140_pos),
    pct_DP140 = round(100*mean(DP140_pos), 3),
    n_DP427 = sum(DP427 == "Yes"),
    n_Dp70  = sum(Dp70 == "Yes"),
    n_HTR2C = sum(HTR2C_pos),
    pct_HTR2C = round(100*mean(HTR2C_pos), 2),
    n_HTR2C_DP140 = sum(HTR2C_pos & DP140_pos)
  ) %>% rename(cluster=seurat_clusters) %>%
  mutate(cluster=as.integer(as.character(cluster))) %>% arrange(cluster)

# === Annotation Log: cluster ごとの根拠 ===
log_df <- cluster_meta %>%
  left_join(score_df %>% select(cluster, top1, top1_score, top2, top2_score, top3, top3_score), by="cluster") %>%
  left_join(top5_df, by="cluster") %>%
  left_join(overlap, by="cluster") %>%
  mutate(
    confidence = case_when(
      top1_score > 2 * top2_score ~ "high",
      top1_score > 1.3 * top2_score ~ "medium",
      TRUE ~ "low"
    ),
    annotation_note = paste0(
      "top1=", top1, "(", top1_score, "), top2=", top2, "(", top2_score, "), top3=", top3, "(", top3_score, ")"
    )
  ) %>%
  select(cluster, n_cells, days_dist, top1, top1_score, top2, top2_score, top3, top3_score,
         confidence, top5_markers, n_DP140, pct_DP140, n_HTR2C, pct_HTR2C, n_HTR2C_DP140)
write.csv(log_df, file.path(out, "F2_annotation_log.csv"), row.names=FALSE)
cat("\n=== Annotation log saved ===\n")
print(log_df, max=ncol(log_df)*nrow(log_df))

# === Auto annotation (final, considering top1 with confidence) ===
auto_anno <- log_df %>% select(cluster, top1, confidence) %>%
  rename(celltype_auto=top1)
write.csv(auto_anno, file.path(out, "F2_auto_annotation.csv"), row.names=FALSE)

# === Per-cluster annotation suggestion (Markdown table for human review) ===
sink(file.path(out, "F2_ANNOTATION_DECISION_LOG.md"))
cat("# F2 Organoid Cluster Annotation Decision Log\n\n")
cat("**Date**: 2026-04-28\n")
cat("**Data**: Yang 2023 PRJNA947248 cerebral organoid scRNA-seq, 22,310 cells, 18 clusters\n")
cat("**Method**: Cell-type marker panel scoring via average expression per cluster\n\n")
cat("## Marker Panel Used\n\n")
for (ct in names(markers_panel)) {
  feats <- intersect(markers_panel[[ct]], present)
  cat(sprintf("- **%s**: %s\n", ct, paste(feats, collapse=", ")))
}
cat("\n## Per-cluster Decision Table\n\n")
cat("| Cluster | n cells | Days | Top1 (score) | Top2 (score) | Top3 (score) | Confidence | Top5 markers | DP140+ | HTR2C+ | HTR2C+∩DP140+ |\n")
cat("|--------:|--------:|------|----|----|----|----|----|------:|------:|----:|\n")
for (i in 1:nrow(log_df)) {
  r <- log_df[i,]
  cat(sprintf("| %d | %d | %s | %s (%g) | %s (%g) | %s (%g) | %s | %s | %d (%.2f%%) | %d (%.2f%%) | %d |\n",
              r$cluster, r$n_cells, r$days_dist,
              r$top1, r$top1_score, r$top2, r$top2_score, r$top3, r$top3_score,
              r$confidence, r$top5_markers,
              r$n_DP140, r$pct_DP140, r$n_HTR2C, r$pct_HTR2C, r$n_HTR2C_DP140))
}
cat("\n## Confidence Categories\n\n")
cat("- **high**: top1 score > 2× top2 score (clear single identity)\n")
cat("- **medium**: top1 score > 1.3× top2 score (probable identity)\n")
cat("- **low**: top1 score ≤ 1.3× top2 score (mixed identity, requires manual judgment)\n\n")
cat("## Open Questions for Final Annotation\n\n")
cat("- For 'low confidence' clusters, manual judgment based on marker dot plot needed\n")
cat("- Cycling cells (ASPM/MKI67) may overlap with RG; check whether to call as 'Cycling RG' vs 'IPC'\n")
cat("- HTR2C+ cells in ChoroidPlexus (TTR+) clusters may be artifact (HTR2C is also CP marker)\n")
cat("- Deep PN markers (FEZF2/FOXP2) appear in multiple clusters — may indicate maturation gradient\n\n")
sink()

# === Plots ===
pdf(file.path(out, "F2_marker_dotplot_clean.pdf"), width=22, height=8)
key <- intersect(c("HES1","HES5","FABP7","SOX2","HOPX","ASPM","MKI67",
                   "EOMES","NEUROD2","NEUROD6","CUX2","SATB2","POU3F2","LHX2",
                   "RORB","FEZF2","BCL11B","FOXP2","HTR2C","GAD1","GAD2","DLX1",
                   "GFAP","AQP4","SLC1A3","OLIG1","PDGFRA","CLDN5","TTR","RELN"), present)
print(DotPlot(sobj, features=key, group.by="seurat_clusters") + 
        theme(axis.text.x=element_text(angle=45, hjust=1)) +
        ggtitle("Cortical organoid marker DotPlot"))
dev.off()

pdf(file.path(out, "F2_UMAP_annotated.pdf"), width=14, height=8)
print(DimPlot(sobj, reduction="umap", group.by="seurat_clusters", label=TRUE) + 
        ggtitle("seurat_clusters (raw)"))
sobj$celltype_auto <- auto_anno$celltype_auto[match(as.integer(as.character(sobj$seurat_clusters)), auto_anno$cluster)]
print(DimPlot(sobj, reduction="umap", group.by="celltype_auto", label=TRUE, repel=TRUE) + 
        ggtitle("Auto-annotated cell type (top1 score)"))
sobj$DP140_label <- ifelse(md$DP140_pos, "DP140+", "other")
print(DimPlot(sobj, reduction="umap", group.by="DP140_label",
              cols=c("DP140+"="red","other"="lightgrey"), order="DP140+") +
        ggtitle("DP140+ overlay"))
print(FeaturePlot(sobj, features=c("HTR2C","FOXP2","FEZF2","CUX2","HES1","EOMES"), order=TRUE, ncol=3))
dev.off()

# === Time-point bar ===
by_time <- md %>% group_by(days) %>%
  summarise(
    n=n(), n_DP140=sum(DP140_pos), pct_DP140=round(100*mean(DP140_pos),3),
    n_HTR2C=sum(HTR2C_pos), pct_HTR2C=round(100*mean(HTR2C_pos),2)
  ) %>% arrange(days)
write.csv(by_time, file.path(out, "F2_DP140_by_timepoint.csv"), row.names=FALSE)
print(as.data.frame(by_time))

pdf(file.path(out, "F2_DP140_by_timepoint.pdf"), width=8, height=5)
print(ggplot(by_time, aes(x=factor(days), y=pct_DP140)) +
        geom_bar(stat="identity", fill="steelblue") +
        geom_text(aes(label=sprintf("%.3f%% (n=%d)", pct_DP140, n_DP140)), vjust=-0.5, size=3) +
        theme_minimal() + 
        labs(x="Days post-induction", y="DP140+ cells (%)", 
             title="DP140+ rate by time point in organoid"))
dev.off()

# === Save annotated obj ===
saveRDS(sobj, file.path(out, "combined_seurat_annotated_v2.rds"))

cat("\n=== DONE ===\n")
cat("Output dir: ", out, "\n")
