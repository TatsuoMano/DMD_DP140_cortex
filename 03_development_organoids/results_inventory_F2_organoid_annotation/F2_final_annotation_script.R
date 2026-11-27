#!/usr/bin/env Rscript
# F2 最終アノテーション: 手動判定を適用 + 完全記録
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2)
})

base <- paste0(Sys.getenv("ORGANOID_LR_ROOT"))
out  <- file.path(base, "F2_annotation_20260428")
sobj <- readRDS(file.path(out, "combined_seurat_annotated_v2.rds"))

# === 手動確定アノテーション (各クラスタの根拠は LOG.md に記載) ===
final_anno <- data.frame(
  cluster = 0:17,
  final_label = c(
    "DeepPN_immature",     # 0: BCL11B/FOXP2/NEUROD6 mix
    "NewbornN_DeepPN",     # 1: NEUROD6=10.8↑↑↑, BCL11B=4.1
    "NewbornN_RG_trans",   # 2: VIM=12 + NEUROD6=6.9 mixed
    "Mixed_low",           # 3: 低 score 全般
    "DeepPN_L6_mature",    # 4: FOXP2=12.9 dominant
    "DeepPN_L6",           # 5: FOXP2=3.6, TLE4=1.7
    "DeepPN_L6",           # 6: FOXP2=3.3, TLE4=1.6
    "RadialGlia_mature",   # 7: VIM=73, FABP7, HES1, SOX2
    "NewbornN",            # 8: NEUROD6=8, BCL11B=3.6
    "outerRG",             # 9: FABP7=22.5↑↑↑, PTPRZ1=16, SLC1A3
    "CajalRetzius",        # 10: RELN=7.4 specific
    "RadialGlia_early",    # 11: VIM=45, HES1, NES, SOX2 で early
    "outerRG",             # 12: PTPRZ1=9, SLC1A3=7, TNC=4.5
    "InhibitoryN",         # 13: GAD2=10.9, GAD1=5.9
    "RadialGlia",          # 14: VIM=25, SOX2, FABP7
    "ChoroidPlexus",       # 15: TTR=14.3 specific (HTR2C 3.5% は CP artifact)
    "Cycling_RG",          # 16: TOP2A=9.2, CENPF=9.1, VIM=38
    "Endothelial_Vasc"     # 17: PECAM1=1.3 (小クラスタ)
  ),
  rationale = c(
    "BCL11B+FOXP2+NEUROD6 → newborn-to-deep-PN transition",
    "NEUROD6 highest in dataset; BCL11B → deep PN newborn",
    "Mixed VIM(RG)+NEUROD6(neuron); low confidence",
    "Low overall scores; pre-deciding pool; tag as Mixed",
    "FOXP2=12.88 dominant; minor CUX2 = some upper marker contamination ok",
    "FOXP2+TLE4 deep L6 signature, less mature than 4",
    "FOXP2+TLE4, similar profile to 5",
    "VIM=73 + FABP7+HES1+SOX2 = canonical RG (mature)",
    "NEUROD6+BCL11B = newborn neurons (similar to 1, less BCL11B)",
    "FABP7=22.5 highest, PTPRZ1+SLC1A3 = oRG (HOPX/MOXD1 absent in integrated)",
    "RELN-specific = CR cells",
    "VIM+HES1+NES+SOX2 high; less FABP7 than 7 = early RG",
    "PTPRZ1+SLC1A3+TNC = oRG signature",
    "GAD2+GAD1 high = clearly inhibitory neurons",
    "VIM+SOX2+FABP7 = RG, intermediate maturation",
    "TTR=14.3 = choroid plexus; HTR2C 3.5% is CP-intrinsic, not deep-PN HTR2C",
    "TOP2A+CENPF+VIM = cycling/dividing RG",
    "PECAM1+ small vascular component"
  ),
  category = c(
    "Newborn/Transition","Newborn","Newborn/RG","Mixed",
    "DeepPN","DeepPN","DeepPN","RG","Newborn","oRG",
    "CajalRetzius","RG","oRG","Inhibitory","RG",
    "ChoroidPlexus","Cycling_RG","Vascular"
  )
)

# Apply
sobj$final_celltype <- final_anno$final_label[match(as.integer(as.character(sobj$seurat_clusters)), final_anno$cluster)]
sobj$cell_category   <- final_anno$category[match(as.integer(as.character(sobj$seurat_clusters)), final_anno$cluster)]

write.csv(final_anno, file.path(out, "F2_final_annotation.csv"), row.names=FALSE)

# === 最終 UMAP ===
pdf(file.path(out, "F2_UMAP_FINAL.pdf"), width=14, height=8)
print(DimPlot(sobj, reduction="umap", group.by="final_celltype", label=TRUE, repel=TRUE) + 
        ggtitle("Final cell-type annotation"))
print(DimPlot(sobj, reduction="umap", group.by="cell_category", label=TRUE, repel=TRUE) + 
        ggtitle("Cell category"))
print(DimPlot(sobj, reduction="umap", group.by="cell_category", split.by="days", label=TRUE, repel=TRUE) +
        ggtitle("Cell category by time point"))
md <- sobj@meta.data
md$DP140_pos <- md$DP140 == "Yes"
sobj$DP140_label <- ifelse(md$DP140_pos, "DP140+", "other")
print(DimPlot(sobj, reduction="umap", group.by="DP140_label",
              cols=c("DP140+"="red","other"="lightgrey"), order="DP140+", split.by="days") +
        ggtitle("DP140+ overlay by time"))
dev.off()

# === DP140 × 細胞型 × 時点 のクロス集計 ===
htr2c_expr <- FetchData(sobj, "HTR2C")[,1]
md$HTR2C_pos <- htr2c_expr > 0

ct_time <- md %>% mutate(DP140_pos = DP140 == "Yes") %>%
  group_by(final_celltype, days) %>%
  summarise(
    n=n(), n_DP140=sum(DP140_pos), pct_DP140=round(100*mean(DP140_pos), 3),
    n_HTR2C=sum(HTR2C_pos), pct_HTR2C=round(100*mean(HTR2C_pos), 2),
    .groups="drop"
  ) %>% arrange(desc(pct_DP140))
write.csv(ct_time, file.path(out, "F2_celltype_DP140_by_time.csv"), row.names=FALSE)
cat("\n=== Top final_celltype × time × DP140 ===\n")
print(head(as.data.frame(ct_time), 25))

# === Save final ===
saveRDS(sobj, file.path(out, "combined_seurat_FINAL.rds"))
cat("\n=== DONE FINAL ===\n")
