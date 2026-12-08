#!/usr/bin/env Rscript
# Step 2 of the organoid analysis without 28126_D84: labels the 19 clusters of step 1 (18 cell types; the basis of each label is
# in the rationale column, from F2_noD84_cluster_review.csv) and writes the tables of Figure 2B-F, Supplementary Data 3 and the
# Source Data of Figure 2 in the format of the earlier analysis. The labels keep the names of the earlier annotation
# (F2_final_annotation_script.R) where they apply; clusters that the regional check (FOXG1 and other regional markers, the
# projection onto Braun et al. 2023) showed to be non-telencephalic have new names.
# Input: F2_noD84/combined_noD84_step1.rds. Outputs in F2_noD84/: F2_final_annotation.csv, organoid_umap_coords.csv,
# F2_celltype_DP140_by_time.csv, F2_DP140_by_timepoint.csv, L9_htr2c_by_cluster_stage.tsv,
# organoid_marker_dotplot_direct_export.csv, F2_fisher_newbornN_deepPN.csv, F2_category_counts.csv, combined_noD84_FINAL.rds.
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
base <- paste0(Sys.getenv("ORGANOID_LR_ROOT"))
out  <- file.path(base, "2026-12-07_D84_regional/F2_noD84")
so <- readRDS(file.path(out, "combined_noD84_step1.rds"))
DefaultAssay(so) <- "RNA"

anno <- data.frame(cluster = 0:18, final_label = c(
  "NewbornN", "NewbornN_DeepPN", "DeepPN_immature", "NewbornN_RG_trans", "RadialGlia_mature", "Mixed_low", "RadialGlia_early",
  "Mixed_nonTel", "outerRG", "Cycling_RG", "Mixed_neuron", "IPC", "outerRG", "ChoroidPlexus", "Endothelial_Vasc",
  "PurkinjeLike_nonTel", "InhibitoryN", "RELN_nonTel", "CajalRetzius"),
  category = c("Newborn", "Newborn", "Newborn/Transition", "Newborn/RG", "RG", "Mixed", "RG",
  "NonTelencephalic", "oRG", "Cycling_RG", "Mixed", "IPC", "oRG", "ChoroidPlexus", "Vascular",
  "NonTelencephalic", "Inhibitory", "NonTelencephalic", "CajalRetzius"),
  rationale = c(
  "NEUROD6 + VIM, low UMI; NewbornN top score; anterior 80%",
  "NEUROD6 highest (det 0.91), BCL11B 0.86, FOXG1 0.78; anterior 96%, telencephalon 85% -> newborn deep-layer PN",
  "BCL11B 0.43 + NEUROD6 0.40 + RORB; anterior 86% -> newborn-to-deep-PN transition",
  "VIM-high + NEUROD6 mixed; anterior 75%",
  "VIM/FABP7/HES1/SOX2; FOXG1 0.74, EMX2 0.59, LHX2 0.78 -> dorsal telencephalic RG",
  "low panel scores, stress-like; anterior 63%",
  "VIM very high, HES1/SOX2; EMX2 0.42, LHX2 0.36; projection anterior 33% (early RG maps less specifically)",
  "GAD2 0.26 + FOXP2 0.34 with LHX1 0.31, TFAP2B 0.27, PAX2 0.13, EN2 0.11; anterior 37% -> mixed, includes non-telencephalic cells",
  "PTPRZ1/SLC1A3/TNC/FOXP1 -> oRG; anterior 93%",
  "TOP2A/CENPF/VIM -> cycling RG; FOXG1 0.59",
  "D89-dominant neuronal pool; FOXP2 0.23, GAD2 0.18, RELN 0.13, FOXG1 0.05; anterior 52% -> neurons of unclear region",
  "EOMES + NEUROD6 0.60, FOXG1 0.56, EMX2 0.51 -> intermediate progenitors; anterior 87%",
  "PTPRZ1/FABP7/SLC1A3 high -> oRG; anterior 36% (glial progenitors map less specifically)",
  "TTR high -> choroid plexus",
  "PECAM1 low-level + VIM -> small vascular-like cluster (low confidence)",
  "FOXP2 0.74, LHX1 0.73, CA8 0.62, SKOR2 0.40, FOXG1 0.07; anterior 3% -> Purkinje-like, not telencephalic",
  "GAD2 0.61, FOXG1 0.44; anterior 99% -> inhibitory neurons",
  "RELN 0.96 but EMX2 0.01 and FOXG1 0.08; 86% of cells project to cerebellum/hindbrain (joint-processing category RELN+ ZIC1+) -> RELN+ neurons, not telencephalic (relabelled 2026-12-08)",
  "RELN 0.96, EMX2 0.56; anterior 83% -> Cajal-Retzius"))
cl <- as.integer(as.character(so$seurat_clusters))
so$final_celltype <- anno$final_label[match(cl, anno$cluster)]
so$cell_category  <- anno$category[match(cl, anno$cluster)]
so$DP140_pos <- so$DP140 == "Yes" & so$isoseq
so$DP140_label <- ifelse(so$DP140_pos, "DP140+", "other")
review <- read.csv(file.path(out, "F2_noD84_cluster_review.csv"))
anno <- left_join(anno, review[, c("cluster", "n", "n_D89", "n_D137", "n_D145", "pct_anterior", "pct_telencephalon", "FOXG1", "n_DP140")], by = "cluster")
write.csv(anno, file.path(out, "F2_final_annotation.csv"), row.names = FALSE)

um <- Embeddings(so, "umap")
write.csv(data.frame(barcode = colnames(so), UMAP_1 = um[, 1], UMAP_2 = um[, 2], celltype = so$final_celltype,
                     seurat_clusters = so$seurat_clusters, sample = so$sample_id, days = so$days,
                     cell_category = so$cell_category, DP140_label = so$DP140_label, anterior = so$anterior),
          file.path(out, "organoid_umap_coords.csv"), row.names = FALSE)

md <- so@meta.data
md$HTR2C_pos <- FetchData(so, "HTR2C")[, 1] > 0
md$HTR2C_rna <- GetAssayData(so, assay = "RNA", slot = "counts")["HTR2C", ] > 0
ct_time <- md %>% group_by(final_celltype, days) %>% summarise(n = n(), n_isoform = sum(isoseq), n_DP140 = sum(DP140_pos),
  pct_DP140 = round(100 * sum(DP140_pos) / max(sum(isoseq), 1), 3), n_HTR2C = sum(HTR2C_pos), pct_HTR2C = round(100 * mean(HTR2C_pos), 2),
  .groups = "drop") %>% arrange(desc(pct_DP140))
write.csv(ct_time, file.path(out, "F2_celltype_DP140_by_time.csv"), row.names = FALSE)
by_time <- md %>% group_by(days) %>% summarise(n = n(), n_isoform = sum(isoseq), n_DP140 = sum(DP140_pos),
  pct_DP140 = round(100 * sum(DP140_pos) / max(sum(isoseq), 1), 3), .groups = "drop")
write.csv(by_time, file.path(out, "F2_DP140_by_timepoint.csv"), row.names = FALSE)
l9 <- md %>% group_by(seurat_clusters, final_celltype, days) %>% summarise(n_cells = n(), n_isoform = sum(isoseq),
  n_DP140 = sum(DP140_pos), n_HTR2C_fetch = sum(HTR2C_pos), pct_HTR2C_fetch = round(100 * mean(HTR2C_pos), 2),
  n_HTR2C_rna = sum(HTR2C_rna), pct_HTR2C_rna = round(100 * mean(HTR2C_rna), 2), .groups = "drop") %>%
  arrange(as.integer(as.character(seurat_clusters)), days)
write.table(l9, file.path(out, "L9_htr2c_by_cluster_stage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

genes <- c("HES1","HES5","FABP7","SOX2","HOPX","ASPM","MKI67","EOMES","NEUROD2","NEUROD6","CUX2","SATB2","POU3F2","LHX2","RORB",
           "FEZF2","BCL11B","FOXP2","HTR2C","GAD1","GAD2","DLX1","GFAP","AQP4","SLC1A3","OLIG1","PDGFRA","CLDN5","TTR","RELN",
           "FOXG1","LHX1","CA8","SKOR2")
dp <- DotPlot(so, features = genes, group.by = "seurat_clusters")$data
write.csv(data.frame(gene = dp$features.plot, cluster = dp$id, pct_expressed = dp$pct.exp, avg_exp = dp$avg.exp,
                     avg_exp_scaled = dp$avg.exp.scaled), file.path(out, "organoid_marker_dotplot_direct_export.csv"), row.names = FALSE)

# Fisher: NewbornN_DeepPN vs all other cells with isoform data, DP140 call yes/no (cells as units, two-sided, conditional OR)
fis <- function(d, label) {
  a <- sum(d$final_celltype == "NewbornN_DeepPN" & d$DP140_pos); b <- sum(d$final_celltype == "NewbornN_DeepPN" & !d$DP140_pos)
  c <- sum(d$final_celltype != "NewbornN_DeepPN" & d$DP140_pos); e <- sum(d$final_celltype != "NewbornN_DeepPN" & !d$DP140_pos)
  f <- fisher.test(matrix(c(a, b, c, e), 2, byrow = TRUE))
  data.frame(subset = label, nb_pos = a, nb_n = a + b, rest_pos = c, rest_n = c + e,
             pct_nb = round(100 * a / (a + b), 3), pct_rest = round(100 * c / (c + e), 3),
             OR = round(unname(f$estimate), 2), CI_low = round(f$conf.int[1], 2), CI_high = round(f$conf.int[2], 2), p = signif(f$p.value, 3))
}
iso <- md[md$isoseq, ]
ft <- rbind(fis(iso[iso$days == 137, ], "D137"), fis(iso[iso$days == 145, ], "D145"), fis(iso, "D137+D145"),
            fis(iso[iso$anterior, ], "D137+D145, cells projecting to forebrain"))
write.csv(ft, file.path(out, "F2_fisher_newbornN_deepPN.csv"), row.names = FALSE)
cat_counts <- md %>% count(cell_category, final_celltype, name = "n_cells") %>% arrange(cell_category)
write.csv(cat_counts, file.path(out, "F2_category_counts.csv"), row.names = FALSE)
print(by_time); print(ft); print(as.data.frame(ct_time %>% filter(n_DP140 > 0)))
cat("cells:", ncol(so), " isoform cells:", sum(so$isoseq), " DP140 calls:", sum(so$DP140_pos), "\n")
saveRDS(so, file.path(out, "combined_noD84_FINAL.rds"))
cat("DONE step2\n")
