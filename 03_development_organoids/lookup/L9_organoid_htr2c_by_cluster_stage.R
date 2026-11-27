#!/usr/bin/env Rscript
# L9 needs_recomputation (2026-09-29; NOT run). Per Seurat cluster x collection time: cells, DP140+,
# HTR2C-detected cells, for Supplementary Data 2 sheets 2-3. The only cells not in any existing output are
# HTR2C by stage for clusters 5, 6 (both labelled DeepPN_L6) and 9, 12 (both outerRG); every other
# number is reproduced locally by L9_organoid_cluster_by_stage.py.
# Object: ncnp-linux:${ORGANOID_LR_ROOT}/F2_annotation_20260428/combined_seurat_FINAL.rds (659 MB)
# Run on ncnp-linux (user's decision; memory ~8-10 GB), writing to a project dir, not /tmp, e.g.
#   Rscript L9_organoid_htr2c_by_cluster_stage.R ${ORGANOID_LR_ROOT}/F2_annotation_20260428/L9_htr2c_by_cluster_stage.tsv
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args)) args[1] else "L9_htr2c_by_cluster_stage.tsv"
so <- readRDS(paste0(Sys.getenv("ORGANOID_LR_ROOT"), "/F2_annotation_20260428/combined_seurat_FINAL.rds"))
cat("DefaultAssay:", DefaultAssay(so), "\n")                       # settles which assay FetchData used
cat("HTR2C in integrated features:", "HTR2C" %in% rownames(so[["integrated"]]), "\n")
md <- so@meta.data
md$DP140_pos  <- md$DP140 == "Yes"
md$isoform    <- md$days != 89                                        # 21792_D89 has no Iso-Seq
md$HTR2C_fetch <- FetchData(so, "HTR2C")[, 1] > 0                     # exactly as F2_final_annotation_script.R L85-86
md$HTR2C_rna   <- GetAssayData(so, assay = "RNA", slot = "counts")["HTR2C", ] > 0   # >=1 UMI, explicit
tab <- md %>% group_by(seurat_clusters, final_celltype, days) %>%
  summarise(n_cells = n(), n_isoform = sum(isoform), n_DP140 = sum(DP140_pos & isoform),
            n_HTR2C_fetch = sum(HTR2C_fetch), pct_HTR2C_fetch = round(100 * mean(HTR2C_fetch), 2),
            n_HTR2C_rna = sum(HTR2C_rna), pct_HTR2C_rna = round(100 * mean(HTR2C_rna), 2), .groups = "drop") %>%
  arrange(as.integer(as.character(seurat_clusters)), days)
write.table(tab, OUT, sep = "\t", quote = FALSE, row.names = FALSE)
# check: labels 5+6 and 9+12 must add up to F2_celltype_DP140_by_time.csv (DeepPN_L6 HTR2C 13,6,4,13; outerRG 3,10,8,22)
print(tab %>% filter(seurat_clusters %in% c(5, 6, 9, 12)) %>% as.data.frame())
cat("wrote", OUT, nrow(tab), "rows\n")
