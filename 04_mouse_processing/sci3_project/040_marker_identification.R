# ──────────────────────────────────────────────────────────────
# 0. 前準備 ─ フォルダ作成 & Seurat オブジェクトの読み込み
# ──────────────────────────────────────────────────────────────

library(Seurat)
library(tidyverse)
library(ggplot2)
library(patchwork)   # FeaturePlot をまとめるのに使用

# ▼ 保存先フォルダ
# define the report folder from sci-RNA-seq pipeline
report_folder ="output_full/report"

# define the output folder for output the df_cell, df_gene and gene_count matrix
output_folder = "output_full/report/"

seurat_output_folder = "output_full/seurat/"
dir.create(seurat_output_folder)

output_folder = "output_full/report/"
R_output = "R_output/"
dir.create(output_folder)
dir.create(R_output)

plots_base          <- file.path(R_output, "Plots")          # 例: R_output/Plots
cluster_markers_dir <- file.path(plots_base, "ClusterMarkers")
canonical_dir       <- file.path(plots_base, "CanonicalMarkers")

dir.create(plots_base,          showWarnings = FALSE, recursive = TRUE)
dir.create(cluster_markers_dir, showWarnings = FALSE)
dir.create(canonical_dir,       showWarnings = FALSE)

# すでにメモリにある場合は読み込み不要
seurat_object <- readRDS(file.path(R_output, "seurat_object_afterQC.rds"))

# ------------------------------------------------------------
# helper: FeaturePlot を “出し分け” するラッパー
# ------------------------------------------------------------
fp_wrapper <- function(obj, gene, title = gene) {
  FeaturePlot(
    obj,
    features     = gene,
    reduction    = "umap",
    order        = TRUE,            # ←★ 高発現セルを最前面に！
    pt.size      = 0.05,            # ←★ 小さめにして重なりを緩和
    min.cutoff   = "q05",           # ←★ (0–5%) を同じ色でクリップ
    max.cutoff   = "q95"            # ←★ (95–100%) を同じ色でクリップ
  ) + ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5))
}
# ──────────────────────────────────────────────────────────────
# 1. クラスターマーカーの抽出 & 可視化
# ──────────────────────────────────────────────────────────────
#   - only.pos = TRUE で陽性マーカーのみ
#   - min.pct / logfc.threshold は必要に応じて調整してください
all.markers <- FindAllMarkers(
  seurat_object,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25,
  assay           = "RNA"
)

# gene 名に “<cluster>_<gene>” というラベル列を付与
all.markers <- all.markers %>% 
  mutate(cluster_gene = paste0(cluster, "_", gene))

# ① すべてのマーカー表を保存
write.csv(
  all.markers,
  file = file.path(cluster_markers_dir, "cluster_marker_table.csv"),
  row.names = FALSE
)

top5 <- all.markers %>% 
  group_by(cluster) %>% 
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE)

# --- 各クラスターの Top5 gene を FeaturePlot で保存 (JPEG) ---
for (cl in sort(unique(top5$cluster))) {
  genes_cl <- top5 %>% filter(cluster == cl) %>% pull(gene)
  genes_cl <- genes_cl[genes_cl %in% rownames(seurat_object)]  # 安全対策
  
  if (length(genes_cl) == 0) next
  
  # FeaturePlot をリストで作成 → patchwork::wrap_plots で合体
  plots <- lapply(
    genes_cl,
    function(g) fp_wrapper(seurat_object, g,
                           title = paste0("Cluster ", cl, " : ", g))
  )
  
  
  combined <- wrap_plots(plots, ncol = 3)   # 行数は自動調整
  
  ggsave(
    filename = file.path(
      cluster_markers_dir,
      paste0("Cluster", cl, "_FeaturePlot_Top5.jpeg")
    ),
    plot   = combined,
    width  = 24,
    height = 8 * ceiling(length(plots) / 3),
    dpi    = 300
  )
}


# ──────────────────────────────────────────────────────────────
# 2. Canonical マーカーセットの可視化
# ──────────────────────────────────────────────────────────────
# canonical_markers_originalをそのまま利用
canonical_markers_original <- list(
  # Immature principal neurons (PNs)
  "PN_dev" = c("MEIS2", "UNC5D", "FOXG1", "LINC01158", "EIF1B", "MEF2C", "DCX"),
  
  # Excitatory neurons (glutamatergic)
  "Ex_Neuron" = c("SLC17A7", "SLC17A6"), #SLC17A7 (VGLUT1) and SLC17A6 (VGLUT2)
  
  # Principal neurons L2-3
  "PN_L2_3_dev"    = c("SATB2", "FAM19A2", "CUX2", "FGF13", "MEF2C", "STMN2"),
  "PN_L2_3_mature" = c("CUX2", "CAMK2A","LAMP5", "PRSS12"),
  
  # Principal neurons L4
  "PN_L4_dev"    = c("RORB", "SATB2", "FOXP2", "FOXP1"),
  "PN_L4_mature" = c("FOXP2", "RORB", "MET", "MME"),
  
  # Principal neurons L5/6 THEMIS
  "PN_L5_6_THEMIS_dev"    = c("THEMIS", "SATB2", "FOXP1"),
  "PN_L5_6_THEMIS_mature" = c("THEMIS", "CNR1", "NTNG2"),
  
  # Principal neurons L5/6 TLE4
  "PN_L5_6_TLE4_dev"    = c("SOX5", "TLE4", "FOXP2", "NFIB", "BCL11B", "HS3ST4", "TUBA1A"),
  "PN_L5_6_TLE4_mature" = c("TLE4", "FOXP2", "NFIB", "BCL11B", "HS3ST4", "HTR2C", "SCUBE1", "SORCS1"),
  
  # Inhibitory interneurons
  "Inhibitory_neurons" = c("GAD1", "GAD2", "SLC32A1", "SLC6A5"),
  "GABA_imature_IN"   = c("LHX6", "SOX6", "DLX1", "DLX2", "DCX", "GAD1"),
  "GABA_VIP"           = c("GAD1", "VIP", "CALB2"),
  "GABA_ID2"           = c("RELN", "SV2C", "KIT", "CXCL14", "LAMP5", "CCK"),
  "GABA_LAMP5_NOS1"         = c("NOS1", "CA1"),
  "GABA_PVALB"         = c("LHX6", "SOX6", "PVALB", "SLIT2"),
  "GABA_PVALB_SCUBE3"  = c("SCUBE3"),
  "GABA_SST"           = c("SST", "LHX6", "SOX6", "ERBB4", "RELN"),
  
  # GABAergic interneurons
  "PV_IN"         = c("PVALB", "KIT"),              # パルブアルブミン陽性
  "NPY_SST_IN"    = c("SST", "NPY", "NOS1"),        # NPY / SST / nNOS
  "ChAT_IN"       = c("CHAT", "SLC5A7"),            # コリン作動性 (TAN)
  "TH_IN"         = c("TH", "CHRNA3", "GFRA2"),     # ドーパミン合成能あり
  "CR_IN"         = c("CALB2", "SCGN"),             # カルレチニン陽性
  
  # MSN (Medium Spiny Neurons)
  "MSN_D1" = c("DRD1", "PDYN", "TAC1"),
  "MSN_D2" = c("DRD2", "PENK", "ADORA2A"),
  "patch_MSNs" = c("DRD1", "DRD2", "OPRM1"),
  
  # Dentate gyrus granule cells
  "DG_granule"            = c("PROX1", "CALB1"),
  
  # Granule neuroblasts
  "Granule_neuroblast"    = c("DCX"),
  
  # Pyramidal neurons (CA1/CA3)
  "CA1_pyramidal"         = c("WFS1"),
  "CA3_pyramidal"         = c("SPARCL1"),
  
  # Radial glia–like neural stem cells
  "RGL_neurons"           = c("GFAP", "VIM", "FABP7", "HOPX"),
  
  # Neuronal Intermediate progenitors
  "NIPC"                  = c("EOMES", "TBR2"),
  
  # Neural progenitors
  "NP"                    = c("SOX2", "NES", "MKI67"),
  
  # Glial cell annotation
  "Astrocytes" = c("AQP4", "GFAP", "SLC1A3", "GJA1", "APOE"),
  "Astro_dev"    = c("MEIS2", "LINC01158", "EIF1B", "SLC1A3", "SLC1A2"),
  "Astro_mature" = c("AQP4", "SLC1A2", "SLC1A3", "GFAP", "S100B", "ALDH1L1"),
  
  # Oligodendroglial lineage
  "OPC"                   = c("PDGFRA", "OLIG1", "OLIG2", "CSPG4"),
  "ODC" = c("MAG", "MOG", "PLP1","MYRF", "MOBP", "LRP2"),
  "Oligo_progenitor"      = c("OLIG1", "VCAN", "SOX10", "SEMA5B", "GPR17"),
  "COP"                   = c("GPR17"),  # committed OL precursors
  "MFOL"                  = c("MOG", "MOBP"), #Myelin-forming oligodendrocytes (MFOLs)
  "MOL"                   = c("MBP", "PLP1"), #Mature oligodendrocytes (MOLs)
  
  # Dividing OPCs
  "DivOPC"                = c("PDGFRA", "CSPG4", "MKI67"),
  
  # Lymphocytes
  "T_cell" = c("CD3E", "CD4", "CD8A"),
  "B_cell" = c("CD19", "CD79A"),
  "NK_cell" = c("NKG7", "PRF1"),
  
  # Microglia
  "Microglia" = c("C1QA", "TREM2", "CSF1R", "LYN", "PTPRC", "P2RY12", "CX3CR1"),
  
  # Vasculature
  "Endothelial_cell" = c("PECAM1", "CLDN5", "VWF", "FLT1"),
  "Pericyte" = c("PDGFRB", "CSPG4", "RGS5", "ABCC9"),
  "Smooth_muscle_cell" = c("ACTA2", "MYH11", "TAGLN"),
  "Fibroblast" = c("TBX18", "COL1A1", "COL1A2"),
  
  # Cerebellum
  "Purkinje" = c("RORA", "CALB1", "ALDOC", "CAR8", "PCP2", "GRID2", "ITPR1", "CBLN1"),
  "Granule"  = c("ZIC1", "NEUROD1", "ETV1", "NFIA", "GABRA6", "ATOH1", "SEMA6A", "PDE1A"),
  "Golgi"    = c("SORCS3", "GJD2", "NXPH1", "GRM2", "NRGN", "KCNIP4", "PAX2", "PCP4L1"),
  "Bergmann" = c("FABP7", "SLC1A3", "GFAP", "S100B", "ZEB2", "MLC1", "GPR37L1", "AQP4"),
  "UBC"      = c("EOMES", "GRM1", "PLCB4", "CALB2", "LHX1"),
  "PLI"      = c("NXPH1", "CDH22", "CALB2", "GAD2", "RELN"),
  "Molecular_layer" = c("LYPD6", "SORCS3", "PTPRK", "PVALB", "CNR1", "GAD1", "GAD2"),
  "Ependymal" = c("FOXJ1"),
  "Chroid_flexus" = c("TTR"),
  
  # Thalamus
  "Primary_relay"        = c("Pvalb", "Tnnt1", "Slc17a6"),       # 一次感覚中継 (LGN, VPM/VPL, MGN)
  "Higher_order_relay"   = c("Calb1", "Necab1", "S100a10"),      # 高次連合中継 (LP, PO, MD, VA/VL)
  "Intralaminar_midline" = c("Calb2", "Penk", "Htr2a"),         # 中線・髄板内 (CM/PF, Re, Rh, PVT)
  "Anterior_limbic"      = c("Foxp1", "Rreb1", "Calb1"),        # 前核群 (AD, AV, AM) ※Calb1も発現
  "Reticular_nucleus"    = c("Pvalb", "Sst", "Gad1"),           # 視床網様核 (TRN) 
  "LGN_interneuron"      = c("Calb1", "Calb2", "Gad1"),          # LGN局所介在 (視覚視床内介在ニューロン)
  
  # Hippocampus
  # Excitatory neurons
  "DG_Granule_Immature" = c("DCX","PROX1","NEUROD1"),
  "DG_Granule_Mature"   = c("CALB1","PROX1"),
  "Mossy_Cell"          = c("SLC17A7","NTSR2","MEF2C"),
  "CA1_Pyramidal"       = c("PCP4","WFS1","RGS14"),
  "CA2_Pyramidal"       = c("AMIGO2","RGS14","PCP4"),
  "CA3_Pyramidal"       = c("GRM2","KIT","NRGN"),
  # Inhibitory interneurons
  "IN_PV"   = c("PVALB","GAD1","GAD2"),
  "IN_SST"  = c("SST","RELN","MAGED1"),
  "IN_VIP"  = c("VIP","CRH","RELN"),
  "IN_LAMP5"= c("LAMP5","RELN","NOS1"),
  "IN_SNCG" = c("SNCG","CPLX3"),
  "IN_CCK"  = c("CCK","CADM1","NRG1"),
  # Glia
  "Astro_Protoplasmic"  = c("SLC1A3","ALDH1L1","GJA1"),
  "Astro_DG"            = c("OCIAD2","SLC1A2","NKAIN4"),
  "Astro_Fibrous"       = c("GFAP","AQP4","NKAIN4"),
  "OPC"                 = c("PDGFRA","CSPG4"),
  "NFOL"                = c("ENPP6","SOX10"),
  "Mature_OL"           = c("MBP","PLP1","OPALIN"),
  # Immune
  "Microglia_Homeo"     = c("P2RY12","TMEM119","SALL1"),
  "Microglia_DAM"       = c("APOE","TREM2","TYROBP"),
  # Vascular
  "Endo_Capillary"      = c("MFS2DA","TFR2"),
  "Pericyte"            = c("PDGFRB","ATP13A5","ABCC9"),
  # Others
  "Ependymal"           = c("FOXJ1","S100B"),
  "ChoroidPlexus"       = c("TTR","OTX2"), 
  # --------------------------------------------------------
  # 1. 未成熟（Immature）共通マーカー
  # --------------------------------------------------------
  "Pyr_Immature" = c(
    "Dcx",          # Doublecortin
    "Ncam1",        # PSA-NCAM のコア遺伝子
    "Eomes",        # Tbr2 - intermediate progenitor
    "Neurod1",
    "Calb2",        # Calretinin
    "Sox4", "Sox11",
    "Gap43",        # 軸索成長関連
    "Grin2b",       # NMDA NR2B
    "Gria4",        # AMPA GluA4
    "Gabra2", "Gabra3",
    "Slc12a2"       # NKCC1
  ),
  
  # --------------------------------------------------------
  # 2. 過渡期／活動依存 IEG（目安）
  # --------------------------------------------------------
  "Pyr_Activity_IEG" = c(
    "Egr1", "Arc", "Fos"
  ),
  
  # --------------------------------------------------------
  # 3. 成熟（Mature）共通マーカー
  # --------------------------------------------------------
  "Pyr_Mature" = c(
    "Rbfox3",       # NeuN
    "Syp",          # Synaptophysin
    "Dlg4",         # PSD95
    "Shank2", "Shank3",
    "Grin2a",       # NMDA NR2A
    "Gria2",        # AMPA GluA2
    "Gabra1",
    "Slc12a5"       # KCC2
  ),
  
  # --------------------------------------------------------
  # 4. サブフィールド特異的マーカー（成熟段階）
  # --------------------------------------------------------
  "CA1_Pyr_Mature" = c("Wfs1", "Pcp4", "Calb1", "Camk2a", "Nrgn"),
  "CA2_Pyr_Mature" = c("Pcp4", "Rgs14", "Amigo2", "Map3k15", "Cacng5"),
  "CA3_Pyr_Mature" = c("Grik4", "Spink8", "Nkain3", "Camk2a", "Nrgn"),
  "Subiculum_Pyr_Mature" = c("Nr2f2", "Satb2", "Tpbg", "Wfs1", "Calb1"),
  
  "Hemoglobin" = c("Hbb-bt", "Hbb-bs", "Hbb-bh2", "Hbb-bh1", "Hbb-y", "Hba-x", "Hba-a1", "Hbq1b", "Hba-a2", "Hbq1a")
)

convert_gene_name <- function(gene) {
  if (nchar(gene) > 1) {
    # 先頭1文字を大文字、残りを小文字に変換
    return(
      paste0(
        toupper(substr(gene, 1, 1)),
        tolower(substr(gene, 2, nchar(gene)))
      )
    )
  } else {
    # 1文字しかない場合は大文字にする
    return(toupper(gene))
  }
}


canonical_markers <- lapply(canonical_markers_original, function(marker_vec) {
  sapply(marker_vec, convert_gene_name, USE.NAMES = FALSE)
})

# ──────────────────────────────────────────────────────────────
# 2. FeaturePlot ループ（fp_wrapper 使用版）
# ──────────────────────────────────────────────────────────────
for (ct in names(canonical_markers)) {
  genes_ct      <- canonical_markers[[ct]]
  genes_in_data <- genes_ct[genes_ct %in% rownames(seurat_object)]
  if (length(genes_in_data) == 0) next
  
  # fp_wrapper でプロットを生成
  plots <- lapply(
    genes_in_data,
    function(g) fp_wrapper(
      obj   = seurat_object,
      gene  = g,
      title = paste0(ct, " : ", g)
    )
  )
  
  combined <- wrap_plots(plots, ncol = 3)
  
  ggsave(
    filename = file.path(canonical_dir, paste0(ct, "_FeaturePlot.jpeg")),
    plot     = combined,
    width    = 24,
    height   = 8 * ceiling(length(plots) / 3),
    dpi      = 300
  )
  
  # gene リスト（celltype_gene 形式）も保存
  writeLines(
    paste0(ct, "_", genes_in_data),
    con = file.path(canonical_dir, paste0(ct, "_gene_list.txt"))
  )
}
# ──────────────────────────────────────────────────────────────
# 3. セッション情報の保存（再現性確認用：任意）
# ──────────────────────────────────────────────────────────────
sink(file.path(plots_base, "sessionInfo.txt"))
sessionInfo()
sink()
