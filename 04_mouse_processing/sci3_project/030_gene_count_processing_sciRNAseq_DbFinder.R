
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

library(Seurat)
library(Matrix)
library(tidyverse)
library(data.table)
library(gridExtra)
library(loomR)
library(Matrix.utils)
library(SeuratDisk)
library(harmony)

combine_exon_intron <- function (df_gene, gene_count) 
{
  gene_count_exon = gene_count[df_gene$exon_intron == "exon", 
  ]
  gene_count_intron = gene_count[df_gene$exon_intron == "intron", 
  ]
  if (nrow(gene_count_exon) == nrow(gene_count_intron)) {
    gene_count_combine = gene_count_exon + gene_count_intron
  }
  else {
    gene_count_combine = gene_count_exon[-nrow(gene_count_exon), 
    ] + gene_count_intron
    gene_count_combine = rbind(gene_count_combine, gene_count_exon[nrow(gene_count_exon), 
    ])
  }
  return(gene_count_combine)
}

sciRNAseq_gene_count_summary <- function (gene_count_folder) {
  gene_matrix = paste(gene_count_folder, "/count.MM", sep = "")
  df_gene = paste(gene_count_folder, "/gene_name_annotate.txt", 
                  sep = "")
  df_cell = paste(gene_count_folder, "/cell_annotate.txt", 
                  sep = "")
  df_report = paste(gene_count_folder, "/report.MM", sep = "")
  report_annotate = paste(gene_count_folder, "/report_annotate.txt", 
                          sep = "")
  df_gene = read.csv(df_gene, header = F)
  df_cell = read.csv(df_cell, header = F)
  gene_matrix = read.csv(gene_matrix, header = F)
  colnames(df_gene) = c("gene_id", "gene_type", "exon_intron", 
                        "gene_name", "index")
  colnames(df_cell) = c("sample", "index")
  rownames(df_gene) = df_gene$gene_id
  rownames(df_cell) = df_cell$cell_name
  gene_count = sparseMatrix(i = gene_matrix$V1, j = gene_matrix$V2, 
                            x = gene_matrix$V3)
  df_gene = df_gene[1:nrow(gene_count), ]
  rownames(gene_count) = df_gene$gene_id
  colnames(gene_count) = df_cell$cell_name
  gene_count = combine_exon_intron(df_gene, gene_count)
  df_gene = df_gene %>% filter(exon_intron == "exon")
  reportMM = read.csv(df_report, header = F)
  df_report = sparseMatrix(i = reportMM$V1, j = reportMM$V2, 
                           x = reportMM$V3)
  df_report = as.matrix(t(df_report))
  df_report_annotate = read.csv(report_annotate, header = F)
  colnames(df_report) = df_report_annotate$V2
  df_report = data.frame(df_report)
  df_report["index"] = as.numeric(rownames(df_report))
  df_cell_combine = inner_join(df_cell, df_report, by = "index")
  df_cell_combine["all_exon"] = df_cell_combine$X.Perfect.intersect.exon.match + 
    df_cell_combine$X.Nearest.intersect.exon.match + df_cell_combine$X.Perfect.combine.exon.match + 
    df_cell_combine$X.Nearest.combine.exon.match
  df_cell_combine["all_intron"] = df_cell_combine$X.Perfect.intersect.gene.match + 
    df_cell_combine$X.Nearest.intersect.gene.match + df_cell_combine$X.Perfect.combine.gene.match + 
    df_cell_combine$X.Nearest.combine.gene.match
  df_cell_combine["all_reads"] = df_cell_combine$all_exon + 
    df_cell_combine$all_intron + df_cell_combine$X.No.match
  df_cell_combine["unmatched_rate"] = df_cell_combine$X.No.match/df_cell_combine$all_reads
  df_cell = df_cell_combine %>% select(sample, unmatched_rate)
  df_cell$UMI_count = df_cell_combine$all_exon + df_cell_combine$all_intron
  df_gene = df_gene %>% select(gene_id, gene_type, gene_name)
  return(list(df_cell, df_gene, gene_count))
}

gene_count_folder = paste0(report_folder, "/human_mouse_gene_count/")

# --- cell_annotate 読み込みを堅牢化（2～3列どちらでも対応） ---
df_cell_path = paste(gene_count_folder, "/cell_annotate.txt", sep = "")
df_cell = read.csv(df_cell_path, header = FALSE, stringsAsFactors = FALSE)

if (ncol(df_cell) == 3) {
  colnames(df_cell) = c("cell_name", "sample", "index")
} else if (ncol(df_cell) == 2) {
  # 2列の場合は cell_name / index とみなし、sample は NA にする
  colnames(df_cell) = c("cell_name", "index")
  df_cell$sample <- NA_character_
  df_cell = df_cell[, c("cell_name","sample","index")]
} else {
  stop("cell_annotate.txt は 2 または 3 列を想定しています。")
}

# 0始まりなら1始まりに補正
if (min(df_cell$index, na.rm = TRUE) == 0) df_cell$index <- df_cell$index + 1
result = sciRNAseq_gene_count_summary(paste0(report_folder, "/human_mouse_gene_count/"))
df_cell = result[[1]]
df_gene = result[[2]]
gene_count = result[[3]]
# In R environment
write.csv(df_cell, file = paste0(seurat_output_folder,"df_cell.csv"), row.names = FALSE)
write.csv(df_gene, file = paste0(seurat_output_folder,"df_gene.csv"), row.names = FALSE)
writeMM(gene_count, file = paste0(seurat_output_folder,"gene_count.mtx"))  # For sparse matrix

save(df_cell, df_gene, gene_count, file = paste0(output_folder, "/sci_summary.RData"))


#################################################
load(file = paste0(output_folder, "/sci_summary.RData"))

# Make sure gene_count has column and row names
colnames(gene_count) <- df_cell$sample            # セル名として df_cell$sample を付与
rownames(gene_count) <- df_gene$gene_name         # 遺伝子名として df_gene$gene_name を付与
rownames(df_cell) <- df_cell$sample

# Check the alignment
all(colnames(gene_count) %in% df_cell$sample)
all(rownames(gene_count) %in% df_gene$gene_name)

# 重複遺伝子名の数を確認
sum(duplicated(df_gene$gene_name))

# 重複している遺伝子名を抽出
duplicated_genes <- df_gene$gene_name[duplicated(df_gene$gene_name)]
# 重複遺伝子名の詳細を確認（gene_type 等）
duplicated_gene_details <- df_gene[df_gene$gene_name %in% duplicated_genes, ]
print(duplicated_gene_details)

# aggregate.Matrix で同じ遺伝子名をまとめる
aggregated_counts_sparse <- aggregate.Matrix(
  x = gene_count,                      # 元のスパース行列
  groupings = rownames(gene_count),    # 行のラベル(=遺伝子名)で集計
  fun = "sum"
)

# このまま Seurat オブジェクトを作成
seurat_object <- CreateSeuratObject(
  counts = aggregated_counts_sparse,
  project = "sciRNA_NAD_KO",
  assay = "RNA"
)

# 確認
print(seurat_object)

# ---- protein_coding のみをサブセット ----
# df_gene_protein_coding を抽出
df_gene_protein_coding <- df_gene[df_gene$gene_type == "protein_coding", ]
# protein_coding に該当する遺伝子名のみ残す
# aggregated_counts_sparse の rowname と df_gene_protein_coding$gene_name が対応
seurat_object <- subset(seurat_object, features = df_gene_protein_coding$gene_name)

# ---- Sample_sheet.csv からメタデータを付与 ----
sample_sheet <- read.csv("Sample_sheet.csv")

# Seuratオブジェクトの colnames（=細胞名）から末尾10文字を抽出して Index としてマッチさせる例
cell_indices <- substr(colnames(seurat_object), 
                       nchar(colnames(seurat_object)) - 9, 
                       nchar(colnames(seurat_object))
)

# 追加するメタデータを準備
metadata_to_add <- data.frame(Cell_Name = colnames(seurat_object),
                              Index = cell_indices)

# left_join で sample_sheet を照合
metadata_to_add <- metadata_to_add %>%
  left_join(sample_sheet, by = c("Index" = "Index"))

# もし Sample が NA (= 未マッチ) のセルがあれば警告
non_matched_cells <- which(is.na(metadata_to_add$Sample))
if(length(non_matched_cells) > 0) {
  warning(paste0("There are cells that didn’t match with the sample sheet. ",
                 "The number of unmatched cell(s) is ", 
                 length(non_matched_cells), ".")
  )
}

# Seurat オブジェクトにメタデータを追加
# Well_Position, Index, Sample, Condition など
seurat_object[["Well"]] <- metadata_to_add$Well_Position
seurat_object[["Index"]] <- metadata_to_add$Index
seurat_object[["Sample"]] <- metadata_to_add$Sample
seurat_object[["Condition"]] <- metadata_to_add$Condition
seurat_object[["Region"]] <- metadata_to_add$Region

# Condition が NA の細胞は取り除く
seurat_object <- subset(seurat_object, subset = Condition != "NA")

# 最終的な Seurat オブジェクトの確認
seurat_object

# 保存
saveRDS(seurat_object, file = paste0(R_output, "/seurat_object_original.rds"))

# R で実行
# SeuratDiskパッケージを使う (まだなら install.packages("SeuratDisk") )
library(Seurat)
library(SeuratDisk)

# 例: Seuratオブジェクトとして seurat_object を想定
#     これを H5Seurat フォーマットに保存
#SaveH5Seurat(seurat_object, filename = "mydata.h5Seurat", overwrite = TRUE)

# H5Seurat -> h5ad への変換
#Convert("mydata.h5Seurat", dest = "h5ad", overwrite = TRUE)
# これで "mydata.h5ad" が作成される





# 1. ミトコンドリア＆リボソーム遺伝子の割合を計算 --------------------------------
# マウス遺伝子では、通常ミトコンドリア遺伝子は "^mt-", リボソーム遺伝子は "^Rpl" "^Rps" 等
seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, pattern = "^mt-")
seurat_object[["percent.ribo"]] <- PercentageFeatureSet(seurat_object, pattern = "^Rpl|^Rps")

# 2. ヴァイオリンプロットなどで QC 指標を可視化 ---------------------------------
VlnPlot(seurat_object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"), ncol = 4)

# 3. 細胞フィルタリングの例 ----------------------------------------------------
#   - nFeature_RNA が 200〜5000 の範囲
#   - ミトコンドリア遺伝子割合 < 5%
# 実際には snRNA-seq の場合やライブラリ特性で閾値は変更してください
seurat_object <- subset(
  seurat_object,
  subset = nFeature_RNA > 200 & nFeature_RNA < 10000 & percent.mt < 5
)

# 4. 正規化・可変遺伝子の選択・スケーリング ------------------------------------
seurat_object <- NormalizeData(seurat_object)  # デフォルトは "LogNormalize"
seurat_object <- FindVariableFeatures(seurat_object, selection.method = "vst", nfeatures = 2000)
seurat_object <- ScaleData(seurat_object)

# 5. PCA 計算 & エルボープロット ---------------------------------------------
seurat_object <- RunPCA(seurat_object, npcs = 150)
ElbowPlot(seurat_object, ndims = 150)  
# この図を見ながら、何次元目まで使うか検討（例: 10〜20PC など）



# ──────────────────────────────────────────────────────────────
# すでにここまで実行済み:
#   ・NormalizeData
#   ・FindVariableFeatures
#   ・ScaleData
#   ・RunPCA (npcs = 100 など)
# ──────────────────────────────────────────────────────────────

seurat_object <- RunHarmony(
  object         = seurat_object,
  group.by.vars  = "Sample",
  reduction.use      = "pca",
  dims.use       = 1:50,      # or however many PCs you really want
  theta          = NULL       # default is fine; raise if residual batch remains
)

## --- ② 粗いクラスタリングで seurat_clusters を付与 ---
seurat_object <- FindNeighbors(seurat_object, reduction = "harmony",dims = 1:50)
seurat_object <- FindClusters(seurat_object,
                              resolution = 1,   # ざっくりで OK
                              verbose = FALSE)
library(DoubletFinder)

## --- ① パラメータ探索 (pK) ---
sweep.res      <- paramSweep_v3(seurat_object, PCs = 1:50, sct = FALSE)
sweep.stats    <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn          <- find.pK(sweep.stats)                # BCmetric が最大の pK を採用
optimal_pK     <- bcmvn$pK[ which.max(bcmvn$BCmetric) ] |> as.numeric()

## --- ② 想定ダブレット数 (nExp) を計算 ---
# 目安: 10x Genomics droplet → 全セルの ~7.5％、Smart-seq などプレート法なら ~1–2％
expected_rate  <- 0.01
nExp           <- round(expected_rate * ncol(seurat_object))

# ホモタイプ補正 (同じクラスタ由来ダブレットを補正; オプション)
homotypic.prop <- modelHomotypic(seurat_object$seurat_clusters)
nExp.adj       <- round(nExp * (1 - homotypic.prop))

## --- ③ DoubletFinder を実行 ---
seurat_object <- doubletFinder_v3(
  seurat_object,
  PCs        = 1:50,         # PCA と合わせる
  pN         = 0.25,         # デフォルト
  pK         = optimal_pK,   # 上で求めた値
  nExp       = nExp.adj,     # 補正済み想定ダブレット数
  reuse.pANN = FALSE,
  sct        = FALSE
)

# DoubletFinder の列名を固定名に付け替え
dbl_col <- grep("^DF.classifications", colnames(seurat_object@meta.data), value = TRUE)[1]
seurat_object$DF_class <- seurat_object@meta.data[[dbl_col]]

# Singlet のみ抽出
seurat_object <- subset(seurat_object, subset = DF_class == "Singlet")




## --------  Batch-correction with Harmony  --------
#   - group.by.vars = "Sample"   … use the Sample column you already added
#   - theta           : how strongly to force mixing (larger = more aggressive);
#                      start with default (2–3) and tweak if needed.
#   - dims.use        : tell Harmony how many PCs to correct (use all PCs you plan to keep)

seurat_object <- RunHarmony(
  object         = seurat_object,
  group.by.vars  = "Sample",
  reduction.use      = "pca",
  dims.use       = 1:50,      # or however many PCs you really want
  theta          = NULL       # default is fine; raise if residual batch remains
)



# 6. 近傍探索 & クラスタリング ------------------------------------------------
#   - dims: PCA の上位 10次元を例示
#   - resolution: 0.5 は一例、細かいクラスター分けをしたい場合は上げる
seurat_object <- FindNeighbors(
  seurat_object,
  reduction = "harmony",
  dims      = 1:50
)

seurat_object <- FindClusters(
  seurat_object,
  resolution = 1.5               # tweak as before
)
# 7. UMAP による次元圧縮 ------------------------------------------------------
seurat_object <- RunUMAP(
  seurat_object,
  reduction = "harmony",
  dims      = 1:50, min.dist = 1
)

# 8. UMAP 可視化 -------------------------------------------------------------
plot_dir <- file.path(R_output, "Plots")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# メタデータ（例: Condition）ごとに色分け
p_condition <- DimPlot(seurat_object, reduction = "umap", group.by = "Condition")
p_condition
ggsave(
  filename = file.path(plot_dir, "UMAP_byCondition.png"),
  plot     = p_condition,
  width    = 6,       # inch
  height   = 5,
  dpi      = 300
)

p_sample <- DimPlot(seurat_object, reduction = "umap", group.by = "Sample")
p_sample
ggsave(
  filename = file.path(plot_dir, "UMAP_bySample.png"),
  plot     = p_sample,
  width    = 6,       # inch
  height   = 5,
  dpi      = 300
)

# クラスタIDごとに色分け
p_ident <- DimPlot(seurat_object, reduction = "umap", label = TRUE, group.by = "ident")
p_ident
ggsave(
  filename = file.path(plot_dir, "UMAP_byident.png"),
  plot     = p_ident,
  width    = 6,       # inch
  height   = 5,
  dpi      = 300
)
# 9. 結果の保存 --------------------------------------------------------------
# RDS 形式で Seurat オブジェクトを保存
saveRDS(seurat_object, file = paste0(R_output, "/seurat_object_afterQC.rds"))


