#!/usr/bin/env Rscript
# ------------------------------------------------------------
# ApplyCelltypeLabels.R
#   1. cluster ↔ cell_type 対応表 (CSV) を読み込み
#   2. Seurat オブジェクトに追加
#   3. UMAP 可視化を保存
#   4. Seurat オブジェクトを保存
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

# ---------- ユーザー設定 --------------------------------------
# 1) 入力ファイル
csv_mapping      <- "Cluster2Celltype.csv"          # <- テンプレートを編集して保存
seurat_rds_in    <- "R_output/seurat_object_afterQC.rds"

# 2) 出力ファイル・フォルダ
plots_dir        <- "R_output/Plots"
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
umap_file        <- file.path(plots_dir, "UMAP_by_Celltype.jpeg")
seurat_rds_out   <- "R_output/seurat_object_withCelltype.rds"

# ---------- 1. Seurat オブジェクト読み込み --------------------
message("Loading Seurat object: ", seurat_rds_in)
seurat_object <- readRDS(seurat_rds_in)

# ---------- 2. CSV を読み込み & 整形 --------------------------
mapping_tbl <- read_csv(csv_mapping,
                        show_col_types = FALSE) %>%
  mutate(cluster = as.character(cluster))            # Idents は文字列が安全

# チェック: 未定義クラスターがないか
clusters_in_obj <- levels(Idents(seurat_object))
missing <- setdiff(clusters_in_obj, mapping_tbl$cluster)
if (length(missing) > 0) {
  stop("以下のクラスター番号が CSV に見当たりません: ",
       paste(missing, collapse = ", "))
}

# ---------- 3. メタデータ追加 & Idents を cell_type に変更 ----
#   - cluster → cell_type をベクトルに変換
cl2ct <- setNames(mapping_tbl$cell_type, mapping_tbl$cluster)

# メタデータ列を追加
seurat_object$cell_type <- cl2ct[as.character(Idents(seurat_object))]

# Idents も cell_type に変更（任意）
Idents(seurat_object) <- seurat_object$cell_type

# ---------- 4. UMAP プロット保存 ------------------------------
p <- DimPlot(
  seurat_object,
  reduction = "umap",
  group.by  = "cell_type",
  label     = TRUE,
  repel     = TRUE
) + ggtitle("UMAP: cell_type")

ggsave(
  filename = umap_file,
  plot     = p,
  width    = 8,
  height   = 6,
  dpi      = 300
)
message("UMAP saved to: ", umap_file)


# ──────────────────────────────────────────────────────────────
# File: export_seurat_structure.R
# 目的 : Seurat オブジェクトの内部構造をテキストで出力する
# 使い方: Rscript export_seurat_structure.R /path/to/seurat.rds output.txt
# ──────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(Seurat)        # Seurat ≥ 4.3.0
})

# ------------- 引数処理 --------------------------------------------------------
out_txt    <- "seurat_object.txt"


# ------------- 構造をまとめてテキストへ ----------------------------------------
utils::capture.output(
  {
    cat("======== High-level summary ========\n")
    print(seurat_object)                       # Showメソッド
    
    cat("\n======== slotNames ========\n")
    print(slotNames(seurat_object))
    
    cat("\n======== Assays ========\n")
    print(Assays(seurat_object))
    
    cat("\n======== Dimensional reductions ========\n")
    print(names(seurat_object@reductions))
    
    cat("\n======== Graphs (neighbor graphs etc.) ========\n")
    print(names(seurat_object@graphs))
    
    cat("\n======== Misc slot names ========\n")
    print(names(seurat_object@misc))
    
    cat("\n======== Metadata columns (colnames(seurat_obj@meta.data)) ========\n")
    print(colnames(seurat_object@meta.data))
    
    cat("\n======== str(seurat_obj, max.level = 2) ========\n")
    str(seurat_object, max.level = 3)          # ネストが深いので level を抑える
  },
  file = out_txt, append = FALSE, split = FALSE
)

message("✓ Export finished: ", normalizePath(out_txt))

# ---------- 5. Seurat オブジェクト保存 ------------------------
saveRDS(seurat_object, seurat_rds_out)
message("Updated Seurat object saved to: ", seurat_rds_out)


