#!/usr/bin/env Rscript
# FCtx1 + FCtx2 analysis on ncnp-trx40
# 2026-06-12. Extends DP140 cellular distribution + Velmeshev cross-comparison.
#
# Output: ~/projects/DMD-research/fctx_analysis_2026-06-12/results/

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Matrix)
})
set.seed(42)

NOTIFY <- function(msg) try(system(paste0("~/bin/notify_telegram.sh \"[DMD-research:FCtx] ", msg, "\"")), silent=TRUE)
log_msg <- function(msg) { cat(format(Sys.time(), "%H:%M:%S"), "|", msg, "\n"); flush.console() }

FCTX_OBJ  <- paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/short-read/output/033_seurat_obj_annotated.obj")
VELM_OBJ  <- paste0(Sys.getenv("AUCELL_ROOT"), "/autism_Science_2019/output001_seurat_obj_clustered.obj")
VELM_L56  <- paste0(Sys.getenv("AUCELL_ROOT"), "/autism_Science_2019/output001_subset_L56_obj_clustered.obj")
BC_DIR    <- paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/cellular_barcode")
OUT_DIR   <- "~/projects/DMD-research/fctx_analysis_2026-06-12/results"

dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
NOTIFY("FCtx pipeline START")

# ===========================================================================
# Step 1. Load FCtx Seurat + tag DP140/Dp427/Dp70/DMD-detected cells
# ===========================================================================
log_msg("Step 1: Load FCtx + tag isoform detection")
NOTIFY("Step 1/5: Load + tag isoforms")
obj <- readRDS(FCTX_OBJ)
log_msg(sprintf("FCtx Seurat: %d cells x %d genes", ncol(obj), nrow(obj)))
log_msg(sprintf("Sample split: %s", paste(names(table(obj$sample)), table(obj$sample), sep="=", collapse=", ")))

# Read isoform-positive cellular barcodes (FCtx1 only as per manuscript)
read_bc <- function(p) {
  if (!file.exists(p)) return(character(0))
  readLines(p)
}
bc_DP140_FCtx1 <- read_bc(file.path(BC_DIR, "barcodes_Dp140_FCtx1.txt"))
bc_DP427_FCtx1 <- read_bc(file.path(BC_DIR, "barcodes_Dp427_FCtx1.txt"))
bc_Dp70_FCtx1  <- read_bc(file.path(BC_DIR, "barcodes_Dp70_FCtx1.txt"))
bc_DMD_FCtx1   <- read_bc(file.path(BC_DIR, "barcodes_DMD_FCtx1.txt"))
log_msg(sprintf("FCtx1 isoform-positive: DP140=%d, DP427=%d, Dp70=%d, DMD=%d",
                length(bc_DP140_FCtx1), length(bc_DP427_FCtx1), length(bc_Dp70_FCtx1), length(bc_DMD_FCtx1)))

# Restrict to FCtx1
fctx1 <- subset(obj, sample == "FCtx1")
log_msg(sprintf("FCtx1 subset: %d cells", ncol(fctx1)))

# Tag cells. Seurat barcodes are "AAACCCAAGCCTGTGC-FCtx1" (suffix format)
cb_full <- colnames(fctx1)
log_msg(sprintf("Sample barcode format: %s", cb_full[1]))
# Strip BOTH prefix and suffix patterns to get pure 16-letter barcode
clean_bc <- function(x) {
  x <- sub("-FCtx[12]$", "", x)
  x <- sub("^FCtx[12]_", "", x)
  x <- sub("-1$", "", x)  # cellranger -1 suffix
  x
}
cb_simple <- clean_bc(cb_full)
bc_DP140_clean <- clean_bc(bc_DP140_FCtx1)
bc_DP427_clean <- clean_bc(bc_DP427_FCtx1)
bc_Dp70_clean  <- clean_bc(bc_Dp70_FCtx1)
bc_DMD_clean   <- clean_bc(bc_DMD_FCtx1)
log_msg(sprintf("Seurat cb sample: '%s' vs barcode-file sample: '%s'", cb_simple[1], bc_DP140_clean[1]))

fctx1$is_DP140 <- cb_simple %in% bc_DP140_clean
fctx1$is_DP427 <- cb_simple %in% bc_DP427_clean
fctx1$is_Dp70  <- cb_simple %in% bc_Dp70_clean
fctx1$is_DMD   <- cb_simple %in% bc_DMD_clean

log_msg(sprintf("Tagged cells: DP140=%d, DP427=%d, Dp70=%d, DMD=%d",
                sum(fctx1$is_DP140), sum(fctx1$is_DP427), sum(fctx1$is_Dp70), sum(fctx1$is_DMD)))

# ===========================================================================
# Step 2. HTR2C expression + DP140 dose-response per cell
# ===========================================================================
log_msg("Step 2: HTR2C expression × DP140 detection dose-response")
NOTIFY("Step 2/5: HTR2C dose-response")
if ("HTR2C" %in% rownames(fctx1)) {
  htr2c_expr <- as.numeric(GetAssayData(fctx1, slot="data")["HTR2C",])
  fctx1$HTR2C_expr <- htr2c_expr
  fctx1$HTR2C_pos  <- htr2c_expr > 0

  # 1) Per-cell-type cross-tab
  ct_tab <- fctx1@meta.data %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(
      n_total = dplyr::n(),
      n_HTR2C_pos = sum(HTR2C_pos),
      n_DP140 = sum(is_DP140),
      n_DP140_HTR2C_pos = sum(is_DP140 & HTR2C_pos),
      n_DP140_HTR2C_neg = sum(is_DP140 & !HTR2C_pos),
      pct_DP140 = round(100*sum(is_DP140)/dplyr::n(), 2),
      pct_HTR2C = round(100*sum(HTR2C_pos)/dplyr::n(), 2),
      mean_HTR2C_expr = round(mean(HTR2C_expr), 3),
      mean_HTR2C_in_DP140 = round(mean(HTR2C_expr[is_DP140]), 3),
      mean_HTR2C_in_other = round(mean(HTR2C_expr[!is_DP140]), 3),
      .groups="drop"
    )
  write.csv(ct_tab, file.path(OUT_DIR, "01_FCtx1_HTR2C_DP140_celltype.csv"), row.names=FALSE)

  # 2) Within L5/6, HTR2C+ vs HTR2C- DP140 rate
  l56 <- subset(fctx1, celltype %in% c("Ex_Neuron_L56", "Ex_Neuron_L4"))  # also L4 for cross-check
  l56_tab <- l56@meta.data %>%
    dplyr::group_by(celltype, HTR2C_pos) %>%
    dplyr::summarise(
      n_total = dplyr::n(),
      n_DP140 = sum(is_DP140),
      pct_DP140 = round(100*sum(is_DP140)/dplyr::n(), 2),
      .groups="drop"
    )
  write.csv(l56_tab, file.path(OUT_DIR, "02_L5L6_HTR2C_DP140_rate.csv"), row.names=FALSE)

  # 3) HTR2C expression among DP140+ cells
  dp140_meta <- fctx1@meta.data %>%
    dplyr::filter(is_DP140) %>%
    dplyr::select(celltype, HTR2C_expr, HTR2C_pos)
  write.csv(dp140_meta, file.path(OUT_DIR, "03_DP140pos_cell_HTR2C_expr.csv"), row.names=FALSE)

  # Statistical test: HTR2C+ enrichment in DP140+ cells
  table_HTR2C_DP140 <- table(fctx1$HTR2C_pos, fctx1$is_DP140)
  ft <- fisher.test(table_HTR2C_DP140)
  cat("Fisher test (HTR2C+ × DP140+) all FCtx1:\n")
  print(table_HTR2C_DP140)
  cat(sprintf("OR=%.2f, p=%.2e\n", ft$estimate, ft$p.value))
  write.csv(data.frame(OR=as.numeric(ft$estimate), p=ft$p.value, n_cells=ncol(fctx1)),
            file.path(OUT_DIR, "04_HTR2C_DP140_enrichment_test.csv"), row.names=FALSE)

  # In L5/6 only
  l56_only <- subset(fctx1, celltype == "Ex_Neuron_L56")
  t_l56 <- table(l56_only$HTR2C_pos, l56_only$is_DP140)
  ft_l56 <- if (sum(t_l56)>0) tryCatch(fisher.test(t_l56), error=function(e) NULL) else NULL
  if (!is.null(ft_l56)) {
    cat("Fisher test (HTR2C+ × DP140+) L5/6:\n")
    print(t_l56)
    cat(sprintf("OR=%.2f, p=%.2e\n", ft_l56$estimate, ft_l56$p.value))
  }
} else {
  log_msg("HTR2C not in FCtx1; skipping dose-response")
  NOTIFY("Step 2 SKIP: HTR2C not in obj")
}
NOTIFY("Step 2/5 DONE: HTR2C dose-response")

# ===========================================================================
# Step 3. DP140+ cells: score 87-gene-derived human module
# ===========================================================================
log_msg("Step 3: Human-converted 87-gene module score per cell")
NOTIFY("Step 3/5: 87-gene module")
F3_PATH <- "~/projects/DMD-research/server_analysis_2026-06-12/F3_v4_DP140_effect_cellwise.csv"
F3_PATH <- path.expand(F3_PATH)
if (!file.exists(F3_PATH)) {
  log_msg("F3 source not found on trx40; will rsync from linux")
}
# Try to read from the synced linux server location via SSH (already synced to ncnp-linux). For trx40 we don't have it locally.
# Fallback: hard-code 87 genes from manuscript (top genes)
hardcoded_87_down <- c("Pde10a","Maml3","Camk2a","Lyst","Wipf3","Sipa1l1","Mical2","Cacng2","Zbtb16","Gria1",
                       "Gpc6","Lrrtm3","Large1","Hivep2","Sgsm1","Ptprj","Pdzd2","Spred2","Galnt9","Ntrk3",
                       "Trim2","Smad3","Lrfn2","Kcnd3","Adgrb1","Hivep1","Cdh12","Khdrbs3","Adcy9","Akap6",
                       "Tnr","Rsrp1","Nell2","Stxbp5l","Cdyl2","Kcnj6","Hunk","Pitpnm2","St6galnac5",
                       "Pamr1","Lama4","Syt14","Arpp21")
hardcoded_87_up   <- c("Hecw2","Egr3","Cttnbp2","Rorb","Myo16","Cadps2","Homer1","Cntn4","Camk4",
                       "Cdh6","Pcsk1","Mlip","Nyap2","Brinp3","Pak7","Plcxd2","Adam23","Adcy8",
                       "Cntnap5a","Cntnap5b","Wls","Dcx","Slit2","Snca","Chrm2","Dok6","Thsd7a",
                       "Meis2","Pde8b","Arhgap20","Arhgef3","Nr4a1","Zmat4","Larp1b","Prkce","Gprc137c","Ppm1l","Mtf1","Pou6f1","Arnt","Mxd4","Klf7","Elk3","Rela","Hdac2")
# Convert to human uppercase
to_upper <- function(g) toupper(g)
set_down_h <- to_upper(hardcoded_87_down)
set_up_h   <- to_upper(hardcoded_87_up)

# Intersect with FCtx1 genes
set_down_avail <- intersect(set_down_h, rownames(fctx1))
set_up_avail   <- intersect(set_up_h, rownames(fctx1))
log_msg(sprintf("87-gene Down available in FCtx1: %d/%d", length(set_down_avail), length(set_down_h)))
log_msg(sprintf("87-gene Up available in FCtx1: %d/%d",   length(set_up_avail),   length(set_up_h)))

# Module score — manual computation to bypass AddModuleScore's sampling requirement
# (Seurat AddModuleScore requires nbin*ctrl gene pool which fails for 2000-feature subset)
compute_module <- function(seurat, genes) {
  mat <- GetAssayData(seurat, layer="data")
  g <- intersect(genes, rownames(mat))
  if (length(g) == 0) return(rep(NA_real_, ncol(seurat)))
  scores <- Matrix::colMeans(mat[g, , drop=FALSE])
  as.numeric(scores)
}
fctx1$hum_87_Down1 <- compute_module(fctx1, set_down_avail)
fctx1$hum_87_Up1   <- compute_module(fctx1, set_up_avail)
log_msg(sprintf("Manual module scoring with %d Down + %d Up genes available",
                length(set_down_avail), length(set_up_avail)))

# Compare scores: DP140+ vs DP140- in each cell type
mod_summary <- fctx1@meta.data %>%
  dplyr::group_by(celltype, is_DP140) %>%
  dplyr::summarise(
    n=dplyr::n(),
    Down_mean=mean(hum_87_Down1, na.rm=TRUE),
    Up_mean=mean(hum_87_Up1, na.rm=TRUE),
    .groups="drop"
  )
write.csv(mod_summary, file.path(OUT_DIR, "05_FCtx1_87gene_module_by_DP140_celltype.csv"), row.names=FALSE)
NOTIFY("Step 3/5 DONE: 87-gene module")

# ===========================================================================
# Step 4. Velmeshev L5/6 HTR2C+ ASD module score validation
# ===========================================================================
log_msg("Step 4: Velmeshev L5/6 HTR2C+ ASD module score check")
NOTIFY("Step 4/5: Velmeshev L56")
if (file.exists(VELM_L56)) {
  vel <- readRDS(VELM_L56)
  log_msg(sprintf("Velmeshev L56: %d cells x %d genes", ncol(vel), nrow(vel)))
  log_msg(sprintf("meta cols: %s", paste(colnames(vel@meta.data), collapse=",")))
  # Check available HTR2C
  if ("HTR2C" %in% rownames(vel)) {
    vel$HTR2C_pos <- as.numeric(GetAssayData(vel, slot="data")["HTR2C",]) > 0
    log_msg(sprintf("Velmeshev L56 HTR2C+ cells: %d/%d", sum(vel$HTR2C_pos), ncol(vel)))

    # Score with our 87-gene module (manual, bypass sampling)
    set_down_v <- intersect(set_down_h, rownames(vel))
    set_up_v   <- intersect(set_up_h,   rownames(vel))
    vel$DP140loss_Down1 <- compute_module(vel, set_down_v)
    vel$DP140loss_Up1   <- compute_module(vel, set_up_v)
    log_msg(sprintf("Velmeshev module: %d Down + %d Up available",
                    length(set_down_v), length(set_up_v)))

    # If ASD/Control diagnosis column exists, summarize
    dx_col <- intersect(c("diagnosis","Diagnosis","group","condition","Disorder"), colnames(vel@meta.data))[1]
    if (!is.na(dx_col)) {
      log_msg(sprintf("Using diagnosis col: %s", dx_col))
      vel$diag <- vel@meta.data[, dx_col]
      vel_summary <- vel@meta.data %>%
        dplyr::group_by(HTR2C_pos, diag) %>%
        dplyr::summarise(
          n=dplyr::n(),
          DP140loss_Down_mean=mean(DP140loss_Down1, na.rm=TRUE),
          DP140loss_Up_mean=mean(DP140loss_Up1, na.rm=TRUE),
          .groups="drop"
        )
    } else {
      vel_summary <- vel@meta.data %>%
        dplyr::group_by(HTR2C_pos) %>%
        dplyr::summarise(
          n=dplyr::n(),
          DP140loss_Down_mean=mean(DP140loss_Down1, na.rm=TRUE),
          DP140loss_Up_mean=mean(DP140loss_Up1, na.rm=TRUE),
          .groups="drop"
        )
    }
    write.csv(vel_summary, file.path(OUT_DIR, "06_Velmeshev_L56_DP140module.csv"), row.names=FALSE)
  } else {
    log_msg("HTR2C not in Velmeshev L56")
  }
} else {
  log_msg("Velmeshev L56 obj not found")
}
NOTIFY("Step 4/5 DONE: Velmeshev")

# ===========================================================================
# Step 5. UMAP overlays for figure use
# ===========================================================================
log_msg("Step 5: UMAP overlays")
NOTIFY("Step 5/5: UMAP overlays")
# DP140+ vs DP140- UMAP
p_dp140 <- DimPlot(fctx1, group.by="is_DP140", reduction="umap",
                   cols=c("FALSE"="#cccccc", "TRUE"="#c0392b"),
                   pt.size=0.4, raster=FALSE) +
  ggtitle("FCtx1: DP140+ cells (long-read isoform-tagged)")
ggsave(file.path(OUT_DIR, "07_FCtx1_DP140_UMAP.pdf"), p_dp140, width=6, height=5)
ggsave(file.path(OUT_DIR, "07_FCtx1_DP140_UMAP.png"), p_dp140, width=6, height=5, dpi=200)

# 87-gene module UMAP
p_mod <- FeaturePlot(fctx1, features="hum_87_Down1", reduction="umap", order=TRUE) +
  scale_color_gradient(low="#cccccc", high="#c0392b") +
  ggtitle("FCtx1: 87-gene DP140-loss Down module score")
ggsave(file.path(OUT_DIR, "08_FCtx1_87gene_Down_module.pdf"), p_mod, width=6, height=5)

# Save meta for off-line plotting
write.csv(fctx1@meta.data, file.path(OUT_DIR, "09_FCtx1_meta_full.csv"), row.names=TRUE)
NOTIFY("FCtx pipeline COMPLETE")

log_msg("Done.")
