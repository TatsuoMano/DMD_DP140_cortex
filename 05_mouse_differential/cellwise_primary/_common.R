# Shared helpers for the 2026-09-29 cell-wise primary analyses (sourced by sv1-sv5).
# Server: ncnp-linux. Project dir below; nothing is written to /tmp.
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
PROJ <- path.expand("~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary")
RES  <- file.path(PROJ, "results")
OBJ  <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
CANON <- file.path(PROJ, "F3_v5_DP140_effect_136.csv")  # copy of Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
logm <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", sprintf(...), "\n"); flush.console() }
notify <- function(msg, error = FALSE) {
  h <- as.integer(format(Sys.time(), "%H", tz = "Asia/Tokyo"))
  if (!error && (h >= 23 || h < 6)) { logm("notify suppressed (night): %s", msg); return(invisible()) }
  try(system(sprintf("~/bin/notify_telegram.sh \"[DMD-research] cell-wise primary %s\"", msg)), silent = TRUE)
}
canon136 <- function() {
  f <- read.csv(CANON, stringsAsFactors = FALSE)
  f <- f[f$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up"), ]
  stopifnot(sum(f$dp140_effect == "DP140_loss_Down") == 113, sum(f$dp140_effect == "DP140_loss_Up") == 23)
  f
}
# 136 definition (D1): Wilcoxon, Bonferroni (Seurat, n = all 21,823 features) p_val_adj < 0.05,
# |avg_log2FC| > 0.25, max(pct.1, pct.2) >= 0.1. ident.1 = mdx23, ident.2 = mdx52, so
# avg_log2FC > 0 = higher in mdx23 = lower in mdx52 = DP140_loss_Down.
apply_def <- function(d) {
  sig <- d$p_val_adj < 0.05 & abs(d$avg_log2FC) > 0.25 & pmax(d$pct.1, d$pct.2) >= 0.1
  ifelse(sig & d$avg_log2FC > 0, "DP140_loss_Down", ifelse(sig & d$avg_log2FC < 0, "DP140_loss_Up", "NS"))
}
run_fm <- function(seu, id1, id2, min.pct = 0, logfc = 0) {
  Idents(seu) <- "Condition"
  d <- FindMarkers(seu, ident.1 = id1, ident.2 = id2, test.use = "wilcox",
                   min.pct = min.pct, logfc.threshold = logfc, verbose = FALSE)
  d$gene <- rownames(d)
  d$ident.1 <- id1; d$ident.2 <- id2
  d$n_ident.1 <- sum(seu$Condition == id1); d$n_ident.2 <- sum(seu$Condition == id2)
  d[, c("gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "ident.1", "ident.2", "n_ident.1", "n_ident.2")]
}
# Signed rank: sign(avg_log2FC) * -log10(p), descending; universe = genes detected (pct.1 or pct.2 > 0).
top5_down <- function(d, down_genes) {
  u <- d[d$pct.1 > 0 | d$pct.2 > 0, ]
  s <- sign(u$avg_log2FC) * -log10(pmax(u$p_val, 1e-300))
  o <- order(-s, -u$avg_log2FC)
  k <- ceiling(0.05 * nrow(u))
  top <- u$gene[o][seq_len(k)]
  list(n_universe = nrow(u), k = k, n_down_in_top5 = sum(down_genes %in% top))
}
main_wrap <- function(tag, fn) {
  notify(sprintf("%s (started)", tag))
  ok <- tryCatch({ fn(); TRUE }, error = function(e) { logm("ERROR: %s", conditionMessage(e)); notify(sprintf("%s (error: %s)", tag, conditionMessage(e)), error = TRUE); FALSE })
  if (ok) { notify(sprintf("%s (complete)", tag)); logm("DONE") } else quit(status = 1)
}
logm("R %s | Seurat %s", R.version.string, as.character(packageVersion("Seurat")))
