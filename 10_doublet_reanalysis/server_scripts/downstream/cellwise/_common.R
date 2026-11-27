# Shared helpers for the 2026-09-29 cell-wise primary analyses (sourced by sv1-sv5).
# Server: ncnp-linux. Project dir below; nothing is written to /tmp.
# DR (doublet reanalysis, stage 2, 2026-10-21): retargeted copy of the server original
# ~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary/_common.R (md5 92f474592a87b6c99ab88b45def9aafd).
# Edits (RERUN_PLAN.md 3-1; each marked "# DR"): object and output folder from the driver (DR_OBJ, DR_STEP_OUT); CANON is
# the frozen old 136 (DR_CANON_OLD, same sha256 as the project copy); canon136() reads the set chosen by the driver
# (DR_SET_FILE, else the re-derived signature DR_SIGNATURE) and asserts its counts from L02w's signature_summary.json, not
# 113/23 (113/23 only for the frozen old 136); notify() only logs, since run_downstream.sh sends the Telegram messages
# (the old night rule dropped messages); assert_analysis_object() refuses NA in cell_type (2-1). Nothing else changed.
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
.dr_need <- function(k) { v <- Sys.getenv(k); if (!nzchar(v)) stop(k, " is not set (run through run_downstream.sh)"); v }  # DR
PROJ <- .dr_need("DR_STEP_OUT")                       # DR: was ~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary
RES  <- PROJ                                          # DR: was file.path(PROJ, "results")
OBJ  <- .dr_need("DR_OBJ")                            # DR: was ${DMD_SCI3_ROOT}/R_output/seurat_object_withCelltype.rds
CANON <- .dr_need("DR_CANON_OLD")                     # DR: frozen old 136 (inputs_frozen); was file.path(PROJ, "F3_v5_DP140_effect_136.csv")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
logm <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", sprintf(...), "\n"); flush.console() }
notify <- function(msg, error = FALSE) logm("notify (sent by run_downstream.sh, not here): %s", msg)   # DR
# DR: the analysis object never holds NA in cell_type (RERUN_PLAN.md 2-1); per-type steps stop otherwise
assert_analysis_object <- function(o) if (anyNA(o$cell_type)) stop(sum(is.na(o$cell_type)), " nuclei with NA in cell_type: read the analysis object")
canon136 <- function() {   # DR: the set file and the expected counts come from the driver and L02w, not from constants
  sf <- Sys.getenv("DR_SET_FILE"); if (!nzchar(sf)) sf <- .dr_need("DR_SIGNATURE")
  if (!file.exists(sf)) stop("signature file not found: ", sf)
  f <- read.csv(sf, stringsAsFactors = FALSE)
  f <- f[f$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up"), ]
  nd <- sum(f$dp140_effect == "DP140_loss_Down"); nu <- sum(f$dp140_effect == "DP140_loss_Up")
  if (normalizePath(sf) == normalizePath(CANON)) {
    stopifnot(nd == 113, nu == 23)                     # the frozen old 136
  } else {
    s <- jsonlite::fromJSON(file.path(dirname(sf), "signature_summary.json"))
    stopifnot(identical(unname(tools::md5sum(sf)), s$signature_md5), nd == s$n_down, nu == s$n_up)
  }
  logm("gene set %s: %d Down, %d Up (md5 %s)", sf, nd, nu, unname(tools::md5sum(sf)))
  f
}
# 136 definition (D1): Wilcoxon, Bonferroni (Seurat, n = all 21,823 features) p_val_adj < 0.05,
# |avg_log2FC| > 0.25, max(pct.1, pct.2) >= 0.1. ident.1 = mdx23, ident.2 = mdx52, so
# avg_log2FC > 0 = higher in mdx23 = lower in mdx52 = DP140_loss_Down.
apply_def <- function(d) {
  sig <- d$p_val_adj < 0.05 & abs(d$avg_log2FC) > 0.25 & pmax(d$pct.1, d$pct.2) >= 0.1
  ifelse(sig & d$avg_log2FC > 0, "DP140_loss_Down", ifelse(sig & d$avg_log2FC < 0, "DP140_loss_Up", "NS"))
}
# Fold-change mean (fix of 2026-10-21). Seurat 4.3 FindMarkers.Seurat picks the mean used for avg_log2FC from the
# NormalizeData command record (norm.method). The stage-1 and 06 objects hold the same LogNormalize data as the old object
# but no @commands, so the default averaged the log values and shrank avg_log2FC by about half while the Wilcoxon p values
# stayed the same. The LogNormalize mean is passed explicitly, so the result no longer depends on the record, and every
# call is checked against a direct computation.
LOGNORM_MEAN_FXN <- function(x) log(x = Matrix::rowMeans(x = expm1(x = x)) + 1, base = 2)
check_fc <- function(seu, d, id1, id2, n = 25) {
  g <- head(rownames(d)[order(-abs(d$avg_log2FC))], n)
  m <- GetAssayData(seu, slot = "data")[g, , drop = FALSE]
  a <- colnames(seu)[seu$Condition == id1]; b <- colnames(seu)[seu$Condition == id2]
  man <- LOGNORM_MEAN_FXN(m[, a, drop = FALSE]) - LOGNORM_MEAN_FXN(m[, b, drop = FALSE])
  dev <- max(abs(man - d[g, "avg_log2FC"]))
  if (!is.finite(dev) || dev > 1e-8) stop("avg_log2FC differs from the LogNormalize fold change (max ", dev, ")")
  invisible(dev)
}
run_fm <- function(seu, id1, id2, min.pct = 0, logfc = 0) {
  Idents(seu) <- "Condition"
  d <- FindMarkers(seu, ident.1 = id1, ident.2 = id2, test.use = "wilcox",
                   min.pct = min.pct, logfc.threshold = logfc, verbose = FALSE, mean.fxn = LOGNORM_MEAN_FXN)
  check_fc(seu, d, id1, id2)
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
