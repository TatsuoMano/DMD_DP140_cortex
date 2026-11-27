#!/usr/bin/env Rscript
# Doublet reanalysis (2026-10-20), step 05: per-animal differential expression unified on the
# 12-animal, three-level genotype design that DESeq2 already used (pipeline.R step 1).
#
#   edger   edgeR-QLF on per-animal pseudo-bulk of all 12 animals (WT, mdx23, mdx52),
#           filterByExpr with the three groups, contrast mdx52 - mdx23
#   nebula  genome-wide NEBULA on the nuclei of all 12 animals, animal as the subject random
#           effect, three-level genotype with mdx23 as the reference level, so the reported
#           coefficient "mdx52" is mdx52 vs mdx23
#   fgsea   ranked-list GSEA on the new edgeR ranking, exactly as PassA3_mouse.R
#           (mouse-native MSigDB M5 GO:BP, 15-500 genes, nPermSimple 10000, seed 42)
#
# Base scripts (code release, 05_mouse_differential/): server_analysis_2026_09_01/
# PassA_123_de_methods.R (A1, 8 animals), PassA_23_retry.R (A2, 8 animals), PassA3_mouse.R (A3).
# What changed relative to them: WT animals are kept, genotype has three levels, and the
# mdx52-vs-mdx23 effect is taken as a contrast (edgeR) or as the coefficient against the mdx23
# reference (NEBULA). Everything else (tests, thresholds, sign convention) is unchanged.
# NEBULA gene filter (audit F12 and R06, addendum A6): genes detected in at least
# ceiling(0.01 x the number of PN_L6_Htr2c nuclei of the 12 animals) nuclei, the "at least 1%" of the
# Methods. The old 8-animal analysis used a fixed 20 nuclei (PassA_23_retry.R line 32), which is
# 0.9995% of its 2,001 nuclei; the replay and the 8-animal tracking keep the old value 20.
# NEBULA estimation (audit R06, addendum A6): the default nebula() call, as before (method = "LN",
# including the package's internal switches to HL or LN+HL for some genes). Genes that do not
# converge are not refitted with method = "HL". The per-gene algorithm (res$algorithm) is written to
# the output as the column algorithm.
# NEBULA convergence (audit F11, addendum A6), as in the old analysis (sd4_e.py lines 339-346 and
# _S12_de_method_sensitivity.py lines 73-95 treat code -10 as converged and <= -20 as failed):
# converged = !is.na(convergence) & convergence > -20 (codes 1 and -10 in nebula 1.5.6). FDR_converged
# is the BH adjustment over the converged genes; FDR is the BH adjustment over all genes, as before.
# converged_strict_code1_info is an info-only column (code == 1); no call uses it.
#
# The 12-animal design is asserted (audit F10): after the PN_L6_Htr2c subset, exactly the 12 expected
# animals, one genotype per animal matching its name, 4 animals per genotype, a nonzero library per
# animal, and count columns aligned with the metadata rows. A missing animal stops the run; it is
# never filled with zeros.
#
# Gene sets (audit F13): --set_old136 is the frozen old 136-gene signature (F3_v5_DP140_effect_136.csv),
# required for the edger and nebula steps (the run stops if the file is missing or does not hold 136
# genes); --set_new is the re-derived signature (optional; stops if given and missing). Columns
# in_old136 and in_new_signature; the size and md5 of each list are logged and written to the summary.
#
# Threads (audit F14): --threads (1-8) is the worker count of NEBULA (ncore) and fgsea (nproc). When it
# is above 1, BLAS/OpenMP run with 1 thread in this process and in every worker, so workers x BLAS
# threads <= 8. With --threads=1, BLAS uses up to 8 threads (from the environment).
#
# Notifications (audit F16): through the shared helper _notify.sh in this folder (held 23:00-06:00 JST
# and sent at 06:00 by an independent sender, progress every 30 min, errors at once). The driver
# passes --notify=FALSE and notifies itself.
#
# Sign convention as before: POSITIVE log2FC_mdx23_vs_mdx52 = higher in mdx23 = DOWN on DP140 loss.
# Primary call: FDR < 0.05 and |log2FC| > 0.25.
#
# Output file names are the old ones with "_12animals" appended, and the columns are the old
# columns (NEBULA adds FDR_converged, the BH adjustment over converged genes only, which is what
# the manuscript reports). Existing files are never overwritten: the script stops instead.
#
# Usage:
#   Rscript 05_pseudobulk_edger_nebula_12animals.R --obj=<seurat.rds> --out=<dir> \
#     --set_old136=<frozen F3_v5_DP140_effect_136.csv> [--set_new=<re-derived signature csv>] \
#     [--steps=edger,nebula,fgsea] [--celltype=PN_L6_Htr2c] [--celltype_col=cell_type] \
#     [--deseq2_ref=<01_DESeq2_PB_mdx23_vs_mdx52.csv>] \
#     [--edger_old=<A1_edgeR_QLF_mdx23_vs_mdx52.csv>] [--threads=8] [--notify=TRUE] [--tag=main]

suppressPackageStartupMessages({ library(Matrix) })

## ---- arguments ---------------------------------------------------------------
parse_args <- function(a) {
  kv <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))
  out <- list()
  for (x in kv) if (length(x) == 3) out[[x[2]]] <- x[3]
  out
}
A <- parse_args(commandArgs(trailingOnly = TRUE))
arg <- function(k, default = NULL) if (!is.null(A[[k]]) && nzchar(A[[k]])) A[[k]] else default

OBJ      <- arg("obj")
OUT      <- arg("out")
if (is.null(OBJ) || is.null(OUT)) stop("--obj and --out are required")
STEPS    <- strsplit(arg("steps", "edger,nebula,fgsea"), ",")[[1]]
CT       <- arg("celltype", "PN_L6_Htr2c")
CT_COL   <- arg("celltype_col", "cell_type")
if (!is.null(A[["set136"]])) stop("--set136 was replaced by --set_old136 (frozen old 136) and --set_new (new signature)")
SET_OLD  <- arg("set_old136")
SET_NEW  <- arg("set_new")
DESEQ2   <- arg("deseq2_ref")
EDGE_OLD <- arg("edger_old")
THREADS  <- suppressWarnings(as.integer(arg("threads", "8")))
if (is.na(THREADS) || THREADS < 1 || THREADS > 8) stop("--threads must be 1-8")
DO_NOTE  <- toupper(arg("notify", "TRUE")) == "TRUE"
TAG      <- arg("tag", "main")
if (!all(STEPS %in% c("edger", "nebula", "fgsea"))) stop("unknown step in --steps")
SELF_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
EXPECTED_ANIMALS <- c(paste0("WT_", 1:4), paste0("mdx23_", 1:4), paste0("mdx52_", 1:4))

# output root (F19): the fixed root of this host, after realpath -m
real_path <- function(p) system2("realpath", c("-m", shQuote(path.expand(p))), stdout = TRUE)
host <- Sys.info()[["nodename"]]
FIXED_ROOT <- real_path(if (grepl("trx40", host)) "~/projects/DMD-research/doublet_reanalysis_2026-10-20"
                        else paste0(Sys.getenv("DMD_SCI3_ROOT"), "/doublet_reanalysis_2026-10-20"))
OUT <- real_path(OUT)
if (!startsWith(OUT, paste0(FIXED_ROOT, "/"))) stop("--out must lie under ", FIXED_ROOT, ": ", OUT)
if (grepl("/R_output(/|$)", OUT)) stop("refusing to write under R_output/ (read-only)")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# threads (F14): workers x BLAS threads <= 8
BLAS_THREADS <- if (THREADS > 1 && any(c("nebula", "fgsea") %in% STEPS)) 1L else 8L
ENV0 <- Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"))   # what this process's BLAS was started with
Sys.setenv(OMP_NUM_THREADS = BLAS_THREADS, OPENBLAS_NUM_THREADS = BLAS_THREADS, MKL_NUM_THREADS = BLAS_THREADS,
           OMP_THREAD_LIMIT = BLAS_THREADS)                                   # inherited by the PSOCK workers
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {                       # this process
  RhpcBLASctl::blas_set_num_threads(BLAS_THREADS); RhpcBLASctl::omp_set_num_threads(BLAS_THREADS)
} else if (BLAS_THREADS == 1 && any(ENV0 != "1")) {
  stop("RhpcBLASctl is not installed: launch with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 when --threads > 1")
}

say <- function(m) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", m, "\n"); flush.console() }
helper <- file.path(SELF_DIR, "_notify.sh")
nt <- function(kind, m) if (DO_NOTE) {
  st <- system2("bash", c(shQuote(helper), kind, shQuote(paste0("[DMD-research] doublet reanalysis 05 (", TAG, "): ", m))))
  if (st != 0) message("notify helper returned ", st)
}
NOTIFY <- function(m) nt("notify", m)
if (DO_NOTE) {
  if (!file.exists(helper)) stop("notification helper not found: ", helper)
  options(error = function() { nt("error", paste("FAILED:", gsub("[\r\n]+", " ", geterrmessage()))); quit(save = "no", status = 1) })
  system2("bash", c(shQuote(helper), "watch", shQuote(paste0("[DMD-research] doublet reanalysis 05 (", TAG, ")")), Sys.getpid()), wait = FALSE)
}
out_file <- function(name) {
  f <- file.path(OUT, name)
  if (file.exists(f)) stop("output exists, not overwriting: ", f)
  f
}

LEVELS <- c("WT", "mdx23", "mdx52")
say(sprintf("obj=%s out=%s steps=%s celltype=%s workers=%d BLAS threads=%d", OBJ, OUT, paste(STEPS, collapse = ","), CT, THREADS, BLAS_THREADS))

# gene sets (F13)
read_set <- function(f, what) {
  if (!file.exists(f)) stop(what, " file not found: ", f)
  r <- read.csv(f, stringsAsFactors = FALSE)
  if (!all(c("gene", "dp140_effect") %in% colnames(r))) stop(what, ": columns gene and dp140_effect are required")
  r <- r[r$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up"), c("gene", "dp140_effect")]
  if (anyDuplicated(r$gene) || anyNA(r$gene)) stop(what, ": duplicated or missing genes")
  say(sprintf("%s: %d genes (%d Down, %d Up), %s, md5 %s", what, nrow(r), sum(r$dp140_effect == "DP140_loss_Down"),
              sum(r$dp140_effect == "DP140_loss_Up"), f, unname(tools::md5sum(f))))
  r
}
ref_old <- NULL; ref_new <- NULL
if (any(c("edger", "nebula") %in% STEPS)) {
  if (is.null(SET_OLD)) stop("--set_old136 (the frozen old 136-gene list) is required for the edger and nebula steps")
  ref_old <- read_set(SET_OLD, "old 136 (frozen)")
  if (nrow(ref_old) != 136) stop("the frozen old signature holds ", nrow(ref_old), " genes, not 136")
}
if (!is.null(SET_NEW)) ref_new <- read_set(SET_NEW, "new signature")
set_old136 <- if (is.null(ref_old)) character(0) else ref_old$gene
set_new <- if (is.null(ref_new)) character(0) else ref_new$gene
set_info <- list(set_old136_file = if (is.null(SET_OLD)) NA else SET_OLD, set_old136_md5 = if (is.null(SET_OLD)) NA else unname(tools::md5sum(SET_OLD)),
                 set_old136_size = length(set_old136), set_new_file = if (is.null(SET_NEW)) NA else SET_NEW,
                 set_new_md5 = if (is.null(SET_NEW)) NA else unname(tools::md5sum(SET_NEW)), set_new_size = if (is.null(SET_NEW)) NA else length(set_new))

## ---- load the object once (only if edger or nebula is requested) --------------
if (any(c("edger", "nebula") %in% STEPS)) {
  suppressPackageStartupMessages(library(Seurat))
  say("loading Seurat object")
  say(sprintf("object md5 %s", unname(tools::md5sum(OBJ))))
  o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
  ctv <- o@meta.data[[CT_COL]]
  keep_cells <- colnames(o)[!is.na(ctv) & ctv == CT & o$Condition %in% LEVELS]
  sub <- subset(o, cells = keep_cells)
  rm(o); invisible(gc())
  counts <- GetAssayData(sub, assay = "RNA", slot = "counts")
  meta   <- sub@meta.data
  # the 12-animal design (F10): stop instead of fitting fewer animals
  meta$Sample <- as.character(meta$Sample); meta$Condition <- as.character(meta$Condition)
  s2c <- unique(meta[, c("Sample", "Condition")])
  if (!setequal(s2c$Sample, EXPECTED_ANIMALS) || length(unique(s2c$Sample)) != 12)
    stop("the ", CT, " subset does not hold exactly the 12 expected animals: ", paste(sort(unique(s2c$Sample)), collapse = ","))
  if (any(duplicated(s2c$Sample))) stop("an animal maps to more than one genotype")
  if (any(sub("_[0-9]+$", "", s2c$Sample) != s2c$Condition)) stop("genotype does not match the animal name")
  if (any(table(factor(s2c$Condition, LEVELS)) != 4)) stop("not 4 animals per genotype")
  if (!identical(colnames(counts), rownames(meta))) stop("count columns and metadata rows are not aligned")
  lib <- tapply(Matrix::colSums(counts), meta$Sample, sum)
  if (any(lib[EXPECTED_ANIMALS] <= 0) || anyNA(lib[EXPECTED_ANIMALS])) stop("an animal has an empty library")
  say(sprintf("%s, 12-animal set: %d nuclei over %d animals (%s); nuclei per animal %s", CT, ncol(sub),
              nrow(s2c), paste(names(table(factor(s2c$Condition, LEVELS))),
                               table(factor(s2c$Condition, LEVELS)), sep = "=", collapse = " "),
              paste(EXPECTED_ANIMALS, as.integer(table(factor(meta$Sample, EXPECTED_ANIMALS))), sep = "=", collapse = " ")))
}

## ---- edgeR-QLF, 12 animals, three-level genotype -------------------------------
if ("edger" %in% STEPS) {
  suppressPackageStartupMessages(library(edgeR))
  set.seed(42)
  NOTIFY("edgeR-QLF 12 animals START")
  samples <- sort(unique(meta$Sample))
  pb <- sapply(samples, function(s) Matrix::rowSums(counts[, rownames(meta)[meta$Sample == s], drop = FALSE]))
  pb <- as.matrix(pb)
  grp <- factor(s2c$Condition[match(samples, s2c$Sample)], levels = LEVELS)
  if (!identical(colnames(pb), samples) || length(samples) != 12 || anyNA(grp) || any(table(grp) != 4) || any(colSums(pb) <= 0))
    stop("edgeR pseudo-bulk is not 12 animals x 4 per genotype with nonzero libraries")
  say(sprintf("pseudo-bulk matrix: %d genes x %d animals (%s)", nrow(pb), ncol(pb),
              paste(levels(grp), table(grp), sep = "=", collapse = "/")))
  write.csv(data.frame(Sample = samples, genotype = grp,
                       n_nuclei = as.integer(table(meta$Sample)[samples]),
                       lib_size = colSums(pb)),
            out_file("A1_edgeR_QLF_samples_12animals.csv"), row.names = FALSE)

  y <- DGEList(counts = pb, group = grp)
  keep <- filterByExpr(y, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  say(sprintf("after filterByExpr (three groups): %d genes retained", nrow(y)))

  design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  con <- makeContrasts(mdx52 - mdx23, levels = design)   # logFC = mdx52 vs mdx23, as old coef 2
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, contrast = con)
  tt  <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  tt$log2FC_mdx23_vs_mdx52 <- -tt$logFC
  tt$in_old136 <- tt$gene %in% set_old136
  tt$in_new_signature <- if (is.null(ref_new)) NA else tt$gene %in% set_new
  tt$dp140_dir <- ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 >  0.25, "DP140_loss_Down",
                  ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 < -0.25, "DP140_loss_Up", "NS"))
  tt <- tt[, c("logFC", "logCPM", "F", "PValue", "FDR", "gene", "log2FC_mdx23_vs_mdx52", "in_old136", "in_new_signature", "dp140_dir")]
  write.csv(tt, out_file("A1_edgeR_QLF_mdx23_vs_mdx52_12animals.csv"), row.names = FALSE)

  sig <- tt$gene[tt$dp140_dir != "NS"]
  summ <- list(
    n_animals = ncol(pb), n_genes_filterByExpr = nrow(y),
    residual_df = unique(fit$df.residual)[1], df_prior_median = median(fit$df.prior),
    common_dispersion = y$common.dispersion,
    n_FDR05 = sum(tt$FDR < 0.05), n_FDR05_LFC025 = length(sig),
    n_down = sum(tt$dp140_dir == "DP140_loss_Down"), n_up = sum(tt$dp140_dir == "DP140_loss_Up"),
    n_sig_in_old136 = sum(sig %in% set_old136), n_sig_in_new_signature = if (is.null(ref_new)) NA else sum(sig %in% set_new),
    min_FDR = min(tt$FDR), sig_genes = paste(sig, collapse = ";"))
  summ <- c(summ, set_info)
  if (!is.null(DESEQ2) && file.exists(DESEQ2)) {
    d <- read.csv(DESEQ2, stringsAsFactors = FALSE)
    d50 <- d$gene[!is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) > 0.25]
    m <- merge(tt[, c("gene", "log2FC_mdx23_vs_mdx52")], d[!is.na(d$log2FoldChange), c("gene", "log2FoldChange")], by = "gene")
    summ$deseq2_ref <- DESEQ2
    summ$deseq2_n_sig <- length(d50)
    summ$n_sig_in_deseq2 <- sum(sig %in% d50)
    summ$sig_in_deseq2 <- paste(intersect(sig, d50), collapse = ";")
    summ$deseq2_sig_tested_in_edger <- sum(d50 %in% tt$gene)
    summ$spearman_vs_deseq2 <- cor(m$log2FC_mdx23_vs_mdx52, m$log2FoldChange, method = "spearman")
    summ$spearman_vs_deseq2_n <- nrow(m)
  }
  if (!is.null(EDGE_OLD) && file.exists(EDGE_OLD)) {
    e <- read.csv(EDGE_OLD, stringsAsFactors = FALSE)
    eo <- e$gene[e$dp140_dir != "NS"]
    m2 <- merge(tt[, c("gene", "log2FC_mdx23_vs_mdx52")], e[, c("gene", "log2FC_mdx23_vs_mdx52")], by = "gene")
    summ$edger_old_ref <- EDGE_OLD
    summ$edger_old_n_sig <- length(eo)
    summ$n_old_sig_recalled <- sum(eo %in% sig)
    summ$spearman_vs_edger_old <- cor(m2[[2]], m2[[3]], method = "spearman")
    summ$spearman_vs_edger_old_n <- nrow(m2)
  }
  # old 136, with the 136 as the denominator (genes not tested by edgeR are counted as missing)
  t136 <- tt[tt$gene %in% set_old136, ]
  ref_dir <- ifelse(ref_old$dp140_effect[match(t136$gene, ref_old$gene)] == "DP140_loss_Down", 1, -1)
  summ$old136_size <- length(set_old136)
  summ$old136_tested <- nrow(t136)
  summ$old136_missing <- length(set_old136) - nrow(t136)
  summ$old136_same_direction <- sum(sign(t136$log2FC_mdx23_vs_mdx52) == ref_dir)
  write.table(data.frame(item = names(summ), value = unlist(lapply(summ, as.character))),
              out_file("A1_edgeR_QLF_summary_12animals.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  for (k in names(summ)) say(sprintf("A1 %s = %s", k, summ[[k]]))
  NOTIFY(sprintf("edgeR-QLF 12 animals DONE: %d genes FDR<0.05 & |LFC|>0.25 (%d in the old 136)",
                 length(sig), summ$n_sig_in_old136))
}

## ---- NEBULA genome-wide, 12 animals ---------------------------------------------
if ("nebula" %in% STEPS) {
  suppressPackageStartupMessages(library(nebula))
  set.seed(42)
  NOTIFY("NEBULA genome-wide 12 animals START")
  min_cells <- ceiling(0.01 * ncol(counts))   # ncol(counts) = PN_L6_Htr2c nuclei of the 12 animals (addendum A6)
  keep_g <- Matrix::rowSums(counts > 0) >= min_cells
  cnt <- counts[keep_g, , drop = FALSE]
  ord <- order(meta$Sample)
  cnt <- cnt[, ord, drop = FALSE]; m2 <- meta[ord, ]
  say(sprintf("A2 input: %d genes (detected in >= %d nuclei) x %d nuclei, %d animals",
              nrow(cnt), min_cells, ncol(cnt), length(unique(m2$Sample))))
  # reference level mdx23, so coefficient "mdx52" is mdx52 vs mdx23 (as in the old 8-animal run)
  pred <- model.matrix(~ factor(m2$Condition, levels = c("mdx23", "WT", "mdx52")))
  colnames(pred) <- c("intercept", "WT", "mdx52")
  res <- nebula(count = cnt, id = m2$Sample, pred = pred, offset = m2$nCount_RNA, ncore = THREADS)
  s <- as.data.frame(res$summary)
  say(paste("A2 summary columns:", paste(colnames(s), collapse = ", ")))
  eff_col <- grep("^logFC.*mdx52", colnames(s), value = TRUE)[1]
  p_col   <- grep("^p_.*mdx52",    colnames(s), value = TRUE)[1]
  if (is.na(eff_col) || is.na(p_col)) stop("could not find the mdx52 columns in the nebula summary")
  say(sprintf("A2 using effect column '%s' and p column '%s'", eff_col, p_col))
  s$gene <- if ("gene" %in% colnames(s)) s$gene else rownames(cnt)
  s$FDR  <- p.adjust(s[[p_col]], method = "BH")
  s$log2FC_mdx23_vs_mdx52 <- -s[[eff_col]] / log(2)
  s$in_old136   <- s$gene %in% set_old136
  s$in_new_signature <- if (is.null(ref_new)) NA else s$gene %in% set_new
  s$convergence <- res$convergence
  s$overdispersion_subject <- res$overdispersion[, 1]
  s$overdispersion_cell    <- res$overdispersion[, 2]
  if (is.null(res$algorithm) || length(res$algorithm) != nrow(s)) stop("nebula did not return one algorithm entry per gene")
  s$algorithm <- as.character(res$algorithm)
  say(paste("A2 algorithms:", paste(names(table(s$algorithm)), table(s$algorithm), sep = "=", collapse = " ")))
  conv_ok <- !is.na(s$convergence) & s$convergence > -20     # codes 1 and -10, as the old analysis (F11)
  s$converged <- conv_ok
  s$converged_strict_code1_info <- !is.na(s$convergence) & s$convergence == 1   # info only
  s$FDR_converged <- NA_real_
  s$FDR_converged[conv_ok] <- p.adjust(s[[p_col]][conv_ok], method = "BH")
  write.csv(s, out_file("A2_NEBULA_mdx23_vs_mdx52_12animals.csv"), row.names = FALSE)
  conv <- table(res$convergence)
  n2c <- sum(s$FDR_converged < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25, na.rm = TRUE)
  say(sprintf("A2 DONE: %d tested, %d converged (code > -20; %d with code 1), %d failed (%.1f%%); FDR<0.05 (all) %d; FDR_converged<0.05 & |LFC|>0.25 %d; min FDR_converged %.3g",
              nrow(s), sum(conv_ok), sum(s$converged_strict_code1_info), sum(!conv_ok), 100 * mean(!conv_ok),
              sum(s$FDR < 0.05, na.rm = TRUE), n2c, min(s$FDR_converged, na.rm = TRUE)))
  say(paste("A2 convergence codes:", paste(names(conv), conv, sep = "=", collapse = " ")))
  NOTIFY(sprintf("NEBULA 12 animals DONE: %d converged of %d, %d sig (converged BH, |LFC|>0.25)",
                 sum(conv_ok), nrow(s), n2c))
}

## ---- fgsea on the new edgeR ranking (as PassA3_mouse.R) --------------------------
if ("fgsea" %in% STEPS) {
  suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
  NOTIFY("fgsea on 12-animal edgeR ranking START")
  set.seed(42)
  tt <- read.csv(arg("edger_table", file.path(OUT, "A1_edgeR_QLF_mdx23_vs_mdx52_12animals.csv")), stringsAsFactors = FALSE)
  rk <- tt$log2FC_mdx23_vs_mdx52 * -log10(pmax(tt$PValue, .Machine$double.xmin))
  names(rk) <- tt$gene; rk <- sort(rk[is.finite(rk)], decreasing = TRUE)
  msig <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "M5", subcollection = "GO:BP")
  paths <- split(msig$gene_symbol, msig$gs_name)
  paths <- paths[sapply(paths, length) >= 15 & sapply(paths, length) <= 500]
  say(sprintf("mouse-native GO:BP sets: %d ; ranked genes: %d", length(paths), length(rk)))
  # nproc caps the workers at the thread limit (the old run used the BiocParallel default)
  fg <- fgsea(pathways = paths, stats = rk, minSize = 15, maxSize = 500, nPermSimple = 10000, nproc = THREADS)
  fg <- fg[order(fg$padj), ]; fg$leadingEdge <- sapply(fg$leadingEdge, paste, collapse = ";")
  write.csv(fg, out_file("A3_fgsea_GOBP_mouse_12animals.csv"), row.names = FALSE)
  n3 <- sum(fg$padj < 0.05, na.rm = TRUE)
  say(sprintf("A3(mouse) DONE: %d of %d sets padj<0.05; top=%s padj=%.3g NES=%.2f",
              n3, nrow(fg), fg$pathway[1], fg$padj[1], fg$NES[1]))
  NOTIFY(sprintf("fgsea DONE: %d of %d GO:BP sets padj<0.05 (min padj %.2g)", n3, nrow(fg), fg$padj[1]))
}

writeLines(capture.output(sessionInfo()), out_file(sprintf("sessionInfo_05_%s.txt", paste(STEPS, collapse = "_"))))
say("05 COMPLETE")
