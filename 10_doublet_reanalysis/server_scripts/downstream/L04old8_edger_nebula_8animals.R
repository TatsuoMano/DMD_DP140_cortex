#!/usr/bin/env Rscript
# L04old8: tracking of the OLD 8-animal edgeR and NEBULA design on the object of the variant (PREREGISTRATION addendum 1 A6
# D-h, RERUN_PLAN.md 9 D-h and 11-4; doublet reanalysis, stage 2 wave 2, 2026-10-21). Separate script, separate output
# folder and separate manifest; the main 12-animal script (05_pseudobulk_edger_nebula_12animals.R, step L04) is untouched
# and keeps its 12-animal asserts. The tracking results go to Supplementary Data 15, not to the Methods (A6).
#
# Copies of the server originals (ncnp-linux ~/projects/DMD-research/server_analysis_2026-09-01/):
#   A1  edgeR-QLF  = PassA_123_de_methods.R lines 26-75 (md5 163e733448a4df0dd9976a7ba4f49742)
#   A2  NEBULA     = PassA_23_retry.R lines 25-70       (md5 d886590d679322afa1bee3fb33e08a4a)
#   (A3 fgsea is not part of the D-h tracking and is not run here.)
# Design kept as before: PN_L6_Htr2c nuclei of mdx23 and mdx52 only (8 animals, 4 + 4), per-animal pseudo-bulk with
# group factor (mdx23, mdx52), filterByExpr(group), TMM, ~grp, QLF on coefficient 2 (mdx52 vs mdx23), sign flipped so that
# positive = higher in mdx23; NEBULA with the animal as subject, reference mdx23, offset nCount_RNA, the default call
# (method LN with the package's internal switches), the OLD fixed gene filter of >= 20 nuclei (A6: the replay and the
# 8-animal tracking keep 20; the main 12-animal L04 uses ceiling(1% of the nuclei)), FDR = BH over all tested genes as before.
#
# Input matrix (finding of this wave, 2026-10-21): both originals called GetAssayData(sub, assay = "RNA", layer = "counts")
# on ncnp-linux, where SeuratObject is 4.1.3. That version has no `layer` argument: it ignores it with the warning
# "The following arguments are not used: layer" (present in passA_123.log and passA_23.log) and returns the default slot,
# "data" (log-normalized values). The old A1 and A2 (passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv, A2_NEBULA_mdx23_vs_mdx52.csv,
# 2026-09-01) were therefore fitted on log-normalized data, not on counts. This script runs both inputs and labels them:
#   counts        the raw counts, as the Methods describe (and as the main L04 does)  -> files *_8animals_counts.csv
#   data_as_old   the data slot, reproducing what the old scripts actually did          -> files *_8animals_dataAsOld.csv
# The gene filter of A2 is the same under both inputs (data > 0 exactly where counts > 0).
#
# Added columns (appended after the old columns, so the old columns keep their order): A1 in_new_signature; A2
# in_new_signature, algorithm, converged (code > -20, A6), FDR_converged (BH over converged genes). in_set136 keeps its
# old meaning (the frozen old 136, DR_CANON_OLD). Manifest: L04old8_manifest.json; summary: L04old8_summary.tsv.
# Environment from run_downstream.sh (step L04old8): DR_OBJ (analysis object), DR_STEP_OUT, DR_WORKERS (NEBULA ncore, 1-8),
# DR_CANON_OLD, DR_SIGNATURE (optional), DR_RUN_MANIFEST.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(edgeR); library(nebula) })
set.seed(42)
t_start <- Sys.time()
rm_ <- dr_run_manifest()
WORKERS <- as.integer(dr_env("DR_WORKERS", FALSE, "1"))
dr_check(!is.na(WORKERS) && WORKERS >= 1 && WORKERS <= 8, "DR_WORKERS must be 1-8")
MIN_CELLS <- 20L                                     # the old fixed NEBULA filter (A6)
INPUTS <- c(counts = "counts", data_as_old = "dataAsOld")

# gene sets: the frozen old 136 (required, 136 genes) and the re-derived signature (optional)
read_set <- function(f, what) {
  dr_check(file.exists(f), what, " not found: ", f)
  r <- read.csv(f, stringsAsFactors = FALSE)
  r <- r[r$dp140_effect %in% c("DP140_loss_Down", "DP140_loss_Up"), c("gene", "dp140_effect")]
  dr_log(what, ":", nrow(r), "genes,", f, "md5", dr_md5(f)); r
}
ref <- read_set(dr_env("DR_CANON_OLD"), "frozen old 136")
dr_check(nrow(ref) == 136, "the frozen old 136 holds ", nrow(ref), " genes")
set136 <- ref$gene
sig_f <- dr_env("DR_SIGNATURE", FALSE)
set_new <- if (nzchar(sig_f) && file.exists(sig_f)) read_set(sig_f, "re-derived signature (L02w)")$gene else NULL

o <- dr_read_obj(DR$obj)
dr_assert_no_na_types(o, "the analysis object")
DefaultAssay(o) <- "RNA"
sub <- subset(o, cells = colnames(o)[o$cell_type == "PN_L6_Htr2c" & o$Condition %in% c("mdx23", "mdx52")])
rm(o); invisible(gc())
meta <- sub@meta.data
EXP8 <- c(paste0("mdx23_", 1:4), paste0("mdx52_", 1:4))
dr_check(setequal(unique(as.character(meta$Sample)), EXP8), "the PN_L6_Htr2c mdx23 + mdx52 subset does not hold the 8 animals: ",
         paste(sort(unique(as.character(meta$Sample))), collapse = ","))
dr_check(all(sub("_[0-9]+$", "", as.character(meta$Sample)) == as.character(meta$Condition)), "genotype does not match the animal name")
n_exp <- rm_$PN_L6_Htr2c$per_genotype$mdx23 + rm_$PN_L6_Htr2c$per_genotype$mdx52
dr_check(ncol(sub) == n_exp, "the subset holds ", ncol(sub), " nuclei, the run manifest ", n_exp)
nuc_per_animal <- as.list(setNames(as.integer(table(factor(meta$Sample, EXP8))), EXP8))
dr_log(sprintf("PN_L6_Htr2c mdx23+mdx52: %d nuclei over %d animals", ncol(sub), length(unique(meta$Sample))))

summ <- list(); written <- character(0)
for (inp in names(INPUTS)) {
  tag <- INPUTS[[inp]]
  counts <- GetAssayData(sub, assay = "RNA", slot = if (inp == "counts") "counts" else "data")
  dr_check(identical(colnames(counts), rownames(meta)), "count columns and metadata rows are not aligned")
  dr_log("input", inp, ": slot", if (inp == "counts") "counts" else "data", "; integer-valued:", all(counts@x == round(counts@x)))

  ## ---- A1 edgeR-QLF on per-animal pseudo-bulk (PassA_123_de_methods.R) ----
  set.seed(42)   # as at the top of PassA_123_de_methods.R (edgeR itself draws no random numbers)
  samples <- sort(unique(meta$Sample))
  pb <- sapply(samples, function(s) Matrix::rowSums(counts[, rownames(meta)[meta$Sample == s], drop = FALSE]))
  pb <- as.matrix(pb)
  grp <- factor(sub("_[0-9]+$", "", samples), levels = c("mdx23", "mdx52"))
  dr_check(length(samples) == 8 && all(table(grp) == 4) && all(colSums(pb) > 0), "pseudo-bulk is not 8 animals x 4 per genotype")
  y <- DGEList(counts = pb, group = grp)
  keep <- filterByExpr(y, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ grp)                 # coefficient 2 = mdx52 vs mdx23
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  tt  <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  tt$log2FC_mdx23_vs_mdx52 <- -tt$logFC
  tt$in_set136 <- tt$gene %in% set136
  tt$dp140_dir <- ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 >  0.25, "DP140_loss_Down",
                  ifelse(tt$FDR < 0.05 & tt$log2FC_mdx23_vs_mdx52 < -0.25, "DP140_loss_Up", "NS"))
  tt$in_new_signature <- if (is.null(set_new)) NA else tt$gene %in% set_new
  f1 <- sprintf("A1_edgeR_QLF_mdx23_vs_mdx52_8animals_%s.csv", tag)
  write.csv(tt, dr_out(f1), row.names = FALSE); written <- c(written, f1)
  sig <- tt$gene[tt$dp140_dir != "NS"]
  dr_log(sprintf("A1 %s: %d genes after filterByExpr; %d FDR<0.05; %d also |LFC|>0.25; %d of those in the old 136",
                 inp, nrow(y), sum(tt$FDR < 0.05), length(sig), sum(sig %in% set136)))

  ## ---- A2 NEBULA (PassA_23_retry.R) ----
  set.seed(42)   # as at the top of PassA_23_retry.R: nebula() runs its genes under %dorng%, seeded from this state
  keep_g <- Matrix::rowSums(counts > 0) >= MIN_CELLS
  cnt <- counts[keep_g, , drop = FALSE]
  ord <- order(meta$Sample)
  cnt <- cnt[, ord, drop = FALSE]; m2 <- meta[ord, ]
  dr_log(sprintf("A2 %s input: %d genes x %d cells, %d animals", inp, nrow(cnt), ncol(cnt), length(unique(m2$Sample))))
  pred <- model.matrix(~ factor(m2$Condition, levels = c("mdx23", "mdx52")))
  colnames(pred) <- c("intercept", "mdx52")
  res <- nebula(count = cnt, id = m2$Sample, pred = pred, offset = m2$nCount_RNA, ncore = WORKERS)
  s <- as.data.frame(res$summary)
  eff_col <- grep("^logFC.*mdx52", colnames(s), value = TRUE)[1]
  p_col   <- grep("^p_.*mdx52",    colnames(s), value = TRUE)[1]
  dr_check(!is.na(eff_col) && !is.na(p_col), "could not find the mdx52 columns in the nebula summary")
  s$gene <- if ("gene" %in% colnames(s)) s$gene else rownames(cnt)
  s$FDR  <- p.adjust(s[[p_col]], method = "BH")
  s$log2FC_mdx23_vs_mdx52 <- -s[[eff_col]] / log(2)
  s$in_set136  <- s$gene %in% set136
  s$convergence <- res$convergence
  s$overdispersion_subject <- res$overdispersion[, 1]
  s$overdispersion_cell    <- res$overdispersion[, 2]
  s$in_new_signature <- if (is.null(set_new)) NA else s$gene %in% set_new
  s$algorithm <- if (!is.null(res$algorithm) && length(res$algorithm) == nrow(s)) as.character(res$algorithm) else NA
  conv_ok <- !is.na(s$convergence) & s$convergence > -20
  s$converged <- conv_ok
  s$FDR_converged <- NA_real_
  s$FDR_converged[conv_ok] <- p.adjust(s[[p_col]][conv_ok], method = "BH")
  f2 <- sprintf("A2_NEBULA_mdx23_vs_mdx52_8animals_%s.csv", tag)
  write.csv(s, dr_out(f2), row.names = FALSE); written <- c(written, f2)
  conv <- table(res$convergence)
  n2  <- sum(s$FDR < 0.05, na.rm = TRUE)
  n2s <- sum(s$FDR < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25, na.rm = TRUE)
  n2c <- sum(s$FDR_converged < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25, na.rm = TRUE)
  dr_log(sprintf("A2 %s: %d tested; %d FDR<0.05; %d also |log2FC|>0.25 (%d in the old 136); converged %d; converged-BH sig %d; codes %s",
                 inp, nrow(s), n2, n2s, sum(s$FDR < 0.05 & abs(s$log2FC_mdx23_vs_mdx52) > 0.25 & s$in_set136, na.rm = TRUE),
                 sum(conv_ok), n2c, paste(names(conv), conv, sep = "=", collapse = " ")))
  summ[[inp]] <- list(
    input = inp, slot = if (inp == "counts") "counts" else "data",
    edger_n_genes_filterByExpr = nrow(y), edger_n_FDR05 = sum(tt$FDR < 0.05), edger_n_FDR05_LFC025 = length(sig),
    edger_n_down = sum(tt$dp140_dir == "DP140_loss_Down"), edger_n_up = sum(tt$dp140_dir == "DP140_loss_Up"),
    edger_n_sig_in_old136 = sum(sig %in% set136), edger_n_sig_in_new_signature = if (is.null(set_new)) NA else sum(sig %in% set_new),
    edger_sig_genes = paste(sig, collapse = ";"), edger_min_FDR = min(tt$FDR),
    nebula_min_cells = MIN_CELLS, nebula_n_genes = nrow(s), nebula_n_converged = sum(conv_ok), nebula_n_failed = sum(!conv_ok),
    nebula_convergence_codes = paste(names(conv), conv, sep = "=", collapse = " "),
    nebula_n_FDR05_all = n2, nebula_n_FDR05_LFC025_all = n2s, nebula_n_FDR_converged05_LFC025 = n2c,
    nebula_ncore = WORKERS)
}

sm <- do.call(rbind, lapply(summ, function(x) data.frame(item = names(x), value = vapply(x, as.character, ""), input = x$input)))
dr_write_tsv(sm[, c("input", "item", "value")], "L04old8_summary.tsv")
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
dr_write_json(list(
  schema = "L04old8_tracking", step = DR$step, variant = DR$variant, mode = DR$mode,
  purpose = "old 8-animal edgeR and NEBULA design on the object of the variant (addendum 1 A6 D-h; RERUN_PLAN 11-4); tracking only, not the main L04",
  object = list(path = DR$obj, md5_checked_by = "run_downstream.sh (06 manifest or the frozen old object)"),
  run_manifest = list(path = DR$run_manifest, md5 = dr_md5(DR$run_manifest)),
  design = list(cell_type = "PN_L6_Htr2c", genotypes = c("mdx23", "mdx52"), animals = EXP8, nuclei = ncol(sub),
                nuclei_per_animal = nuc_per_animal, edger = "per-animal pseudo-bulk, filterByExpr(group), TMM, ~grp, QLF coef 2 (mdx52 vs mdx23), sign flipped",
                nebula = sprintf("subject = animal, reference mdx23, offset nCount_RNA, default nebula() call, genes detected in >= %d nuclei (old fixed value), FDR = BH over all genes; FDR_converged = BH over convergence > -20", MIN_CELLS)),
  inputs = list(counts = "slot counts (raw counts; the Methods' description)",
                data_as_old = "slot data (log-normalized): what the 2026-09-01 scripts actually used, because SeuratObject 4.1.3 ignores layer = \"counts\""),
  sets = list(old136 = list(file = dr_env("DR_CANON_OLD"), md5 = dr_md5(dr_env("DR_CANON_OLD")), n = length(set136)),
              new_signature = if (is.null(set_new)) NULL else list(file = sig_f, md5 = dr_md5(sig_f), n = length(set_new))),
  originals = list(PassA_123_de_methods.R = "163e733448a4df0dd9976a7ba4f49742", PassA_23_retry.R = "d886590d679322afa1bee3fb33e08a4a"),
  script = script, script_md5 = dr_md5(script), outputs = written, summary = summ,
  packages = list(R = R.version.string, Seurat = as.character(packageVersion("Seurat")), SeuratObject = as.character(packageVersion("SeuratObject")),
                  edgeR = as.character(packageVersion("edgeR")), limma = as.character(packageVersion("limma")), nebula = as.character(packageVersion("nebula"))),
  started = format(t_start, "%Y-%m-%d %H:%M:%S %z"), finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")), "L04old8_manifest.json")
dr_session()
dr_log("L04old8 COMPLETE")
