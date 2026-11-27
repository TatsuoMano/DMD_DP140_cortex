#!/usr/bin/env Rscript
# SV3 (G17): nucleus-level negative-binomial mixed models for the 136 genes in PN_L6_Htr2c:
#   count ~ genotype + offset(log(nCount_RNA)) + (1 | Sample)
# Primary: lme4::glmer.nb (Laplace, bobyqa). Secondary: nebula (NBGMM, method "LN"; HL refit when
# LN flags non-convergence). glmmTMB is not installed and was not installed.
# Coefficient = log(mean ratio) of ident.1 over reference; reported as log2 (beta / log(2)).
# Contrasts: mdx23 vs mdx52 (reference mdx52), mdx23 vs WT (reference WT).
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-1 L05b): retargeted copy of the server original
# ~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary/sv3_cw136_mixed_model.R (md5 f74ffd8faf1fe9faf83542dd03441f49).
# Edits, each marked "# DR": the retargeted _common.R and _w2_extras.R next to this file (object DR_OBJ, output DR_STEP_OUT,
# gene set from DR_SET_FILE or the L02w signature with its counts from signature_summary.json); the signature must be
# listed in the outputs.sha256 of L02w; the object read is checked for NA in cell_type (2-1); L05_set_used.json records
# the set; SV3_CORES comes from the driver (workers of the step, at most 8; the 2026-09-29 run used 10). The models are
# unchanged: per contrast, the nuclei of the two genotypes only (mdx23 vs mdx52 with reference mdx52; mdx23 vs WT with
# reference WT), glmer.nb with the animal as random intercept and log(nCount_RNA) offset, then NEBULA LN with the HL refit
# of the LN non-converged genes as in 2026-09 (this per-gene refit belongs to sv3; the genome-wide NEBULA of L04 follows
# addendum 1 A6 instead). Column names keep "136", "113", "23" for the local readers; with the re-derived signature the
# BH and the counts are over that signature. Frozen-136 tracking: sv3_cw136_mixed_model_old136.R.
# Addendum 6 (2026-10-21; audit wave-2 review F02): the main columns keep the published method of Supplementary Fig. 12a (NEBULA
# LN, per-gene HL refit of the LN non-converged genes, BH over all tested genes), so the replay reproduces the old table in
# those columns. Appended after them, per gene: nebula_algorithm (the package's algorithm of the fit in the main columns) and
# the reference columns of the addendum-1 A6 rule computed from the LN fit alone (no refit): nebula_LN_log2FC, _se_log2, _p,
# nebula_LN_convergence (package code), nebula_LN_algorithm, nebula_A6_converged (code > -20; 1 and -10 converge),
# nebula_q_BH_A6 (BH over the A6-converged genes, NA for the others). cw136_mixed_model_A6_reference_summary.csv counts them.
# The reference columns are not used by any 3-4 judgement (addendum 6). SV3_TEST_NGENES is refused in a driver run (F03).
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_common.R"))  # DR
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_w2_extras.R"))  # DR
suppressPackageStartupMessages({ library(lme4); library(nebula); library(parallel) })
set.seed(42)
NCORES <- as.integer(Sys.getenv("SV3_CORES", "10"))
if (is.na(NCORES) || NCORES < 1 || NCORES > 8) stop("SV3_CORES must be 1-8 (ncnp-linux thread cap); got ", Sys.getenv("SV3_CORES"))   # DR
main_wrap("SV3/5: NB mixed models for 136 (glmer.nb + nebula)", function() {
  logm("lme4 %s | nebula %s | cores %d", packageVersion("lme4"), packageVersion("nebula"), NCORES)
  can <- canon136()
  if (!nzchar(Sys.getenv("DR_SET_FILE"))) w2_listed_input(Sys.getenv("DR_SIGNATURE")); w2_set_record(can)   # DR
  if (nrow(can) == 0) stop("the gene set is empty: no mixed model to fit")   # DR
  ntest <- as.integer(Sys.getenv("SV3_TEST_NGENES", "0"))  # >0 only for a smoke test; output then goes to *_TEST files
  if (ntest > 0 && Sys.getenv("DR_DRIVER_RUN") == "1") stop("SV3_TEST_NGENES is a smoke-test hook; refused in a driver run (F03)")   # DR
  if (ntest > 0) { can <- can[unique(c(which(can$dp140_effect == "DP140_loss_Down")[1:ntest], which(can$dp140_effect == "DP140_loss_Up")[1:2])), ]; RES <- file.path(PROJ, "test") ; dir.create(RES, showWarnings = FALSE) }
  o <- readRDS(OBJ)
  assert_analysis_object(o)   # DR
  pn <- subset(o, cell_type == "PN_L6_Htr2c"); rm(o); gc()
  cnt <- GetAssayData(pn, slot = "counts")[can$gene, , drop = FALSE]
  meta <- pn@meta.data
  cons <- list(mdx23_vs_mdx52 = c("mdx23", "mdx52"), mdx23_vs_WT = c("mdx23", "WT"))
  out <- list()
  for (nm in names(cons)) {
    g1 <- cons[[nm]][1]; g0 <- cons[[nm]][2]
    keep <- meta$Condition %in% c(g1, g0)
    md <- data.frame(genotype = factor(meta$Condition[keep], levels = c(g0, g1)), Sample = factor(meta$Sample[keep]),
                     off = log(meta$nCount_RNA[keep]))
    Y <- as.matrix(cnt[, keep, drop = FALSE])
    logm("%s: %d nuclei, %d animals", nm, nrow(md), nlevels(md$Sample))
    fit1 <- function(i) {
      df <- md; df$y <- Y[i, ]
      warns <- character(0)
      f <- withCallingHandlers(tryCatch(glmer.nb(y ~ genotype + offset(off) + (1 | Sample), data = df,
                                                 control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))),
                                        error = function(e) e),
                               warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
      if (inherits(f, "error")) return(data.frame(gene = rownames(Y)[i], glmm_beta = NA, glmm_se = NA, glmm_p = NA,
                                                  glmm_animal_var = NA, glmm_theta = NA, glmm_singular = NA,
                                                  glmm_converged = FALSE, glmm_messages = paste("ERROR:", conditionMessage(f))))
      co <- summary(f)$coefficients; r <- paste0("genotype", g1)
      conv_msgs <- f@optinfo$conv$lme4$messages
      allmsg <- unique(c(warns, conv_msgs))
      bad <- any(grepl("converge|failed|Hessian|eigenvalue|iteration limit|alternation limit", allmsg, ignore.case = TRUE))
      data.frame(gene = rownames(Y)[i], glmm_beta = co[r, 1], glmm_se = co[r, 2], glmm_p = co[r, 4],
                 glmm_animal_var = as.numeric(VarCorr(f)$Sample[1]), glmm_theta = getME(f, "glmer.nb.theta"),
                 glmm_singular = isSingular(f), glmm_converged = !bad && is.finite(co[r, 2]),
                 glmm_messages = paste(allmsg, collapse = " | "))
    }
    g <- do.call(rbind, mclapply(seq_len(nrow(Y)), fit1, mc.cores = NCORES, mc.preschedule = FALSE))
    # nebula: cells grouped by subject
    ord <- order(md$Sample); mdo <- md[ord, ]; Yo <- Y[, ord, drop = FALSE]
    X <- model.matrix(~ genotype, data = mdo)
    nb <- nebula(Yo, id = as.character(mdo$Sample), pred = X, offset = exp(mdo$off), model = "NBGMM", method = "LN",
                 ncore = min(NCORES, 8), verbose = FALSE)
    s <- nb$summary; cn <- paste0("genotype", g1)
    alg <- if (length(nb$algorithm) == nrow(s)) as.character(nb$algorithm) else rep(NA_character_, nrow(s))   # DR (addendum 6)
    nbd <- data.frame(gene = s$gene, nebula_beta = s[[paste0("logFC_", cn)]], nebula_se = s[[paste0("se_", cn)]],
                      nebula_p = s[[paste0("p_", cn)]], nebula_animal_var = nb$overdispersion$Subject,
                      nebula_cell_overdisp = nb$overdispersion$Cell, nebula_convergence = nb$convergence, nebula_method = "LN",
                      nebula_algorithm = alg,
                      # DR (addendum 6): the LN fit as returned, kept before any refit, for the A6 reference columns
                      nebula_LN_beta = s[[paste0("logFC_", cn)]], nebula_LN_se = s[[paste0("se_", cn)]], nebula_LN_p = s[[paste0("p_", cn)]],
                      nebula_LN_convergence = nb$convergence, nebula_LN_algorithm = alg, stringsAsFactors = FALSE)
    badn <- which(nbd$nebula_convergence != 1)
    if (length(badn)) {
      hl <- nebula(Yo[nbd$gene[badn], , drop = FALSE], id = as.character(mdo$Sample), pred = X, offset = exp(mdo$off),
                   model = "NBGMM", method = "HL", ncore = min(NCORES, 8), verbose = FALSE)
      sh <- hl$summary; ii <- match(sh$gene, nbd$gene)
      nbd$nebula_beta[ii] <- sh[[paste0("logFC_", cn)]]; nbd$nebula_se[ii] <- sh[[paste0("se_", cn)]]
      nbd$nebula_p[ii] <- sh[[paste0("p_", cn)]]; nbd$nebula_animal_var[ii] <- hl$overdispersion$Subject
      nbd$nebula_cell_overdisp[ii] <- hl$overdispersion$Cell; nbd$nebula_convergence[ii] <- hl$convergence
      nbd$nebula_method[ii] <- "HL(refit after LN non-convergence)"
      if (length(hl$algorithm) == nrow(sh)) nbd$nebula_algorithm[ii] <- as.character(hl$algorithm)   # DR (addendum 6)
    }
    r <- merge(g, nbd, by = "gene")
    r$contrast <- nm; r$ident.1 <- g1; r$reference <- g0
    r$n_ident.1 <- sum(md$genotype == g1); r$n_reference <- sum(md$genotype == g0)
    r$canon_dir <- can$dp140_effect[match(r$gene, can$gene)]
    r$glmm_log2FC <- r$glmm_beta / log(2); r$glmm_se_log2 <- r$glmm_se / log(2)
    r$glmm_q_BH136 <- p.adjust(ifelse(r$glmm_converged, r$glmm_p, NA), "BH")
    r$glmm_q_BH136_all <- p.adjust(r$glmm_p, "BH")
    r$nebula_log2FC <- r$nebula_beta / log(2); r$nebula_se_log2 <- r$nebula_se / log(2)
    r$nebula_q_BH136 <- p.adjust(r$nebula_p, "BH")
    # DR (addendum 6): A6 reference columns from the LN fit (no refit; converged = code > -20; BH over the converged genes)
    r$nebula_LN_log2FC <- r$nebula_LN_beta / log(2); r$nebula_LN_se_log2 <- r$nebula_LN_se / log(2)
    r$nebula_A6_converged <- !is.na(r$nebula_LN_convergence) & r$nebula_LN_convergence > -20
    r$nebula_q_BH_A6 <- p.adjust(ifelse(r$nebula_A6_converged, r$nebula_LN_p, NA), "BH")
    out[[nm]] <- r
    logm("%s: glmer.nb converged %d/136; q<0.05 (converged-only BH) %d; nebula conv==1 %d",
         nm, sum(r$glmm_converged), sum(r$glmm_q_BH136 < 0.05, na.rm = TRUE), sum(r$nebula_convergence == 1))
  }
  res <- do.call(rbind, out)
  cols <- c("contrast", "ident.1", "reference", "n_ident.1", "n_reference", "gene", "canon_dir",
            "glmm_log2FC", "glmm_se_log2", "glmm_p", "glmm_q_BH136", "glmm_q_BH136_all", "glmm_converged", "glmm_singular",
            "glmm_animal_var", "glmm_theta", "glmm_messages",
            "nebula_log2FC", "nebula_se_log2", "nebula_p", "nebula_q_BH136", "nebula_convergence", "nebula_method",
            "nebula_animal_var", "nebula_cell_overdisp",
            # DR (addendum 6): appended after the published columns, which stay unchanged
            "nebula_algorithm", "nebula_LN_log2FC", "nebula_LN_se_log2", "nebula_LN_p", "nebula_LN_convergence", "nebula_LN_algorithm",
            "nebula_A6_converged", "nebula_q_BH_A6")
  write.csv(res[, cols], file.path(RES, "cw136_mixed_model.csv"), row.names = FALSE)
  a6 <- do.call(rbind, lapply(split(res, res$contrast), function(r) data.frame(   # DR (addendum 6)
    contrast = r$contrast[1], n_genes = nrow(r),
    LN_code_counts = paste(sprintf("%s:%d", names(table(r$nebula_LN_convergence)), as.integer(table(r$nebula_LN_convergence))), collapse = ";"),
    LN_algorithm_counts = paste(sprintf("%s:%d", names(table(r$nebula_LN_algorithm, useNA = "ifany")), as.integer(table(r$nebula_LN_algorithm, useNA = "ifany"))), collapse = ";"),
    n_A6_converged = sum(r$nebula_A6_converged), n_A6_nonconverged = sum(!r$nebula_A6_converged),
    fraction_A6_nonconverged = mean(!r$nebula_A6_converged),
    n_refit_HL_main = sum(r$nebula_method != "LN"),
    q05_A6_down = sum(r$nebula_q_BH_A6 < 0.05 & r$canon_dir == "DP140_loss_Down", na.rm = TRUE),
    q05_A6_up = sum(r$nebula_q_BH_A6 < 0.05 & r$canon_dir == "DP140_loss_Up", na.rm = TRUE),
    q05_A6_down_expected_sign = sum(r$nebula_q_BH_A6 < 0.05 & r$canon_dir == "DP140_loss_Down" & r$nebula_LN_log2FC > 0, na.rm = TRUE),
    q05_A6_up_expected_sign = sum(r$nebula_q_BH_A6 < 0.05 & r$canon_dir == "DP140_loss_Up" & r$nebula_LN_log2FC < 0, na.rm = TRUE),
    q05_main_down = sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Down", na.rm = TRUE),
    q05_main_up = sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Up", na.rm = TRUE),
    note = "A6 reference (addendum 6): LN fit as returned, converged = code > -20, BH over converged genes; main columns = published method")))
  write.csv(a6, file.path(RES, "cw136_mixed_model_A6_reference_summary.csv"), row.names = FALSE)
  print(a6)
  sm <- do.call(rbind, lapply(split(res, res$contrast), function(r) data.frame(
    contrast = r$contrast[1], method = c("glmer.nb", "nebula"),
    n_nonconverged = c(sum(!r$glmm_converged), sum(r$nebula_convergence != 1)),
    q05_down113 = c(sum(r$glmm_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Down", na.rm = TRUE), sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Down", na.rm = TRUE)),
    q05_up23 = c(sum(r$glmm_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Up", na.rm = TRUE), sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Up", na.rm = TRUE)),
    q05_down113_expected_sign = c(sum(r$glmm_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Down" & r$glmm_log2FC > 0, na.rm = TRUE), sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Down" & r$nebula_log2FC > 0, na.rm = TRUE)),
    q05_up23_expected_sign = c(sum(r$glmm_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Up" & r$glmm_log2FC < 0, na.rm = TRUE), sum(r$nebula_q_BH136 < 0.05 & r$canon_dir == "DP140_loss_Up" & r$nebula_log2FC < 0, na.rm = TRUE)),
    sign_expected_136 = c(sum(sign(r$glmm_log2FC) == ifelse(r$canon_dir == "DP140_loss_Down", 1, -1), na.rm = TRUE), sum(sign(r$nebula_log2FC) == ifelse(r$canon_dir == "DP140_loss_Down", 1, -1), na.rm = TRUE)),
    n_singular = c(sum(r$glmm_singular, na.rm = TRUE), NA))))
  write.csv(sm, file.path(RES, "cw136_mixed_model_summary.csv"), row.names = FALSE)
  print(sm)
})
