#!/usr/bin/env Rscript
# SV3 (G17): nucleus-level negative-binomial mixed models for the 136 genes in PN_L6_Htr2c:
#   count ~ genotype + offset(log(nCount_RNA)) + (1 | Sample)
# Primary: lme4::glmer.nb (Laplace, bobyqa). Secondary: nebula (NBGMM, method "LN"; HL refit when
# LN flags non-convergence). glmmTMB is not installed and was not installed.
# Coefficient = log(mean ratio) of ident.1 over reference; reported as log2 (beta / log(2)).
# Contrasts: mdx23 vs mdx52 (reference mdx52), mdx23 vs WT (reference WT).
source(file.path(path.expand("~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary"), "_common.R"))
suppressPackageStartupMessages({ library(lme4); library(nebula); library(parallel) })
set.seed(42)
NCORES <- as.integer(Sys.getenv("SV3_CORES", "10"))
main_wrap("SV3/5: NB mixed models for 136 (glmer.nb + nebula)", function() {
  logm("lme4 %s | nebula %s | cores %d", packageVersion("lme4"), packageVersion("nebula"), NCORES)
  can <- canon136()
  ntest <- as.integer(Sys.getenv("SV3_TEST_NGENES", "0"))  # >0 only for a smoke test; output then goes to *_TEST files
  if (ntest > 0) { can <- can[unique(c(which(can$dp140_effect == "DP140_loss_Down")[1:ntest], which(can$dp140_effect == "DP140_loss_Up")[1:2])), ]; RES <- file.path(PROJ, "test") ; dir.create(RES, showWarnings = FALSE) }
  o <- readRDS(OBJ)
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
    nbd <- data.frame(gene = s$gene, nebula_beta = s[[paste0("logFC_", cn)]], nebula_se = s[[paste0("se_", cn)]],
                      nebula_p = s[[paste0("p_", cn)]], nebula_animal_var = nb$overdispersion$Subject,
                      nebula_cell_overdisp = nb$overdispersion$Cell, nebula_convergence = nb$convergence, nebula_method = "LN")
    badn <- which(nbd$nebula_convergence != 1)
    if (length(badn)) {
      hl <- nebula(Yo[nbd$gene[badn], , drop = FALSE], id = as.character(mdo$Sample), pred = X, offset = exp(mdo$off),
                   model = "NBGMM", method = "HL", ncore = min(NCORES, 8), verbose = FALSE)
      sh <- hl$summary; ii <- match(sh$gene, nbd$gene)
      nbd$nebula_beta[ii] <- sh[[paste0("logFC_", cn)]]; nbd$nebula_se[ii] <- sh[[paste0("se_", cn)]]
      nbd$nebula_p[ii] <- sh[[paste0("p_", cn)]]; nbd$nebula_animal_var[ii] <- hl$overdispersion$Subject
      nbd$nebula_cell_overdisp[ii] <- hl$overdispersion$Cell; nbd$nebula_convergence[ii] <- hl$convergence
      nbd$nebula_method[ii] <- "HL(refit after LN non-convergence)"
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
    out[[nm]] <- r
    logm("%s: glmer.nb converged %d/136; q<0.05 (converged-only BH) %d; nebula conv==1 %d",
         nm, sum(r$glmm_converged), sum(r$glmm_q_BH136 < 0.05, na.rm = TRUE), sum(r$nebula_convergence == 1))
  }
  res <- do.call(rbind, out)
  cols <- c("contrast", "ident.1", "reference", "n_ident.1", "n_reference", "gene", "canon_dir",
            "glmm_log2FC", "glmm_se_log2", "glmm_p", "glmm_q_BH136", "glmm_q_BH136_all", "glmm_converged", "glmm_singular",
            "glmm_animal_var", "glmm_theta", "glmm_messages",
            "nebula_log2FC", "nebula_se_log2", "nebula_p", "nebula_q_BH136", "nebula_convergence", "nebula_method",
            "nebula_animal_var", "nebula_cell_overdisp")
  write.csv(res[, cols], file.path(RES, "cw136_mixed_model.csv"), row.names = FALSE)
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
