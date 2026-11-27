#!/usr/bin/env Rscript
# SV4 (G12): cell-wise mdx23 vs mdx52 DE in every cell_type with >= 20 nuclei in each of mdx23 and
# mdx52, using the 136 settings (FindMarkers wilcox, min.pct 0.1, logfc.threshold 0.25, then
# Bonferroni p_val_adj < 0.05 and |avg_log2FC| > 0.25), and overlap with the canonical 136.
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 2-1 and 5-1 L05c): retargeted copy of the server
# original ~/projects/DMD-research/server_analysis_2026-09-29_cellwise_primary/sv4_cw_by_celltype.R (md5 a424291d07fafc239d6ad6fecb8b5c30).
# Edits, each marked "# DR":
#   1. the retargeted _common.R and _w2_extras.R next to this file (object DR_OBJ = the analysis object, output DR_STEP_OUT,
#      gene set from DR_SET_FILE or the L02w signature, listed in the outputs.sha256 of L02w); NA in cell_type refused
#   2. the cell types come from the driver, never from the data (audit C06-02): the table is built over DR_ALLOWED_TYPES
#      (main: the usable types of the 06 manifest; replay: the old 20, which is the old data-derived list); nuclei of
#      other types are left out of every count and test and listed in cw_by_celltype_scope.csv. An allowed type without
#      nuclei stops the step (it contradicts the 06 manifest)
#   3. animals at zero nuclei (addendum 2 B5): this step is nucleus-level (mdx23 vs mdx52 nuclei pooled per type, as
#      before), so a type with an animal at zero nuclei (main: Ependymal WT_3, DR_TYPES_ZERO_ANIMAL) is tested as before;
#      the animals at zero are listed per type in cw_by_celltype_scope.csv. In main the zero animals found in the data
#      must equal DR_TYPES_ZERO_ANIMAL (else the step stops)
#   4. L05_set_used.json records the set; cw_by_celltype_scope.csv is a new file. The two old output files keep their
#      names, columns and row rules ("136", "113", "23" in the column names count the set used)
#   5. a type with no DE gene (zero rows) no longer stops the step (the original `s$cell_type <- ct` fails on a zero-row
#      frame: found by the wave-2 smoke test; the old data had at least one DE gene in every tested type). Its row in
#      cw_by_celltype_overlap.csv shows n_DE = 0 and it adds no row to cw_by_celltype_DE_genes.csv
# Frozen-136 tracking: sv4_cw_by_celltype_old136.R.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_common.R"))  # DR 1
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_w2_extras.R"))  # DR 1
set.seed(42)
main_wrap("SV4/5: per-cell-type cell-wise DE vs 136", function() {
  can <- canon136()
  if (!nzchar(Sys.getenv("DR_SET_FILE"))) w2_listed_input(Sys.getenv("DR_SIGNATURE")); w2_set_record(can)   # DR 1, 4
  o <- readRDS(OBJ); DefaultAssay(o) <- "RNA"
  assert_analysis_object(o)   # DR 1
  allowed <- sort(trimws(strsplit(.dr_need("DR_ALLOWED_TYPES"), ",", fixed = TRUE)[[1]]))   # DR 2
  allowed <- allowed[nzchar(allowed)]; if (!length(allowed)) stop("DR_ALLOWED_TYPES is empty")   # DR 2
  zero_env <- trimws(strsplit(Sys.getenv("DR_TYPES_ZERO_ANIMAL"), ",", fixed = TRUE)[[1]]); zero_env <- sort(zero_env[nzchar(zero_env)])   # DR 3
  outside <- sort(setdiff(unique(o$cell_type), allowed))   # DR 2
  if (length(outside)) logm("left out (not in DR_ALLOWED_TYPES): %s (%d nuclei)", paste(outside, collapse = ","), sum(o$cell_type %in% outside))
  if (length(outside)) { o <- subset(o, cells = colnames(o)[o$cell_type %in% allowed]); gc() }   # DR 2: nuclei of the allowed types only
  tab <- table(factor(o$cell_type, levels = allowed), o$Condition)   # DR 2: rows = the allowed types
  if (any(rowSums(tab) == 0)) stop("allowed types without nuclei: ", paste(rownames(tab)[rowSums(tab) == 0], collapse = ","))   # DR 2
  if (!all(c("WT", "mdx23", "mdx52") %in% colnames(tab))) stop("the object does not hold the three genotypes")   # DR 2
  na <- table(factor(o$cell_type, levels = allowed), factor(o$Sample, levels = sort(unique(o$Sample))))   # DR 3
  zero_animals <- sapply(allowed, function(ct) paste(colnames(na)[na[ct, ] == 0], collapse = ";"))   # DR 3
  zero_data <- sort(allowed[nzchar(zero_animals)])   # DR 3
  if (Sys.getenv("DR_MODE") == "main" && !identical(zero_data, zero_env)) stop("types with an animal at zero nuclei in the data (", paste(zero_data, collapse = ","), ") differ from DR_TYPES_ZERO_ANIMAL (", paste(zero_env, collapse = ","), ")")   # DR 3
  if (length(zero_data)) logm("types with an animal at zero nuclei (nucleus-level test kept): %s", paste(zero_data, ":", zero_animals[zero_data], collapse = " "))   # DR 3
  print(tab)
  cts <- rownames(tab)[tab[, "mdx23"] >= 20 & tab[, "mdx52"] >= 20]
  skipped <- setdiff(rownames(tab), cts)
  logm("cell types tested %d; skipped (<20 nuclei in mdx23 or mdx52): %s", length(cts), paste(skipped, collapse = ","))
  summ <- list(); genes <- list()
  for (ct in cts) {
    sub <- subset(o, cells = colnames(o)[o$cell_type == ct & o$Condition %in% c("mdx23", "mdx52")])
    d <- run_fm(sub, "mdx23", "mdx52", min.pct = 0.1, logfc = 0.25)
    d$def136 <- apply_def(d)
    s <- d[d$def136 != "NS", ]
    s$cell_type <- rep(ct, nrow(s))   # DR 5: was `<- ct`, which stops on a type with no DE gene (0 rows); same values otherwise
    s$canon_dir <- can$dp140_effect[match(s$gene, can$gene)]
    s$in136_same_dir <- !is.na(s$canon_dir) & s$canon_dir == s$def136
    genes[[ct]] <- s
    summ[[ct]] <- data.frame(cell_type = ct, n_total = sum(o$cell_type == ct), n_WT = tab[ct, "WT"],
      n_mdx23 = tab[ct, "mdx23"], n_mdx52 = tab[ct, "mdx52"], n_tested_genes = nrow(d),
      n_DE = nrow(s), n_down_lower_in_mdx52 = sum(s$def136 == "DP140_loss_Down"), n_up_higher_in_mdx52 = sum(s$def136 == "DP140_loss_Up"),
      overlap136_same_dir = sum(s$in136_same_dir), overlap_down113_same_dir = sum(s$in136_same_dir & s$def136 == "DP140_loss_Down"),
      overlap_up23_same_dir = sum(s$in136_same_dir & s$def136 == "DP140_loss_Up"),
      overlap136_opposite_dir = sum(!is.na(s$canon_dir) & s$canon_dir != s$def136))
    logm("%s: %d nuclei (mdx23 %d, mdx52 %d) DE %d (down %d / up %d), 136 same-dir %d", ct, summ[[ct]]$n_total,
         summ[[ct]]$n_mdx23, summ[[ct]]$n_mdx52, nrow(s), summ[[ct]]$n_down_lower_in_mdx52, summ[[ct]]$n_up_higher_in_mdx52, summ[[ct]]$overlap136_same_dir)
  }
  sm <- do.call(rbind, summ); sm <- sm[order(-sm$n_DE), ]
  write.csv(sm, file.path(RES, "cw_by_celltype_overlap.csv"), row.names = FALSE)
  sc <- data.frame(cell_type = c(allowed, outside), allowed = c(rep(TRUE, length(allowed)), rep(FALSE, length(outside))),   # DR 2, 3, 4
                   n_total = c(rowSums(tab), rep(NA, length(outside))), n_WT = c(tab[, "WT"], rep(NA, length(outside))),
                   n_mdx23 = c(tab[, "mdx23"], rep(NA, length(outside))), n_mdx52 = c(tab[, "mdx52"], rep(NA, length(outside))),
                   tested = c(allowed %in% cts, rep(FALSE, length(outside))),
                   reason = c(ifelse(allowed %in% cts, "tested", "fewer than 20 nuclei in mdx23 or mdx52"), rep("not in DR_ALLOWED_TYPES (left out)", length(outside))),
                   animals_with_zero_nuclei = c(unname(zero_animals), rep(NA, length(outside))),
                   in_DR_TYPES_ZERO_ANIMAL = c(allowed %in% zero_env, outside %in% zero_env), stringsAsFactors = FALSE)
  if (file.exists(file.path(RES, "cw_by_celltype_scope.csv"))) stop("refusing to overwrite cw_by_celltype_scope.csv")
  write.csv(sc, file.path(RES, "cw_by_celltype_scope.csv"), row.names = FALSE)   # DR 4
  gl <- do.call(rbind, genes)
  write.csv(gl[, c("cell_type", "gene", "def136", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "n_ident.1", "n_ident.2", "canon_dir", "in136_same_dir")],
            file.path(RES, "cw_by_celltype_DE_genes.csv"), row.names = FALSE)
})
