# Shared settings for the doublet reanalysis of the mouse sci-RNA-seq3 data (2026-10-20).
# Fixed settings come from Analysis/2026-10-20_doublet_reanalysis/PREREGISTRATION.md (section 2) and the readings of
# PREREGISTRATION_ADDENDUM_1 (A1-A5). Do not edit them here without an addendum to the preregistration.
# Server copy: ${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/_common.R
# Local copy:  Analysis/2026-10-20_doublet_reanalysis/server_scripts/_common.R (identical)
# Revised 2026-10-20 after the audit script review (review record script_review, F01-F20; changelog
# review record fixes_2026-10-20).

PROJ      <- paste0(Sys.getenv("DMD_SCI3_ROOT"))
OLD_DIR   <- file.path(PROJ, "R_output")                       # read only
OUT_ROOT  <- file.path(PROJ, "doublet_reanalysis_2026-10-20")  # every output goes under here
SCRIPT_DIR <- file.path(PROJ, "scripts", "doublet_reanalysis_2026-10-20")

# Frozen inputs, read only. The md5 sums were recorded by the 00 probe on 2026-10-20 08:54 JST; every step that reads one
# of these files checks its md5 first (read_frozen_rds) and stops on a mismatch (F07).
OBJ_ORIGINAL <- file.path(OLD_DIR, "seurat_object_original.rds")      # 90,707 nuclei before QC
OBJ_ORIGINAL_MD5 <- "06efd82d8d1fb15992dd2f82d502e2ea"
OBJ_OLD      <- file.path(OLD_DIR, "seurat_object_withCelltype.rds")  # 83,364 nuclei, cell_type, 42 clusters
OBJ_OLD_MD5  <- "38dfa88e2069746d178433025d5785f3"
C2C_CSV      <- file.path(PROJ, "Cluster2Celltype.csv")               # 42 clusters -> 20 cell types (2025-10-23)
C2C_MD5      <- "5c42f0e0d5a675585f2c5ad734c75ae9"
# PN_L6_Htr2c sub-cluster labels (sc0-sc3, column "subcluster" = 0..3), 3,482 nuclei.
# Written by pb_modules.R on ncnp-trx40 (~/projects/DMD-research/reaudit_2026-09-03/, 2026-09-03);
# an identical copy (same md5) sits on ncnp-linux under geo_2026-10-15 and locally under
# Analysis/2026-09-03_full_reaudit/K_pb_modules/data/.
SUBCLUSTER_CSV <- paste0(Sys.getenv("DMD_SERVER_ROOT"), "/geo_2026-10-15/PN_L6_Htr2c_subclusters_markers_modules.csv")
SUBCLUSTER_MD5 <- "f7158685293bd2bd6e660905c3d61491"
SUBCLUSTER_ORIGIN <- "ncnp-trx40:~/projects/DMD-research/reaudit_2026-09-03/PN_L6_Htr2c_subclusters_markers_modules.csv (pb_modules.R, 2026-09-03)"

# Animal order fixes the seed of each animal: set.seed(SEED_BASE + animal_index).
ANIMALS   <- c(paste0("WT_", 1:4), paste0("mdx23_", 1:4), paste0("mdx52_", 1:4))
GENOTYPES <- c("WT", "mdx23", "mdx52")
SEED_BASE <- 20261020

# QC of 030 lines 240-243 and the expected counts
N_QC_EXPECTED  <- 84157
N_OLD_EXPECTED <- 83364
N_MISSING_EXPECTED <- 793
N_SUBCLUSTER_EXPECTED <- 3482

# DoubletFinder 2.0.3 settings (preregistration section 2)
DF_PN    <- 0.25
DF_PCS   <- 1:50
DF_RATES <- c(r05 = 0.05, r10 = 0.10, r15 = 0.15)
PRIMARY_RATE <- "r10"
SCDBL_DBR <- 0.10
# Random numbers (addendum A4, F01): 01 calls RNGkind("L'Ecuyer-CMRG") before any set.seed, and paramSweep_v3 always runs
# with this many fork workers. The worker count is a constant, not min(threads, 6): mclapply hands each worker its own
# stream, so the artificial doublets depend on the number of workers.
DF_SWEEP_CORES <- 6L
DF_RNG_KIND <- "L'Ecuyer-CMRG"
PK_PREREG_EDGES <- c(5e-04, 0.30)   # the grid ends named in the preregistration (literal reading of 3-1a, reported)
PK_TESTED_EDGES <- c(0.005, 0.30)   # the ends DoubletFinder 2.0.3 actually tests at 4,870-9,351 nuclei (addendum A1)
TRANSFER_MIN_SCORE <- 0.5
HTR2C_CLUSTERS <- c("14", "18", "40")
HTR2C_TYPE <- "PN_L6_Htr2c"

# Readings of the rules that the addendum fixes. The constant decides PASS/FAIL; 04 prints every reading.
#   RULE_3_1B "addendum": per animal, distinct pANN values >= min(100, ceiling((k + 1) / 2)), k = round(nCells_total * pK),
#             nCells_total = n + round(n / (1 - pN) - n) (doubletFinder_v3 2.0.3, read on ncnp-linux)   [addendum A2]
#             "literal":  >= 100 distinct pANN values in every animal
#   RULE_3_2B "scaled":  no group above 0.10 * (overall called fraction / 0.043)                        [addendum A3 (b)]
#             "literal": no group above 0.10
#             "info":    groups above 10% are listed, not part of the gate
RULE_3_1B <- "addendum"
RULE_3_2B <- "scaled"
CAO_THRESHOLD <- 0.10
CAO_DETECTED_FRACTION <- 0.043      # Scrublet-detected doublets in Cao et al. 2019 (PMC6434952, Methods)
stopifnot(RULE_3_1B %in% c("addendum", "literal"), RULE_3_2B %in% c("scaled", "literal", "info"))

# stop_if stops when the predicate is TRUE, and also when the predicate itself is invalid (NA, not logical, not length 1):
# a check that cannot be evaluated is a failed check (audit R03).
stop_if <- function(cond, ...) {
  if (!is.logical(cond) || length(cond) != 1 || is.na(cond))
    stop("invalid check (", if (!is.logical(cond)) class(cond)[1] else if (length(cond) != 1) paste("length", length(cond)) else "NA",
         ") for: ", ..., call. = FALSE)
  if (cond) stop(..., call. = FALSE)
  invisible(FALSE)
}

# ---------------------------------------------------------------- paths and writes (F19)
# realpath -m: resolves symlinks and "..", whether or not the path exists (same as the shell drivers).
real_path <- function(p) {
  r <- suppressWarnings(system2("realpath", c("-m", shQuote(path.expand(p))), stdout = TRUE, stderr = FALSE))
  stop_if(length(r) != 1 || !nzchar(r), "realpath failed for ", p)
  r
}
.root_real <- function() real_path(OUT_ROOT)
check_under_root <- function(p) {
  root <- .root_real()
  stop_if(!startsWith(p, paste0(root, "/")), "refusing to write outside ", root, ": ", p)
  stop_if(p == real_path(OLD_DIR) || startsWith(p, paste0(real_path(OLD_DIR), "/")), "refusing to write into R_output: ", p)
  p
}
# The output folder: normalized and checked before it is created.
prep_out_dir <- function(d) {
  d <- check_under_root(real_path(d))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}
# Every write goes through out_path(): under OUT_ROOT, never under R_output, and never onto an existing file.
out_path <- function(dir, file) {
  p <- check_under_root(real_path(file.path(dir, file)))
  stop_if(file.exists(p), "refusing to overwrite an existing output: ", p)
  p
}

md5_of <- function(f) unname(tools::md5sum(f))

check_md5 <- function(f, expected) {
  m <- md5_of(f)
  stop_if(!identical(m, expected), "md5 mismatch for ", f, ": ", m, " (expected ", expected, ")")
  m
}

# Frozen RDS files are read only after their md5 matches the value recorded above.
FROZEN_MD5 <- c(setNames(OBJ_ORIGINAL_MD5, OBJ_ORIGINAL), setNames(OBJ_OLD_MD5, OBJ_OLD))
read_frozen_rds <- function(f) {
  stop_if(!f %in% names(FROZEN_MD5), "not a frozen input: ", f)
  check_md5(f, FROZEN_MD5[[f]])
  readRDS(f)
}

parse_args <- function(defaults) {
  a <- commandArgs(TRUE)
  out <- defaults
  i <- 1
  while (i <= length(a)) {
    key <- sub("^--", "", a[i])
    stop_if(!key %in% names(defaults), "unknown argument: ", a[i])
    stop_if(i + 1 > length(a), "argument without a value: ", a[i])
    out[[key]] <- a[i + 1]
    i <- i + 2
  }
  out
}

logf <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

# Restores the 84,157 QC-passed nuclei from the 90,707 (030 lines 228-243) and stops unless the count matches.
load_qc_object <- function() {
  suppressMessages(library(Seurat))
  o <- read_frozen_rds(OBJ_ORIGINAL)
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^mt-")
  o[["percent.ribo"]] <- PercentageFeatureSet(o, pattern = "^Rpl|^Rps")
  keep <- o$nFeature_RNA > 200 & o$nFeature_RNA < 10000 & o$percent.mt < 5
  stop_if(sum(keep) != N_QC_EXPECTED, "QC left ", sum(keep), " nuclei, expected ", N_QC_EXPECTED)
  o <- subset(o, cells = colnames(o)[keep])
  stop_if(ncol(o) != N_QC_EXPECTED, "subset left ", ncol(o), " nuclei")
  stop_if(!all(o$Sample %in% ANIMALS), "unexpected Sample values: ", paste(setdiff(unique(o$Sample), ANIMALS), collapse = ","))
  check_sample_condition(as.character(o$Sample), as.character(o$Condition), "QC object")
  o
}
qc_table <- function(o) data.frame(barcode = colnames(o), Sample = as.character(o$Sample), Condition = as.character(o$Condition),
                                   nCount_RNA = as.numeric(o$nCount_RNA), stringsAsFactors = FALSE)

# Old labels for the shared barcodes (cell_type, seurat_clusters) from the frozen 83,364-nucleus object.
old_labels <- function(old) {
  data.frame(barcode = colnames(old), old_cell_type = as.character(old$cell_type),
             old_cluster = as.character(old$seurat_clusters), stringsAsFactors = FALSE)
}

write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

write_session <- function(dir, name) {
  writeLines(capture.output(sessionInfo()), out_path(dir, paste0(name, "_sessionInfo.txt")))
}

# ---------------------------------------------------------------- assertions on the stage-1 tables (F07)
genotype_from_name <- function(a) sub("_[0-9]+$", "", a)

# One genotype per animal, matching the animal's name (WT_1 -> WT, mdx23_2 -> mdx23, ...).
check_sample_condition <- function(sample, condition, what) {
  stop_if(anyNA(sample) || anyNA(condition), what, ": NA in Sample or Condition")
  s2c <- unique(data.frame(s = sample, c = condition, stringsAsFactors = FALSE))
  stop_if(anyDuplicated(s2c$s) > 0, what, ": a Sample maps to more than one Condition")
  stop_if(!all(s2c$c %in% GENOTYPES), what, ": unexpected Condition values")
  stop_if(any(genotype_from_name(s2c$s) != s2c$c), what, ": Condition does not match the animal name: ",
          paste(s2c$s[genotype_from_name(s2c$s) != s2c$c], collapse = ","))
  invisible(s2c)
}

# 01 per-nucleus table. qc = qc_table() of the 84,157 nuclei, old_lab = old_labels() of the frozen 83,364-nucleus object.
# partial = TRUE (smoke test only) allows a table that covers some nuclei or animals; the values in it are checked as strictly.
validate_calls <- function(calls, qc, old_lab, partial) {
  need <- c("barcode", "animal", "genotype", "in_old_set", "old_cell_type", "old_cluster", "pK", "pANN",
            "DF_r05", "DF_r10", "DF_r15", "scDbl_score", "scDbl_class", "nUMI")
  stop_if(!all(need %in% colnames(calls)), "calls: missing columns ", paste(setdiff(need, colnames(calls)), collapse = ","))
  stop_if(nrow(calls) == 0, "calls: empty table")
  for (cc in c("barcode", "animal", "genotype", "in_old_set", "pK", "pANN", "DF_r05", "DF_r10", "DF_r15", "scDbl_score", "scDbl_class", "nUMI"))
    stop_if(anyNA(calls[[cc]]), "calls: NA in column ", cc)
  stop_if(anyDuplicated(calls$barcode) > 0, "calls: duplicated barcodes")
  stop_if(!all(calls$barcode %in% qc$barcode), "calls: ", sum(!calls$barcode %in% qc$barcode), " barcodes outside the QC set")
  stop_if(!all(calls$animal %in% ANIMALS), "calls: unknown animals")
  if (!partial) {
    stop_if(nrow(calls) != N_QC_EXPECTED || !setequal(calls$barcode, qc$barcode), "calls: barcode set differs from the 84,157 QC nuclei")
    stop_if(!setequal(unique(calls$animal), ANIMALS), "calls: not the 12 animals")
  }
  iq <- match(calls$barcode, qc$barcode)
  stop_if(any(calls$animal != qc$Sample[iq]), "calls: animal differs from the QC object's Sample")
  stop_if(any(calls$genotype != qc$Condition[iq]), "calls: genotype differs from the QC object's Condition")
  check_sample_condition(calls$animal, calls$genotype, "calls")
  stop_if(!is.numeric(calls$nUMI) || any(abs(calls$nUMI - qc$nCount_RNA[iq]) > 1e-6), "calls: nUMI differs from nCount_RNA of the frozen QC object")
  stop_if(!is.logical(calls$in_old_set), "calls: in_old_set is not logical")
  stop_if(any(calls$in_old_set != (calls$barcode %in% old_lab$barcode)), "calls: in_old_set disagrees with the old object")
  # old labels: complete and identical to the frozen object for the old nuclei, NA for the others
  io <- match(calls$barcode, old_lab$barcode); o_ <- calls$in_old_set
  stop_if(anyNA(calls$old_cell_type[o_]) || anyNA(calls$old_cluster[o_]), "calls: NA in the old labels of old nuclei")
  stop_if(any(as.character(calls$old_cell_type[o_]) != old_lab$old_cell_type[io[o_]]), "calls: old_cell_type differs from the frozen object")
  stop_if(any(as.character(calls$old_cluster[o_]) != old_lab$old_cluster[io[o_]]), "calls: old_cluster differs from the frozen object")
  stop_if(any(!is.na(calls$old_cell_type[!o_])) || any(!is.na(calls$old_cluster[!o_])), "calls: old labels on nuclei outside the old set")
  for (r in c("DF_r05", "DF_r10", "DF_r15"))
    stop_if(!all(calls[[r]] %in% c("Singlet", "Doublet")), "calls: column ", r, " holds values other than Singlet/Doublet")
  stop_if(!all(calls$scDbl_class %in% c("singlet", "doublet")), "calls: scDbl_class holds values other than singlet/doublet")
  stop_if(!is.numeric(calls$pANN) || !all(is.finite(calls$pANN)) || any(calls$pANN < 0 | calls$pANN > 1), "calls: pANN not finite in [0, 1]")
  stop_if(!is.numeric(calls$scDbl_score) || !all(is.finite(calls$scDbl_score)) || any(calls$scDbl_score < 0 | calls$scDbl_score > 1), "calls: scDbl_score not finite in [0, 1]")
  stop_if(!is.numeric(calls$pK) || !all(is.finite(calls$pK)) || any(calls$pK <= 0 | calls$pK > 0.3), "calls: pK not finite in (0, 0.3]")
  stop_if(any(tapply(calls$pK, calls$animal, function(x) length(unique(x))) != 1), "calls: more than one pK in an animal")
  stop_if(any(calls$DF_r05 == "Doublet" & calls$DF_r10 != "Doublet") || any(calls$DF_r10 == "Doublet" & calls$DF_r15 != "Doublet"),
          "calls: DoubletFinder calls not nested across rates")
  stop_if(!all(is.finite(calls$nUMI)) || any(calls$nUMI <= 0), "calls: nUMI not finite and positive")
  invisible(TRUE)
}

# 01 per-animal table: one row per animal, equal to a recount of the per-nucleus table (audit F07, R03, R09).
validate_per_animal <- function(pa, calls, partial) {
  need <- c("animal", "genotype", "animal_index", "seed", "n", "n_in_old_set", "pK", "n_tied_max", "edge_grid", "edge_for_rule",
            "nCells_total", "k", "pANN_distinct", "pANN_distinct_required_addendum", "calls_r05", "calls_r10", "calls_r15", "scDbl_calls",
            "median_UMI_doublet_r10", "median_UMI_singlet_r10",
            paste0(rep(c("pANN_threshold_", "n_above_threshold_", "n_tied_at_threshold_", "n_taken_from_tie_"), each = 3), c("r05", "r10", "r15")))
  stop_if(!all(need %in% colnames(pa)), "per-animal: missing columns ", paste(setdiff(need, colnames(pa)), collapse = ","))
  stop_if(nrow(pa) == 0 || anyNA(pa[, need]), "per-animal: empty table or NA in a required column")
  stop_if(anyDuplicated(pa$animal) > 0, "per-animal: duplicated animals")
  stop_if(!setequal(pa$animal, unique(calls$animal)), "per-animal and per-nucleus tables cover different animals")
  if (!partial) stop_if(!setequal(pa$animal, ANIMALS), "per-animal: not the 12 animals")
  check_sample_condition(pa$animal, pa$genotype, "per-animal")
  stop_if(!all(is.finite(pa$k)) || !all(is.finite(pa$nCells_total)) || any(pa$k < 1), "per-animal: k or nCells_total not finite")
  same <- function(a, b) length(a) == 1 && length(b) == 1 && !is.na(a) && !is.na(b) && abs(a - b) <= 1e-9 * max(1, abs(a))
  for (a in pa$animal) {
    x <- calls[calls$animal == a, ]; p <- pa[pa$animal == a, ]
    d10 <- x$DF_r10 == "Doublet"; sd <- x$scDbl_class == "doublet"
    chk <- c(n = same(p$n, nrow(x)), n_in_old_set = same(p$n_in_old_set, sum(x$in_old_set)),
             calls_r05 = same(p$calls_r05, sum(x$DF_r05 == "Doublet")), calls_r10 = same(p$calls_r10, sum(d10)),
             calls_r15 = same(p$calls_r15, sum(x$DF_r15 == "Doublet")), scDbl_calls = same(p$scDbl_calls, sum(sd)),
             pK = length(unique(x$pK)) == 1 && same(p$pK, unique(x$pK)), pANN_distinct = same(p$pANN_distinct, length(unique(x$pANN))),
             genotype = identical(p$genotype, unique(x$genotype)), seed = same(p$seed, SEED_BASE + match(a, ANIMALS)),
             animal_index = same(p$animal_index, match(a, ANIMALS)),
             median_UMI_doublet_r10 = same(p$median_UMI_doublet_r10, median(x$nUMI[d10])),
             median_UMI_singlet_r10 = same(p$median_UMI_singlet_r10, median(x$nUMI[!d10])),
             nCells_total = same(p$nCells_total, p$n + round(p$n / (1 - DF_PN) - p$n)),
             k = same(p$k, round(p$nCells_total * p$pK)),
             pANN_distinct_required_addendum = same(p$pANN_distinct_required_addendum, min(100, ceiling((p$k + 1) / 2))),
             pANN_at_most_k_plus_1 = p$pANN_distinct <= p$k + 1,
             edge_for_rule = identical(as.logical(p$edge_for_rule), as.logical(p$edge_grid) | p$n_tied_max > 1))
    for (r in c("r05", "r10", "r15")) {   # boundary of the pANN ranking at each rate (R09)
      dd <- x[[paste0("DF_", r)]] == "Doublet"; thr <- min(x$pANN[dd]); ab <- sum(x$pANN > thr); ti <- sum(x$pANN == thr)
      chk[paste0("boundary_", r)] <- same(p[[paste0("pANN_threshold_", r)]], thr) && same(p[[paste0("n_above_threshold_", r)]], ab) &&
        same(p[[paste0("n_tied_at_threshold_", r)]], ti) && same(p[[paste0("n_taken_from_tie_", r)]], sum(dd) - ab) &&
        all(dd[x$pANN > thr]) && !any(dd[x$pANN < thr])
    }
    stop_if(!all(chk), "per-animal table differs from a recount of the per-nucleus table for ", a, ": ", paste(names(chk)[!chk], collapse = ","))
  }
  invisible(TRUE)
}

# 02 transfer table: exactly the QC nuclei outside the old set, with consistent assignment columns.
validate_transfer <- function(tr, qc, old_set, smoke) {
  need <- c("barcode", "animal", "genotype", "assigned", "pred_cell_type_score", "cell_type", "cluster", "subcluster", "min_score_used", "ref_n")
  stop_if(!all(need %in% colnames(tr)), "transfer: missing columns ", paste(setdiff(need, colnames(tr)), collapse = ","))
  stop_if(anyNA(tr$barcode) || anyDuplicated(tr$barcode) > 0, "transfer: barcodes missing or duplicated")
  stop_if(anyNA(tr$animal) || anyNA(tr$genotype), "transfer: NA in animal or genotype")
  stop_if(nrow(tr) != N_MISSING_EXPECTED || !setequal(tr$barcode, setdiff(qc$barcode, old_set)),
          "transfer: barcode set is not the QC nuclei minus the old set")
  iq <- match(tr$barcode, qc$barcode)
  stop_if(any(tr$animal != qc$Sample[iq]) || any(tr$genotype != qc$Condition[iq]), "transfer: animal or genotype differs from the QC object")
  stop_if(!is.logical(tr$assigned) || anyNA(tr$assigned), "transfer: assigned is not a complete logical column")
  ms <- unique(tr$min_score_used)
  stop_if(length(ms) != 1 || !is.finite(ms), "transfer: min_score_used missing")
  stop_if(!smoke && ms != TRANSFER_MIN_SCORE, "transfer: min score ", ms, " differs from the preregistered ", TRANSFER_MIN_SCORE, " outside a smoke test")
  stop_if(!identical(tr$assigned, is.finite(tr$pred_cell_type_score) & tr$pred_cell_type_score >= ms), "transfer: assigned disagrees with the scores")
  stop_if(any(is.na(tr$cell_type) == tr$assigned), "transfer: cell_type must be set exactly for the assigned nuclei")
  stop_if(any(!is.na(tr$cluster) & !tr$assigned), "transfer: cluster on an unassigned nucleus")
  stop_if(any(!is.na(tr$cluster) & !tr$cluster %in% as.character(0:41)), "transfer: cluster outside 0-41")
  stop_if(any(!is.na(tr$subcluster) & (!tr$subcluster %in% as.character(0:3) | !tr$cell_type %in% HTR2C_TYPE)),
          "transfer: sub-cluster outside 0-3 or on a nucleus outside PN_L6_Htr2c")
  invisible(TRUE)
}

# Smoke-test markers carried by the tables (F20: a smoke manifest can never open the downstream gate).
smoke_reasons <- function(pa = NULL, tr = NULL, partial = FALSE, extra = character(0)) {
  r <- extra
  if (isTRUE(partial)) r <- c(r, "partial calls")
  if (!is.null(pa) && (any(pa$max_nuclei > 0) || !setequal(pa$animal, ANIMALS))) r <- c(r, "01 subsampled or not all 12 animals")
  if (!is.null(tr) && (any(tr$ref_n > 0) || any(tr$min_score_used != TRANSFER_MIN_SCORE))) r <- c(r, "02 reference subsampled or score override")
  unique(r)
}
