#!/usr/bin/env Rscript
# 06 Design A labels for the six cell types that failed rule 3-2 (PREREGISTRATION.md addendum 2, B1-B7), 2026-10-20.
#
# What it does (each rule sits in one named constant or function below, so that a change of the addendum is one edit):
#   B1  sets: S = the 73,336 labelled singlets of the primary caller (scDblFinder; the scDbl object named by the 04
#       manifest), one-to-one with 04_recluster_labels.tsv; t0 = their cell_type; O = label_source "old" (72,659);
#       A = t0 in the six design-A types (24,065); B = t0 in the 14 design-B types (49,271); PN_L6_Htr2c 3,298.
#   B2  the frozen stage-1 re-clustering (04_recluster_labels.tsv, md5 RECLUSTER_MD5, 44 new clusters) is used as is.
#   B3  annotation of each new cluster by a strict majority of t0 over O (2 n(k,t) > n(k)); fixed marker panels with fixed
#       denominators; a nucleus scores (panel genes with raw count >= 1) / (panel size); reference R_t = S n O with t0 = t in
#       the old clusters of t that passed 3-2a/b under the primary caller (derived from 04_doublet_fraction_by_group.tsv and
#       the 04 manifest's thresholds, asserted equal to REF_CLUSTERS_EXPECTED); pooled means; cluster mean over every S
#       nucleus in the cluster; conditions 1 and 2 decided exactly on the unrounded values (integer cross-multiplication).
#   B4  relabelling per nucleus: B nuclei keep t0, sub-cluster and old cluster; A nuclei take the annotation of their new
#       cluster when it is a design-A type whose markers are consistent, otherwise no cell type. The result is fixed as
#       cell_type_candidate (provisional t1). Type status, decided once in this order (audit AR01): unevaluated (the type's
#       reference is not evaluable: no nuclei, mean 0, or not finite) > pending (retention on cell_type_candidate below 50%;
#       exactly 50% is kept) > usable; the 14 design-B types are usable. P = unevaluated or pending types; cell_type = NA
#       when the candidate is unassigned or in P (inflow into a P type included; nuclei that left a P type for a usable type
#       follow their destination); retention is not recomputed after P is set; analysis_eligible = !is.na(cell_type).
#       06 finishes, writes the manifest and exits with status 3 when P is not empty. Barcode-set equality of each of the
#       14 types is checked in both objects. Cluster-level "unevaluated" (condition 1 or 2) and type-level "unevaluated"
#       are separate flags (cluster: status in 06_marker_check_by_cluster.tsv; type: status and status_reason).
#   B5  columns cell_type_stage1, cell_type_candidate, cell_type (NA = unassigned or in P), label_source_stage1,
#       reannotation_reason, analysis_eligible, design, old_cluster42, new_cluster, display_cluster; two objects, both in
#       the manifest with path, md5, nucleus count and barcode-list md5: all S nuclei (L00, L01, L13, L14) and
#       analysis_eligible only (per-type analyses, 05 PN_L6_Htr2c, L15 grouped by display_cluster).
#   B6  sensitivity variants (scDbl_no793, DF05, DF15) keep their stage-1 objects, labels and nucleus sets; the manifest
#       lists them with the 14 design-B types allowed and no six-type labels.
#   B7  audit tables and 06_manifest.json (the 04 verdict copied unchanged; per-type design and status; variants; smoke
#       flag; md5 of every input and output; the commit of addendum 2). 06 never writes the downstream gate.
#
# Exit status: 0 = every design-A type usable; 3 = finished, manifest written, at least one type pending or unevaluated
# (the author decides; a new threshold needs another addendum); 1 = a check failed (nothing usable written).
#
#   Rscript 06_design_A_labels.R --addendum_commit <commit of PREREGISTRATION.md holding addendum 2>
#           [--stage1 <stage1 dir>] [--out <dir, default stage1b_designA>] [--save TRUE] [--notify TRUE]
# Smoke-test options (each needs --smoke TRUE; the output must lie under smoke_test/; the manifest then carries smoke = true
# and can never open the downstream gate):
#   --smoke_animals WT_1,mdx52_1   marker scoring, relabelling and objects on these animals only (sets are still checked
#                                  on the full tables)
#   --smoke_counts synthetic|real  synthetic (default) replaces the panel counts by seeded Poisson counts, so that no real
#                                  marker value of B3 is computed before addendum 2 is committed
#   --recluster <file>             another re-clustering table; --smoke_allow_input_md5 TRUE turns its md5 mismatch into a
#                                  smoke reason so that the later checks can be exercised
#   --smoke_rename_gene Aqp4=Aqp4x renames a panel gene in the count rows (tests the missing-gene stop)
#   --smoke_inject_b_swap TRUE     swaps the labels of one PN_L6_Htr2c and one PN_L6_IT nucleus after relabelling (counts
#                                  unchanged; tests the barcode-set equality check)
#   --smoke_force_fail_clusters 17,24,43  marks these clusters as failing the marker check (tests the pending path)
#   --smoke_zero_panel Microglia   sets the synthetic counts of that panel to 0 (tests the unevaluated paths)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
SELF <- real_path(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
S1 <- file.path(OUT_ROOT, "stage1")
args <- parse_args(list(stage1 = S1, out = file.path(OUT_ROOT, "stage1b_designA"), addendum_commit = "", save = "TRUE", notify = "TRUE",
                        smoke = "FALSE", smoke_animals = "", smoke_counts = "synthetic", recluster = "", smoke_allow_input_md5 = "FALSE",
                        smoke_rename_gene = "", smoke_inject_b_swap = "FALSE", smoke_force_fail_clusters = "", smoke_zero_panel = ""))

# ================================================================ rules of addendum 2 (change only with an addendum)
M04_MD5         <- "01efc977c1b599211a84584eeae9a0b6"   # stage1/04_manifest.json read for addendum 2
RECLUSTER_MD5   <- "a4817f0e940fec9e98d905bc886a08b7"   # B2: stage1/04_recluster_labels.tsv
PRIMARY_CALLER  <- "scDbl_class"                         # rule 3-1 failed: scDblFinder is the primary caller
PRIMARY_VARIANT <- "scDbl"                               # 04 manifest objects.main
PRIMARY_OBJ_MD5 <- "e1721f07c531bc4b6fe89f1b4f9a7dff"   # seurat_object_withCelltype_singlets_scDbl.rds
DESIGN_A_TYPES  <- c("Astrocyte", "IN_Pvalb", "Microglia", "ODC", "OPC", "PN_L6_CT")
DESIGN_B_TYPES  <- c("PN_L6_Htr2c", "PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_IT", "IN_Cck", "IN_Lamp5", "IN_Sst", "IN_Vip",
                     "Endothelial", "Ependymal", "Fibroblast", "Meningeal", "Pericyte")
EXPECTED_SETS   <- c(S = 73336, O = 72659, A = 24065, B = 49271, PN_L6_Htr2c = 3298)     # B1, on the full tables
EXPECTED_PN_SUBCLUSTERS <- c("0" = 1725, "1" = 1084, "2" = 351, "3" = 138)               # B4, kept unchanged
REF_CLUSTERS_EXPECTED <- list(Astrocyte = c("7", "30"), IN_Pvalb = "11", Microglia = "26", ODC = c("9", "34"),
                              OPC = "15", PN_L6_CT = c("1", "28"))                         # B3, asserted after derivation
PANELS <- list(Astrocyte = c("Aqp4", "Gja1", "Slc1a3", "Aldh1l1"), Microglia = c("C1qa", "Csf1r", "P2ry12", "Cx3cr1"),
               ODC = c("Mog", "Mag", "Plp1", "Mobp"), OPC = c("Pdgfra", "Cspg4", "Olig1"),
               IN_Pvalb = c("Pvalb", "Gad1", "Gad2", "Lhx6"), PN_L6_CT = c("Slc17a7", "Foxp2", "Tle4", "Syt6"))
PANEL_SIZES     <- c(Astrocyte = 4, Microglia = 4, ODC = 4, OPC = 3, IN_Pvalb = 4, PN_L6_CT = 4)   # fixed denominators
PAN_NEURONAL    <- c("Snap25", "Syt1", "Rbfox3")
GLIAL_TYPES     <- c("Astrocyte", "Microglia", "ODC", "OPC")
NEURONAL_TYPES  <- c("IN_Pvalb", "PN_L6_CT")
GLIAL_UNION     <- unique(unlist(PANELS[GLIAL_TYPES], use.names = FALSE))
GLIAL_UNION_SIZE <- 15
DETECT_MIN_COUNT <- 1                                    # raw count >= 1 = detected
COND1_FRACTION  <- c(num = 1, den = 2)                   # condition 1: cluster own mean >= 1/2 x reference mean
COND2_RATIO     <- 2                                     # condition 2: x <= 2 r ...
COND2_DIFF      <- c(num = 1, den = 20)                  # ... or x - r <= 0.05
RETENTION_MIN   <- c(num = 1, den = 2)                   # B4: retention below 1/2 -> pending (exactly 1/2 is kept)
REASONS <- c("unchanged", "reassigned", "majority_14type", "no_annotation", "unevaluated", "marker_inconsistent", "pending")

opposite_panel <- function(t) if (t %in% GLIAL_TYPES) "pan_neuronal" else "glial_union"
# B3 annotation: strict majority of t0 over the old nuclei of the cluster; none at exactly 50%, none without old nuclei.
annotate_one <- function(t0_old) {
  n <- length(t0_old)
  if (n == 0) return(list(annotation = NA_character_, reason = "no old nuclei", top = NA_character_, top_n = 0L, second = NA_character_, second_n = 0L))
  tb <- sort(table(t0_old), decreasing = TRUE)
  top_n <- as.integer(tb[[1]])
  maj <- 2 * top_n > n
  list(annotation = if (maj) names(tb)[1] else NA_character_,
       reason = if (maj) "strict majority" else if (2 * top_n == n) "exactly 50%" else "no strict majority",
       top = names(tb)[1], top_n = top_n, second = if (length(tb) > 1) names(tb)[2] else NA_character_,
       second_n = if (length(tb) > 1) as.integer(tb[[2]]) else 0L)
}
# B3 conditions on sums of detections (s) over nuclei (n) of one panel of size p: mean = s / (n p). Exact integer forms.
cond1 <- function(s_k, n_k, s_r, n_r) {
  if (n_r == 0) return(list(pass = NA, reason = "reference has no nuclei"))
  if (s_r == 0) return(list(pass = NA, reason = "reference mean is 0"))
  if (n_k == 0) return(list(pass = NA, reason = "cluster has no nuclei"))
  list(pass = COND1_FRACTION[["den"]] * s_k * n_r >= COND1_FRACTION[["num"]] * s_r * n_k, reason = "")
}
cond2 <- function(s_k, n_k, s_r, n_r, p) {
  if (n_r == 0) return(list(pass = NA, reason = "reference has no nuclei"))
  if (n_k == 0) return(list(pass = NA, reason = "cluster has no nuclei"))
  ratio_ok <- s_k * n_r <= COND2_RATIO * s_r * n_k
  diff_ok  <- COND2_DIFF[["den"]] * (s_k * n_r - s_r * n_k) <= COND2_DIFF[["num"]] * n_k * n_r * p
  list(pass = ratio_ok || diff_ok, reason = "", ratio_ok = ratio_ok, diff_ok = diff_ok)
}
cluster_status <- function(c1, c2) {
  if (is.na(c1$pass) || is.na(c2$pass)) return("unevaluated")
  if (c1$pass && c2$pass) "consistent" else "inconsistent"
}
retention_ok <- function(retained, n) RETENTION_MIN[["den"]] * retained >= RETENTION_MIN[["num"]] * n
# ================================================================ end of the rules

smoke_opts <- c(smoke_animals = "", smoke_counts = "synthetic", recluster = "", smoke_allow_input_md5 = "FALSE",
                smoke_rename_gene = "", smoke_inject_b_swap = "FALSE", smoke_force_fail_clusters = "", smoke_zero_panel = "")
smoke_flag <- as.logical(args$smoke); do_save <- as.logical(args$save); do_note <- as.logical(args$notify)
stop_if(is.na(smoke_flag) || is.na(do_save) || is.na(do_note), "--smoke, --save and --notify take TRUE or FALSE")
changed <- names(smoke_opts)[vapply(names(smoke_opts), function(k) !identical(args[[k]], smoke_opts[[k]]), TRUE)]
stop_if(!smoke_flag && length(changed) > 0, "smoke-test options need --smoke TRUE: ", paste(changed, collapse = ","))
stop_if(!args$smoke_counts %in% c("synthetic", "real"), "--smoke_counts takes synthetic or real")
stop_if(!smoke_flag && !grepl("^[0-9a-f]{7,40}$", args$addendum_commit),
        "--addendum_commit must be the git commit (7-40 hex) that holds addendum 2 in PREREGISTRATION.md")
stop_if(!smoke_flag && !do_save, "--save FALSE is a smoke-test option")

# ---------------- output folder: new, under the root, never stage1/ or R_output/; smoke under smoke_test/
out_real <- real_path(args$out); s1_real <- real_path(args$stage1); smoke_root <- real_path(file.path(OUT_ROOT, "smoke_test"))
stop_if(out_real == s1_real || startsWith(out_real, paste0(s1_real, "/")) || startsWith(s1_real, paste0(out_real, "/")),
        "refusing to write into or above the stage-1 folder: ", out_real)
stop_if(smoke_flag && !startsWith(out_real, paste0(smoke_root, "/")), "a smoke run writes under ", smoke_root, " only")
stop_if(!smoke_flag && (out_real == smoke_root || startsWith(out_real, paste0(smoke_root, "/"))), "a real run does not write under smoke_test/")
stop_if(dir.exists(out_real) && length(list.files(out_real, all.files = TRUE, no.. = TRUE)) > 0,
        "refusing to overwrite: ", out_real, " already holds files")
args$out <- prep_out_dir(out_real)
zz <- file(out_path(args$out, "06_design_A_labels.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix); library(jsonlite)})
t_start <- Sys.time()
outputs <- character(0)
w_tsv <- function(x, name) { f <- out_path(args$out, name); write_tsv(x, f); outputs[[name]] <<- f; invisible(f) }

# ---------------- notifications through the shared helper (_notify.sh; NOTIFY_CMD overrides the notifier)
helper <- file.path(dirname(SELF), "_notify.sh")
TAG <- paste0("[DMD-research] doublet reanalysis 06 design A", if (smoke_flag) " (SMOKE)" else "", ": ")
nt <- function(kind, msg) if (do_note) {
  st <- system2("bash", c(shQuote(helper), kind, shQuote(paste0(TAG, msg))))
  if (st != 0) message("notify helper returned ", st)
}
if (do_note) {
  stop_if(!file.exists(helper), "notification helper not found: ", helper)
  options(error = function() { nt("error", paste("FAILED:", gsub("[\r\n]+", " ", geterrmessage()))); quit(save = "no", status = 1) })
}
nt("notify", paste("start; out", args$out))
logf("start 06_design_A_labels; stage1 =", s1_real, "; out =", args$out, "; addendum_commit =", args$addendum_commit,
     "; smoke =", smoke_flag, if (length(changed)) paste0("(", paste(changed, collapse = ","), ")") else "")

smoke <- character(0)
if (smoke_flag) smoke <- c(smoke, "smoke run", if (length(changed)) paste("options:", paste(changed, collapse = ",")))

# ================================================================ B1/B2 inputs and their md5
m04_file <- file.path(s1_real, "04_manifest.json")
m04_md5 <- md5_of(m04_file)
if (!identical(m04_md5, M04_MD5)) {
  stop_if(!(smoke_flag && as.logical(args$smoke_allow_input_md5)), "04 manifest md5 ", m04_md5, " differs from ", M04_MD5)
  smoke <- c(smoke, "04 manifest md5 differs")
}
m04 <- fromJSON(m04_file, simplifyVector = TRUE)
stop_if(!identical(m04$smoke, FALSE), "the 04 manifest is a smoke run")
stop_if(!identical(m04$primary_caller, PRIMARY_CALLER) || !identical(m04$objects$main, PRIMARY_VARIANT),
        "04 manifest: primary caller ", m04$primary_caller, " / main ", m04$objects$main, " is not ", PRIMARY_CALLER, " / ", PRIMARY_VARIANT)
stop_if(!identical(m04$rule_3_2_pass, FALSE), "04 manifest: rule 3-2 did not fail; addendum 2 does not apply")
v04 <- m04$cell_type_verdicts
stop_if(!is.data.frame(v04) || nrow(v04) != 20 || anyDuplicated(v04$cell_type) > 0, "04 manifest: not 20 cell-type verdicts")
stop_if(!setequal(v04$cell_type, c(DESIGN_A_TYPES, DESIGN_B_TYPES)), "04 verdicts cover other cell types than the 6 + 14")
stop_if(!setequal(v04$cell_type[!v04$design_B_ok], DESIGN_A_TYPES) || !setequal(unlist(m04$design_A_cell_types), DESIGN_A_TYPES),
        "04 manifest: the failed cell types are not the six of addendum 2")
out04 <- setNames(m04$outputs$md5, m04$outputs$name)
recl_file <- if (nzchar(args$recluster)) args$recluster else file.path(s1_real, "04_recluster_labels.tsv")
recl_md5 <- md5_of(recl_file)
if (!identical(recl_md5, RECLUSTER_MD5) || !identical(recl_md5, unname(out04["04_recluster_labels.tsv"]))) {
  stop_if(!(smoke_flag && as.logical(args$smoke_allow_input_md5)), "re-clustering table ", recl_file, " md5 ", recl_md5,
          " differs from ", RECLUSTER_MD5, " (B2: the frozen stage-1 re-clustering only)")
  smoke <- c(smoke, "re-clustering table md5 differs")
}
fr_file <- file.path(s1_real, "04_doublet_fraction_by_group.tsv")
invisible(check_md5(fr_file, unname(out04["04_doublet_fraction_by_group.tsv"])))
pv <- m04$variants[[PRIMARY_VARIANT]]
obj_file <- file.path(s1_real, basename(pv$file)); bc_file <- file.path(s1_real, basename(pv$barcodes_file))
stop_if(!identical(pv$md5, PRIMARY_OBJ_MD5), "04 manifest: primary object md5 ", pv$md5, " is not ", PRIMARY_OBJ_MD5)
invisible(check_md5(obj_file, PRIMARY_OBJ_MD5)); invisible(check_md5(bc_file, pv$barcodes_md5))
in_files <- list(manifest_04 = m04_file, recluster_labels = recl_file, doublet_fraction_by_group = fr_file,
                 primary_object = obj_file, primary_barcodes = bc_file, common_R = file.path(dirname(SELF), "_common.R"))
in_md5 <- vapply(in_files, md5_of, "")
logf("input md5:", paste(names(in_md5), in_md5, sep = "=", collapse = " "))

# re-clustering table (B2)
recl <- read.delim(recl_file, stringsAsFactors = FALSE, na.strings = "NA",
                   colClasses = c(barcode = "character", old_cluster42 = "character", subcluster = "character", new_cluster = "character"))
need <- c("barcode", "Sample", "Condition", "label_source", "old_cluster42", "old_cell_type20", "subcluster", "new_cluster")
stop_if(!all(need %in% colnames(recl)), "re-clustering table: missing columns ", paste(setdiff(need, colnames(recl)), collapse = ","))
for (cc in c("barcode", "Sample", "Condition", "label_source", "old_cell_type20", "new_cluster"))
  stop_if(anyNA(recl[[cc]]) || any(!nzchar(recl[[cc]])), "re-clustering table: missing values in ", cc)
stop_if(anyDuplicated(recl$barcode) > 0, "re-clustering table: duplicated barcodes")

# primary object
logf("reading", obj_file)
s <- readRDS(obj_file)
md <- s@meta.data
stop_if(anyDuplicated(colnames(s)) > 0, "primary object: duplicated barcodes")
bc_list <- readLines(bc_file)
stop_if(!identical(sort(colnames(s)), bc_list), "primary object does not hold its barcode list")
# B1: one-to-one barcode correspondence (no rescue of missing nuclei as unassigned)
stop_if(nrow(recl) != ncol(s) || !setequal(recl$barcode, colnames(s)),
        "B1: the re-clustering table (", nrow(recl), " rows) and the primary object (", ncol(s), " nuclei) do not hold the same barcodes: ",
        sum(!colnames(s) %in% recl$barcode), " object nuclei missing from the table, ", sum(!recl$barcode %in% colnames(s)), " table rows outside the object")
ir <- match(colnames(s), recl$barcode)
same_chr <- function(a, b) identical(is.na(a), is.na(b)) && all(a[!is.na(a)] == b[!is.na(b)])
lab <- data.frame(barcode = colnames(s), Sample = as.character(md$Sample), Condition = as.character(md$Condition),
                  label_source = as.character(md$label_source), t0 = as.character(md$cell_type),
                  old_cluster42 = as.character(md$seurat_clusters), subcluster = as.character(md$subcluster),
                  new_cluster = recl$new_cluster[ir], nCount_RNA = as.numeric(md$nCount_RNA), nFeature_RNA = as.numeric(md$nFeature_RNA),
                  stringsAsFactors = FALSE)
stop_if(anyNA(lab$t0) || anyNA(lab$label_source) || !all(lab$label_source %in% c("old", "transferred")), "primary object: cell_type or label_source incomplete")
check_sample_condition(lab$Sample, lab$Condition, "primary object")
stop_if(!all(lab$Sample %in% ANIMALS), "primary object: unknown animals")
chk <- c(Sample = same_chr(lab$Sample, recl$Sample[ir]), Condition = same_chr(lab$Condition, recl$Condition[ir]),
         label_source = same_chr(lab$label_source, recl$label_source[ir]), cell_type = same_chr(lab$t0, recl$old_cell_type20[ir]),
         old_cluster42 = same_chr(lab$old_cluster42, recl$old_cluster42[ir]), subcluster = same_chr(lab$subcluster, recl$subcluster[ir]))
stop_if(!all(chk), "re-clustering table differs from the primary object per barcode in: ", paste(names(chk)[!chk], collapse = ","))
lab$O <- lab$label_source == "old"
lab$design <- ifelse(lab$t0 %in% DESIGN_A_TYPES, "A", ifelse(lab$t0 %in% DESIGN_B_TYPES, "B", NA))
stop_if(anyNA(lab$design), "cell types outside the 6 + 14: ", paste(unique(lab$t0[is.na(lab$design)]), collapse = ","))

# B1 set sizes on the full tables (smoke runs too)
sets <- c(S = nrow(lab), O = sum(lab$O), A = sum(lab$design == "A"), B = sum(lab$design == "B"), PN_L6_Htr2c = sum(lab$t0 == HTR2C_TYPE))
logf("B1 sets (full tables):", paste(names(sets), sets, sep = "=", collapse = " "))
stop_if(!identical(as.numeric(sets[names(EXPECTED_SETS)]), as.numeric(EXPECTED_SETS)),
        "B1 set sizes differ from addendum 2: ", paste(names(sets), sets, sep = "=", collapse = " "))
pn_sc <- table(factor(lab$subcluster[lab$t0 == HTR2C_TYPE], levels = names(EXPECTED_PN_SUBCLUSTERS)))
stop_if(!identical(as.numeric(pn_sc), as.numeric(EXPECTED_PN_SUBCLUSTERS)), "PN_L6_Htr2c sub-clusters differ: ", paste(names(pn_sc), pn_sc, collapse = " "))
stop_if(any(!is.na(lab$subcluster) & lab$t0 != HTR2C_TYPE), "sub-cluster label outside PN_L6_Htr2c")

# ================================================================ B3 reference clusters, derived and asserted
fr <- read.delim(fr_file, stringsAsFactors = FALSE, colClasses = c(group = "character"))
frp <- fr[fr$caller == PRIMARY_CALLER, ]
ov <- unique(frp$overall_labelled)
stop_if(length(ov) != 1 || !is.finite(ov) || abs(frp$fraction[frp$level == "overall_labelled"] - ov) > 1e-12, "overall fraction of the primary caller unclear")
thr_b <- switch(m04$readings$RULE_3_2B, scaled = m04$readings$cao_scaled_threshold_primary, literal = CAO_THRESHOLD, info = Inf)
stop_if(is.null(thr_b) || (!is.finite(thr_b) && m04$readings$RULE_3_2B != "info"), "3-2b threshold missing from the 04 manifest")
if (m04$readings$RULE_3_2B == "scaled")
  stop_if(abs(thr_b - CAO_THRESHOLD * ov / CAO_DETECTED_FRACTION) > 1e-12, "3-2b threshold in the 04 manifest differs from 0.10 x overall / 0.043")
derive_reference_clusters <- function() {
  setNames(lapply(DESIGN_A_TYPES, function(t) {
    cls <- strsplit(v04$clusters[v04$cell_type == t], ",")[[1]]
    x <- frp[frp$level == "cluster42" & frp$group %in% cls, ]
    stop_if(nrow(x) != length(cls), "04 fractions lack clusters of ", t)
    keep <- x$fraction <= 3 * ov & x$fraction <= 0.25 & x$fraction <= thr_b      # 3-2a and 3-2b as in 04 (g_ok)
    as.character(sort(as.integer(x$group[keep])))
  }), DESIGN_A_TYPES)
}
REF_CLUSTERS <- derive_reference_clusters()
logf("B3 reference clusters (3-2a/b passed, primary caller):", paste(names(REF_CLUSTERS), sapply(REF_CLUSTERS, paste, collapse = ","), sep = " ", collapse = "; "))
stop_if(!identical(REF_CLUSTERS, REF_CLUSTERS_EXPECTED[DESIGN_A_TYPES]), "the derived reference clusters differ from addendum 2")

# ================================================================ B3 annotation over O (full table)
clusters <- as.character(sort(as.integer(unique(lab$new_cluster))))
ann <- do.call(rbind, lapply(clusters, function(k) {
  a <- annotate_one(lab$t0[lab$O & lab$new_cluster == k])
  in_k <- lab$new_cluster == k
  data.frame(new_cluster = k, n_S = sum(in_k), n_O = sum(in_k & lab$O), n_A = sum(in_k & lab$design == "A"), n_B = sum(in_k & lab$design == "B"),
             annotation = a$annotation, annotation_reason = a$reason, top_type = a$top, top_n = a$top_n,
             top_share = if (sum(in_k & lab$O)) a$top_n / sum(in_k & lab$O) else NA_real_, second_type = a$second, second_n = a$second_n,
             annotation_design = ifelse(is.na(a$annotation), NA, ifelse(a$annotation %in% DESIGN_A_TYPES, "A", "B")), stringsAsFactors = FALSE)
}))
logf("B3 annotation:", nrow(ann), "new clusters;", sum(!is.na(ann$annotation)), "annotated;",
     sum(ann$annotation %in% DESIGN_A_TYPES), "annotated with a design-A type")

# ================================================================ smoke subset (marker part, relabelling, objects)
full_lab <- lab
if (nzchar(args$smoke_animals)) {
  an_sel <- strsplit(args$smoke_animals, ",")[[1]]
  stop_if(!all(an_sel %in% ANIMALS), "unknown animals in --smoke_animals")
  keep <- lab$Sample %in% an_sel
  s <- subset(s, cells = lab$barcode[keep]); lab <- lab[keep, ]; rownames(lab) <- NULL
  stop_if(!identical(colnames(s), lab$barcode), "subset order")
  logf("SMOKE: marker part on", nrow(lab), "nuclei of", paste(an_sel, collapse = ","))
}

# ================================================================ B3 marker panels and scores
stop_if(!all(lengths(PANELS)[names(PANEL_SIZES)] == PANEL_SIZES) || length(PAN_NEURONAL) != 3 || length(GLIAL_UNION) != GLIAL_UNION_SIZE,
        "panel sizes differ from the fixed denominators (4/4/4/3/4/4, pan-neuronal 3, glial union 15)")
ALL_PANELS <- c(PANELS, list(pan_neuronal = PAN_NEURONAL, glial_union = GLIAL_UNION))
panel_genes <- unique(unlist(ALL_PANELS, use.names = FALSE))
stop_if(!inherits(s[["RNA"]], "Assay"), "RNA assay of class ", class(s[["RNA"]])[1], " (stage-1 object is a v3 Assay)")
cnt_all <- GetAssayData(s, assay = "RNA", slot = "counts")
stop_if(anyDuplicated(rownames(cnt_all)) > 0, "duplicated gene names in the counts")
gene_names <- rownames(cnt_all)
if (nzchar(args$smoke_rename_gene)) {
  rn <- strsplit(args$smoke_rename_gene, "=")[[1]]
  stop_if(length(rn) != 2 || !rn[1] %in% gene_names, "bad --smoke_rename_gene")
  gene_names[gene_names == rn[1]] <- rn[2]; logf("SMOKE: gene", rn[1], "renamed", rn[2], "in the count rows")
}
missing_genes <- setdiff(panel_genes, gene_names)
stop_if(length(missing_genes) > 0, "B3: panel genes missing from the RNA counts (the denominators are fixed): ", paste(missing_genes, collapse = ","))
cnt <- cnt_all[match(panel_genes, gene_names), , drop = FALSE]; rownames(cnt) <- panel_genes
rm(cnt_all); invisible(gc())
stop_if(any(cnt@x < 0) || any(cnt@x != round(cnt@x)), "panel counts are not non-negative integers (raw counts expected)")
if (smoke_flag && args$smoke_counts == "synthetic") {
  # synthetic panel counts: no real marker value is computed in a smoke run (B3 values stay uncomputed until the commit)
  set.seed(SEED_BASE)
  lam <- matrix(0.03, length(panel_genes), nrow(lab))
  for (t in DESIGN_A_TYPES) lam[panel_genes %in% PANELS[[t]], lab$t0 == t] <- 1.2
  lam[panel_genes %in% PAN_NEURONAL, grepl("^(PN_|IN_)", lab$t0)] <- 1.5
  cnt <- Matrix(matrix(rpois(length(lam), lam), nrow = length(panel_genes), dimnames = list(panel_genes, lab$barcode)), sparse = TRUE)
  if (nzchar(args$smoke_zero_panel)) {   # test hook: no detection of one panel anywhere -> reference mean 0 -> type unevaluated
    stop_if(!args$smoke_zero_panel %in% DESIGN_A_TYPES, "bad --smoke_zero_panel")
    cnt[PANELS[[args$smoke_zero_panel]], ] <- 0; cnt <- drop0(cnt); logf("SMOKE: panel of", args$smoke_zero_panel, "set to 0")
  }
  smoke <- c(smoke, "synthetic panel counts")
  f <- out_path(args$out, "06_smoke_synthetic_panel_counts.rds"); saveRDS(cnt, f); outputs[[basename(f)]] <- f   # for an independent recount
  logf("SMOKE: panel counts replaced by seeded Poisson counts (saved to", f, ")")
}
det <- cnt >= DETECT_MIN_COUNT
hits <- vapply(ALL_PANELS, function(g) as.numeric(Matrix::colSums(det[g, , drop = FALSE])), numeric(nrow(lab)))
if (nrow(lab) == 1) hits <- matrix(hits, nrow = 1, dimnames = list(NULL, names(ALL_PANELS)))
psize <- lengths(ALL_PANELS)

# reference R_t: S n O, t0 = t, old cluster among the reference clusters of t (pooled)
ref_idx <- setNames(lapply(DESIGN_A_TYPES, function(t) which(lab$O & lab$t0 == t & lab$old_cluster42 %in% REF_CLUSTERS[[t]])), DESIGN_A_TYPES)
ref <- do.call(rbind, lapply(DESIGN_A_TYPES, function(t) {
  i <- ref_idx[[t]]; op <- opposite_panel(t)
  data.frame(cell_type = t, reference_clusters = paste(REF_CLUSTERS[[t]], collapse = ","), n_ref = length(i),
             own_panel = t, own_sum = sum(hits[i, t]), own_mean = if (length(i)) sum(hits[i, t]) / (length(i) * psize[[t]]) else NA_real_,
             opposite_panel = op, opp_sum = sum(hits[i, op]), opp_mean = if (length(i)) sum(hits[i, op]) / (length(i) * psize[[op]]) else NA_real_,
             stringsAsFactors = FALSE)
}))
for (t in DESIGN_A_TYPES) logf("reference", t, ": n =", ref$n_ref[ref$cell_type == t])

# cluster values over every S nucleus of the cluster, and the conditions for clusters annotated with a design-A type
force_fail <- if (nzchar(args$smoke_force_fail_clusters)) strsplit(args$smoke_force_fail_clusters, ",")[[1]] else character(0)
mk <- do.call(rbind, lapply(clusters, function(k) {
  i <- which(lab$new_cluster == k)
  row <- data.frame(new_cluster = k, annotation = ann$annotation[ann$new_cluster == k], n_nuclei = length(i), stringsAsFactors = FALSE)
  for (p in names(ALL_PANELS)) row[[paste0("mean_", p)]] <- if (length(i)) sum(hits[i, p]) / (length(i) * psize[[p]]) else NA_real_
  row$umi_median <- if (length(i)) median(lab$nCount_RNA[i]) else NA_real_
  row$umi_mean <- if (length(i)) mean(lab$nCount_RNA[i]) else NA_real_
  row$nfeature_median <- if (length(i)) median(lab$nFeature_RNA[i]) else NA_real_
  row
}))
check_cluster <- function(k) {
  i <- which(lab$new_cluster == k); a <- ann$annotation[ann$new_cluster == k]
  r <- ref[ref$cell_type == a, ]; op <- r$opposite_panel
  c1 <- cond1(sum(hits[i, a]), length(i), r$own_sum, r$n_ref)
  c2 <- cond2(sum(hits[i, op]), length(i), r$opp_sum, r$n_ref, psize[[op]])
  st <- cluster_status(c1, c2)
  if (k %in% force_fail) { st <- "inconsistent"; c1$reason <- paste(c1$reason, "SMOKE forced failure") }
  x <- if (length(i)) sum(hits[i, a]) / (length(i) * psize[[a]]) else NA_real_
  xo <- if (length(i)) sum(hits[i, op]) / (length(i) * psize[[op]]) else NA_real_
  thr1 <- r$own_mean * COND1_FRACTION[["num"]] / COND1_FRACTION[["den"]]
  # cross-check: the exact decision equals the floating-point one except exactly at a boundary
  if (!is.na(c1$pass)) stop_if(c1$pass != (x >= thr1) && abs(x - thr1) > 1e-12, "condition 1: exact and floating decisions disagree in cluster ", k)
  data.frame(new_cluster = k, type_checked = a, ref_n = r$n_ref, ref_own_mean = r$own_mean, cond1_threshold = thr1,
             cluster_own_mean = x, cond1_pass = c1$pass, cond1_reason = c1$reason, opposite_panel = op, ref_opp_mean = r$opp_mean,
             cond2_threshold = max(COND2_RATIO * r$opp_mean, r$opp_mean + COND2_DIFF[["num"]] / COND2_DIFF[["den"]]),
             cluster_opp_mean = xo, cond2_pass = c2$pass, cond2_ratio_ok = if (is.null(c2$ratio_ok)) NA else c2$ratio_ok,
             cond2_diff_ok = if (is.null(c2$diff_ok)) NA else c2$diff_ok, cond2_reason = c2$reason, status = st,
             ref_nuclei_in_cluster = sum(lab$new_cluster[ref_idx[[a]]] == k),
             ref_share_in_cluster = if (length(ref_idx[[a]])) mean(lab$new_cluster[ref_idx[[a]]] == k) else NA_real_,
             cluster_share_from_ref = if (length(i)) sum(lab$new_cluster[ref_idx[[a]]] == k) / length(i) else NA_real_,
             stringsAsFactors = FALSE)
}
k_a <- ann$new_cluster[ann$annotation %in% DESIGN_A_TYPES]
stop_if(length(force_fail) && !all(force_fail %in% k_a), "--smoke_force_fail_clusters names clusters without a design-A annotation")
mkc <- if (length(k_a)) do.call(rbind, lapply(k_a, check_cluster)) else NULL
if (!is.null(mkc)) mk <- merge(mk, mkc, by = "new_cluster", all.x = TRUE, sort = FALSE)
mk <- mk[order(as.integer(mk$new_cluster)), ]
cst <- setNames(if (is.null(mkc)) rep(NA_character_, nrow(mk)) else mk$status, mk$new_cluster)
logf("B3 marker check:", paste(sprintf("%s(%s)=%s", mk$new_cluster, mk$annotation, cst)[!is.na(cst)], collapse = " "))

# ================================================================ B4 relabelling per nucleus
ann_of <- setNames(ann$annotation, ann$new_cluster)
relabel <- function(lab) {
  t1 <- rep(NA_character_, nrow(lab)); reason <- rep(NA_character_, nrow(lab))
  b <- lab$design == "B"; t1[b] <- lab$t0[b]; reason[b] <- "unchanged"
  a <- which(!b); k <- lab$new_cluster[a]; an <- unname(ann_of[k]); st <- unname(cst[k])
  ok <- !is.na(an) & an %in% DESIGN_A_TYPES & st %in% "consistent"
  t1[a[ok]] <- an[ok]
  reason[a] <- ifelse(ok, ifelse(an == lab$t0[a], "unchanged", "reassigned"),
               ifelse(is.na(an), "no_annotation", ifelse(an %in% DESIGN_B_TYPES, "majority_14type",
               ifelse(st %in% "unevaluated", "unevaluated", "marker_inconsistent"))))
  list(t1 = t1, reason = reason)
}
rl <- relabel(lab)
lab$cell_type_candidate <- rl$t1; lab$reannotation_reason <- rl$reason
stop_if(any(lab$design == "A" & lab$cell_type_candidate %in% DESIGN_B_TYPES), "B4: a design-A nucleus received a design-B label")
stop_if(!all(lab$reannotation_reason %in% REASONS), "B4: unknown reason")

# B4 type status, decided once on the fixed cell_type_candidate: unevaluated > pending > usable (AR01)
type_status_of <- function(n, kept, r) {
  if (r$n_ref == 0) return(c("unevaluated", "reference has no nuclei"))
  if (r$own_sum == 0) return(c("unevaluated", "reference mean is 0"))
  if (!is.finite(r$own_mean) || !is.finite(r$opp_mean)) return(c("unevaluated", "reference mean not finite"))
  if (n == 0) return(c("unevaluated", "no stage-1 nuclei of the type (smoke subset only)"))
  if (!retention_ok(kept, n)) return(c("pending", "retention below 1/2"))
  c("usable", "")
}
type_status <- do.call(rbind, lapply(DESIGN_A_TYPES, function(t) {
  n <- sum(lab$t0 == t); kept <- sum(lab$t0 == t & lab$cell_type_candidate %in% t)
  st <- type_status_of(n, kept, ref[ref$cell_type == t, ])
  data.frame(cell_type = t, n_stage1 = n, retained = kept, retention = if (n) kept / n else NA_real_, status = st[1], status_reason = st[2],
             inflow = sum(lab$cell_type_candidate %in% t & lab$t0 != t), stringsAsFactors = FALSE)
}))
not_usable <- type_status$cell_type[type_status$status != "usable"]
logf("B4 retention:", paste(sprintf("%s %.4f (%s)", type_status$cell_type, type_status$retention, type_status$status), collapse = "; "))
lab$cell_type <- lab$cell_type_candidate
pend <- !is.na(lab$cell_type_candidate) & lab$cell_type_candidate %in% not_usable
lab$cell_type[pend] <- NA; lab$reannotation_reason[pend] <- "pending"
lab$analysis_eligible <- !is.na(lab$cell_type)
stop_if(any(lab$design == "B" & !lab$analysis_eligible), "B4: a design-B nucleus is not analysis_eligible")
lab$display_cluster <- ifelse(lab$design == "A", paste0("A", lab$new_cluster), lab$old_cluster42)

if (as.logical(args$smoke_inject_b_swap)) {   # test hook: two design-B nuclei swap labels; the counts per type do not change
  i1 <- which(lab$t0 == HTR2C_TYPE)[1]; i2 <- which(lab$t0 == "PN_L6_IT")[1]
  lab$cell_type[c(i1, i2)] <- lab$cell_type[c(i2, i1)]; lab$cell_type_candidate[c(i1, i2)] <- lab$cell_type_candidate[c(i2, i1)]
  smoke <- c(smoke, "injected label swap between two design-B nuclei")
  logf("SMOKE: swapped the labels of", lab$barcode[i1], "and", lab$barcode[i2])
}

# B4 barcode-set equality for each of the 14 types (not counts), and the kept sub-clusters
eq <- do.call(rbind, lapply(DESIGN_B_TYPES, function(t) {
  b0 <- lab$barcode[lab$t0 == t]; b1 <- lab$barcode[lab$cell_type %in% t]
  data.frame(cell_type = t, n_stage1 = length(b0), n_final = length(b1), only_stage1 = length(setdiff(b0, b1)),
             only_final = length(setdiff(b1, b0)), barcode_sets_equal = setequal(b0, b1), stringsAsFactors = FALSE)
}))
pn_now <- table(factor(lab$subcluster[lab$cell_type %in% HTR2C_TYPE], levels = names(EXPECTED_PN_SUBCLUSTERS)))
pn_was <- table(factor(lab$subcluster[lab$t0 == HTR2C_TYPE], levels = names(EXPECTED_PN_SUBCLUSTERS)))
eq <- rbind(eq, data.frame(cell_type = paste0(HTR2C_TYPE, " sc", names(pn_now)), n_stage1 = as.integer(pn_was), n_final = as.integer(pn_now),
                           only_stage1 = NA, only_final = NA, barcode_sets_equal = as.integer(pn_was) == as.integer(pn_now)))
w_tsv(eq, "06_design_B_set_equality.tsv")
stop_if(!all(eq$barcode_sets_equal), "B4: barcode sets of design-B types changed: ", paste(eq$cell_type[!eq$barcode_sets_equal], collapse = ","))
bb <- lab$design == "B"
stop_if(!same_chr(lab$cell_type[bb], lab$t0[bb]) || any(lab$reannotation_reason[bb] != "unchanged"), "B4: a design-B nucleus changed its label")
if (!nzchar(args$smoke_animals)) stop_if(!identical(as.numeric(pn_now), as.numeric(EXPECTED_PN_SUBCLUSTERS)), "PN_L6_Htr2c sub-clusters changed")

# ================================================================ B7 audit tables
w_tsv(ann, "06_new_cluster_annotation.tsv")
w_tsv(mk, "06_marker_check_by_cluster.tsv")
w_tsv(ref, "06_marker_reference.tsv")
gd <- do.call(rbind, c(lapply(clusters, function(k) {
  i <- which(lab$new_cluster == k)
  data.frame(group = paste0("new_cluster ", k), n = length(i), gene = panel_genes,
             detection = if (length(i)) as.numeric(Matrix::rowMeans(det[, i, drop = FALSE])) else NA_real_, stringsAsFactors = FALSE)
}), lapply(DESIGN_A_TYPES, function(t) {
  i <- ref_idx[[t]]
  data.frame(group = paste0("reference ", t), n = length(i), gene = panel_genes,
             detection = if (length(i)) as.numeric(Matrix::rowMeans(det[, i, drop = FALSE])) else NA_real_, stringsAsFactors = FALSE)
})))
gd$panels <- vapply(gd$gene, function(g) paste(names(ALL_PANELS)[vapply(ALL_PANELS, function(p) g %in% p, TRUE)], collapse = ","), "")
w_tsv(gd, "06_gene_detection.tsv")
ro <- do.call(rbind, lapply(DESIGN_A_TYPES, function(t) {
  i <- ref_idx[[t]]; if (!length(i)) return(NULL)
  tb <- table(lab$new_cluster[i])
  data.frame(cell_type = t, n_ref = length(i), new_cluster = names(tb), n = as.integer(tb), share = as.numeric(tb) / length(i),
             cluster_annotation = unname(ann_of[names(tb)]), stringsAsFactors = FALSE)
}))
w_tsv(ro, "06_reference_overlap.tsv")
grp <- function(level, g) {
  x <- split(seq_len(nrow(lab)), list(lab$new_cluster, g), drop = TRUE)
  do.call(rbind, lapply(names(x), function(nm) { i <- x[[nm]]
    data.frame(level = level, new_cluster = lab$new_cluster[i[1]], group = as.character(g[i[1]]), n = length(i),
               umi_median = median(lab$nCount_RNA[i]), umi_mean = mean(lab$nCount_RNA[i]), nfeature_median = median(lab$nFeature_RNA[i]),
               stringsAsFactors = FALSE) }))
}
w_tsv(rbind(grp("animal", lab$Sample), grp("old_cluster42", ifelse(is.na(lab$old_cluster42), "NA", lab$old_cluster42)),
            grp("stage1_cell_type", lab$t0)), "06_nuclei_umi_by_cluster_group.tsv")
xt <- as.data.frame(table(cell_type_stage1 = lab$t0, cell_type_candidate = ifelse(is.na(lab$cell_type_candidate), "(none)", lab$cell_type_candidate),
                          reason = lab$reannotation_reason), stringsAsFactors = FALSE)
w_tsv(xt[xt$Freq > 0, ], "06_type_crosstab.tsv")
acc_row <- function(d, t) {
  x <- d[d$t0 == t, ]
  data.frame(cell_type = t, design = if (t %in% DESIGN_A_TYPES) "A" else "B", n_stage1 = nrow(x),
             retained = sum(x$cell_type_candidate %in% t), inflow = sum(d$cell_type_candidate %in% t & d$t0 != t),
             outflow_to_other_A = sum(!is.na(x$cell_type_candidate) & x$cell_type_candidate != t),
             n_candidate = sum(d$cell_type_candidate %in% t), n_final = sum(d$cell_type %in% t),
             unassigned_majority_14type = sum(x$reannotation_reason == "majority_14type"), unassigned_no_annotation = sum(x$reannotation_reason == "no_annotation"),
             unassigned_unevaluated = sum(x$reannotation_reason == "unevaluated"), unassigned_marker_inconsistent = sum(x$reannotation_reason == "marker_inconsistent"),
             pending = sum(x$reannotation_reason == "pending"), stringsAsFactors = FALSE)
}
types20 <- c(DESIGN_A_TYPES, DESIGN_B_TYPES)
acc <- do.call(rbind, lapply(types20, function(t) acc_row(lab, t)))
acc$retention <- ifelse(acc$n_stage1 > 0, acc$retained / acc$n_stage1, NA)
acc$status <- ifelse(acc$design == "B", "usable", type_status$status[match(acc$cell_type, type_status$cell_type)])
acc$status_reason <- ifelse(acc$design == "B", "design B (04 verdict passed)", type_status$status_reason[match(acc$cell_type, type_status$cell_type)])
w_tsv(acc, "06_accounting_by_type.tsv")
acc_g <- do.call(rbind, lapply(c(sort(unique(lab$Sample)), GENOTYPES), function(g) {
  d <- if (g %in% GENOTYPES) lab[lab$Condition == g, ] else lab[lab$Sample == g, ]
  if (!nrow(d)) return(NULL)
  cbind(data.frame(level = if (g %in% GENOTYPES) "genotype" else "animal", group = g, stringsAsFactors = FALSE),
        do.call(rbind, lapply(types20, function(t) acc_row(d, t))))
}))
w_tsv(acc_g, "06_accounting_by_animal_genotype.tsv")
den <- do.call(rbind, lapply(sort(unique(lab$Sample)), function(a) { d <- lab[lab$Sample == a, ]
  data.frame(animal = a, genotype = d$Condition[1], n_S = nrow(d), n_analysis_eligible = sum(d$analysis_eligible),
             n_unassigned = sum(is.na(d$cell_type_candidate)), n_pending = sum(d$reannotation_reason == "pending"), stringsAsFactors = FALSE) }))
w_tsv(den, "06_denominators_by_animal.tsv")
elig_tab <- table(factor(lab$cell_type[lab$analysis_eligible], levels = types20), factor(lab$Sample[lab$analysis_eligible], levels = ANIMALS))
zero_animals <- setNames(lapply(types20, function(t) ANIMALS[elig_tab[t, ] == 0]), types20)
per_nuc <- data.frame(barcode = lab$barcode, Sample = lab$Sample, Condition = lab$Condition, design = lab$design,
                      cell_type_stage1 = lab$t0, cell_type_candidate = lab$cell_type_candidate, cell_type = lab$cell_type,
                      label_source_stage1 = lab$label_source, reannotation_reason = lab$reannotation_reason,
                      analysis_eligible = lab$analysis_eligible, old_cluster42 = lab$old_cluster42, new_cluster = lab$new_cluster,
                      display_cluster = lab$display_cluster, subcluster = lab$subcluster, stringsAsFactors = FALSE)
w_tsv(per_nuc, "06_labels_per_nucleus.tsv")

# ================================================================ B5 objects
orig <- s@meta.data[, c("cell_type", "seurat_clusters", "subcluster", "Sample", "Condition", "label_source")]
add <- per_nuc[, c("cell_type_stage1", "cell_type_candidate", "cell_type", "label_source_stage1", "reannotation_reason", "analysis_eligible",
                   "design", "old_cluster42", "new_cluster", "display_cluster")]
stop_if(!identical(per_nuc$barcode, colnames(s)), "label table and object differ in order")
for (cc in colnames(add)) s@meta.data[[cc]] <- add[[cc]]
mdn <- s@meta.data
b_ <- mdn$design == "B"
stop_if(!same_chr(mdn$cell_type[b_], as.character(orig$cell_type[b_])) || !same_chr(mdn$subcluster, as.character(orig$subcluster)) ||
        !same_chr(as.character(mdn$seurat_clusters), as.character(orig$seurat_clusters)) || !same_chr(mdn$Sample, as.character(orig$Sample)),
        "B4/B5: the saved metadata of design-B nuclei differ from the stage-1 object")
Idents(s) <- factor(s$cell_type_stage1)    # the all-nuclei object is not for per-type analysis; cell_type holds NA there
s@misc$design_A_06 <- list(created = format(Sys.time()), addendum2_commit = args$addendum_commit, smoke = smoke_flag, smoke_reasons = smoke,
                           primary_object_md5 = PRIMARY_OBJ_MD5, recluster_md5 = recl_md5, manifest_04_md5 = m04_md5,
                           cell_type_column = "cell_type (NA = unassigned or pending)", idents = "cell_type_stage1")
el <- subset(s, cells = colnames(s)[s$analysis_eligible])
# B4 item 6: barcode-set equality of the 14 types in both objects, from the saved metadata
t0_sets <- split(lab$barcode, lab$t0)
eq_obj <- do.call(rbind, lapply(DESIGN_B_TYPES, function(t)
  data.frame(cell_type = t, all_object_equal = setequal(colnames(s)[s$cell_type %in% t], t0_sets[[t]]),
             analysis_object_equal = setequal(colnames(el)[el$cell_type %in% t], t0_sets[[t]]), stringsAsFactors = FALSE)))
w_tsv(eq_obj, "06_design_B_set_equality_objects.tsv")
stop_if(!all(eq_obj$all_object_equal & eq_obj$analysis_object_equal), "B4: barcode sets of design-B types differ in the saved objects: ",
        paste(eq_obj$cell_type[!(eq_obj$all_object_equal & eq_obj$analysis_object_equal)], collapse = ","))
stop_if(!all(el$design == "B" | el$cell_type %in% setdiff(DESIGN_A_TYPES, not_usable)) || sum(s$design == "B") != sum(el$design == "B"),
        "B4: the analysis object must hold every design-B nucleus and only usable design-A labels")
stop_if(anyNA(el$cell_type) || !all(el$cell_type %in% c(setdiff(DESIGN_A_TYPES, not_usable), DESIGN_B_TYPES)), "analysis object holds NA or non-usable cell types")
Idents(el) <- factor(el$cell_type)
el@misc$design_A_06$idents <- "cell_type"
obj_rows <- list()
for (nm in c("designA_all", "designA_analysis")) {
  o <- if (nm == "designA_all") s else el
  bf <- out_path(args$out, paste0("06_barcodes_", nm, ".txt")); writeLines(sort(colnames(o)), bf); outputs[[basename(bf)]] <- bf
  f <- out_path(args$out, paste0("seurat_object_", nm, ".rds"))
  if (do_save) { saveRDS(o, f); outputs[[basename(f)]] <- f; logf(nm, ": saved", f) }
  obj_rows[[nm]] <- list(file = f, md5 = if (do_save) md5_of(f) else NULL, saved = do_save, nuclei = ncol(o), barcodes_file = bf, barcodes_md5 = md5_of(bf),
                         PN_L6_Htr2c = sum(o$cell_type %in% HTR2C_TYPE),
                         PN_L6_Htr2c_subclusters = as.list(setNames(as.integer(table(factor(o$subcluster[o$cell_type %in% HTR2C_TYPE], levels = names(EXPECTED_PN_SUBCLUSTERS)))), paste0("sc", names(EXPECTED_PN_SUBCLUSTERS)))))
}
rm(el); invisible(gc())
write_session(args$out, "06_design_A_labels"); outputs[["06_design_A_labels_sessionInfo.txt"]] <- file.path(args$out, "06_design_A_labels_sessionInfo.txt")

# ================================================================ B7 manifest, written last
usable <- c(setdiff(DESIGN_A_TYPES, not_usable), DESIGN_B_TYPES)
ct_entries <- lapply(types20, function(t) {
  a <- acc[acc$cell_type == t, ]
  list(cell_type = t, design = a$design, status = a$status, status_reason = a$status_reason, design_B_ok_04 = v04$design_B_ok[v04$cell_type == t],
       n_stage1 = a$n_stage1, retained = a$retained, retention = a$retention, inflow = a$inflow, outflow_to_other_A = a$outflow_to_other_A,
       n_final = a$n_final, n_analysis_eligible = sum(elig_tab[t, ]), eligible_per_animal = as.list(setNames(as.integer(elig_tab[t, ]), ANIMALS)),
       animals_with_zero_eligible = as.list(zero_animals[[t]]),
       unassigned = list(majority_14type = a$unassigned_majority_14type, no_annotation = a$unassigned_no_annotation,
                         unevaluated = a$unassigned_unevaluated, marker_inconsistent = a$unassigned_marker_inconsistent, pending = a$pending))
})
var_stage1 <- function(v) { r <- m04$variants[[v]]
  list(file = r$file, md5 = r$md5, nuclei = r$nuclei, barcodes_file = r$barcodes_file, barcodes_md5 = r$barcodes_md5, PN_L6_Htr2c = r$PN_L6_Htr2c,
       labels = "stage-1 labels and nucleus set, unchanged; the 14 design-B types keep their stage-1 labels (addendum 2 B6)",
       allowed_cell_types = list(HTR2C_TYPE), scope = "PN_L6_Htr2c main procedures only (addendum 1 A6 D-e, addendum 2 B5/B6); independent of the six-type status",
       not_allowed = list(cell_types = as.list(DESIGN_A_TYPES), reason = "six-type labels not rebuilt for this variant (B6: only when needed)")) }
manifest <- list(
  schema = "design_A_06", script = "06_design_A_labels.R", script_md5 = md5_of(SELF), created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  host = Sys.info()[["nodename"]], addendum2_commit = args$addendum_commit, smoke = length(smoke) > 0, smoke_reasons = as.list(smoke),
  complete = TRUE, exit_status = if (length(not_usable)) 3L else 0L,
  stage1_verdict = list(note = "copied unchanged from the 04 manifest; rule 3-2 failed and stays failed", manifest_04 = list(path = m04_file, md5 = m04_md5),
                        rule_3_1_pass = m04$rule_3_1_pass, rule_3_2_pass = m04$rule_3_2_pass, primary_caller = m04$primary_caller,
                        design_A_cell_types = m04$design_A_cell_types, cell_type_verdicts = v04),
  rules = list(panels = PANELS, panel_sizes = as.list(PANEL_SIZES), pan_neuronal = PAN_NEURONAL, glial_union = GLIAL_UNION,
               detect_min_count = DETECT_MIN_COUNT, cond1 = "cluster own-panel mean >= 1/2 x reference mean (exactly 1/2 passes)",
               cond2 = "opposite-panel x <= 2 r or x - r <= 0.05 (boundaries pass)", retention_min = "1/2 (exactly 1/2 kept)",
               reference_clusters = lapply(REF_CLUSTERS, as.list), annotation = "strict majority of stage-1 cell types over label_source old (2n > n)"),
  sets = as.list(sets), processed_nuclei = nrow(lab), smoke_animals = if (nzchar(args$smoke_animals)) as.list(strsplit(args$smoke_animals, ",")[[1]]) else list(),
  cell_types = ct_entries, usable_cell_types = as.list(usable), not_usable_cell_types = as.list(not_usable),
  objects = list(main = "designA_analysis", noreinst = "scDbl_no793", r05 = "DF05", r15 = "DF15"),
  objects_all = list(main = "designA_all", noreinst = "scDbl_no793", r05 = "DF05", r15 = "DF15"),
  object_roles = list(all = "designA_all: L00 (S identity, correspondence with the analysis object, NA/eligible consistency, 14-type preservation; NA in cell_type allowed), L01, L13, L14",
                      analysis = "designA_analysis: per-type analyses (proportions, per-type DE and modules, CellChat senders and receivers, per-type scDRS), 05 PN_L6_Htr2c analyses, L15 grouped by display_cluster (the 14-type nuclei without an old cluster left out of that table only); NA in cell_type forbidden"),
  variants = list(
    designA_analysis = c(obj_rows$designA_analysis, list(labels = "06 design A (addendum 2 B4); analysis_eligible nuclei only",
                                                          allowed_cell_types = as.list(usable))),
    designA_all = c(obj_rows$designA_all, list(labels = "06 design A; all S nuclei, cell_type NA = unassigned or pending",
                                                allowed_cell_types = list(), use = "nucleus totals, whole-dataset UMAP, GEO; not for per-type analysis")),
    scDbl_no793 = var_stage1("scDbl_no793"), DF05 = var_stage1("DF05"), DF15 = var_stage1("DF15")),
  inputs = lapply(names(in_files), function(k) list(name = k, path = in_files[[k]], md5 = in_md5[[k]])),
  outputs = lapply(names(outputs), function(k) list(name = k, path = outputs[[k]], md5 = md5_of(outputs[[k]]))))
mf <- out_path(args$out, "06_manifest.json")
writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null", null = "null", dataframe = "rows"), mf)
logf("manifest:", mf, "md5", md5_of(mf), if (length(smoke)) "(smoke = TRUE: cannot open the downstream gate)" else "")
logf("total minutes", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 2))
summary_msg <- paste0(if (length(not_usable)) paste0("PENDING/UNEVALUATED: ", paste(not_usable, collapse = ","), " (author decision needed); ") else "all six types usable; ",
                      paste(sprintf("%s %.3f", type_status$cell_type, type_status$retention), collapse = ", "), "; manifest md5 ", md5_of(mf))
logf("done 06_design_A_labels:", summary_msg)
sink(type = "message"); sink()
if (length(not_usable)) { nt("error", summary_msg); quit(save = "no", status = 3) }
nt("notify", paste("done;", summary_msg))
