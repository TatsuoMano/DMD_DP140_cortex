#!/usr/bin/env Rscript
# 04 Classification-stability check and the preregistered rules 3-1 to 3-3 (PREREGISTRATION.md section 3, addendum 1),
# 2026-10-20. Revised after the audit script review (F02-F05, F07, F08, F20).
#
# 3-1 doublet calling valid: >= 10 of 12 animals with an interior BCmvn maximum; distinct pANN values; median UMI of
#     DoubletFinder (10%) doublets above that of singlets in all 12 animals; Cohen's kappa DoubletFinder (10%) vs
#     scDblFinder >= 0.4 over all nuclei. If 3-1 fails, scDblFinder becomes the primary caller (section 2).
# 3-2 classification unchanged (primary caller): every one of the 42 clusters and of the 4 PN_L6_Htr2c sub-clusters (46
#     groups) has a doublet fraction <= 3x the overall fraction and <= 25%; the Cao et al. 2019 criterion (below); PN_L6_Htr2c
#     (cell type; clusters 14, 18, 40 reported) <= 1.5x the overall fraction; every cell type loses < 25% of its nuclei; the singlets
#     re-clustered with the old settings (2,000 HVG, PCA, Harmony over Sample on PCs 1:50, neighbours on Harmony 1:50,
#     resolution 1.5) agree with the old 42 clusters at ARI >= 0.8, and >= 90% of the PN_L6_Htr2c nuclei stay together.
# 3-3 genotype bias: Kruskal-Wallis on the 12 animal doublet fractions, and the ratio of genotype means; flag (report)
#     when p < 0.05 or the ratio > 1.5. A reporting condition, not a gate.
#
# Readings fixed by addendum 1 before any real run (every reading is printed; the constants in _common.R decide PASS/FAIL):
#   - 3-1a: "interior" uses the grid DoubletFinder tested for the animal (ends 0.005 and 0.30, A1), and a tied maximum counts
#     as an edge (edge_for_rule = edge_grid | n_tied_max > 1, A5). The literal reading (0.0005 or 0.30 as the ends, ties
#     as edges) is reported next to it.
#   - 3-1b: RULE_3_1B = "addendum": per animal, distinct pANN values >= min(100, ceiling((k + 1) / 2)) (A2);
#     "literal": >= 100 in every animal. Both are printed; the pooled count is reported.
#   - 3-2b: RULE_3_2B = "scaled": no group above 0.10 * (overall called fraction / 0.043) (A3 (b)); "literal": 0.10;
#     "info": report only. Every group above 10% is listed (04_groups_above_10pct.tsv) whichever reading is used.
#   - ARI against the old 42 clusters (rule), with the ARI against the 20 cell types reported; old-label nuclei only.
#   - "PN_L6_Htr2c stays together" (A5, F04): the share of the old PN_L6_Htr2c singlets in new clusters where PN_L6_Htr2c
#     is a strict majority (> 50%) of the old labels. Also reported: the share in the single largest new cluster, the
#     purity of those clusters, and the same three quantities on the old clustering (old clusters 14, 18, 40 with the old
#     labels, same nuclei) as a baseline.
#   - Fractions (A5, F05): the overall fraction of 3-2 uses the labelled nuclei (old 83,364 plus the transferred nuclei with
#     a cell type); the fraction over all 84,157 QC nuclei and the per-group counts of unlabelled nuclei are reported
#     (04_unlabelled_by_group.tsv). Fractions per cluster, type and sub-cluster use the labelled nuclei of that group;
#     fractions per animal and genotype use all QC nuclei of that animal.
#   - 3-2c (A5, audit R05): the PN_L6_Htr2c fraction is judged on the cell type PN_L6_Htr2c among the labelled nuclei (the
#     old 3,482 and the reinstated nuclei with that transferred cell type, with or without a cluster label), the set the
#     downstream PN_L6_Htr2c analyses use; the count by clusters 14, 18, 40 (the preregistration's brackets) is reported
#     as 3-2c*. For the old nuclei the two sets are the same.
#
# Checks that stop the run (F07, R03; any check that evaluates to NA also stops): md5 of the frozen inputs; QC barcode set; unique keys; the 12 animals; Sample to Condition
# one-to-one and matching the names; call columns complete and in range; finite scores; the per-animal table equal to a
# recount of the per-nucleus table; the transfer table equal to the QC nuclei minus the old set; the 03 manifest's input md5
# equal to the tables read here, and every object's md5 equal to the 03 manifest.
#
# Manifest (F20): 04_manifest.json, written last, holds the primary caller chosen by 3-1, the objects of the downstream
# variants (main, noreinst, r05, r15, scdbl), every rule result with both readings where applicable, the 3-2 verdict per
# cell type, the analysed nucleus set per variant (count and md5 of the barcode list), the md5 of every input and output,
# and the smoke flag. The design-B gate file holds the md5 of this manifest; run_downstream.sh checks it.
#
#   Rscript 04_stability_check.R --calls <01 per-nucleus> --per_animal <01 per-animal> --transfer <02 tsv>
#           --objects <dir with the 03 objects and manifest> --out <dir> [--recluster_n 0] [--partial_calls FALSE]
#           [--object_variant auto]
# --object_variant other than auto overrides the object chosen by rule 3-1 (smoke test only).
# --recluster_n > 0 re-clusters a random subset of that size (smoke test only).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
S1 <- file.path(OUT_ROOT, "stage1")
args <- parse_args(list(calls = file.path(S1, "01_doublet_calls_per_nucleus.tsv"), per_animal = file.path(S1, "01_doublet_calls_per_animal.tsv"),
                        transfer = file.path(S1, "02_label_transfer_793.tsv"), objects = S1, out = S1,
                        recluster_n = "0", partial_calls = "FALSE", object_variant = "auto"))
recluster_n <- as.integer(args$recluster_n); partial <- as.logical(args$partial_calls)
stop_if(is.na(recluster_n) || recluster_n < 0 || is.na(partial), "bad --recluster_n or --partial_calls")
args$out <- prep_out_dir(args$out)
zz <- file(out_path(args$out, "04_stability_check.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix); library(harmony); library(jsonlite)})
t0 <- Sys.time()
logf("start 04_stability_check; recluster_n =", recluster_n, "; partial =", partial, "; readings: RULE_3_1B =", RULE_3_1B, "; RULE_3_2B =", RULE_3_2B)
outputs <- character(0)
w_tsv <- function(x, name) { f <- out_path(args$out, name); write_tsv(x, f); outputs[[name]] <<- f; invisible(f) }

in_files <- c(calls = args$calls, per_animal = args$per_animal, transfer = args$transfer,
              singlet_manifest = file.path(args$objects, "03_singlet_objects_manifest.tsv"))
in_md5 <- vapply(in_files, md5_of, "")
calls <- read.delim(args$calls, stringsAsFactors = FALSE, colClasses = c(old_cluster = "character"))
pa <- read.delim(args$per_animal, stringsAsFactors = FALSE)
tr <- read.delim(args$transfer, stringsAsFactors = FALSE, colClasses = c(pred_cluster = "character", cluster = "character", subcluster = "character"))
man3 <- read.delim(in_files[["singlet_manifest"]], stringsAsFactors = FALSE)
check_md5(SUBCLUSTER_CSV, SUBCLUSTER_MD5); check_md5(C2C_CSV, C2C_MD5)
sc <- read.csv(SUBCLUSTER_CSV, stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))[, c("cell", "subcluster")]
c2c <- read.csv(C2C_CSV, stringsAsFactors = FALSE); c2c$cluster <- as.character(c2c$cluster)

smoke <- smoke_reasons(pa, tr, partial, c(if (recluster_n > 0) "re-clustering subset", if (args$object_variant != "auto") "object override",
                                          if (any(as.logical(man3$smoke))) "03 objects built from smoke inputs"))
if (length(smoke)) logf("SMOKE-TEST SETTINGS:", paste(smoke, collapse = "; "), "- the values below are not results")
stop_if(!partial && any(grepl("^0[123]|partial", smoke)), "smoke-test inputs (", paste(smoke, collapse = "; "), ") need --partial_calls TRUE")

# ---------------- assertions on the inputs (F07) ----------------
o <- load_qc_object(); qc <- qc_table(o); rm(o); invisible(gc())
old <- read_frozen_rds(OBJ_OLD); old_set <- colnames(old)
old_lab <- old_labels(old); rm(old); invisible(gc())
stop_if(length(old_set) != N_OLD_EXPECTED || !all(old_set %in% qc$barcode), "old object is not the 83,364 nuclei inside the QC set")
validate_calls(calls, qc, old_lab, partial)
validate_per_animal(pa, calls, partial)
validate_transfer(tr, qc, old_set, length(smoke) > 0)
stop_if(anyDuplicated(man3$variant) > 0, "03 manifest: duplicated variants")
for (k in c("calls", "per_animal", "transfer"))
  stop_if(any(man3[[paste0(k, "_md5")]] != in_md5[[k]]), "03 manifest was built from another ", k, " table (md5 differs)")
stop_if(any(man3$obj_old_md5 != OBJ_OLD_MD5 | man3$obj_original_md5 != OBJ_ORIGINAL_MD5), "03 manifest: frozen input md5 differs")
all_variants <- c("DF10", "DF05", "DF15", "DF10_no793", "scDbl", "scDbl_no793")
if (length(smoke) == 0) stop_if(!setequal(man3$variant, all_variants) || anyNA(man3$md5), "03 manifest must list all six saved objects in a real run")
# the objects: recompute md5 and compare with the 03 manifest
man3$md5_now <- NA_character_
for (i in seq_len(nrow(man3))) {
  f <- man3$file[i]
  if (!is.na(f) && file.exists(f)) man3$md5_now[i] <- md5_of(f)
  stop_if(!is.na(man3$md5[i]) && !identical(man3$md5_now[i], man3$md5[i]), "object ", man3$variant[i], " changed after 03 (md5 differs)")
  stop_if(!identical(md5_of(man3$barcodes_file[i]), man3$barcodes_md5[i]), "barcode list of ", man3$variant[i], " changed after 03")
}
logf("input checks passed: calls", nrow(calls), "; per-animal", nrow(pa), "; transfer", nrow(tr), "; objects", nrow(man3))

rules <- list()
add_rule <- function(id, what, value, threshold, pass, scope = "primary", reading = "") {
  rules[[length(rules) + 1]] <<- data.frame(rule = id, description = what, value = as.character(value), threshold = threshold,
                                            result = if (is.na(pass)) "NA" else if (pass) "PASS" else "FAIL", scope = scope,
                                            reading = reading, stringsAsFactors = FALSE)
  cat(sprintf("  [%s] %-8s %s: %s (threshold %s)%s%s\n", if (is.na(pass)) "NA" else if (pass) "PASS" else "FAIL", id, what, value,
              threshold, if (nzchar(reading)) paste0(" [reading: ", reading, "]") else "", if (scope != "primary") paste0(" {", scope, "}") else ""))
}
kappa <- function(a, b) { po <- mean(a == b); pe <- mean(a) * mean(b) + mean(!a) * mean(!b); (po - pe) / (1 - pe) }
ari <- function(x, y) {
  t <- table(x, y); n <- sum(t); c2 <- function(v) sum(v * (v - 1) / 2)
  s <- c2(t); a <- c2(rowSums(t)); b <- c2(colSums(t)); e <- a * b / c2(n)
  (s - e) / ((a + b) / 2 - e)
}
isd <- function(x) x %in% c("Doublet", "doublet")   # values already validated: no NA, no other labels

# ---------------- 3-1 ----------------
cat("\n== 3-1 doublet calling valid ==\n")
n_an <- nrow(pa)
pa$edge_for_rule <- as.logical(pa$edge_for_rule); pa$edge_prereg_literal <- as.logical(pa$edge_prereg_literal)
edge_lit_rule <- pa$edge_prereg_literal | pa$n_tied_max > 1
cat("  per animal: grid", paste(sprintf("%s %g-%g pK=%g ties=%d", pa$animal, pa$grid_min, pa$grid_max, pa$pK, pa$n_tied_max), collapse = "; "), "\n")
if (length(smoke) == 0) stop_if(any(abs(pa$grid_min - PK_TESTED_EDGES[1]) > 1e-12 | abs(pa$grid_max - PK_TESTED_EDGES[2]) > 1e-12),
                                "tested pK grid is not 0.005-0.30 in every animal; addendum A1 does not apply as written")
add_rule("3-1a", "animals with an interior BCmvn maximum (tested grid; ties count as edges)", sprintf("%d of %d", sum(!pa$edge_for_rule), n_an),
         ">= 10 of 12", n_an == 12 && sum(!pa$edge_for_rule) >= 10, "primary", "addendum A1/A5")
add_rule("3-1a*", "animals with an interior maximum, literal reading (0.0005 or 0.30 as the ends; ties count as edges)",
         sprintf("%d of %d", sum(!edge_lit_rule), n_an), ">= 10 of 12", n_an == 12 && sum(!edge_lit_rule) >= 10, "info", "literal")
add_rule("3-1a**", "animals with an interior maximum, tested grid, ties not counted (raw edge_grid)",
         sprintf("%d of %d", sum(!as.logical(pa$edge_grid)), n_an), ">= 10 of 12", n_an == 12 && sum(!as.logical(pa$edge_grid)) >= 10, "info", "raw")
b_add <- all(pa$pANN_distinct >= pa$pANN_distinct_required_addendum); b_lit <- all(pa$pANN_distinct >= 100)
cat("  pANN distinct per animal:", paste(sprintf("%s %d (k=%d, required %d)", pa$animal, pa$pANN_distinct, pa$k, pa$pANN_distinct_required_addendum), collapse = "; "), "\n")
add_rule("3-1b", "every animal: distinct pANN values >= min(100, ceiling((k + 1) / 2))",
         sprintf("%d of %d animals; min margin %d", sum(pa$pANN_distinct >= pa$pANN_distinct_required_addendum), n_an,
                 min(pa$pANN_distinct - pa$pANN_distinct_required_addendum)),
         "all animals", b_add, if (RULE_3_1B == "addendum") "primary" else "info", "addendum A2")
add_rule("3-1b", "every animal: distinct pANN values >= 100", sprintf("min %d (%d of %d animals)", min(pa$pANN_distinct), sum(pa$pANN_distinct >= 100), n_an),
         ">= 100 in every animal", b_lit, if (RULE_3_1B == "literal") "primary" else "info", "literal")
add_rule("3-1b*", "distinct pANN values pooled", length(unique(calls$pANN)), ">= 100", length(unique(calls$pANN)) >= 100, "info", "pooled")
umi_ok <- pa$median_UMI_doublet_r10 > pa$median_UMI_singlet_r10
add_rule("3-1c", "animals with median UMI of DF 10% doublets above singlets", sprintf("%d of %d", sum(umi_ok), n_an), "12 of 12", n_an == 12 && all(umi_ok))
kap <- kappa(isd(calls$DF_r10), isd(calls$scDbl_class))
add_rule("3-1d", "Cohen's kappa, DoubletFinder 10% vs scDblFinder, all nuclei", sprintf("%.3f", kap), ">= 0.4", kap >= 0.4)
r31 <- do.call(rbind, rules)
df_valid <- all(r31$result[r31$scope == "primary"] == "PASS")
primary <- if (df_valid) "DF_r10" else "scDbl_class"
primary_obj <- if (df_valid) "DF10" else "scDbl"
noreinst_obj <- if (df_valid) "DF10_no793" else "scDbl_no793"
logf("rule 3-1:", if (df_valid) "PASS" else "FAIL", "-> primary caller", primary, "(objects", primary_obj, "and", noreinst_obj, ")")
callers <- c("DF_r05", "DF_r10", "DF_r15", "scDbl_class")

# ---------------- labelled universe ----------------
lab <- data.frame(barcode = calls$barcode, animal = calls$animal, genotype = calls$genotype, in_old_set = calls$in_old_set,
                  cell_type = calls$old_cell_type, cluster = calls$old_cluster, stringsAsFactors = FALSE)
it <- match(lab$barcode, tr$barcode); w <- !is.na(it)
lab$cell_type[w] <- tr$cell_type[it[w]]; lab$cluster[w] <- tr$cluster[it[w]]
lab$subcluster <- sc$subcluster[match(lab$barcode, sc$cell)]; lab$subcluster[w] <- tr$subcluster[it[w]]
io <- match(lab$barcode, old_lab$barcode)
stop_if(any(lab$in_old_set & (lab$cell_type != old_lab$old_cell_type[io] | lab$cluster != old_lab$old_cluster[io])),
        "old labels in the calls table differ from the old object")
for (cc in callers) lab[[cc]] <- isd(calls[[cc]])
labd <- lab[!is.na(lab$cell_type), ]
logf("labelled nuclei:", nrow(labd), "(old", sum(labd$in_old_set), "+ transferred", sum(!labd$in_old_set), "); unlabelled:", sum(is.na(lab$cell_type)))

frac_rows <- list()
group_frac <- function(d, cc, level, g) {
  ok <- !is.na(g); x <- tapply(d[[cc]][ok], g[ok], sum); n <- tapply(d[[cc]][ok], g[ok], length)
  data.frame(caller = cc, level = level, group = names(n), n = as.integer(n), doublets = as.integer(x), fraction = as.numeric(x / n), stringsAsFactors = FALSE)
}
for (cc in callers) {
  overall <- mean(labd[[cc]])
  f <- rbind(group_frac(labd, cc, "cluster42", labd$cluster), group_frac(labd, cc, "cell_type20", labd$cell_type),
             group_frac(labd, cc, "PN_L6_Htr2c_subcluster", ifelse(labd$cell_type == HTR2C_TYPE, labd$subcluster, NA)),
             group_frac(labd, cc, "PN_L6_Htr2c_clusters_14_18_40", ifelse(labd$cluster %in% HTR2C_CLUSTERS, HTR2C_TYPE, NA)),
             group_frac(lab, cc, "genotype_all_QC", lab$genotype), group_frac(lab, cc, "animal_all_QC", lab$animal),
             group_frac(labd, cc, "overall_labelled", rep("all", nrow(labd))),
             group_frac(lab, cc, "overall_all_QC", rep("all", nrow(lab))))
  f$overall_labelled <- overall; f$ratio_to_overall <- f$fraction / overall
  frac_rows[[cc]] <- f
}
fr <- do.call(rbind, frac_rows); rownames(fr) <- NULL
w_tsv(fr, "04_doublet_fraction_by_group.tsv")
# unlabelled nuclei per group (F05): no cell type (per animal), a cell type but no cluster, PN_L6_Htr2c but no sub-cluster
un <- rbind(
  data.frame(level = "animal: no cell type", group = ANIMALS, n = as.integer(table(factor(lab$animal[is.na(lab$cell_type)], ANIMALS))), stringsAsFactors = FALSE),
  { x <- labd[is.na(labd$cluster), ]; if (nrow(x)) data.frame(level = "cell type: no cluster", group = names(table(x$cell_type)), n = as.integer(table(x$cell_type)))
    else data.frame(level = "cell type: no cluster", group = "none", n = 0L) },
  data.frame(level = "PN_L6_Htr2c: no sub-cluster", group = HTR2C_TYPE, n = sum(labd$cell_type == HTR2C_TYPE & is.na(labd$subcluster))))
for (cc in callers) {
  un[[paste0("doublets_", cc)]] <- vapply(seq_len(nrow(un)), function(i) {
    sel <- switch(un$level[i],
                  "animal: no cell type" = is.na(lab$cell_type) & lab$animal == un$group[i],
                  "cell type: no cluster" = !is.na(lab$cell_type) & is.na(lab$cluster) & lab$cell_type %in% un$group[i],
                  "PN_L6_Htr2c: no sub-cluster" = lab$cell_type %in% HTR2C_TYPE & is.na(lab$subcluster))
    as.integer(sum(lab[[cc]][sel]))
  }, 0L)
}
w_tsv(un, "04_unlabelled_by_group.tsv")
cat("\n== unlabelled nuclei by group ==\n"); print(un[un$n > 0, ], row.names = FALSE)

# ---------------- 3-2 a-d, every caller (primary decides) ----------------
above10 <- list()
for (cc in callers) {
  scope <- if (cc == primary) "primary" else paste0("info:", cc)
  cat("\n== 3-2 classification, caller", cc, if (cc == primary) "(PRIMARY)" else "(sensitivity)", "==\n")
  f <- fr[fr$caller == cc, ]; ov <- f$overall_labelled[1]
  ov_all <- f$fraction[f$level == "overall_all_QC"]
  cat(sprintf("  overall doublet fraction: labelled nuclei %.4f (n = %d); all QC nuclei %.4f (n = %d)\n",
              ov, f$n[f$level == "overall_labelled"], ov_all, f$n[f$level == "overall_all_QC"]))
  cs <- f[f$level %in% c("cluster42", "PN_L6_Htr2c_subcluster"), ]
  if (length(smoke) == 0) stop_if(sum(cs$level == "cluster42") != 42 || sum(cs$level == "PN_L6_Htr2c_subcluster") != 4, "3-2: not 46 groups")
  worst <- cs[which.max(cs$fraction), ]
  add_rule("3-2a", sprintf("max doublet fraction over the %d groups (42 clusters, 4 sub-clusters) (%s %s; overall %.4f)", nrow(cs), worst$level, worst$group, ov),
           sprintf("%.4f (%.2fx overall)", worst$fraction, worst$fraction / ov), "<= 3x overall and <= 0.25",
           all(cs$fraction <= 3 * ov & cs$fraction <= 0.25), scope)
  thr_scaled <- CAO_THRESHOLD * ov / CAO_DETECTED_FRACTION
  n_sc <- sum(cs$fraction > thr_scaled); n_lit <- sum(cs$fraction > CAO_THRESHOLD)
  add_rule("3-2b", sprintf("groups above 0.10 x (overall %.4f / 0.043) = %.4f (Cao et al. 2019, scaled)", ov, thr_scaled), n_sc, "0", n_sc == 0,
           if (cc == primary && RULE_3_2B == "scaled") "primary" else if (cc == primary) "info" else scope, "addendum A3 (b)")
  add_rule("3-2b", "groups above 10% doublets (Cao et al. 2019, literal)", n_lit, "0", n_lit == 0,
           if (cc == primary && RULE_3_2B == "literal") "primary" else if (cc == primary) "info" else scope, "literal")
  ab <- cs[cs$fraction > CAO_THRESHOLD, ]
  if (nrow(ab)) { ab$above_scaled_threshold <- ab$fraction > thr_scaled; ab$scaled_threshold <- thr_scaled; above10[[cc]] <- ab }
  cat(sprintf("  groups above 10%% (%s): %s\n", cc, if (nrow(ab)) paste(sprintf("%s %s %.3f", ab$level, ab$group, ab$fraction), collapse = "; ") else "none"))
  # 3-2c (addendum A5, audit R05): judged on the cell type PN_L6_Htr2c among the labelled nuclei (old 3,482 plus reinstated
  # nuclei with that transferred cell type, with or without a cluster label); clusters 14, 18, 40 reported next to it
  hc <- f[f$level == "cell_type20" & f$group == HTR2C_TYPE, ]
  h <- f[f$level == "PN_L6_Htr2c_clusters_14_18_40", ]
  stop_if(nrow(hc) != 1 || nrow(h) != 1, "3-2c: PN_L6_Htr2c missing from the labelled nuclei")
  add_rule("3-2c", sprintf("PN_L6_Htr2c (cell type, n = %d) doublet fraction / overall", hc$n), sprintf("%.4f / %.4f = %.2f", hc$fraction, ov, hc$fraction / ov),
           "<= 1.5", hc$fraction / ov <= 1.5, scope, "addendum A5 (cell type)")
  add_rule("3-2c*", sprintf("PN_L6_Htr2c by clusters 14, 18, 40 (n = %d) doublet fraction / overall", h$n), sprintf("%.4f / %.4f = %.2f", h$fraction, ov, h$fraction / ov),
           "<= 1.5", h$fraction / ov <= 1.5, if (cc == primary) "info" else scope, "preregistration brackets (clusters)")
  ct <- f[f$level == "cell_type20", ]; wct <- ct[which.max(ct$fraction), ]
  add_rule("3-2d", sprintf("max share of nuclei lost per cell type (%s)", wct$group), sprintf("%.4f", wct$fraction), "< 0.25", all(ct$fraction < 0.25), scope)
}
ab_all <- if (length(above10)) do.call(rbind, above10) else
  data.frame(caller = character(0), level = character(0), group = character(0), n = integer(0), doublets = integer(0), fraction = numeric(0))
w_tsv(ab_all, "04_groups_above_10pct.tsv")

# ---------------- 3-2 e: re-clustering of the singlets of the primary caller ----------------
cat("\n== 3-2e re-clustering of the primary singlets ==\n")
recl_obj <- primary_obj
if (args$object_variant != "auto") { logf("object override (smoke test):", args$object_variant); recl_obj <- args$object_variant }
mrow <- man3[man3$variant == recl_obj, ]
stop_if(nrow(mrow) != 1 || is.na(mrow$file) || !file.exists(mrow$file), "object ", recl_obj, " is not in the 03 manifest or was not saved")
s <- readRDS(mrow$file)
stop_if(!identical(sort(colnames(s)), readLines(mrow$barcodes_file)), "object ", recl_obj, " does not hold its barcode list")
logf("re-clustering", mrow$file, "(md5", mrow$md5_now, "):", ncol(s), "nuclei")
if (recluster_n > 0 && ncol(s) > recluster_n) { set.seed(SEED_BASE); s <- subset(s, cells = sort(sample(colnames(s), recluster_n))) }
s$old_cluster42 <- as.character(s$seurat_clusters)   # keep the old labels: FindClusters below overwrites seurat_clusters
s$old_cell_type20 <- as.character(s$cell_type)
s <- FindVariableFeatures(s, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
s <- ScaleData(s, verbose = FALSE)
s <- RunPCA(s, npcs = min(150, ncol(s) - 1), verbose = FALSE)      # 030 line 251
set.seed(SEED_BASE)
s <- RunHarmony(s, group.by.vars = "Sample", reduction.use = "pca", dims.use = 1:50, theta = NULL, verbose = FALSE)  # 030 lines 322-328
s <- FindNeighbors(s, reduction = "harmony", dims = 1:50, verbose = FALSE)
s <- FindClusters(s, resolution = 1.5, verbose = FALSE)
md <- s@meta.data[, c("Sample", "Condition", "label_source", "old_cluster42", "old_cell_type20", "subcluster")]
md$new_cluster <- as.character(s$seurat_clusters)
rm(s); invisible(gc())
logf("new clusters:", length(unique(md$new_cluster)))
mo <- md[md$label_source == "old", ]
ari_cl <- ari(mo$old_cluster42, mo$new_cluster); ari_ct <- ari(mo$old_cell_type20, mo$new_cluster)
ari_all <- ari(md$old_cell_type20, md$new_cluster)
add_rule("3-2e1", "ARI, re-clustered singlets vs the old 42 clusters (old-label nuclei)", sprintf("%.3f", ari_cl), ">= 0.8", ari_cl >= 0.8)
add_rule("3-2e1*", "ARI vs the old 20 cell types (old-label nuclei)", sprintf("%.3f", ari_ct), ">= 0.8", ari_ct >= 0.8, "info")
add_rule("3-2e1**", "ARI vs the 20 cell types, old plus transferred nuclei", sprintf("%.3f", ari_all), ">= 0.8", ari_all >= 0.8, "info")

# PN_L6_Htr2c stays together (F04): strict-majority clusters, the largest cluster, purity; new and old clustering
stay_together <- function(type, clus, target = HTR2C_TYPE) {
  is_t <- type == target
  purity <- tapply(is_t, clus, mean)                      # share of the target among the old labels of each cluster
  maj <- names(purity)[purity > 0.5]                      # strict majority
  tt <- table(clus[is_t]); top <- names(tt)[which.max(tt)]
  list(n = sum(is_t), share_majority = mean(clus[is_t] %in% maj), majority_clusters = maj,
       purity_majority = if (length(maj)) sum(is_t & clus %in% maj) / sum(clus %in% maj) else NA_real_,
       purity_each = purity[maj], share_largest = max(tt) / sum(is_t), largest_cluster = top, purity_largest = unname(purity[top]))
}
st_new <- stay_together(mo$old_cell_type20, mo$new_cluster)
st_old <- stay_together(mo$old_cell_type20, mo$old_cluster42)
fmt_st <- function(x) sprintf("share in strict-majority clusters %.3f (clusters %s; pooled purity %.3f); share in the largest cluster %.3f (cluster %s, purity %.3f); n = %d",
                              x$share_majority, paste(sprintf("%s:%.2f", x$majority_clusters, x$purity_each), collapse = ","), x$purity_majority,
                              x$share_largest, x$largest_cluster, x$purity_largest, x$n)
cat("  new clustering:", fmt_st(st_new), "\n  old clustering (baseline):", fmt_st(st_old), "\n")
add_rule("3-2e2", "old PN_L6_Htr2c singlets in new clusters where PN_L6_Htr2c is a strict majority (> 50%) of the old labels",
         sprintf("%.3f (n = %d)", st_new$share_majority, st_new$n), ">= 0.90", st_new$share_majority >= 0.90, "primary", "addendum A5")
add_rule("3-2e2*", "old PN_L6_Htr2c singlets in the single largest new cluster", sprintf("%.3f (cluster %s)", st_new$share_largest, st_new$largest_cluster),
         ">= 0.90", st_new$share_largest >= 0.90, "info", "single cluster")
add_rule("3-2e2**", "pooled purity of the strict-majority new clusters", sprintf("%.3f", st_new$purity_majority), "report", NA, "info")
add_rule("3-2e2b", "baseline, old clustering (14, 18, 40): share in strict-majority clusters / largest cluster / purity",
         sprintf("%.3f / %.3f / %.3f", st_old$share_majority, st_old$share_largest, st_old$purity_majority), "report", NA, "info")
per_type <- do.call(rbind, lapply(sort(unique(mo$old_cell_type20)), function(ct) {
  st <- stay_together(mo$old_cell_type20, mo$new_cluster, ct)
  data.frame(cell_type = ct, n = st$n, share_in_majority_clusters = st$share_majority, n_majority_clusters = length(st$majority_clusters),
             purity_majority_clusters = st$purity_majority, largest_new_cluster_share = st$share_largest)
}))
w_tsv(per_type, "04_recluster_per_type.tsv")
conf <- as.data.frame(table(old_cluster42 = mo$old_cluster42, new_cluster = mo$new_cluster)); conf <- conf[conf$Freq > 0, ]
w_tsv(conf, "04_recluster_confusion_clusters.tsv")
w_tsv(data.frame(barcode = rownames(md), md), "04_recluster_labels.tsv")
print(per_type)

# ---------------- 3-3 genotype bias (all callers; primary is the report) ----------------
for (cc in callers) {
  scope <- if (cc == primary) "primary" else paste0("info:", cc)
  cat("\n== 3-3 genotype bias, caller", cc, "==\n")
  a <- fr[fr$caller == cc & fr$level == "animal_all_QC", ]
  a$genotype <- genotype_from_name(a$group)
  gm <- tapply(a$fraction, a$genotype, mean)
  kw <- if (length(unique(a$genotype)) > 1) kruskal.test(a$fraction, factor(a$genotype))$p.value else NA
  ratio <- max(gm) / min(gm)
  flag <- (!is.na(kw) && kw < 0.05) || ratio > 1.5
  add_rule("3-3", sprintf("genotype means %s; Kruskal-Wallis p; max/min ratio", paste(names(gm), sprintf("%.4f", gm), sep = "=", collapse = " ")),
           sprintf("p = %s; ratio = %.2f -> %s", if (is.na(kw)) "NA" else sprintf("%.3g", kw), ratio, if (flag) "REPORT (biased)" else "no bias flag"),
           "flag if p < 0.05 or ratio > 1.5", !flag, if (cc == primary) "report" else scope)
}

rt <- do.call(rbind, rules)
w_tsv(rt, "04_rules.tsv")
cat("\n== summary (primary caller", primary, ") ==\n")
print(rt[rt$scope %in% c("primary", "report"), c("rule", "result", "value", "threshold", "reading")], row.names = FALSE)
r32 <- rt[rt$scope == "primary" & grepl("^3-2", rt$rule), ]
cl_ok <- all(r32$result == "PASS")

# ---------------- 3-2 verdict per cell type (primary caller) ----------------
fp <- fr[fr$caller == primary, ]; ov <- fp$overall_labelled[1]
thr_b <- switch(RULE_3_2B, scaled = CAO_THRESHOLD * ov / CAO_DETECTED_FRACTION, literal = CAO_THRESHOLD, info = Inf)
g_ok <- function(level, groups) { x <- fp[fp$level == level & fp$group %in% groups, ]
  nrow(x) == length(groups) && all(x$fraction <= 3 * ov & x$fraction <= 0.25 & x$fraction <= thr_b) }
e1_ok <- rt$result[rt$rule == "3-2e1"] == "PASS"
verdict <- do.call(rbind, lapply(sort(unique(c2c$cell_type)), function(ct) {
  cls <- c2c$cluster[c2c$cell_type == ct]
  loss <- fp$fraction[fp$level == "cell_type20" & fp$group == ct]
  is_pn <- ct == HTR2C_TYPE
  a_ok <- g_ok("cluster42", cls) && (!is_pn || g_ok("PN_L6_Htr2c_subcluster", as.character(0:3)))
  c_ok <- if (is_pn) rt$result[rt$rule == "3-2c" & rt$scope == "primary"] == "PASS" else NA
  e2_ok <- if (is_pn) rt$result[rt$rule == "3-2e2" & rt$scope == "primary"] == "PASS" else NA
  d_ok <- length(loss) == 1 && loss < 0.25
  data.frame(cell_type = ct, clusters = paste(cls, collapse = ","), loss_fraction = if (length(loss)) loss else NA_real_,
             groups_ok_3_2a_b = a_ok, pn_3_2c_ok = c_ok, loss_3_2d_ok = d_ok, ari_3_2e1_ok = e1_ok, pn_3_2e2_ok = e2_ok,
             design_B_ok = a_ok && d_ok && e1_ok && (!is_pn || (isTRUE(c_ok) && isTRUE(e2_ok))), stringsAsFactors = FALSE)
}))
w_tsv(verdict, "04_design_verdict_by_cell_type.tsv")
cat("\n== 3-2 verdict per cell type (primary", primary, "; design A where FALSE) ==\n"); print(verdict, row.names = FALSE)
logf("rule 3-1:", if (df_valid) "PASS" else "FAIL (scDblFinder primary)", "; rule 3-2:", if (cl_ok) "PASS (design B stands)" else
       paste0("FAIL (design A for: ", paste(verdict$cell_type[!verdict$design_B_ok], collapse = ","), ")"),
     "; rule 3-3:", rt$result[rt$scope == "report" & rt$rule == "3-3"], "(FAIL here means: report the genotype bias)",
     if (length(smoke)) "; SMOKE RUN, not a result" else "")
write_session(args$out, "04_stability_check")
outputs[["04_stability_check_sessionInfo.txt"]] <- file.path(args$out, "04_stability_check_sessionInfo.txt")

# ---------------- manifest (F20), written last ----------------
vrow <- function(v) { r <- man3[man3$variant == v, ]
  if (!nrow(r)) return(NULL)
  list(file = r$file, md5 = r$md5_now, nuclei = r$nuclei, barcodes_file = r$barcodes_file, barcodes_md5 = r$barcodes_md5,
       transferred_kept = r$transferred_kept, PN_L6_Htr2c = r$PN_L6_Htr2c) }
manifest <- list(
  script = "04_stability_check.R", created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), host = Sys.info()[["nodename"]],
  smoke = length(smoke) > 0, smoke_reasons = as.list(smoke),
  readings = list(RULE_3_1B = RULE_3_1B, RULE_3_2B = RULE_3_2B, cao_scaled_threshold_primary = CAO_THRESHOLD * ov / CAO_DETECTED_FRACTION),
  rule_3_1_pass = df_valid, primary_caller = primary,
  objects = list(main = primary_obj, noreinst = noreinst_obj, r05 = "DF05", r15 = "DF15", scdbl = "scDbl"),
  variants = setNames(lapply(man3$variant, vrow), man3$variant),
  rule_3_2c_pn = list(cell_type = as.list(fp[fp$level == "cell_type20" & fp$group == HTR2C_TYPE, c("n", "doublets", "fraction", "ratio_to_overall")]),
                      clusters_14_18_40 = as.list(fp[fp$level == "PN_L6_Htr2c_clusters_14_18_40", c("n", "doublets", "fraction", "ratio_to_overall")]),
                      judged_on = "cell_type"),
  rule_3_2_pass = cl_ok, design_A_cell_types = as.list(verdict$cell_type[!verdict$design_B_ok]),
  cell_type_verdicts = verdict, rules = rt,
  pn_stay_together = list(new = st_new[c("n", "share_majority", "majority_clusters", "purity_majority", "share_largest", "largest_cluster", "purity_largest")],
                          old_baseline = st_old[c("n", "share_majority", "majority_clusters", "purity_majority", "share_largest", "largest_cluster", "purity_largest")]),
  inputs = c(lapply(names(in_files), function(k) list(name = k, path = in_files[[k]], md5 = in_md5[[k]])),
             list(list(name = "seurat_object_original", path = OBJ_ORIGINAL, md5 = OBJ_ORIGINAL_MD5),
                  list(name = "seurat_object_withCelltype", path = OBJ_OLD, md5 = OBJ_OLD_MD5),
                  list(name = "Cluster2Celltype", path = C2C_CSV, md5 = C2C_MD5),
                  list(name = "subclusters", path = SUBCLUSTER_CSV, md5 = SUBCLUSTER_MD5))),
  outputs = lapply(names(outputs), function(k) list(name = k, path = outputs[[k]], md5 = md5_of(outputs[[k]]))))
mf <- out_path(args$out, "04_manifest.json")
writeLines(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null", dataframe = "rows"), mf)
logf("manifest:", mf, "md5", md5_of(mf), if (length(smoke)) "(smoke = TRUE: cannot open the downstream gate)" else "")
logf("total minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
logf("done 04_stability_check")
sink(type = "message"); sink()
