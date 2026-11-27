#!/usr/bin/env Rscript
# L00 preflight: checks the input contract of RERUN_PLAN.md 2-1 for the variant and writes dr_manifest.json, the one file
# from which every later step, the manuscript numbers and the Methods counts take nucleus counts (RERUN_PLAN.md 5-1 L00).
# New script (stage 2, 2026-10-21). Reads the objects only; writes only under DR_STEP_OUT.
#
# Branches by DR_MODE (RERUN_PLAN.md 2-1, mode table; audit C06-04):
#   main         06 all-nuclei object (DR_OBJ_ALL) and analysis object (DR_OBJ_ANALYSIS):
#                - the all-nuclei barcodes equal the 06 barcode list of S and its count (manifest sets.S)
#                - S lies inside the 84,157 QC nuclei of the stage-1 calls and holds no scDblFinder doublet (primary caller)
#                - 12 animals, one genotype each, in both objects
#                - the analysis object is exactly the analysis_eligible nuclei of the all-nuclei object
#                - cell_type NA <=> analysis_eligible FALSE in the all-nuclei object; no NA in the analysis object
#                - the 14 design-B types hold the same barcode sets as in the stage-1 primary object (06 manifest input
#                  primary_object, md5 checked), in both objects
#                - the 2-1 columns are present; data is LogNormalize of counts (1,000 nuclei, seed 20261021)
#                - per-type eligible counts per animal equal the 06 manifest (eligible_per_animal)
#                The full side counts all of S; DR_ALLOWED_TYPES never drops a nucleus here (C06-02).
#   sensitivity  the variant's stage-1 object (one object for both roles): barcodes and counts equal the 06 manifest entry of
#                the variant, no doublet of the variant's caller remains, 12 animals, PN_L6_Htr2c count, LogNormalize.
#   replay       the frozen old object (83,364 nuclei, md5 checked by the driver): old columns, no NA in cell_type, the 20
#                old types (= DR_ALLOWED_TYPES), cell_type = Cluster2Celltype[seurat_clusters] (frozen 2025-10-23 table),
#                PN_L6_Htr2c 3,482 with the frozen sub-cluster labels (DR_OLD_SUBCLUSTERS), LogNormalize. The 06 columns,
#                eligibility and S are not checked in replay.
# Any failed check stops the step (no partial manifest is written).
# Smoke test only: DR_SMOKE=1 lets the main and sensitivity branches read a synthetic 06 manifest that carries smoke = true
# and lies under smoke_test/ (built by smoke/build_smoke_wave1.R); the output is then marked smoke = true. DR_SMOKE=1 with
# a real manifest (smoke = false) stops the step, and a smoke manifest without DR_SMOKE=1 stops it too. The driver
# refuses smoke_test/ paths in --run, so a smoke manifest never reaches a real run.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages(library(Seurat))
set.seed(20261021)
checks <- list()
ok <- function(name, cond, ...) { dr_check(cond, name, ": ", ...); checks[[length(checks) + 1]] <<- list(check = name, pass = TRUE); invisible(TRUE) }

lognorm_check <- function(o, cells, what) {
  cnt <- GetAssayData(o, assay = "RNA", slot = "counts")[, cells, drop = FALSE]
  dat <- GetAssayData(o, assay = "RNA", slot = "data")[, cells, drop = FALSE]
  ref <- cnt %*% Diagonal(x = 1e4 / Matrix::colSums(cnt)); ref@x <- log1p(ref@x)
  d <- max(abs(as.matrix(ref - dat)))
  dr_log(what, ": max |data - LogNormalize(counts)| over", length(cells), "nuclei =", format(d, digits = 3))
  ok(paste0("lognormalize_", what), is.finite(d) && d <= 1e-6, "data is not LogNormalize(counts) (max diff ", d, ")")
  d
}
count_tab <- function(x, levels = NULL) { t <- table(if (is.null(levels)) x else factor(x, levels = levels)); as.list(setNames(as.integer(t), names(t))) }
animal_type_rows <- function(sample, type) {
  t <- as.data.frame(table(animal = factor(sample, ANIMALS12), cell_type = type), stringsAsFactors = FALSE)
  t$genotype <- sub("_[0-9]+$", "", t$animal); t[, c("animal", "genotype", "cell_type", "Freq")] |> setNames(c("animal", "genotype", "cell_type", "n"))
}
pn_block <- function(sample, cond, type, subcl) {
  pn <- type %in% HTR2C
  list(total = sum(pn), per_animal = count_tab(sample[pn], ANIMALS12), per_genotype = count_tab(cond[pn], GENOTYPES3),
       subclusters = setNames(count_tab(subcl[pn & !is.na(subcl)], c("0", "1", "2", "3")), paste0("sc", 0:3)),
       subcluster_unlabelled = sum(pn & is.na(subcl)))
}

man <- list(schema = "dr_run_manifest", step = "L00", variant = DR$variant, mode = DR$mode,
            created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), host = DR_HOST,
            script = normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))),
            allowed_cell_types = DR$allowed, excluded_cell_types = DR$excluded, types_zero_animal = DR$zero_animal)
man$script_md5 <- dr_md5(man$script)
SMOKE <- Sys.getenv("DR_SMOKE") == "1"
man$smoke <- SMOKE
manifest_smoke_ok <- function(dm) {   # real manifest: smoke false and no DR_SMOKE; smoke manifest: DR_SMOKE=1 and under smoke_test/
  if (SMOKE) isTRUE(dm$smoke) && length(dm$smoke_reasons) > 0 && grepl("/smoke_test/", dr_real(DR$design_manifest), fixed = TRUE)
  else identical(dm$smoke, FALSE) && length(dm$smoke_reasons) == 0
}

if (DR$mode == "replay") {
  o <- dr_read_obj(DR$obj)
  md <- o@meta.data
  need <- c("Sample", "Condition", "cell_type", "seurat_clusters", "nCount_RNA", "nFeature_RNA", "percent.mt")
  ok("old_columns", all(need %in% colnames(md)), "missing columns ", paste(setdiff(need, colnames(md)), collapse = ","))
  ok("old_nuclei_83364", ncol(o) == 83364, ncol(o), " nuclei")
  ct <- as.character(md$cell_type)
  ok("no_na_cell_type", !anyNA(ct), sum(is.na(ct)), " NA")
  ok("old_20_types", setequal(unique(ct), OLD20_TYPES) && setequal(DR$allowed, OLD20_TYPES), "types differ from the old 20 or from DR_ALLOWED_TYPES")
  dr_check_animals(md$Sample, md$Condition, "old object")
  ok("12_animals", TRUE)
  c2c <- read.csv(file.path(DR$frozen, "Cluster2Celltype_HDD1_2025-10-23.csv"), stringsAsFactors = FALSE)
  map <- setNames(as.character(c2c[[2]]), as.character(c2c[[1]]))
  ok("cell_type_equals_c2c", all(unname(map[as.character(md$seurat_clusters)]) == ct), "cell_type differs from Cluster2Celltype[seurat_clusters]")
  sc <- read.csv(dr_env("DR_OLD_SUBCLUSTERS"), stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))
  pn_cells <- colnames(o)[ct == HTR2C]
  ok("pn_3482", length(pn_cells) == 3482, length(pn_cells), " PN_L6_Htr2c nuclei")
  ok("old_subclusters_cover_pn", setequal(sc$cell, pn_cells) && nrow(sc) == 3482 && !anyNA(sc$subcluster), "frozen sub-cluster labels do not cover the PN set")
  subcl <- sc$subcluster[match(colnames(o), sc$cell)]
  lognorm_check(o, sample(colnames(o), 1000), "old_object")
  man$objects <- list(analysis = list(path = DR$obj, md5 = dr_md5(DR$obj), nuclei = ncol(o)), all = list(path = DR$obj, md5 = dr_md5(DR$obj), nuclei = ncol(o)))
  man$frozen_inputs <- list(cluster2celltype_md5 = dr_md5(file.path(DR$frozen, "Cluster2Celltype_HDD1_2025-10-23.csv")),
                            old_subclusters = dr_env("DR_OLD_SUBCLUSTERS"), old_subclusters_md5 = dr_md5(dr_env("DR_OLD_SUBCLUSTERS")))
  man$nuclei <- list(all_total = ncol(o), analysis_total = ncol(o), per_animal_all = count_tab(md$Sample, ANIMALS12),
                     per_animal_analysis = count_tab(md$Sample, ANIMALS12), per_genotype_analysis = count_tab(md$Condition, GENOTYPES3))
  man$cell_types_analysis <- count_tab(ct, sort(OLD20_TYPES))
  man$animal_by_type_analysis <- animal_type_rows(as.character(md$Sample), factor(ct, sort(OLD20_TYPES)))
  man$PN_L6_Htr2c <- pn_block(as.character(md$Sample), as.character(md$Condition), ct, subcl)
  man$doublets <- list(note = "old object: the 2025 run; no stage-1 calls apply")
  man$reinstated <- list(in_all = 0L, in_analysis = 0L)
  man$unassigned <- list(note = "old labels: none")
} else if (DR$mode == "main") {
  dm <- fromJSON(DR$design_manifest, simplifyVector = FALSE)
  ok("design_manifest_complete", identical(dm$schema, "design_A_06") && isTRUE(dm$complete) && manifest_smoke_ok(dm),
     "06 manifest not complete, or its smoke flag does not match DR_SMOKE")
  va <- dm$variants[[dm$objects_all$main]]; vn <- dm$variants[[dm$objects$main]]
  ok("objects_named_by_manifest", dr_real(DR$obj_all) == dr_real(va$file) && dr_real(DR$obj_analysis) == dr_real(vn$file),
     "DR_OBJ_ALL / DR_OBJ_ANALYSIS are not the 06 objects")
  a <- dr_read_obj(DR$obj_all); n <- dr_read_obj(DR$obj_analysis)
  ma <- a@meta.data; mn <- n@meta.data
  cols21 <- c("cell_type_stage1", "cell_type_candidate", "cell_type", "analysis_eligible", "reannotation_reason", "design",
              "label_source_stage1", "old_cluster42", "seurat_clusters", "new_cluster", "display_cluster", "subcluster")
  ok("columns_2_1", all(cols21 %in% colnames(ma)) && all(cols21 %in% colnames(mn)), "2-1 columns missing: ",
     paste(union(setdiff(cols21, colnames(ma)), setdiff(cols21, colnames(mn))), collapse = ","))
  S <- readLines(va$barcodes_file)
  ok("barcode_list_md5", dr_md5(va$barcodes_file) == va$barcodes_md5, "06 barcode list md5 differs")
  ok("all_is_S", setequal(colnames(a), S) && ncol(a) == length(S) && ncol(a) == dm$sets$S, "all-nuclei object is not S (", ncol(a), " vs ", dm$sets$S, ")")
  calls <- read.delim(file.path(DR$stage1_dir, "01_doublet_calls_per_nucleus.tsv"), stringsAsFactors = FALSE)
  ok("qc_84157", nrow(calls) == 84157 && anyDuplicated(calls$barcode) == 0, nrow(calls), " rows in the stage-1 calls")
  ok("S_in_qc", all(colnames(a) %in% calls$barcode), sum(!colnames(a) %in% calls$barcode), " nuclei of S outside the QC set")
  ok("no_scDbl_doublet_in_S", all(calls$scDbl_class[match(colnames(a), calls$barcode)] == "singlet"), "scDblFinder doublets remain in S")
  dr_check_animals(ma$Sample, ma$Condition, "all-nuclei object"); dr_check_animals(mn$Sample, mn$Condition, "analysis object")
  ok("12_animals", TRUE)
  el <- as.logical(ma$analysis_eligible)
  ok("eligible_logical", !anyNA(el), "NA in analysis_eligible")
  ok("analysis_is_eligible", setequal(colnames(n), colnames(a)[el]) && ncol(n) == sum(el) && ncol(n) == vn$nuclei, "analysis object is not the eligible nuclei")
  ok("na_iff_not_eligible", all(is.na(ma$cell_type) == !el), "cell_type NA does not match analysis_eligible in the all-nuclei object")
  ok("analysis_no_na", !anyNA(mn$cell_type) && all(as.logical(mn$analysis_eligible)), "the analysis object holds NA or ineligible nuclei")
  # 14 design-B types: barcode sets equal to the stage-1 primary object
  pin <- Filter(function(x) identical(x$name, "primary_object"), dm$inputs)[[1]]
  ok("stage1_object_md5", dr_md5(pin$path) == pin$md5, "stage-1 primary object md5 differs from the 06 manifest")
  s1 <- readRDS(pin$path); t0 <- setNames(as.character(s1$cell_type), colnames(s1)); rm(s1); invisible(gc())
  for (t in DESIGN_B_TYPES) {
    b0 <- names(t0)[t0 %in% t]
    ok(paste0("designB_set_", t), setequal(b0, colnames(a)[ma$cell_type %in% t]) && setequal(b0, colnames(n)[mn$cell_type %in% t]),
       t, " barcode set differs from stage 1")
  }
  # per-type eligible counts per animal against the 06 manifest
  for (r in dm$cell_types) {
    got <- sapply(ANIMALS12, function(s) sum(mn$cell_type %in% r$cell_type & mn$Sample == s))
    exp <- sapply(ANIMALS12, function(s) as.integer(r$eligible_per_animal[[s]]))
    ok(paste0("eligible_per_animal_", r$cell_type), all(got == exp), r$cell_type, " eligible counts per animal differ from the 06 manifest")
  }
  lognorm_check(n, sample(colnames(n), 1000), "analysis_object")
  # counts
  rs <- as.character(ma$reannotation_reason)
  man$objects <- list(analysis = list(path = DR$obj_analysis, md5 = dr_md5(DR$obj_analysis), nuclei = ncol(n)),
                      all = list(path = DR$obj_all, md5 = dr_md5(DR$obj_all), nuclei = ncol(a)))
  man$design_manifest <- list(path = DR$design_manifest, md5 = dr_md5(DR$design_manifest), addendum2_commit = dm$addendum2_commit)
  man$nuclei <- list(all_total = ncol(a), analysis_total = ncol(n), per_animal_all = count_tab(ma$Sample, ANIMALS12),
                     per_animal_analysis = count_tab(mn$Sample, ANIMALS12), per_genotype_analysis = count_tab(mn$Condition, GENOTYPES3),
                     per_genotype_all = count_tab(ma$Condition, GENOTYPES3))
  man$cell_types_analysis <- count_tab(as.character(mn$cell_type), sort(OLD20_TYPES))
  man$animal_by_type_analysis <- animal_type_rows(as.character(mn$Sample), factor(as.character(mn$cell_type), sort(OLD20_TYPES)))
  man$PN_L6_Htr2c <- pn_block(as.character(mn$Sample), as.character(mn$Condition), as.character(mn$cell_type), as.character(mn$subcluster))
  qc_s <- calls[calls$animal %in% ANIMALS12, ]
  man$doublets <- list(caller = "scDbl_class", qc_nuclei = nrow(calls), flagged = sum(calls$scDbl_class == "doublet"),
                       flagged_per_animal = count_tab(calls$animal[calls$scDbl_class == "doublet"], ANIMALS12))
  man$reinstated <- list(in_all = sum(ma$label_source_stage1 == "transferred"), in_analysis = sum(mn$label_source_stage1 == "transferred"))
  man$unassigned <- list(per_animal_unassigned = count_tab(ma$Sample[!el & rs != "pending"], ANIMALS12),
                         per_animal_pending = count_tab(ma$Sample[!el & rs == "pending"], ANIMALS12),
                         by_reason = count_tab(rs[!el]))
  man$design <- count_tab(as.character(mn$design))
} else {   # sensitivity: the variant's stage-1 object, PN_L6_Htr2c scope (2-1, B6)
  dm <- fromJSON(DR$design_manifest, simplifyVector = FALSE)
  ok("design_manifest_complete", identical(dm$schema, "design_A_06") && isTRUE(dm$complete) && manifest_smoke_ok(dm),
     "06 manifest not complete, or its smoke flag does not match DR_SMOKE")
  v <- dm$variants[[dm$objects[[DR$variant]]]]
  ok("object_named_by_manifest", dr_real(DR$obj) == dr_real(v$file) && dr_real(DR$obj_all) == dr_real(v$file), "DR_OBJ is not the variant's stage-1 object")
  ok("allowed_pn_only", identical(DR$allowed, HTR2C) || length(DR$allowed) == 0, "sensitivity variants allow PN_L6_Htr2c only")
  o <- dr_read_obj(DR$obj); md <- o@meta.data
  bc <- readLines(v$barcodes_file)
  ok("barcode_list_md5", dr_md5(v$barcodes_file) == v$barcodes_md5, "variant barcode list md5 differs")
  ok("object_is_variant_set", setequal(colnames(o), bc) && ncol(o) == v$nuclei, "object is not the variant's nucleus set")
  calls <- read.delim(file.path(DR$stage1_dir, "01_doublet_calls_per_nucleus.tsv"), stringsAsFactors = FALSE)
  caller <- c(r05 = "DF_r05", r15 = "DF_r15", noreinst = "scDbl_class")[[DR$variant]]
  flag <- calls[[caller]] %in% c("Doublet", "doublet")
  ok("no_caller_doublet", all(colnames(o) %in% calls$barcode) && !any(flag[match(colnames(o), calls$barcode)]), "doublets of ", caller, " remain")
  if (DR$variant == "noreinst") ok("no_reinstated", all(md$label_source == "old"), "reinstated nuclei in noreinst")
  dr_check_animals(md$Sample, md$Condition, "variant object"); ok("12_animals", TRUE)
  ct <- as.character(md$cell_type)
  ok("pn_count", sum(ct %in% HTR2C) == v$PN_L6_Htr2c, sum(ct %in% HTR2C), " PN_L6_Htr2c vs ", v$PN_L6_Htr2c)
  lognorm_check(o, sample(colnames(o)[ct %in% HTR2C], min(1000, sum(ct %in% HTR2C))), "variant_pn")
  man$objects <- list(analysis = list(path = DR$obj, md5 = dr_md5(DR$obj), nuclei = ncol(o)), all = list(path = DR$obj, md5 = dr_md5(DR$obj), nuclei = ncol(o)))
  man$design_manifest <- list(path = DR$design_manifest, md5 = dr_md5(DR$design_manifest))
  man$nuclei <- list(all_total = ncol(o), analysis_total = ncol(o), per_animal_all = count_tab(md$Sample, ANIMALS12),
                     per_animal_analysis = count_tab(md$Sample, ANIMALS12), per_genotype_analysis = count_tab(md$Condition, GENOTYPES3))
  man$PN_L6_Htr2c <- pn_block(as.character(md$Sample), as.character(md$Condition), ct, as.character(md$subcluster))
  man$doublets <- list(caller = caller, qc_nuclei = nrow(calls), flagged = sum(flag), flagged_per_animal = count_tab(calls$animal[flag], ANIMALS12))
  man$reinstated <- list(in_all = sum(md$label_source == "transferred"), in_analysis = sum(md$label_source == "transferred"))
}
for (z in DR$zero_animal) {
  r <- man$animal_by_type_analysis
  if (!is.null(r)) dr_log("zero-animal type", z, ": animals with 0 nuclei:", paste(r$animal[r$cell_type == z & r$n == 0], collapse = ","))
}
man$checks <- checks
dr_write_json(man, "dr_manifest.json")
if (!is.null(man$animal_by_type_analysis)) dr_write_tsv(man$animal_by_type_analysis, "L00_animal_by_type_analysis.tsv")
dr_session()
dr_log("L00 COMPLETE:", length(checks), "checks passed; PN_L6_Htr2c", man$PN_L6_Htr2c$total)
