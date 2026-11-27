#!/usr/bin/env Rscript
# L13: GEO processed files with the corrected doublet flags (RERUN_PLAN.md 5-1 L13, 2-1, 5-4 G1). Retargeted copy of
# Analysis/2026-10-15_geo_submission/server_scripts/export_processed.R (stage 2 wave 2, 2026-10-21). Prepares the files only;
# nothing is uploaded (G1 copies them to the HDD and the upload is done by hand from a laptop).
#
# Changes from export_processed.R (each marked "# DR" below):
#   - reads the all-nuclei object of the variant (step table object = all, DR_OBJ; main: 06 designA_all = all of S, NA in
#     cell_type kept; DR_ALLOWED_TYPES never drops a nucleus here, C06-02) instead of R_output/seurat_object_withCelltype.rds
#   - writes to DR_STEP_OUT instead of GEO_2026-10-15/processed/ (never overwritten)
#   - the old flag doubletfinder_excluded meant "QC-passed but not analysed by the 2025 run" (the erroneous DoubletFinder call);
#     it keeps its values under the name excluded_by_2025_run (RERUN_PLAN.md 5-1 L13), and the corrected calls of stage 1 are
#     added per QC-passed nucleus: DoubletFinder pK, pANN and the 5/10/15% calls, scDblFinder score and call (the primary
#     caller, addendum 2), from $DR_STAGE1_DIR/01_doublet_calls_per_nucleus.tsv
#   - the 793 nuclei excluded by the 2025 run are taken from $DR_STAGE1_DIR/02_label_transfer_793.tsv and must equal
#     qc_pass & !in_old_set of the stage-1 calls; reinstated = in S and label_source_stage1 == transferred
#   - the 2-1 columns of the all-nuclei object (cell_type_stage1, cell_type_candidate, cell_type, reannotation_reason,
#     analysis_eligible, design, old_cluster42, new_cluster, display_cluster) are joined by barcode; nuclei outside S get NA
#   - count assertions: 90,707 barcoded nuclei, 21,823 genes and 84,157 QC-passed nuclei are facts of the raw data and stay;
#     83,364, 793 and 3,482 come from the run manifest (L00 dr_manifest.json) and the stage-1 tables
#   - the sub-cluster labels come from the object's subcluster column (main) or the frozen table (replay), not from a CSV in
#     the working directory
# Column meanings in main: in_singlet_set = in S (73,336, scDblFinder singlets with the reinstated nuclei); analyzed =
# analysis_eligible (in the analysis object); cluster = display_cluster (A<new cluster> for the six design-A types, the old
# 42-cluster number for the 14 others); cell_type = the 06 cell_type (NA = unassigned, pending, or outside S).
# In replay (the frozen old object) the old columns must reproduce DMD_mPFC_sci3_cell_metadata.csv.gz of 2026-10-15 exactly
# (excluded_by_2025_run = the old doubletfinder_excluded), and the MEX content must equal the 2026-10-15 files.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
stopifnot_n <- function(x, n, what) { dr_check(isTRUE(x == n), sprintf("%s: %s, expected %s", what, x, n)); dr_log(sprintf("ok %s = %s", what, x)) }

dr_check(DR$mode %in% c("main", "replay"), "L13 runs for main (GEO) and replay only; mode is ", DR$mode)
rm_ <- dr_run_manifest()
SCI3 <- paste0(Sys.getenv("DMD_SCI3_ROOT"))
R  <- file.path(SCI3, "R_output")              # read only
PO <- file.path(SCI3, "output_full/seurat")    # read only (df_gene.csv)

o  <- dr_read_obj(file.path(R, "seurat_object_original.rds"))
cnt <- GetAssayData(o, assay = "RNA", slot = "counts")
stopifnot_n(ncol(cnt), 90707, "barcoded nuclei"); stopifnot_n(nrow(cnt), 21823, "protein-coding genes")
m <- o@meta.data
m$percent_mt <- PercentageFeatureSet(o, pattern = "^mt-")[, 1]
m$qc_pass <- m$nFeature_RNA > 200 & m$nFeature_RNA < 10000 & m$percent_mt < 5
stopifnot_n(sum(m$qc_pass), 84157, "QC-passed nuclei")
bc <- rownames(m)

# DR: stage-1 calls (84,157 QC-passed nuclei) and the 793 nuclei excluded by the 2025 run
calls <- fread(file.path(DR$stage1_dir, "01_doublet_calls_per_nucleus.tsv"))
stopifnot_n(nrow(calls), 84157, "rows of the stage-1 calls"); dr_check(anyDuplicated(calls$barcode) == 0, "duplicate barcodes in the stage-1 calls")
dr_check(setequal(calls$barcode, bc[m$qc_pass]), "the stage-1 calls are not the QC-passed nuclei")
t793 <- fread(file.path(DR$stage1_dir, "02_label_transfer_793.tsv"))
ex2025 <- calls$barcode[!as.logical(calls$in_old_set)]
stopifnot_n(length(ex2025), nrow(t793), "QC-passed nuclei outside the old set (= rows of 02_label_transfer_793.tsv)")
dr_check(setequal(ex2025, t793$barcode), "the 793 of 02_label_transfer_793.tsv differ from the QC-passed nuclei outside the old set")
stopifnot_n(sum(as.logical(calls$in_old_set)), 83364, "QC-passed nuclei in the old set")

# DR: the all-nuclei object of the variant
a <- dr_read_obj(DR$obj)
am <- a@meta.data
dr_check(all(rownames(am) %in% bc[m$qc_pass]), "nuclei of the object outside the QC-passed set")
stopifnot_n(nrow(am), rm_$nuclei$all_total, "nuclei of the all-nuclei object (run manifest)")
has <- function(k) k %in% colnames(am)
el <- if (has("analysis_eligible")) as.logical(am$analysis_eligible) else !is.na(am$cell_type)
dr_check(!anyNA(el) && all(el == !is.na(am$cell_type)), "analysis_eligible and NA in cell_type disagree")
stopifnot_n(sum(el), rm_$nuclei$analysis_total, "analysis-eligible nuclei (run manifest)")
if (DR$mode == "replay") {
  dr_check(setequal(rownames(am), calls$barcode[as.logical(calls$in_old_set)]), "replay: the object is not the old set of the stage-1 calls")
  stopifnot_n(sum(m$qc_pass & !(bc %in% rownames(am))), 793, "replay: QC-passed nuclei not analysed (old doubletfinder_excluded)")
}

m$in_singlet_set <- bc %in% rownames(am)
m$analyzed <- FALSE; m[rownames(am)[el], "analyzed"] <- TRUE
m$excluded_by_2025_run <- bc %in% ex2025
stopifnot_n(sum(m$excluded_by_2025_run), nrow(t793), "nuclei excluded by the 2025 run")
dr_check(all(!m$excluded_by_2025_run | m$qc_pass), "an excluded nucleus failed QC")
put <- function(col, from, cells = rownames(am)) { v <- rep(NA, nrow(m)); names(v) <- bc; v[cells] <- from; v }
m$cluster   <- put("cluster", if (has("display_cluster")) as.character(am$display_cluster) else as.character(am$seurat_clusters))
m$cell_type <- put("cell_type", as.character(am$cell_type))
stopifnot_n(sum(!is.na(m$cell_type)), rm_$nuclei$analysis_total, "nuclei with a cell type")
# sub-clusters of the analysed PN_L6_Htr2c nuclei
if (DR$mode == "replay") {
  sc <- fread(dr_env("DR_OLD_SUBCLUSTERS"), select = c("cell", "subcluster"), colClasses = c(subcluster = "character"))
  dr_check(all(sc$cell %in% rownames(am)) && all(am[sc$cell, "cell_type"] == HTR2C), "frozen sub-cluster labels outside the PN set")
  subcl <- setNames(sc$subcluster, sc$cell)
} else {
  pn <- rownames(am)[el & am$cell_type %in% HTR2C]
  subcl <- setNames(as.character(am[pn, "subcluster"]), pn); subcl <- subcl[!is.na(subcl)]
}
m$pn_l6_htr2c_subcluster <- NA; m[names(subcl), "pn_l6_htr2c_subcluster"] <- paste0("sc", subcl)
pn_lab <- unlist(rm_$PN_L6_Htr2c$subclusters)
stopifnot_n(sum(!is.na(m$pn_l6_htr2c_subcluster)), sum(pn_lab), "PN_L6_Htr2c nuclei with a sub-cluster (run manifest)")
stopifnot_n(sum(m$cell_type %in% HTR2C), rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c nuclei (run manifest)")

# DR: stage-1 calls per QC-passed nucleus
ci <- match(bc, calls$barcode)
m$df_pK <- calls$pK[ci]; m$df_pANN <- calls$pANN[ci]
m$df_call_5pct <- calls$DF_r05[ci]; m$df_call_10pct <- calls$DF_r10[ci]; m$df_call_15pct <- calls$DF_r15[ci]
m$scdbl_score <- calls$scDbl_score[ci]; m$scdbl_call <- calls$scDbl_class[ci]
dr_check(all(is.na(ci) == !m$qc_pass), "stage-1 calls missing for a QC-passed nucleus")
if (DR$mode == "main") dr_check(all(m$scdbl_call[m$in_singlet_set] == "singlet"), "a scDblFinder doublet is in S")
# DR: 2-1 columns and the label source of the all-nuclei object
col2 <- function(k) if (has(k)) put(k, as.character(am[[k]])) else rep(NA, nrow(m))
m$cell_type_source <- if (has("label_source_stage1")) col2("label_source_stage1") else put("x", "old")
m$transfer_score <- if (has("transfer_score")) put("x", am$transfer_score) else rep(NA_real_, nrow(m))
m$reinstated <- m$in_singlet_set & m$cell_type_source %in% "transferred"
stopifnot_n(sum(m$reinstated), rm_$reinstated$in_all, "reinstated nuclei in S (run manifest)")
dr_check(all(!m$reinstated | m$excluded_by_2025_run), "a reinstated nucleus was not excluded by the 2025 run")
for (k in c("cell_type_stage1", "cell_type_candidate", "reannotation_reason", "design", "new_cluster", "display_cluster")) m[[k]] <- col2(k)
m$analysis_eligible <- ifelse(m$in_singlet_set, m$analyzed, NA)
m$old_cluster42 <- if (has("old_cluster42")) col2("old_cluster42") else col2("seurat_clusters")
if (DR$mode == "replay") m$display_cluster <- m$cluster

meta <- data.table(barcode = bc,
  pcr_well_library = sub("[.].*$", "", bc),               # = name of the FASTQ pair (e.g. TM3486.R1.fastq.gz)
  rt_barcode = m$Index, rt_well = m$Well, animal = m$Sample, genotype = m$Condition,
  umi_count = m$nCount_RNA, genes_detected = m$nFeature_RNA, percent_mt = round(m$percent_mt, 4),
  qc_pass = m$qc_pass, excluded_by_2025_run = m$excluded_by_2025_run, analyzed = m$analyzed,   # DR: renamed flag
  cluster = m$cluster, cell_type = m$cell_type, pn_l6_htr2c_subcluster = m$pn_l6_htr2c_subcluster,
  # DR: added columns (corrected doublet calls, reinstatement, 06 labels)
  in_singlet_set = m$in_singlet_set, reinstated = m$reinstated,
  df_pK = m$df_pK, df_pANN = m$df_pANN, df_call_5pct = m$df_call_5pct, df_call_10pct = m$df_call_10pct, df_call_15pct = m$df_call_15pct,
  scdbl_score = m$scdbl_score, scdbl_call = m$scdbl_call,
  cell_type_source = m$cell_type_source, transfer_score = m$transfer_score,
  cell_type_stage1 = m$cell_type_stage1, cell_type_candidate = m$cell_type_candidate, reannotation_reason = m$reannotation_reason,
  analysis_eligible = m$analysis_eligible, design = m$design, old_cluster42 = m$old_cluster42, new_cluster = m$new_cluster,
  display_cluster = m$display_cluster)
dr_check(all(substring(bc, nchar(bc) - 9) == m$Index), "the RT barcode is not the last 10 nt of the cell barcode")
mf <- dr_out("DMD_mPFC_sci3_cell_metadata.csv.gz"); fwrite(meta, mf); dr_log("wrote", mf, nrow(meta), "rows")

genes <- fread(file.path(PO, "df_gene.csv"))
pc_names <- unique(genes[gene_type == "protein_coding", gene_name])
dr_check(setequal(pc_names, rownames(cnt)), "protein-coding gene names differ from the count rows")
f <- genes[gene_name %in% rownames(cnt), .(gene_id = paste(gene_id, collapse = ";"), gene_type = paste(unique(gene_type), collapse = ";")), by = gene_name]
f <- f[match(rownames(cnt), f$gene_name)]
dr_log(sprintf("feature rows with more than one GENCODE ID: %d", sum(grepl(";", f$gene_id))))
ff <- dr_out("DMD_mPFC_sci3_features.tsv.gz"); fwrite(f[, .(gene_id, gene_name, gene_type)], ff, sep = "\t", col.names = FALSE)
bf <- dr_out("DMD_mPFC_sci3_barcodes.tsv.gz"); fwrite(data.table(bc), bf, col.names = FALSE)
xf <- dr_out("DMD_mPFC_sci3_matrix.mtx"); writeMM(cnt, xf)
dr_check(system2("gzip", c("-n", shQuote(xf))) == 0 && file.exists(paste0(xf, ".gz")), "gzip of the matrix failed")
xf <- paste0(xf, ".gz")
# md5 list in the form of Analysis/2026-10-15_geo_submission/data/processed_md5.txt (md5sum format), and the md5 of the
# uncompressed content (gzip headers differ between runs of the 2026-10-15 export; the content is what must match)
files <- c(bf, mf, ff, xf)
md5l <- dr_out("processed_md5.txt"); writeLines(sprintf("%s  %s", dr_md5(files), basename(files)), md5l)
content_md5 <- vapply(files, function(p) sub(" .*$", "", system(paste("gzip -dc", shQuote(p), "| md5sum"), intern = TRUE)), "")
dr_write_tsv(data.frame(file = basename(files), md5_gz = unname(dr_md5(files)), md5_content = unname(content_md5)), "processed_content_md5.tsv")
cat_tab <- as.data.frame.matrix(table(meta$animal, factor(meta$analyzed, levels = c(FALSE, TRUE))))
dr_log("animals (analyzed FALSE/TRUE):"); print(cat_tab)
dr_write_json(list(step = "L13", variant = DR$variant, mode = DR$mode, object_all = list(path = DR$obj, md5 = dr_md5(DR$obj)),
                   run_manifest = list(path = DR$run_manifest, md5 = dr_md5(DR$run_manifest)),
                   stage1_calls_md5 = dr_md5(file.path(DR$stage1_dir, "01_doublet_calls_per_nucleus.tsv")),
                   transfer_793_md5 = dr_md5(file.path(DR$stage1_dir, "02_label_transfer_793.tsv")),
                   counts = list(barcoded = nrow(meta), qc_pass = sum(meta$qc_pass), excluded_by_2025_run = sum(meta$excluded_by_2025_run),
                                 in_singlet_set = sum(meta$in_singlet_set), analyzed = sum(meta$analyzed), reinstated = sum(meta$reinstated),
                                 with_cell_type = sum(!is.na(meta$cell_type)), pn_subclustered = sum(!is.na(meta$pn_l6_htr2c_subcluster)),
                                 scdbl_doublets = sum(meta$scdbl_call %in% "doublet")),
                   note = "prepared for GEO only; nothing uploaded (G1 copies to the HDD; upload by hand)"), "L13_summary.json")
dr_session()
dr_log("L13 COMPLETE")
