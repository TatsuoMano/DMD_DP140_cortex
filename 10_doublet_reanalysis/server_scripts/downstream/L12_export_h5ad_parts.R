#!/usr/bin/env Rscript
# L12: parts of the scDRS h5ad (RERUN_PLAN.md 5-1 L12, 2-1). New script (stage 2 wave 2, 2026-10-21; GAPS 31).
# Replaces 06_gene_sets_genetics/server_analysis_2026_06_19/export_h5ad.R (+ export2.R, export3.R on ncnp-trx40), which wrote
# metadata.csv and count slots under /tmp; the step that assembled tl0234.h5ad was not saved. The h5ad is assembled from
# these parts on ncnp-trx40 by T00 (downstream/trx40/T00_assemble_h5ad.py) in the scDRS environment.
#
# Object: the analysis object (step table object = analysis; 2-1): the analysis_eligible nuclei, no NA in cell_type.
#   main         06 designA_analysis
#   replay       the frozen old object (83,364 nuclei): must reproduce tl0234.h5ad (X = counts, var and obs order, cell_type)
#   sensitivity  refused: scDRS is not part of the sensitivity variants (RERUN_PLAN.md 7, addendum 1 A6 D-e)
# Every nucleus of the object goes into the parts. scDRS normalises each cell against control gene sets over all cells, so
# the h5ad is not filtered by type; DR_ALLOWED_TYPES is the permission list of the per-type group tests (T02), and the types
# of the object that are not allowed are listed in L12_summary.json and in obs (allowed_type = FALSE) for T02 to drop from
# its group tables (audit C06-02: never a load-time filter, never a list derived from the data).
#
# Outputs (DR_STEP_OUT):
#   counts.mtx.gz   raw UMI counts, genes x nuclei, Matrix Market (Matrix::writeMM), gzip -n (no name or time stamp)
#   genes.tsv       var names in the object's order; must equal the var order of tl0234.h5ad (B1 genes.txt, md5 below)
#   barcodes.tsv    obs names in the object's order
#   obs.csv         barcode, cell_type, cell_type_stage1, Sample, Condition, nCount_RNA, nFeature_RNA, label_source,
#                   display_cluster, subcluster, allowed_type
#   PN_L6_Htr2c_subset.rds  the PN_L6_Htr2c nuclei of the object (counts, data, metadata; no reductions) for T01 on
#                   ncnp-trx40, so that the full objects need not cross the slow link (replay: kept sub-cluster labels added)
#   L12_summary.json  counts (nuclei, genes, non-zeros, total UMI, per type, per animal), md5 of every part, object md5,
#                   allowed and excluded types, the run manifest it was checked against
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages(library(Seurat))

# md5 of B1_scDRS_MAGMA/genes.txt on ncnp-trx40 (= var names of tl0234.h5ad, writeLines of rownames of the old object;
# checked 2026-10-21). The objects of the reanalysis keep the 21,823 genes of the old object in the same order.
GENES_MD5_TL0234 <- "b4189d4c38b95b51a7465378af6afea1"

dr_check(DR$mode %in% c("main", "replay"), "L12 runs for main and replay only (scDRS is not part of the sensitivity variants, RERUN_PLAN.md 7); mode is ", DR$mode)
rm_ <- dr_run_manifest()
o <- dr_read_obj(DR$obj)   # the analysis object
dr_assert_no_na_types(o, "the L12 object")
md <- o@meta.data
ct <- dr_celltype(o)
dr_check(ncol(o) == rm_$nuclei$analysis_total, "object holds ", ncol(o), " nuclei, the run manifest says ", rm_$nuclei$analysis_total)
dr_check(sum(ct == HTR2C) == rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c nuclei differ from the run manifest")
dr_check_animals(md$Sample, md$Condition, "L12 object")
allowed <- dr_allowed_types()
present <- sort(unique(ct))
not_allowed <- setdiff(present, allowed)
if (length(not_allowed)) dr_log("types in the object but not allowed for per-type tests (kept in the h5ad, flagged allowed_type = FALSE):", paste(not_allowed, collapse = ","))
if (DR$mode == "replay") dr_check(setequal(present, OLD20_TYPES), "replay: the old object does not hold the old 20 types")

cnt <- GetAssayData(o, assay = "RNA", slot = "counts")
dr_check(inherits(cnt, "dgCMatrix"), "counts are not a dgCMatrix (", class(cnt)[1], ")")
dr_check(identical(colnames(cnt), colnames(o)), "count columns are not the nuclei of the object")
dr_check(length(cnt@x) == 0 || (all(cnt@x > 0) && all(cnt@x == round(cnt@x))), "counts are not positive integers")
nnz <- length(cnt@x); tot <- sum(cnt@x)
dr_log("counts:", nrow(cnt), "genes x", ncol(cnt), "nuclei,", nnz, "non-zeros, total UMI", format(tot, big.mark = ","), ", max", max(cnt@x))

gf <- dr_out("genes.tsv"); writeLines(rownames(cnt), gf)
dr_check(dr_md5(gf) == GENES_MD5_TL0234, "gene order differs from tl0234.h5ad (genes.tsv md5 ", dr_md5(gf), ")")
bf <- dr_out("barcodes.tsv"); writeLines(colnames(cnt), bf)

has <- function(k) k %in% colnames(md)
col_or <- function(k, alt = NA) if (has(k)) as.character(md[[k]]) else rep(alt, nrow(md))
obs <- data.frame(barcode = colnames(o), cell_type = ct,
                  cell_type_stage1 = col_or("cell_type_stage1"),
                  Sample = as.character(md$Sample), Condition = as.character(md$Condition),
                  nCount_RNA = md$nCount_RNA, nFeature_RNA = md$nFeature_RNA,
                  label_source = if (has("label_source_stage1")) as.character(md$label_source_stage1) else col_or("label_source", "old"),
                  display_cluster = if (has("display_cluster")) as.character(md$display_cluster) else as.character(md$seurat_clusters),
                  subcluster = col_or("subcluster"),
                  allowed_type = ct %in% allowed, stringsAsFactors = FALSE)
if (DR$mode == "replay") {   # old object: sub-cluster labels from the frozen table (as L01)
  sc <- read.csv(dr_env("DR_OLD_SUBCLUSTERS"), stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))
  obs$subcluster <- sc$subcluster[match(obs$barcode, sc$cell)]
}
dr_check(all(obs$nCount_RNA == Matrix::colSums(cnt)), "nCount_RNA differs from the column sums of the counts")
of <- dr_write_csv(obs, "obs.csv")

mf <- dr_out("counts.mtx")
Matrix::writeMM(cnt, mf)
st <- system2("gzip", c("-n", shQuote(mf)))
dr_check(st == 0 && file.exists(paste0(mf, ".gz")) && !file.exists(mf), "gzip of counts.mtx failed")
mf <- paste0(mf, ".gz")
dr_log("wrote", mf)

# PN_L6_Htr2c subset for T01 (ncnp-trx40, Seurat 5.3.1). The link from ncnp-linux to ncnp-trx40 runs through the Mac at about
# 0.1 MB/s (measured 2026-10-21), so the full objects are not sent; T01 reads this subset (counts, data and metadata of the
# PN_L6_Htr2c nuclei of the analysis object, no reductions), whose md5 and source object md5 are recorded below.
pn_cells <- colnames(o)[ct == HTR2C]
pn <- DietSeurat(subset(o, cells = pn_cells), counts = TRUE, data = TRUE, scale.data = FALSE, dimreducs = NULL, graphs = NULL)
if (DR$mode == "replay") pn$subcluster <- obs$subcluster[match(colnames(pn), obs$barcode)]
pn@misc$dr_L12 <- list(source_object = DR$obj, source_md5 = dr_md5(DR$obj), variant = DR$variant, mode = DR$mode, nuclei = ncol(pn))
pf <- dr_out("PN_L6_Htr2c_subset.rds"); saveRDS(pn, pf)
dr_check(ncol(pn) == rm_$PN_L6_Htr2c$total, "PN subset size differs from the run manifest")
dr_log("wrote", pf, ncol(pn), "PN_L6_Htr2c nuclei")

per_type <- as.list(table(factor(ct, levels = sort(union(allowed, present)))))
summ <- list(step = "L12", variant = DR$variant, mode = DR$mode, created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
             object = list(path = DR$obj, md5 = dr_md5(DR$obj)), run_manifest = list(path = DR$run_manifest, md5 = dr_md5(DR$run_manifest)),
             nuclei = ncol(cnt), genes = nrow(cnt), nonzeros = nnz, total_umi = tot, max_count = max(cnt@x),
             genes_md5 = dr_md5(gf), genes_md5_expected_tl0234 = GENES_MD5_TL0234,
             parts = list(counts = list(file = basename(mf), md5 = dr_md5(mf)), genes = list(file = basename(gf), md5 = dr_md5(gf)),
                          barcodes = list(file = basename(bf), md5 = dr_md5(bf)), obs = list(file = basename(of), md5 = dr_md5(of)),
                          pn_subset = list(file = basename(pf), md5 = dr_md5(pf), nuclei = ncol(pn))),
             allowed_types = allowed, excluded_types_by_driver = DR$excluded, types_in_object_not_allowed = not_allowed,
             nuclei_per_type = per_type, nuclei_per_animal = as.list(table(factor(obs$Sample, ANIMALS12))),
             note = "every nucleus of the analysis object is in the parts; per-type scDRS tests use allowed_type == TRUE only (T02)")
dr_write_json(summ, "L12_summary.json")
dr_session()
dr_log("L12 COMPLETE:", ncol(cnt), "nuclei,", nrow(cnt), "genes")
