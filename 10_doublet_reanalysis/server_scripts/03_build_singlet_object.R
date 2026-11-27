#!/usr/bin/env Rscript
# 03 Singlet objects that keep the old labels (design B, 2026-10-20).
#
# Start: the frozen 83,364-nucleus object (cell_type, 42 clusters, UMAP), plus the 793 nuclei that the faulty step removed and
# that 02 assigned a cell type (finite score >= 0.5). Then the doublets called in 01 are removed. Nothing is re-clustered here.
# When 02 assigned no nucleus, the query merge is skipped and every object is built from the old nuclei only (F09).
#
# Variants (one .rds each, under --out):
#   DF10         primary when rule 3-1 passes: old + 793, minus DoubletFinder doublets at the expected rate 10%
#   DF05, DF15   sensitivity: expected rate 5% and 15%
#   DF10_no793   sensitivity: old nuclei only, minus DoubletFinder 10% doublets
#   scDbl        old + 793, minus scDblFinder doublets (primary when rule 3-1 fails)
#   scDbl_no793  sensitivity: old nuclei only, minus scDblFinder doublets (F08: the "793 not reinstated" sensitivity of
#                the scDblFinder primary, so that this comparison changes only the 793, not the caller)
# 04 decides the primary caller (rule 3-1) and writes it into 04_manifest.json; the downstream driver takes main and
# noreinst from there (F20).
#
# Labels carried in the metadata:
#   cell_type, seurat_clusters  old labels; for the 793, the transferred cell type and, when consistent, the transferred cluster
#   label_source                "old" or "transferred"
#   subcluster                  PN_L6_Htr2c sub-cluster 0-3 (sc0-sc3) from SUBCLUSTER_CSV (pb_modules.R, ncnp-trx40
#                               reaudit_2026-09-03; identical copy on ncnp-linux, md5 checked); transferred for the 793 when
#                               the score is >= 0.5; NA otherwise
#   dbl_*                       the 01 calls (pANN, DoubletFinder at 5/10/15%, scDblFinder score and class, pK)
# The faulty columns pANN_0.25_33_793, DF.classifications_0.25_33_793 and DF_class are dropped. The PCA and Harmony
# reductions and scale.data are not carried; the UMAP is carried, with the 793 placed at the anchor-weighted average of the
# reference UMAP (umap_source = "transferred"). Counts and log-normalized data are the same as in the old object for the
# old nuclei.
#
# Checks that stop the run (F07): md5 of the frozen inputs; the calls table (unique barcodes, QC set, 12 animals, Sample to
# Condition one-to-one and matching the names, call columns without NA and only Singlet/Doublet or singlet/doublet, finite
# pANN and scores in [0, 1]); the per-animal table equal to a recount of the per-nucleus table; the transfer table equal to
# the QC nuclei minus the old set. A nucleus without a call stops the run; only --partial_calls TRUE (smoke test) lets
# uncovered nuclei count as singlets, and the manifest then carries smoke = TRUE.
#
# Outputs (under --out, never overwritten): seurat_object_withCelltype_singlets_<variant>.rds, 03_barcodes_<variant>.txt,
# 03_singlet_objects_manifest.tsv (file, md5, nuclei, barcode-list md5, input md5, smoke), log, sessionInfo
#
#   Rscript 03_build_singlet_object.R --calls <01 per-nucleus tsv> --per_animal <01 per-animal tsv> --transfer <02 tsv>
#           --out <dir> [--save TRUE] [--partial_calls FALSE] [--variants all|DF10,scDbl,...]
# --save FALSE skips writing the .rds files (smoke test).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
S1 <- file.path(OUT_ROOT, "stage1")
args <- parse_args(list(calls = file.path(S1, "01_doublet_calls_per_nucleus.tsv"),
                        per_animal = file.path(S1, "01_doublet_calls_per_animal.tsv"),
                        transfer = file.path(S1, "02_label_transfer_793.tsv"),
                        out = S1, save = "TRUE", partial_calls = "FALSE", variants = "all"))
do_save <- as.logical(args$save); partial <- as.logical(args$partial_calls)
stop_if(is.na(do_save) || is.na(partial), "--save and --partial_calls take TRUE or FALSE")
args$out <- prep_out_dir(args$out)
zz <- file(out_path(args$out, "03_build_singlet_object.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix)})
t0 <- Sys.time()
logf("start 03_build_singlet_object; calls =", args$calls, "; per_animal =", args$per_animal, "; transfer =", args$transfer,
     "; save =", do_save, "; partial =", partial)
logf("sub-cluster labels:", SUBCLUSTER_CSV, "md5", check_md5(SUBCLUSTER_CSV, SUBCLUSTER_MD5), "; origin:", SUBCLUSTER_ORIGIN)
check_md5(C2C_CSV, C2C_MD5)
in_md5 <- c(calls = md5_of(args$calls), per_animal = md5_of(args$per_animal), transfer = md5_of(args$transfer))
logf("input md5:", paste(names(in_md5), in_md5, sep = "=", collapse = " "))

calls <- read.delim(args$calls, stringsAsFactors = FALSE, colClasses = c(old_cluster = "character"))
pa <- read.delim(args$per_animal, stringsAsFactors = FALSE)
tr <- read.delim(args$transfer, stringsAsFactors = FALSE, colClasses = c(pred_cluster = "character", cluster = "character", subcluster = "character"))
smoke <- smoke_reasons(pa, tr, partial)
if (length(smoke)) logf("SMOKE-TEST INPUTS:", paste(smoke, collapse = "; "), "- the objects are not results")
stop_if(!partial && length(smoke) > 0, "smoke-test inputs (", paste(smoke, collapse = "; "), ") need --partial_calls TRUE")

old <- read_frozen_rds(OBJ_OLD)
stop_if(ncol(old) != N_OLD_EXPECTED, "old object has ", ncol(old), " nuclei")
o <- load_qc_object()
qc <- qc_table(o)
stop_if(!all(colnames(old) %in% qc$barcode), "old nuclei outside the QC set")
validate_calls(calls, qc, old_labels(old), partial)
validate_per_animal(pa, calls, partial)
validate_transfer(tr, qc, colnames(old), length(smoke) > 0)
logf("input tables pass the checks: calls", nrow(calls), "rows over", length(unique(calls$animal)), "animals; transfer", nrow(tr),
     "rows,", sum(tr$assigned), "assigned")

norm_cmd <- old@commands$NormalizeData.RNA
nm <- if (!is.null(norm_cmd)) norm_cmd@params$normalization.method else "LogNormalize"
sf <- if (!is.null(norm_cmd)) norm_cmd@params$scale.factor else 1e4
logf("old normalization:", nm, sf, if (is.null(norm_cmd)) "(command not stored; Seurat default assumed)" else "")
umap_old <- Embeddings(old, "umap")

# The assigned nuclei of the 793, from the QC object
add <- tr$barcode[tr$assigned]
for (col in c("pANN_0.25_33_793", "DF.classifications_0.25_33_793", "DF_class")) old@meta.data[[col]] <- NULL
old <- DietSeurat(old, counts = TRUE, data = TRUE, scale.data = FALSE, dimreducs = NULL, graphs = NULL)
if (length(add) > 0) {
  q <- subset(o, cells = add); rm(o); invisible(gc())
  q <- NormalizeData(q, normalization.method = nm, scale.factor = sf, verbose = FALSE)
  logf("transferred nuclei added:", ncol(q), "of", nrow(tr))
  m <- merge(old, q, merge.data = TRUE)
  rm(q)
} else {
  rm(o); invisible(gc())
  logf("no transferred nucleus assigned: the objects hold the old nuclei only")
  m <- old
}
rm(old); invisible(gc())
stop_if(ncol(m) != N_OLD_EXPECTED + length(add), "merged object has ", ncol(m), " nuclei")
md <- m@meta.data
for (cc in colnames(md)) if (is.factor(md[[cc]])) md[[cc]] <- as.character(md[[cc]])   # same as merge() does
md$label_source <- ifelse(rownames(md) %in% add, "transferred", "old")
i_tr <- match(rownames(md), tr$barcode)
is_tr <- md$label_source == "transferred"
md$cell_type[is_tr] <- tr$cell_type[i_tr[is_tr]]
md$transfer_score <- ifelse(is_tr, tr$pred_cell_type_score[i_tr], NA)
cl <- as.character(md$seurat_clusters); cl[is_tr] <- tr$cluster[i_tr[is_tr]]
md$seurat_clusters <- factor(cl, levels = as.character(0:41))
sc <- read.csv(SUBCLUSTER_CSV, stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))[, c("cell", "subcluster")]
md$subcluster <- sc$subcluster[match(rownames(md), sc$cell)]
md$subcluster[is_tr] <- tr$subcluster[i_tr[is_tr]]
md$subcluster_source <- ifelse(is.na(md$subcluster), NA, md$label_source)
stop_if(sum(md$label_source == "old" & !is.na(md$subcluster)) != N_SUBCLUSTER_EXPECTED, "old sub-cluster labels not carried for all 3,482 nuclei")
stop_if(any(!is.na(md$subcluster) & md$cell_type != HTR2C_TYPE), "sub-cluster label on a nucleus outside PN_L6_Htr2c")
stop_if(anyNA(md$cell_type), "nuclei without a cell type in the merged object")
check_sample_condition(as.character(md$Sample), as.character(md$Condition), "merged object")
i_c <- match(rownames(md), calls$barcode)
n_uncovered <- sum(is.na(i_c))
stop_if(!partial && n_uncovered > 0, n_uncovered, " nuclei without doublet calls")
if (n_uncovered > 0) logf("SMOKE: ", n_uncovered, "nuclei are not in the calls table and count as singlets (--partial_calls TRUE)")
md$dbl_pK <- calls$pK[i_c]; md$dbl_pANN <- calls$pANN[i_c]
for (r in c("DF_r05", "DF_r10", "DF_r15")) md[[paste0("dbl_", r)]] <- calls[[r]][i_c]
md$dbl_scDbl_score <- calls$scDbl_score[i_c]; md$dbl_scDbl_class <- calls$scDbl_class[i_c]
m@meta.data <- md
Idents(m) <- factor(m$cell_type)
emb <- umap_old[intersect(rownames(umap_old), colnames(m)), , drop = FALSE]
if (length(add) > 0) emb <- rbind(emb, as.matrix(tr[match(add, tr$barcode), c("UMAP_1_transferred", "UMAP_2_transferred")]) |> `rownames<-`(add))
stop_if(!setequal(rownames(emb), colnames(m)), "UMAP rows do not match the nuclei")
emb <- emb[colnames(m), , drop = FALSE]; colnames(emb) <- c("UMAP_1", "UMAP_2")
m[["umap"]] <- CreateDimReducObject(embeddings = emb, key = "UMAP_", assay = "RNA")
m$umap_source <- ifelse(is_tr, "transferred", "old")
logf("merged object:", ncol(m), "nuclei; cell types", length(unique(m$cell_type)), "; PN_L6_Htr2c", sum(m$cell_type == HTR2C_TYPE))

# A call column must be complete; NA is allowed only for nuclei outside a partial (smoke) calls table.
is_dbl <- function(x, what) {
  bad <- !is.na(x) & !tolower(x) %in% c("singlet", "doublet")
  stop_if(any(bad), what, ": unclassified values ", paste(unique(x[bad]), collapse = ","))
  stop_if(!partial && anyNA(x), what, ": ", sum(is.na(x)), " nuclei without a call")
  !is.na(x) & tolower(x) == "doublet"
}
variants <- list(
  DF10        = list(keep_793 = TRUE,  flag = is_dbl(m$dbl_DF_r10, "DF_r10")),
  DF05        = list(keep_793 = TRUE,  flag = is_dbl(m$dbl_DF_r05, "DF_r05")),
  DF15        = list(keep_793 = TRUE,  flag = is_dbl(m$dbl_DF_r15, "DF_r15")),
  DF10_no793  = list(keep_793 = FALSE, flag = is_dbl(m$dbl_DF_r10, "DF_r10")),
  scDbl       = list(keep_793 = TRUE,  flag = is_dbl(m$dbl_scDbl_class, "scDbl_class")),
  scDbl_no793 = list(keep_793 = FALSE, flag = is_dbl(m$dbl_scDbl_class, "scDbl_class")))
if (args$variants != "all") {
  sel <- strsplit(args$variants, ",")[[1]]; stop_if(!all(sel %in% names(variants)), "unknown variant")
  variants <- variants[sel]
}
manifest <- list()
for (v in names(variants)) {
  keep <- !variants[[v]]$flag & (variants[[v]]$keep_793 | m$label_source == "old")
  s <- subset(m, cells = colnames(m)[keep])
  stop_if(ncol(s) != sum(keep) || anyDuplicated(colnames(s)) > 0, v, ": subset size mismatch")
  bfile <- out_path(args$out, paste0("03_barcodes_", v, ".txt"))
  writeLines(sort(colnames(s)), bfile)
  s@misc$doublet_reanalysis <- list(variant = v, created = format(Sys.time()), calls = args$calls, transfer = args$transfer,
                                    per_animal = args$per_animal, input_md5 = in_md5, subcluster_csv = SUBCLUSTER_CSV,
                                    subcluster_origin = SUBCLUSTER_ORIGIN, partial_calls = partial, smoke = length(smoke) > 0,
                                    smoke_reasons = smoke, barcodes_md5 = md5_of(bfile))
  f <- out_path(args$out, paste0("seurat_object_withCelltype_singlets_", v, ".rds"))
  if (do_save) { saveRDS(s, f); logf(v, ": saved", f) }
  g <- table(factor(s$Condition, levels = GENOTYPES))
  manifest[[v]] <- data.frame(variant = v, file = if (do_save) f else NA, md5 = if (do_save) md5_of(f) else NA,
                              nuclei = ncol(s), removed_doublets = sum(variants[[v]]$flag & (variants[[v]]$keep_793 | m$label_source == "old")),
                              transferred_kept = sum(s$label_source == "transferred"),
                              WT = g[["WT"]], mdx23 = g[["mdx23"]], mdx52 = g[["mdx52"]],
                              PN_L6_Htr2c = sum(s$cell_type == HTR2C_TYPE),
                              sc0 = sum(s$subcluster %in% "0"), sc1 = sum(s$subcluster %in% "1"), sc2 = sum(s$subcluster %in% "2"), sc3 = sum(s$subcluster %in% "3"),
                              barcodes_file = bfile, barcodes_md5 = md5_of(bfile),
                              calls_md5 = in_md5[["calls"]], per_animal_md5 = in_md5[["per_animal"]], transfer_md5 = in_md5[["transfer"]],
                              obj_old_md5 = OBJ_OLD_MD5, obj_original_md5 = OBJ_ORIGINAL_MD5,
                              smoke = length(smoke) > 0, smoke_reasons = paste(smoke, collapse = "; "), stringsAsFactors = FALSE)
  logf(v, ":", ncol(s), "nuclei; PN_L6_Htr2c", manifest[[v]]$PN_L6_Htr2c)
  rm(s); invisible(gc())
}
man <- do.call(rbind, manifest); rownames(man) <- NULL
write_tsv(man, out_path(args$out, "03_singlet_objects_manifest.tsv"))
print(man[, c("variant", "nuclei", "removed_doublets", "transferred_kept", "WT", "mdx23", "mdx52", "PN_L6_Htr2c", "sc0", "sc1", "sc2", "sc3", "smoke")])
logf("total minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
write_session(args$out, "03_build_singlet_object")
logf("done 03_build_singlet_object")
sink(type = "message"); sink()
