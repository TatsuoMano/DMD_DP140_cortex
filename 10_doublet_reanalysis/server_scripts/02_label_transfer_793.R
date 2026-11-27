#!/usr/bin/env Rscript
# 02 Label transfer for the 793 QC-passed nuclei that the faulty DoubletFinder step removed (2026-10-20).
# PREREGISTRATION.md section 4: Seurat 4.3.0.1 FindTransferAnchors + TransferData, reference = the old 83,364 nuclei with
# their cell_type; nuclei whose prediction score is below 0.5 get no cell type and are dropped.
#
# Also transferred, for use in 03 and 04 (not part of the preregistered rule):
#   - the 42-cluster label (kept only when its score is >= 0.5 and Cluster2Celltype maps it to the transferred cell type),
#   - UMAP coordinates as the anchor-weighted average of the reference UMAP (for plotting only),
#   - the PN_L6_Htr2c sub-cluster (sc0-sc3) for query nuclei assigned to PN_L6_Htr2c, from the 3,482 labelled nuclei
#     re-embedded with the pb_modules.R settings (2,000 HVG, 30 PCs, dims 1:20). Kept when its score is >= 0.5.
# A marker table compares the detection of canonical markers in the transferred nuclei with the reference of the same type.
#
# Assignment (F09): assigned = is.finite(score) & score >= 0.5; nuclei with a missing or non-finite score are counted in the
# log and never assigned. When no nucleus is assigned, the marker table is written empty with its columns, and 03 builds
# the singlet objects from the old nuclei only.
#
# Outputs (under --out, never overwritten): 02_label_transfer_793.tsv (with the columns ref_n and min_score_used, which mark
# a smoke test), 02_label_transfer_markers.tsv, 02_label_transfer_793.log, sessionInfo
#   Rscript 02_label_transfer_793.R --out <dir> [--ref_n 0] [--smoke_min_score <x>]
# --ref_n > 0 draws that many reference nuclei at random (smoke test only; not a result).
# --smoke_min_score replaces the 0.5 threshold (for example 1.01 forces the zero-assigned path); allowed only with ref_n > 0.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
args <- parse_args(list(out = file.path(OUT_ROOT, "stage1"), ref_n = "0", smoke_min_score = ""))
ref_n <- as.integer(args$ref_n); stop_if(is.na(ref_n) || ref_n < 0, "ref_n must be >= 0")
min_score <- TRANSFER_MIN_SCORE
if (nzchar(args$smoke_min_score)) {
  stop_if(ref_n == 0, "--smoke_min_score is a smoke-test option and needs --ref_n > 0")
  min_score <- as.numeric(args$smoke_min_score); stop_if(!is.finite(min_score), "smoke_min_score must be a number")
}
args$out <- prep_out_dir(args$out)
zz <- file(out_path(args$out, "02_label_transfer_793.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix)})
t0 <- Sys.time()
logf("start 02_label_transfer_793; out =", args$out, "; ref_n =", ref_n, "; min score =", min_score)
if (ref_n > 0) logf("SMOKE-TEST SETTINGS: the values below are not results")
check_md5(C2C_CSV, C2C_MD5); check_md5(SUBCLUSTER_CSV, SUBCLUSTER_MD5)
c2c <- read.csv(C2C_CSV, stringsAsFactors = FALSE); c2c_map <- setNames(c2c$cell_type, as.character(c2c$cluster))

o <- load_qc_object()
old <- read_frozen_rds(OBJ_OLD)
stop_if(ncol(old) != N_OLD_EXPECTED, "old object has ", ncol(old), " nuclei")
stop_if(!all(colnames(old) %in% colnames(o)), "old nuclei outside the QC set")
query_cells <- setdiff(colnames(o), colnames(old))
stop_if(length(query_cells) != N_MISSING_EXPECTED, "query has ", length(query_cells), " nuclei, expected ", N_MISSING_EXPECTED)
q <- subset(o, cells = query_cells); rm(o); invisible(gc())
q <- NormalizeData(q, verbose = FALSE)
logf("query nuclei:", ncol(q))

ref <- old
if (ref_n > 0) { set.seed(SEED_BASE); ref <- subset(old, cells = sort(sample(colnames(old), ref_n))) }
logf("reference nuclei:", ncol(ref), "; cell types", length(unique(ref$cell_type)))

# The query is projected onto the old PCA (2,000 features). Projection divides by each feature's sd in the reference, so a
# feature with sd 0 turns every projected coordinate into NaN. The full reference has none (asserted); a reference
# subsampled for the smoke test does, and those features are left out there only.
f_pca <- rownames(Loadings(ref[["pca"]]))
Xr <- GetAssayData(ref, slot = "data")[f_pca, ]
sd_r <- sqrt(Seurat:::SparseRowVar2(Xr, Matrix::rowMeans(Xr), FALSE)); rm(Xr)
f_use <- f_pca[sd_r > 0]
stop_if(ref_n == 0 && length(f_use) != length(f_pca), length(f_pca) - length(f_use), " PCA features have sd 0 in the full reference")
logf("PCA features used for the projection:", length(f_use), "of", length(f_pca))
# Seurat defaults otherwise (k.anchor 5, k.filter 200, k.score 30, k.weight 50)
kw <- 50
anchors <- FindTransferAnchors(reference = ref, query = q, normalization.method = "LogNormalize",
                               reference.reduction = "pca", features = f_use, dims = DF_PCS, verbose = FALSE)
n_anchors <- nrow(anchors@anchors)
logf("anchors:", n_anchors, "; unique query nuclei in anchors:", length(unique(anchors@anchors[, 2])),
     "; unique reference nuclei:", length(unique(anchors@anchors[, 1])))
stop_if(length(unique(anchors@anchors[, 2])) <= kw, "too few query nuclei in the anchors for k.weight = ", kw)
p_ct <- TransferData(anchors, refdata = as.character(ref$cell_type), dims = DF_PCS, k.weight = kw, verbose = FALSE)
p_cl <- TransferData(anchors, refdata = as.character(ref$seurat_clusters), dims = DF_PCS, k.weight = kw, verbose = FALSE)
umap_ref <- t(Embeddings(ref, "umap")); rownames(umap_ref) <- c("UMAP-1", "UMAP-2")
p_um <- TransferData(anchors, refdata = umap_ref, dims = DF_PCS, k.weight = kw, verbose = FALSE)
um <- if (inherits(p_um, "Assay")) as.matrix(GetAssayData(p_um, slot = "data")) else as.matrix(p_um)
um <- um[, colnames(q), drop = FALSE]

res <- data.frame(barcode = colnames(q), animal = q$Sample, genotype = as.character(q$Condition),
                  nUMI = q$nCount_RNA, nFeature = q$nFeature_RNA, percent_mt = q$percent.mt,
                  pred_cell_type = p_ct[colnames(q), "predicted.id"], pred_cell_type_score = p_ct[colnames(q), "prediction.score.max"],
                  pred_cluster = p_cl[colnames(q), "predicted.id"], pred_cluster_score = p_cl[colnames(q), "prediction.score.max"],
                  UMAP_1_transferred = um[1, ], UMAP_2_transferred = um[2, ], stringsAsFactors = FALSE)
n_invalid <- sum(!is.finite(res$pred_cell_type_score))
res$assigned <- is.finite(res$pred_cell_type_score) & res$pred_cell_type_score >= min_score
res$cell_type <- ifelse(res$assigned, res$pred_cell_type, NA)
cmap <- unname(c2c_map[res$pred_cluster])
res$cluster_consistent <- !is.na(cmap) & !is.na(res$pred_cell_type) & cmap == res$pred_cell_type
res$cluster <- ifelse(res$assigned & is.finite(res$pred_cluster_score) & res$pred_cluster_score >= min_score & res$cluster_consistent,
                      res$pred_cluster, NA)
res$ref_n <- ref_n; res$min_score_used <- min_score
logf("assigned (finite score >=", min_score, "):", sum(res$assigned), "of", nrow(res), "; dropped:", sum(!res$assigned),
     "(of which missing or non-finite scores:", n_invalid, "); with a consistent cluster:", sum(!is.na(res$cluster)))
if (sum(res$assigned) == 0) logf("no nucleus assigned: 03 will build the singlet objects from the old nuclei only")
print(table(res$cell_type, useNA = "ifany"))
print(table(res$animal[res$assigned])[ANIMALS])

# Sub-cluster transfer for nuclei assigned to PN_L6_Htr2c
res$subcluster <- NA_character_; res$subcluster_score <- NA_real_
sc <- read.csv(SUBCLUSTER_CSV, stringsAsFactors = FALSE)[, c("cell", "subcluster")]
qpn <- res$barcode[res$assigned & res$cell_type == "PN_L6_Htr2c"]
logf("query nuclei assigned to PN_L6_Htr2c:", length(qpn))
sub_status <- "not run"
if (length(qpn) >= 2) {
  sub_status <- tryCatch({
    pnref <- subset(old, cells = sc$cell)
    pnref$subcluster <- as.character(sc$subcluster[match(colnames(pnref), sc$cell)])
    pnref <- NormalizeData(pnref, verbose = FALSE); pnref <- FindVariableFeatures(pnref, nfeatures = 2000, verbose = FALSE)
    pnref <- ScaleData(pnref, verbose = FALSE); pnref <- RunPCA(pnref, npcs = 30, verbose = FALSE)
    qq <- subset(q, cells = qpn)
    a2 <- FindTransferAnchors(reference = pnref, query = qq, normalization.method = "LogNormalize", reference.reduction = "pca",
                              dims = 1:20, k.filter = NA, k.score = min(30, length(qpn) - 1), verbose = FALSE)
    na2 <- nrow(a2@anchors); nuq <- length(unique(a2@anchors[, 2]))
    # The query here is small (about 4% of 793), so k.weight is capped at half the query nuclei in the anchors.
    kw2 <- max(2, min(50, floor(nuq / 2)))
    p_sc <- TransferData(a2, refdata = pnref$subcluster, dims = 1:20, k.weight = kw2, verbose = FALSE)
    res$subcluster[match(qpn, res$barcode)] <- p_sc[qpn, "predicted.id"]
    res$subcluster_score[match(qpn, res$barcode)] <- p_sc[qpn, "prediction.score.max"]
    sprintf("ok (%d anchors, %d query nuclei in anchors, k.weight %d)", na2, nuq, kw2)
  }, error = function(e) paste("failed:", conditionMessage(e)))
}
res$subcluster[!(is.finite(res$subcluster_score) & res$subcluster_score >= min_score)] <- NA
logf("sub-cluster transfer:", sub_status, "; kept:", sum(!is.na(res$subcluster)))
if (any(!is.na(res$subcluster))) print(table(res$subcluster))

# Marker check: detection fraction per assigned type, query vs reference of the same type
markers <- c("Snap25", "Rbfox3", "Slc17a7", "Gad1", "Gad2", "Pvalb", "Sst", "Vip", "Lamp5", "Cux2", "Rorb", "Fezf2", "Syt6", "Foxp2",
             "Htr2c", "Mbp", "Plp1", "Mog", "Pdgfra", "Aqp4", "Gja1", "Cx3cr1", "P2ry12", "Cldn5", "Flt1", "Vtn", "Dcn", "Foxj1")
markers <- intersect(markers, rownames(q))
detq <- GetAssayData(q, slot = "counts")[markers, , drop = FALSE] > 0
detr <- GetAssayData(ref, slot = "counts")[markers, , drop = FALSE] > 0
mk <- list()
for (ct in sort(unique(na.omit(res$cell_type)))) {
  qc <- res$barcode[!is.na(res$cell_type) & res$cell_type == ct]; rc <- colnames(ref)[ref$cell_type == ct]
  mk[[ct]] <- data.frame(cell_type = ct, n_query = length(qc), n_ref = length(rc), marker = markers,
                         det_query = Matrix::rowMeans(detq[, qc, drop = FALSE]), det_ref = Matrix::rowMeans(detr[, rc, drop = FALSE]))
}
mk <- if (length(mk)) do.call(rbind, mk) else
  data.frame(cell_type = character(0), n_query = integer(0), n_ref = integer(0), marker = character(0),
             det_query = numeric(0), det_ref = numeric(0), stringsAsFactors = FALSE)
rownames(mk) <- NULL
write_tsv(mk, out_path(args$out, "02_label_transfer_markers.tsv"))
if (nrow(mk) > 1) logf("marker detection, correlation query vs reference over type x marker:", signif(cor(mk$det_query, mk$det_ref), 3))

write_tsv(res, out_path(args$out, "02_label_transfer_793.tsv"))
logf("total minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
write_session(args$out, "02_label_transfer_793")
logf("done 02_label_transfer_793")
sink(type = "message"); sink()
