#!/usr/bin/env Rscript
# Read-only probe of the inputs of the doublet reanalysis (2026-10-20). Checks the counts, the barcode format,
# the label columns and the sub-cluster file, and records md5 sums. Writes only under OUT_ROOT/<out>.
# Every mismatch that would change a later step stops the run (F07): the md5 of the frozen RDS files, the QC count,
# the old set inside the QC set, the 793 missing nuclei, identical genes, nCount/nFeature and counts on the shared nuclei,
# cell_type = Cluster2Celltype[seurat_clusters] (20 types, 42 clusters), the 3,482 PN_L6_Htr2c nuclei in clusters 14/18/40,
# and the sub-cluster file covering exactly those nuclei.
# Outputs (under --out): 00_probe_inputs.log, 00_inputs_manifest.tsv (path, md5, bytes of every frozen input), sessionInfo
#   Rscript 00_probe_inputs.R --out ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20/stage1/probe
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
args <- parse_args(list(out = file.path(OUT_ROOT, "probe")))
args$out <- prep_out_dir(args$out)
zz <- file(out_path(args$out, "00_probe_inputs.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix)})
logf("start")
logf("md5 Cluster2Celltype:", check_md5(C2C_CSV, C2C_MD5))
logf("md5 sub-cluster csv:", check_md5(SUBCLUSTER_CSV, SUBCLUSTER_MD5))
o <- load_qc_object()   # checks the md5 of seurat_object_original.rds
logf("QC object:", ncol(o), "nuclei,", nrow(o), "genes; meta:", paste(colnames(o@meta.data), collapse = ","))
print(head(colnames(o), 3))
print(table(o$Sample)[ANIMALS])
stop_if(!setequal(unique(o$Sample), ANIMALS), "QC object does not hold the 12 animals")
old <- read_frozen_rds(OBJ_OLD)
logf("old object:", ncol(old), "nuclei,", nrow(old), "genes; meta:", paste(colnames(old@meta.data), collapse = ","))
stop_if(ncol(old) != N_OLD_EXPECTED, "old object has ", ncol(old), " nuclei")
logf("old reductions:", paste(names(old@reductions), collapse = ","), "; assays:", paste(Assays(old), collapse = ","))
logf("old RNA slots: counts", paste(dim(GetAssayData(old, slot = "counts")), collapse = "x"),
     "data", paste(dim(GetAssayData(old, slot = "data")), collapse = "x"),
     "scale.data", paste(dim(GetAssayData(old, slot = "scale.data")), collapse = "x"))
logf("old PCA loadings:", paste(dim(Loadings(old[["pca"]])), collapse = "x"), "embeddings", paste(dim(Embeddings(old[["pca"]])), collapse = "x"))
stop_if(!"umap" %in% names(old@reductions) || !"pca" %in% names(old@reductions), "old object lacks the pca or umap reduction")
logf("Idents levels:", paste(head(levels(Idents(old)), 25), collapse = ","))
shared <- intersect(colnames(o), colnames(old))
n_old_out <- length(setdiff(colnames(old), colnames(o))); n_qc_out <- length(setdiff(colnames(o), colnames(old)))
logf("shared barcodes:", length(shared), "; old not in QC set:", n_old_out, "; QC not in old set:", n_qc_out)
stop_if(n_old_out != 0, n_old_out, " old nuclei are outside the QC set")
stop_if(n_qc_out != N_MISSING_EXPECTED, n_qc_out, " QC nuclei outside the old set, expected ", N_MISSING_EXPECTED)
genes_eq <- identical(rownames(o), rownames(old))
logf("genes identical:", genes_eq)
stop_if(!genes_eq, "gene rows differ between the QC object and the old object")
ncount_eq <- isTRUE(all.equal(unname(o$nCount_RNA[shared]), unname(old$nCount_RNA[shared])))
nfeat_eq <- isTRUE(all.equal(unname(o$nFeature_RNA[shared]), unname(old$nFeature_RNA[shared])))
logf("nCount_RNA equal on shared:", ncount_eq, "; nFeature equal:", nfeat_eq)
stop_if(!ncount_eq || !nfeat_eq, "nCount_RNA or nFeature_RNA differ on the shared nuclei")
meta_eq <- identical(as.character(o$Sample[shared]), as.character(old$Sample[shared])) &&
  identical(as.character(o$Condition[shared]), as.character(old$Condition[shared]))
logf("Sample and Condition equal on shared:", meta_eq)
stop_if(!meta_eq, "Sample or Condition differ on the shared nuclei")
cnt_eq <- identical(GetAssayData(o, slot = "counts")[, shared[1:200]], GetAssayData(old, slot = "counts")[, shared[1:200]])
logf("counts identical on 200 shared nuclei:", cnt_eq)
stop_if(!cnt_eq, "counts differ on the first 200 shared nuclei")
c2c <- read.csv(C2C_CSV, stringsAsFactors = FALSE)
map <- setNames(c2c$cell_type, as.character(c2c$cluster))
via <- unname(map[as.character(old$seurat_clusters)])
c2c_eq <- all(!is.na(via) & via == as.character(old$cell_type))
n_types <- length(unique(old$cell_type)); n_cl <- length(unique(old$seurat_clusters))
logf("cell_type equals Cluster2Celltype[seurat_clusters]:", c2c_eq, "; n types", n_types, "; n clusters", n_cl)
stop_if(!c2c_eq || n_types != 20 || n_cl != 42 || nrow(c2c) != 42, "cell_type / cluster mapping is not the frozen 42 -> 20 map")
n_pn <- sum(old$cell_type == HTR2C_TYPE); n_pn_cl <- sum(old$seurat_clusters %in% HTR2C_CLUSTERS)
logf("PN_L6_Htr2c by cell_type:", n_pn, "; by clusters 14/18/40:", n_pn_cl)
stop_if(n_pn != N_SUBCLUSTER_EXPECTED || n_pn_cl != N_SUBCLUSTER_EXPECTED ||
        !setequal(sort(unique(c2c$cluster[c2c$cell_type == HTR2C_TYPE])), as.integer(HTR2C_CLUSTERS)),
        "PN_L6_Htr2c is not the 3,482 nuclei of clusters 14, 18, 40")
print(table(old$cell_type))
sc <- read.csv(SUBCLUSTER_CSV, stringsAsFactors = FALSE)[, c("cell", "subcluster", "Sample", "Condition")]
sc_in <- all(sc$cell %in% colnames(old)); sc_cov <- setequal(sc$cell, colnames(old)[old$cell_type == HTR2C_TYPE])
logf("sub-cluster rows:", nrow(sc), "; all in old:", sc_in, "; all old PN_L6_Htr2c covered:", sc_cov)
stop_if(nrow(sc) != N_SUBCLUSTER_EXPECTED || anyDuplicated(sc$cell) > 0 || !sc_in || !sc_cov || !all(sc$subcluster %in% 0:3),
        "sub-cluster file does not cover exactly the old PN_L6_Htr2c nuclei with labels 0-3")
print(table(sc$subcluster, sc$Condition))
miss <- setdiff(colnames(o), colnames(old))
print(table(o$Sample[miss])[ANIMALS])
man <- data.frame(input = c("seurat_object_original", "seurat_object_withCelltype", "Cluster2Celltype", "subclusters"),
                  path = c(OBJ_ORIGINAL, OBJ_OLD, C2C_CSV, SUBCLUSTER_CSV),
                  md5 = c(md5_of(OBJ_ORIGINAL), md5_of(OBJ_OLD), md5_of(C2C_CSV), md5_of(SUBCLUSTER_CSV)),
                  expected_md5 = c(OBJ_ORIGINAL_MD5, OBJ_OLD_MD5, C2C_MD5, SUBCLUSTER_MD5),
                  bytes = file.size(c(OBJ_ORIGINAL, OBJ_OLD, C2C_CSV, SUBCLUSTER_CSV)), stringsAsFactors = FALSE)
stop_if(any(man$md5 != man$expected_md5), "frozen input md5 changed while the probe ran")
write_tsv(man, out_path(args$out, "00_inputs_manifest.tsv"))
logf("md5 original:", man$md5[1]); logf("md5 withCelltype:", man$md5[2])
write_session(args$out, "00_probe_inputs")
logf("done: all input checks passed")
sink(type = "message"); sink()
