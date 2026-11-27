#!/usr/bin/env Rscript
# T01: PN_L6_Htr2c UMAP of the new PN set (RERUN_PLAN.md 5-2 T01). Retargeted copy of
# 04_mouse_processing/htr2c_subcluster_umap/subcluster_umap.R (ncnp-trx40 subcluster_umap_2026-10-05/, Seurat 5.3.1).
# Stage 2 wave 2, 2026-10-21. Runs with /usr/bin/Rscript on ncnp-trx40 (R 4.5.2, Seurat 5.3.1, uwot 0.2.4), as the original.
#
# Changes (marked "# DR"):
#   - input: the PN_L6_Htr2c subset written by L12 on ncnp-linux and relayed to $DR_STAGE1_DIR/L12_<variant>/
#     (PN_L6_Htr2c_subset.rds; md5 checked against L12_summary.json, whose source object md5 must be the run manifest's
#     analysis object). The full objects are not sent to ncnp-trx40 (about 0.1 MB/s through the Mac).
#   - the PN set is cell_type == PN_L6_Htr2c (2-1), not Cluster2Celltype[seurat_clusters]; its size is asserted against the
#     run manifest (relayed L00 dr_manifest.json), not 3,482
#   - the computation is unchanged: NormalizeData, 2,000 HVG, ScaleData, 30 PCs, neighbours on 20 dims, resolution 0.4,
#     RunUMAP on 20 dims, seed.use 42. The re-derived clusters (subcluster_rederived) stay a stability reference only
#   - outputs to DR_STEP_OUT: PN_L6_Htr2c_subcluster_umap.csv in the old six columns (cell, UMAP_1, UMAP_2,
#     subcluster_rederived, Sample, Condition; replay must reproduce the 2026-10-05 file byte for byte, md5 47f13262...) and
#     PN_L6_Htr2c_subcluster_labels.csv (cell, subcluster = the kept label used for the colours, label_source), T01_inputs.json
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "_dr_env.R"))
suppressMessages(library(Seurat))
dr_check(DR$mode %in% c("main", "replay"), "T01 runs for main and replay only; mode is ", DR$mode)
# DR (audit wave-2 review F05, 2026-10-21): derivation of the relayed L00 and L12 folders up to the approved 06 manifest and
# gate (main) or the frozen old object (replay); writes T01_inputs.json with the hashes of every file consumed
T_HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
chk <- system2("python3", c(file.path(T_HERE, "T_inputs_check.py"), "--step", "T01", "--variant", DR$variant, "--mode", DR$mode,
                            "--inputs", DR$stage1_dir, "--steps", "L00,L12", "--out", file.path(DR$out, "T01_inputs.json")))
dr_check(identical(as.integer(chk), 0L), "T01 inputs do not derive from the approved inputs (T_inputs_check.py exit ", chk, ")")
inp <- file.path(DR$stage1_dir, paste0("L12_", DR$variant))                                  # DR
if (!nzchar(DR$run_manifest) || !file.exists(DR$run_manifest)) DR$run_manifest <- file.path(DR$stage1_dir, paste0("L00_", DR$variant), "dr_manifest.json")
rm_ <- dr_run_manifest()
s12 <- jsonlite::fromJSON(file.path(inp, "L12_summary.json"), simplifyVector = FALSE)
pf <- file.path(inp, s12$parts$pn_subset$file)
dr_check(dr_md5(pf) == s12$parts$pn_subset$md5, "PN subset md5 differs from L12_summary.json")
dr_check(identical(s12$object$md5, rm_$objects$analysis$md5), "L12 read another object than the run manifest's analysis object")
cat("start", format(Sys.time()), "\n")
o <- readRDS(pf)                                                                               # DR
dr_check(identical(o@misc$dr_L12$source_md5, rm_$objects$analysis$md5), "the PN subset does not come from the run manifest's object")
pn <- subset(o, cells = colnames(o)[!is.na(o$cell_type) & o$cell_type == HTR2C])                # DR: cell_type (2-1)
dr_check(ncol(pn) == rm_$PN_L6_Htr2c$total && ncol(pn) == ncol(o), "PN_L6_Htr2c nuclei: ", ncol(pn), " vs run manifest ", rm_$PN_L6_Htr2c$total)
cat("PN_L6_Htr2c nuclei:", ncol(pn), "\n")
pn <- NormalizeData(pn, verbose = FALSE); pn <- FindVariableFeatures(pn, nfeatures = 2000, verbose = FALSE)
pn <- ScaleData(pn, verbose = FALSE); pn <- RunPCA(pn, npcs = 30, verbose = FALSE)
pn <- FindNeighbors(pn, dims = 1:20, verbose = FALSE); pn <- FindClusters(pn, resolution = 0.4, verbose = FALSE)
pn <- RunUMAP(pn, dims = 1:20, seed.use = 42, verbose = FALSE)
emb <- Embeddings(pn, "umap")
out <- data.frame(cell = colnames(pn), UMAP_1 = emb[, 1], UMAP_2 = emb[, 2], subcluster_rederived = as.character(pn$seurat_clusters), Sample = pn$Sample, Condition = pn$Condition)
dr_write_csv(out, "PN_L6_Htr2c_subcluster_umap.csv")                                          # DR
lab <- data.frame(cell = colnames(pn), subcluster = as.character(pn$subcluster),
                  label_source = if ("label_source_stage1" %in% colnames(pn@meta.data)) pn$label_source_stage1 else "old")
dr_write_csv(lab, "PN_L6_Htr2c_subcluster_labels.csv")                                        # DR
print(table(out$subcluster_rederived, out$Condition))
print(table(kept = lab$subcluster, rederived = out$subcluster_rederived, useNA = "ifany"))
cat("Seurat", as.character(packageVersion("Seurat")), "uwot", as.character(packageVersion("uwot")), "\n")
dr_session()
cat("done", format(Sys.time()), "\n")
