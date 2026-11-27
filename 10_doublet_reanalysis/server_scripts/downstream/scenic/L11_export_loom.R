#!/usr/bin/env Rscript
# L11 part 1: the PN_L6_Htr2c loom for AUCell with the frozen feature list (RERUN_PLAN.md 5-1 L11; author decision D3,
# addendum 1 A6 D-g). Called by L11_scenic_aucell.sh with the step environment of run_downstream.sh.
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): written from Step 1 of the 2026-04-28 production script as logged
# (code release 07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh, lines 15-37; the
# original ran from /tmp and was lost, GAPS 29/30; copy in downstream/_orig/scenic/). Kept from Step 1: subset to
# cell_type == "PN_L6_Htr2c", NormalizeData, subset(features = ...), SeuratDisk::SaveLoom. Changed:
#   1. object: DR_OBJ (the analysis object; NA in cell_type refused) instead of R_output/seurat_object_withCelltype.rds
#   2. features: the frozen list $FROZEN/scenic/mouse_full_loom_features.txt (the 6,339 rows of the 2026-04-28 loom = its
#      5,000 HVG of the old PN set and the TFs present) instead of FindVariableFeatures + TF list. Every frozen feature must
#      be a row of the object; the loom rows keep the object's row order, as subset() did in 2026-04-28
#   3. the meta.data written to the loom is reduced to fixed columns (orig.ident, nCount_RNA, nFeature_RNA, Sample,
#      Condition, cell_type) so that the new objects, whose extra 2-1 columns hold NA, write the same col_attrs; AUCell reads
#      only the matrix, CellID and Gene
#   4. the PN_L6_Htr2c count must equal the run manifest (L00 dr_manifest.json); 12 animals required
#   5. output: DR_STEP_OUT/mouse_full_new.loom (never overwritten) and L11_loom.json (features, nuclei, md5). In replay the
#      loom matrix, genes and cell ids are compared with the frozen 2026-04-28 loom by L11_export_auc.py
source(file.path(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))), "_dr_env.R"))  # DR
suppressPackageStartupMessages({ library(Seurat); library(SeuratDisk) })
rm_ <- dr_run_manifest()                                                                                 # DR 4
dr_check(HTR2C %in% dr_allowed_types(), "PN_L6_Htr2c is not in DR_ALLOWED_TYPES")
feat_f <- file.path(DR$frozen, "scenic", "mouse_full_loom_features.txt")                                 # DR 2
dr_check(file.exists(feat_f), "frozen feature list missing: ", feat_f)
keep <- readLines(feat_f); keep <- keep[nzchar(keep)]
dr_check(length(keep) == 6339 && anyDuplicated(keep) == 0, "the frozen feature list must hold 6,339 distinct genes")

sobj <- dr_read_obj(DR$obj)                                                                              # DR 1
dr_assert_no_na_types(sobj, "the analysis object")
htr <- subset(sobj, cell_type == "PN_L6_Htr2c")
rm(sobj); gc()
cat("PN_L6_Htr2c:", ncol(htr), "cells\n")
dr_check(ncol(htr) == rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c nuclei ", ncol(htr), " differ from the run manifest ", rm_$PN_L6_Htr2c$total)  # DR 4
dr_check_animals(htr$Sample, htr$Condition, "PN_L6_Htr2c")                                              # DR 4
htr <- NormalizeData(htr, verbose = FALSE)
miss <- setdiff(keep, rownames(htr))
dr_check(length(miss) == 0, length(miss), " frozen features are not rows of the object: ", paste(head(miss, 10), collapse = ","))  # DR 2
htr_filt <- subset(htr, features = keep)
dr_check(nrow(htr_filt) == length(keep), "subset() kept ", nrow(htr_filt), " features, not ", length(keep))
meta_keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA", "Sample", "Condition", "cell_type")             # DR 3
dr_check(all(meta_keep %in% colnames(htr_filt@meta.data)), "meta.data lacks one of ", paste(meta_keep, collapse = ","))
htr_filt@meta.data <- htr_filt@meta.data[, meta_keep]
for (k in c("orig.ident", "Sample", "Condition", "cell_type")) htr_filt@meta.data[[k]] <- as.character(htr_filt@meta.data[[k]])
cat("Filtered Seurat:", ncol(htr_filt), "cells x", nrow(htr_filt), "genes\n")
loom <- dr_out("mouse_full_new.loom")                                                                    # DR 5
SaveLoom(htr_filt, loom, verbose = FALSE)
dr_write_json(list(step = DR$step, mode = DR$mode, variant = DR$variant, object = DR$obj,
                   n_nuclei = ncol(htr_filt), n_features = nrow(htr_filt), features_file = feat_f, features_md5 = dr_md5(feat_f),
                   nuclei_per_animal = as.list(table(htr_filt$Sample)), loom = basename(loom), loom_md5 = dr_md5(loom),
                   seurat = as.character(packageVersion("Seurat")), seuratdisk = as.character(packageVersion("SeuratDisk"))),
              "L11_loom.json")
dr_session()
