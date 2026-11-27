#!/usr/bin/env Rscript
# L09 (part 2): log-normalized expression of 26 layer/projection genes in every labelled PN_L6_Htr2c nucleus (Fig. 3c,
# _F7_subcluster_PB.py) and Htr2c detection by cell type (Supplementary Table 1 footnote; RERUN_PLAN.md 5-1 L09).
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): retargeted copy of code release
#   03_development_organoids/reaudit_2026_09_03/pn_extra_genes.R (ncnp-trx40 ~/projects/DMD-research/reaudit_2026-09-03/
#   pn_extra_genes.R, sha256 44632ffc..., run 2026-09-03 with Seurat 5.3.1 on the NAS copy of the old object).
# Edits (each marked "# DR"):
#   1. object: DR_OBJ (the analysis object; NA in cell_type refused); output: DR_STEP_OUT (no setwd)
#   2. the sub-cluster table is the L07 output of the same variant ($DR_OUT/L07/PN_L6_Htr2c_subclusters_markers_modules.csv,
#      listed in the outputs.sha256 of L07), not the old reaudit file; its nuclei must be PN_L6_Htr2c nuclei of the object.
#      L07 holds the nuclei with a kept sub-cluster label (reinstated nuclei without a transfer label are not in it,
#      addendum 1 A6 D-a), as the old table held every old PN nucleus
#   3. cell type: cell_type instead of Cluster2Celltype[seurat_clusters] (same values in the old object, L00 replay check);
#      the Htr2c table is built over the nuclei of DR_ALLOWED_TYPES only (audit C06-02; replay: the old 20 = every nucleus)
#   4. Seurat 4 API on ncnp-linux: GetAssayData(slot = "data") (layer = "data" is silently ignored by SeuratObject 4.1.3,
#      which returns the data slot anyway; written explicitly here)
# Values, files and columns unchanged otherwise.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))  # DR 1
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
o <- dr_read_obj(DR$obj)                                                                              # DR 1
dr_assert_no_na_types(o, "the analysis object")                                                       # DR 1
pm_f <- file.path(dr_env("DR_OUT"), "L07", "PN_L6_Htr2c_subclusters_markers_modules.csv")             # DR 2
dr_check(file.exists(pm_f), "L07 sub-cluster table not found: ", pm_f, " (run L07 first)")
l7 <- file.path(dirname(pm_f), "outputs.sha256"); dr_check(file.exists(l7), "L07 has no outputs.sha256 (step unfinished): ", l7)
l7l <- readLines(l7); hit <- l7l[sub("^[0-9a-f]+ [ *]?", "", l7l) == "./PN_L6_Htr2c_subclusters_markers_modules.csv"]
dr_check(length(hit) == 1 && identical(sub(" .*$", "", hit), sub(" .*$", "", system2("sha256sum", shQuote(pm_f), stdout = TRUE))),
         pm_f, " is not the file listed in ", l7)
pm <- read.csv(pm_f)
dr_check(all(pm$cell %in% colnames(o)) && all(o$cell_type[match(pm$cell, colnames(o))] == "PN_L6_Htr2c"),
         "the L07 sub-cluster table names nuclei that are not PN_L6_Htr2c nuclei of the object")      # DR 2
dr_log("L07 sub-cluster table:", nrow(pm), "nuclei; md5", dr_md5(pm_f))
X <- GetAssayData(o, assay = "RNA", slot = "data")                                                    # DR 4
genes <- c("Htr2c","Fezf2","Bcl11b","Crym","Pcp4","Foxp2","Bhlhe22","Slc30a3","Tle4","Hcn1","Tshz2","Nxph1","Trhr","Cpne7","Rorb","Cux2","Satb2","Syt6","Etv1","Ptpru","Fam84b","Npr3","Dmd","Sulf2","Lypd1","Rprm")
genes <- intersect(genes, rownames(X))
M <- as.matrix(t(X[genes, pm$cell]))
write.csv(data.frame(cell=pm$cell, subcluster=pm$subcluster, Condition=pm$Condition, M), dr_out("PN_L6_Htr2c_extra_genes.csv"), row.names=FALSE)   # DR 1
# also Htr2c detection across all cell types
allowed <- dr_allowed_types()                                                                         # DR 3
o$celltype42 <- dr_celltype(o)                                                                        # DR 3
kc <- o$celltype42 %in% allowed                                                                       # DR 3
if (any(!kc)) dr_log("Htr2c table: left out", sum(!kc), "nuclei of types not in DR_ALLOWED_TYPES:", paste(sort(unique(o$celltype42[!kc])), collapse = ","))
miss <- setdiff(allowed, unique(o$celltype42[kc])); dr_check(length(miss) == 0, "allowed types without nuclei: ", paste(miss, collapse = ","))
h <- X["Htr2c", kc]; tab <- aggregate(list(pct_Htr2c=h>0, mean_Htr2c=h), by=list(celltype=o$celltype42[kc]), FUN=mean)   # DR 3
n <- table(o$celltype42[kc]); tab$n <- as.integer(n[tab$celltype]); write.csv(tab, dr_out("Htr2c_by_celltype42.csv"), row.names=FALSE); cat("done\n")   # DR 1, 3
writeLines(capture.output(sessionInfo()), dr_out("sessionInfo_L09_pn_extra_genes.txt"))
