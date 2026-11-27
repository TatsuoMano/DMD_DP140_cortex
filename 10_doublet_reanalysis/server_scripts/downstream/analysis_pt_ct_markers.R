#!/usr/bin/env Rscript
# L09 (part 1): detection of layer and projection-class markers by cell type, and median UMI by cell type (Fig. 3c,
# Supplementary Data 4 and 11, manuscript L64; RERUN_PLAN.md 5-1 L09).
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): retargeted copy of code release
#   04_mouse_processing/pt_ct_markers/analysis_pt_ct_markers.R (ncnp-linux $DMD_SCI3_ROOT/scripts/analysis_pt_ct_markers.R,
#   run 2026-09-15 into analysis_2026-09-15_pt_ct_markers/).
# Edits (each marked "# DR"):
#   1. object: DR_OBJ (the analysis object; NA in cell_type refused); output: DR_STEP_OUT
#   2. cell types come from the driver, never from the data (audit C06-02): one row per type of DR_ALLOWED_TYPES, in the
#      sorted order the old script used for sort(unique(cell_type)) (replay: the old 20, the same list). Nuclei of other
#      types are left out and listed in L09_celltype_scope.csv. An allowed type without nuclei stops the step.
#   3. L09_celltype_scope.csv (new): per type, allowed or left out, nuclei, animals at zero nuclei (this step pools the
#      nuclei of a type, so a type in DR_TYPES_ZERO_ANIMAL, main: Ependymal WT_3, keeps its row; the zero animals are listed)
# Values, files and columns unchanged otherwise (fraction of nuclei with >= 1 count; median nCount_RNA).
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))  # DR 1
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

MARKERS <- list(
  NP  = c("Tshz2", "Cpne7", "Etv1"),
  IT  = c("Rorb", "Satb2", "Cux2"),
  PT  = c("Fezf2", "Bcl11b", "Crym", "Npr3", "Bcl6"),
  CT  = c("Syt6", "Foxp2", "Tle4", "Ntng2"),
  HT  = c("Htr2c"))

so <- dr_read_obj(DR$obj)                                                                             # DR 1
dr_assert_no_na_types(so, "the analysis object")                                                      # DR 1
DefaultAssay(so) <- "RNA"
cts_all <- as.character(so@meta.data[["cell_type"]])
if (all(is.na(cts_all))) stop("cell_type not found in metadata")
allowed <- sort(dr_allowed_types())                                                                   # DR 2
outside <- sort(setdiff(unique(cts_all), allowed))
keep <- cts_all %in% allowed
cts <- cts_all[keep]
miss <- setdiff(allowed, unique(cts)); dr_check(length(miss) == 0, "allowed types without nuclei: ", paste(miss, collapse = ","))
if (length(outside)) dr_log("left out (not in DR_ALLOWED_TYPES):", paste(outside, collapse = ","), sum(!keep), "nuclei")
cnt <- GetAssayData(so, slot = "counts")[, keep, drop = FALSE]                                        # DR 2
umi <- so$nCount_RNA[keep]

genes <- unlist(MARKERS, use.names = FALSE)
missing <- setdiff(genes, rownames(cnt))
if (length(missing)) message("absent from the matrix: ", paste(missing, collapse = ", "))
genes <- intersect(genes, rownames(cnt))

rows <- do.call(rbind, lapply(allowed, function(ct) {                                                 # DR 2: was sort(unique(cts))
  k <- which(cts == ct)
  frac <- sapply(genes, function(g) mean(cnt[g, k] > 0))
  data.frame(cell_type = ct, n_cells = length(k), t(frac), check.names = FALSE)
}))
write.csv(rows, dr_out("marker_detection_by_celltype.csv"), row.names = FALSE)                        # DR 1

# Detection scales with depth, so report median UMI per type alongside: a type
# with markers absent AND low depth is not evidence of absence.
depth <- sapply(allowed, function(ct) median(umi[cts == ct]))                                         # DR 2
write.csv(data.frame(cell_type = names(depth), median_umi = as.numeric(depth)),
          dr_out("median_umi_by_celltype.csv"), row.names = FALSE)                                    # DR 1

# DR 3: scope of the per-type rows
smp <- as.character(so$Sample)
za <- sapply(allowed, function(ct) paste(setdiff(ANIMALS12, unique(smp[keep][cts == ct])), collapse = ";"))
dr_write_csv(data.frame(cell_type = c(allowed, outside), in_table = c(rep(TRUE, length(allowed)), rep(FALSE, length(outside))),
                        n_nuclei = c(as.integer(table(factor(cts, allowed))), as.integer(table(factor(cts_all[!keep], outside)))),
                        animals_with_zero_nuclei = c(unname(za), rep(NA, length(outside))),
                        in_DR_TYPES_ZERO_ANIMAL = c(allowed, outside) %in% DR$zero_animal,
                        reason = c(rep("allowed (DR_ALLOWED_TYPES)", length(allowed)), rep("not in DR_ALLOWED_TYPES (left out)", length(outside)))),
             "L09_celltype_scope.csv")

cat("\n== fraction of cells with >=1 count, by cell type ==\n")
print(format(rows, digits = 3), row.names = FALSE)
cat("\n== median UMI ==\n"); print(depth)
writeLines(capture.output(sessionInfo()), dr_out("sessionInfo_L09_pt_ct_markers.txt"))
