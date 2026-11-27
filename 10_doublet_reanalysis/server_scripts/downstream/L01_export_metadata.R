#!/usr/bin/env Rscript
# L01: per-nucleus metadata of all nuclei of the all-nuclei object (RERUN_PLAN.md 5-1 L01, 2-1).
# New script (stage 2, 2026-10-21). Replaces the mouse part of
#   04_mouse_processing/full_reaudit_L_panel_data/extract_panel_data.R (lines 17-21: mouse_umap.csv from the NAS object)
# and the missing writer of S4_PN_L6_Htr2c_per_mouse_counts.csv (GAPS 9).
#
# The all-nuclei side keeps every nucleus of S (no cell-type filter, C06-02): L01_nuclei_metadata.csv.gz and mouse_umap.csv
# hold all of S, NA in cell_type included. The per-type counts are a separate table over the analysis_eligible nuclei and
# the allowed types only (DR_ALLOWED_TYPES), with the per-animal unassigned and pending counts beside the denominators.
#
# mouse_umap.csv keeps the old 7 columns (cell, Sample, Condition, UMAP_1, UMAP_2, cluster, celltype):
#   cluster  = display_cluster when the object has it (main: A<new_cluster> for the six design-A types, the old 42-cluster
#              number for the 14 others), else seurat_clusters (replay, sensitivity)
#   celltype = cell_type (main: NA = unassigned or pending). The old file took it from Cluster2Celltype[seurat_clusters],
#              which equals cell_type in the old object (00 probe, 2026-10-20).
# UMAP: the object's umap reduction. Stage-1 and 06 objects carry the 2025 UMAP, with the reinstated nuclei at the
# anchor-weighted average of the reference UMAP (umap_source = transferred; addendum 1 A6 D-b).
# S4_PN_L6_Htr2c_per_mouse_counts.csv: PN_L6_Htr2c nuclei per animal (cell_type, so eligible nuclei only).
#
# Scope by DR_MODE (audit stage-2 core review F01, 2026-10-21; addendum 2 B5 and B6, RERUN_PLAN.md 2-1 and 7):
#   main, replay  every nucleus of the object (main: all of S, NA in cell_type included)
#   sensitivity   the variant's own PN_L6_Htr2c nuclei only (its stage-1 labels and nucleus set; never the main PN set).
#                 The whole-object checks (nucleus count against the run manifest, UMAP rows = nuclei, eligibility) run on
#                 the whole object first; the per-nucleus metadata, mouse_umap.csv, the per-type counts and the
#                 denominators are then limited to the PN nuclei. Every table carries a scope column or note
#                 (L01_scope.json) so that a sensitivity output is never read as a whole-object account.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages(library(Seurat))
rm_ <- dr_run_manifest()
o <- dr_read_obj(DR$obj)   # the all-nuclei object (step table: object = all)
dr_check(ncol(o) == rm_$nuclei$all_total, "object holds ", ncol(o), " nuclei, the run manifest says ", rm_$nuclei$all_total)
md <- o@meta.data
dr_check("umap" %in% names(o@reductions), "the object has no umap reduction")
um <- Embeddings(o, "umap")
dr_check(identical(rownames(um), colnames(o)), "umap rows are not the nuclei")
ct <- dr_celltype(o)
has <- function(k) k %in% colnames(md)
col_or_na <- function(k) if (has(k)) md[[k]] else NA
cluster <- if (has("display_cluster")) as.character(md$display_cluster) else as.character(md$seurat_clusters)
eligible <- if (has("analysis_eligible")) as.logical(md$analysis_eligible) else !is.na(ct)
dr_check(!anyNA(eligible) && all(eligible == !is.na(ct)), "analysis_eligible and NA in cell_type disagree")
# F01: the whole-object checks above ran on every nucleus; a sensitivity variant now keeps its own PN_L6_Htr2c nuclei only
SCOPE <- if (DR$mode == "sensitivity") "PN_L6_Htr2c" else "all_nuclei"
n_object <- ncol(o)
bc <- colnames(o)
if (DR$mode == "sensitivity") {
  dr_check(identical(DR$allowed, HTR2C), "sensitivity variants allow PN_L6_Htr2c only (DR_ALLOWED_TYPES = ", paste(DR$allowed, collapse = ","), ")")
  sel <- ct %in% HTR2C
  dr_check(sum(sel) == rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c nuclei of the object (", sum(sel), ") differ from the run manifest (", rm_$PN_L6_Htr2c$total, ")")
  bc <- bc[sel]; md <- md[sel, , drop = FALSE]; um <- um[sel, , drop = FALSE]; ct <- ct[sel]; eligible <- eligible[sel]
  cluster <- cluster[sel]
  dr_check(identical(rownames(um), bc) && identical(rownames(md), bc), "PN subset lost the nucleus order")
  dr_log("sensitivity scope:", length(bc), "PN_L6_Htr2c nuclei of", n_object, "in the object")
}

meta <- data.frame(barcode = bc, Sample = as.character(md$Sample), Condition = as.character(md$Condition),
                   nCount_RNA = md$nCount_RNA, nFeature_RNA = md$nFeature_RNA, percent.mt = col_or_na("percent.mt"),
                   cell_type = ct, analysis_eligible = eligible,
                   cell_type_stage1 = col_or_na("cell_type_stage1"), cell_type_candidate = col_or_na("cell_type_candidate"),
                   reannotation_reason = col_or_na("reannotation_reason"), design = col_or_na("design"),
                   label_source = if (has("label_source_stage1")) md$label_source_stage1 else if (has("label_source")) md$label_source else "old",
                   transfer_score = col_or_na("transfer_score"),
                   old_cluster42 = if (has("old_cluster42")) md$old_cluster42 else as.character(md$seurat_clusters),
                   new_cluster = col_or_na("new_cluster"), display_cluster = cluster,
                   subcluster = col_or_na("subcluster"), subcluster_source = col_or_na("subcluster_source"),
                   UMAP_1 = um[, 1], UMAP_2 = um[, 2], umap_source = if (has("umap_source")) md$umap_source else "old",
                   stringsAsFactors = FALSE)
if (DR$mode == "replay") {   # old object: sub-cluster labels from the frozen table
  sc <- read.csv(dr_env("DR_OLD_SUBCLUSTERS"), stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))
  meta$subcluster <- sc$subcluster[match(meta$barcode, sc$cell)]
  meta$subcluster_source <- ifelse(is.na(meta$subcluster), NA, "old")
}
f <- dr_out("L01_nuclei_metadata.csv.gz"); con <- gzfile(f, "w"); write.csv(meta, con, row.names = FALSE); close(con)
dr_log("wrote", f, nrow(meta), if (SCOPE == "PN_L6_Htr2c") "rows (sensitivity: the variant's PN_L6_Htr2c nuclei only)" else "rows (all nuclei, no type filter)")

dm <- data.frame(cell = bc, Sample = as.character(md$Sample), Condition = as.character(md$Condition),
                 UMAP_1 = um[, 1], UMAP_2 = um[, 2], cluster = cluster, celltype = ct, stringsAsFactors = FALSE)
dr_write_csv(dm, "mouse_umap.csv")

# per-type counts over the eligible nuclei and the allowed types only
allowed <- dr_allowed_types()
keep <- eligible & ct %in% allowed
tab <- as.data.frame(table(Sample = factor(meta$Sample[keep], ANIMALS12), cell_type = factor(ct[keep], sort(allowed))), stringsAsFactors = FALSE)
names(tab)[3] <- "n_nuclei"; tab$Condition <- sub("_[0-9]+$", "", tab$Sample)
tab$zero_animal_type <- tab$cell_type %in% DR$zero_animal
dr_write_csv(tab[, c("Sample", "Condition", "cell_type", "n_nuclei", "zero_animal_type")], "L01_counts_animal_by_type.csv")
rs <- as.character(meta$reannotation_reason)
den <- data.frame(Sample = ANIMALS12, Condition = sub("_[0-9]+$", "", ANIMALS12),
                  n_all = sapply(ANIMALS12, function(s) sum(meta$Sample == s)),
                  n_analysis_eligible = sapply(ANIMALS12, function(s) sum(meta$Sample == s & eligible)),
                  n_eligible_allowed_types = sapply(ANIMALS12, function(s) sum(meta$Sample == s & keep)),
                  n_unassigned = sapply(ANIMALS12, function(s) sum(meta$Sample == s & !eligible & !rs %in% "pending")),
                  n_pending = sapply(ANIMALS12, function(s) sum(meta$Sample == s & !eligible & rs %in% "pending")))
den$scope <- SCOPE   # F01: in sensitivity every count of this table is over the variant's PN_L6_Htr2c nuclei, not the object
dr_write_csv(den, "L01_denominators_by_animal.csv")
dr_write_json(list(variant = DR$variant, mode = DR$mode, scope = SCOPE, nuclei_in_object = n_object, nuclei_written = nrow(meta),
                   tables = c("L01_nuclei_metadata.csv.gz", "mouse_umap.csv", "L01_counts_animal_by_type.csv", "L01_denominators_by_animal.csv"),
                   note = if (SCOPE == "PN_L6_Htr2c") "sensitivity variant: per-nucleus metadata, UMAP, per-type counts and denominators are limited to the variant's own PN_L6_Htr2c nuclei (addendum 2 B5/B6; audit F01); the whole-object checks ran before the limit"
                          else "every nucleus of the object (main: all of S, NA in cell_type kept)"), "L01_scope.json")

pn <- ct %in% HTR2C
s4 <- aggregate(list(n_cells = rep(1L, sum(pn))), by = list(Sample = meta$Sample[pn], Condition = meta$Condition[pn]), FUN = sum)
dr_check(setequal(s4$Sample, ANIMALS12), "PN_L6_Htr2c is missing in an animal: ", paste(setdiff(ANIMALS12, s4$Sample), collapse = ","))
dr_check(sum(s4$n_cells) == rm_$PN_L6_Htr2c$total, "PN_L6_Htr2c total differs from the run manifest")
dr_write_csv(s4[order(s4$Sample), ], "S4_PN_L6_Htr2c_per_mouse_counts.csv")
dr_session()
dr_log("L01 COMPLETE")
