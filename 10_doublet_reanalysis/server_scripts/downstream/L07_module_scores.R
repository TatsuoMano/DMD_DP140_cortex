#!/usr/bin/env Rscript
# L07: module scores per nucleus, per animal x cell type, and per kept PN_L6_Htr2c sub-cluster (RERUN_PLAN.md 5-1 L07).
# DR (doublet reanalysis, stage 2, 2026-10-21): retargeted copy of
#   code release 05_mouse_differential/full_reaudit_K_pb_modules/pb_modules.R (ncnp-trx40 ~/projects/DMD-research/
#   reaudit_2026-09-03/pb_modules.R, md5 206f97b4..., run 2026-09-03 with Seurat 5.3.1 on the NAS copy of the old object).
# Edits (each marked "# DR" below; RERUN_PLAN.md 3-1 and 5-1 L07):
#   1. object: DR_OBJ (the analysis object; NA in cell_type refused) instead of the NAS copy; output: DR_STEP_OUT
#   2. cell type: o$celltype42 <- o$cell_type instead of Cluster2Celltype[seurat_clusters] (the reinstated nuclei have no
#      cluster); in the old object both are the same (00 probe, 2026-10-20)
#   3. the 3,482 assert becomes the PN_L6_Htr2c count of the run manifest (L00 dr_manifest.json)
#   4. gene sets: every .txt in DR_GENESETS (L06: the new sets without counts and the frozen old sets with suffix _old)
#   5. per-type work over DR_ALLOWED_TYPES only (the per-nucleus table holds the nuclei of the allowed types; main: all 20
#      usable types = every nucleus of the analysis object; sensitivity: PN_L6_Htr2c only; replay: the old 20). The type
#      list is never taken from the data. Types in DR_TYPES_ZERO_ANIMAL get explicit rows with n_cells = 0 (module means
#      NA) for the animals without nuclei in the per-animal table, so that the 12-animal design is never shrunk silently.
#   6. sub-clusters: the PN_L6_Htr2c re-clustering (FindVariableFeatures ... FindClusters, old lines 28-31) is removed. The
#      kept labels are used (design B keeps labels): the object's subcluster column (0-3; reinstated nuclei: stage-1
#      transfer, score >= 0.5, addendum 1 A6 D-a), checked against the frozen old labels (DR_OLD_SUBCLUSTERS) for every old
#      nucleus; in replay the frozen old labels themselves. Nuclei without a label are left out of the sub-cluster table
#      only. NP/ET_PT/CT/IT scores use the object's log-normalized data (the old script re-normalized the subset, which
#      gives the same values under LogNormalize; L00 checks that data is LogNormalize of counts).
#   7. Seurat 4 API on ncnp-linux: GetAssayData(slot = "data") for layer = "data".
#   8. empty new sets (audit stage-2 core review F02, 2026-10-21): the set list and sizes come from L06_set_sizes.tsv next to
#      DR_GENESETS (every set file must match its listed size). A new set that L06 wrote empty is "not scorable: empty set":
#      its column is kept and filled with NA (never a mean over zero genes), and the other sets are scored as usual. A frozen
#      _old set that is empty, a non-empty set none of whose genes is in the matrix, and a non-finite score of a non-empty
#      set stop the step. L07_set_status.tsv records, per set, the kind, the number of genes, the number present in the
#      matrix and the status.
# Score: mean log-normalized expression of the set genes present (AddModuleScore is not used), as before.
# Output names as before: per_cell_modules_all_celltypes.csv, per_animal_celltype_modules.csv,
# PN_L6_Htr2c_subclusters_markers_modules.csv. Columns as before, set columns renamed by the set files; extra columns
# (display_cluster, subcluster, label_source) are appended at the end of the per-nucleus table, subcluster_source at the
# end of the sub-cluster table.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))  # DR
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
rm_ <- dr_run_manifest()                                                                           # DR 3
o <- dr_read_obj(DR$obj)                                                                           # DR 1
dr_assert_no_na_types(o, "the analysis object")                                                    # DR 1
o$celltype42 <- dr_celltype(o)                                                                     # DR 2
stopifnot(sum(o$celltype42 == "PN_L6_Htr2c", na.rm = TRUE) == rm_$PN_L6_Htr2c$total)             # DR 3
allowed <- dr_allowed_types()                                                                      # DR 5
gs_dir <- dr_env("DR_GENESETS")                                                                    # DR 4
sets <- list(); for (f in list.files(gs_dir, pattern = "\\.txt$", full.names = TRUE)) { g <- readLines(f); sets[[sub(".txt$", "", basename(f))]] <- g[nzchar(g)] }
dr_check(length(sets) > 0 && any(grepl("_old$", names(sets))) && any(!grepl("_old$", names(sets))), "DR_GENESETS must hold the new and the _old sets: ", gs_dir)
# DR 8 (F02): sizes from L06; empty new sets are not scorable, everything else must score
sz_f <- file.path(dirname(gs_dir), "L06_set_sizes.tsv")
dr_check(file.exists(sz_f), "L06_set_sizes.tsv not found next to DR_GENESETS: ", sz_f)
sz <- read.delim(sz_f, stringsAsFactors = FALSE)
dr_check(setequal(sz$set, names(sets)) && anyDuplicated(sz$set) == 0, "the set files in ", gs_dir, " differ from L06_set_sizes.tsv")
dr_check(all(sapply(sz$set, function(k) length(sets[[k]])) == sz$n_genes), "a set file differs from its size in L06_set_sizes.tsv")
dr_check(all(sz$n_genes[sz$kind == "old"] > 0), "a frozen _old set is empty")
EMPTY <- sz$set[sz$n_genes == 0]
for (k in EMPTY) dr_log("set", k, "is empty (L06): not scorable; its column is written as NA")
score_set <- function(Xm, g) { if (length(g) == 0) return(rep(NA_real_, ncol(Xm))); g <- intersect(g, rownames(Xm)); Matrix::colMeans(Xm[g, , drop = FALSE]) }
keep_cells <- colnames(o)[o$celltype42 %in% allowed]                                               # DR 5
dr_log("nuclei of allowed types:", length(keep_cells), "of", ncol(o), "; allowed:", paste(allowed, collapse = ","))
X <- GetAssayData(o, assay = "RNA", slot = "data")[, keep_cells, drop = FALSE]                     # DR 7
score <- function(g) score_set(X, g)                                                               # DR 8
md <- o@meta.data[keep_cells, c("Sample", "Condition", "nCount_RNA", "nFeature_RNA", "percent.mt", "seurat_clusters")]
md$celltype42 <- o$celltype42[keep_cells]
n_present <- sapply(names(sets), function(n) length(intersect(sets[[n]], rownames(X))))
bad <- names(sets)[!names(sets) %in% EMPTY & n_present == 0]
dr_check(length(bad) == 0, "non-empty sets with no gene in the matrix: ", paste(bad, collapse = ","))     # DR 8
for (n in names(sets)) { md[[n]] <- score(sets[[n]]); cat(n, "genes present", n_present[[n]], "of", length(sets[[n]]), "\n") }
SCORED <- setdiff(names(sets), EMPTY)
dr_check(all(sapply(SCORED, function(n) all(is.finite(md[[n]])))), "a non-empty set has a non-finite score")   # DR 8
st <- data.frame(set = names(sets), kind = ifelse(grepl("_old$", names(sets)), "old", "new"), n_genes = sapply(sets, length),
                 n_in_matrix = as.integer(n_present), status = ifelse(names(sets) %in% EMPTY, "not scorable: empty set", "scored"),
                 stringsAsFactors = FALSE)
dr_write_tsv(st, "L07_set_status.tsv")
IEG <- c("Fos","Fosb","Jun","Junb","Egr1","Egr2","Egr3","Arc","Npas4","Nr4a1","Ier2")
md$IEG <- score(IEG)
md$cell <- rownames(md)
extra <- function(k) if (k %in% colnames(o@meta.data)) as.character(o@meta.data[keep_cells, k]) else NA        # DR
md$display_cluster <- extra("display_cluster"); md$label_source <- if ("label_source_stage1" %in% colnames(o@meta.data)) extra("label_source_stage1") else extra("label_source")
# sub-cluster labels (DR 6)
sc_old <- read.csv(dr_env("DR_OLD_SUBCLUSTERS"), stringsAsFactors = FALSE, colClasses = c(subcluster = "character"))
if (DR$mode == "replay") {
  subcl <- sc_old$subcluster[match(colnames(o), sc_old$cell)]
  dr_check(setequal(sc_old$cell, colnames(o)[o$celltype42 %in% "PN_L6_Htr2c"]), "frozen sub-cluster labels do not cover the old PN set")
  sc_src <- ifelse(is.na(subcl), NA, "old_frozen")
} else {
  dr_check("subcluster" %in% colnames(o@meta.data), "the object has no subcluster column")
  subcl <- as.character(o$subcluster)
  old_nuc <- colnames(o) %in% sc_old$cell
  same <- subcl[old_nuc] == sc_old$subcluster[match(colnames(o)[old_nuc], sc_old$cell)]
  dr_check(all(!is.na(same) & same), sum(!same | is.na(same), na.rm = FALSE), " old nuclei carry a sub-cluster label that differs from the frozen labels")
  sc_src <- if ("subcluster_source" %in% colnames(o@meta.data)) as.character(o$subcluster_source) else ifelse(old_nuc, "old", NA)
}
names(subcl) <- colnames(o); names(sc_src) <- colnames(o)
md$subcluster <- unname(subcl[keep_cells])
write.csv(md, dr_out("per_cell_modules_all_celltypes.csv"), row.names = FALSE)                    # DR 1
# per animal x cell type means
mcols <- c(names(sets), "IEG", "nCount_RNA", "percent.mt")
agg <- aggregate(md[, mcols], by = list(Sample = md$Sample, Condition = md$Condition, celltype = md$celltype42), FUN = mean)
n <- aggregate(list(n_cells = rep(1, nrow(md))), by = list(Sample = md$Sample, Condition = md$Condition, celltype = md$celltype42), FUN = sum)
agg <- merge(agg, n)
for (z in intersect(DR$zero_animal, allowed)) {                                                    # DR 5
  have <- agg$Sample[agg$celltype == z]
  for (s in setdiff(ANIMALS12, have)) {
    r <- agg[1, ]; r[] <- NA; r$Sample <- s; r$Condition <- sub("_[0-9]+$", "", s); r$celltype <- z; r$n_cells <- 0
    agg <- rbind(agg, r); dr_log("zero-animal row:", z, s)
  }
}
miss <- setdiff(allowed, unique(agg$celltype))
dr_check(length(miss) == 0, "allowed types without nuclei: ", paste(miss, collapse = ","))
write.csv(agg, dr_out("per_animal_celltype_modules.csv"), row.names = FALSE)                      # DR 1
# ---- PN_L6_Htr2c sub-clusters (kept labels; the re-clustering of the old script is removed, DR 6) ----
pn_cells <- colnames(o)[o$celltype42 %in% "PN_L6_Htr2c" & !is.na(subcl)]
dr_log("PN_L6_Htr2c nuclei with a kept sub-cluster label:", length(pn_cells), "; without:", sum(o$celltype42 %in% "PN_L6_Htr2c" & is.na(subcl)))
if ("PN_L6_Htr2c" %in% allowed) {
  Xp <- GetAssayData(o, assay = "RNA", slot = "data")[, pn_cells, drop = FALSE]                     # DR 6, 7
  sc <- function(g) score_set(Xp, g)                                                               # DR 8
  markers <- list(NP = c("Tshz2","Nxph1","Slc17a8","Trhr","Cpne7","Nxph3"), ET_PT = c("Fezf2","Bcl11b","Crym","Fam84b","Pcp4","Npr3","Bhlhe22"), CT = c("Syt6","Foxp2","Tle4","Nxph4"), IT = c("Cux2","Satb2","Rorb","Lmo7"),
                  corticofugal_paper = c("Fezf2","Bcl11b","Crym","Pcp4","Foxp2","Bhlhe22","Slc30a3","Tle4","Hcn1"))
  pm <- data.frame(cell = pn_cells, subcluster = unname(subcl[pn_cells]), Sample = o$Sample[pn_cells], Condition = o$Condition[pn_cells])
  for (n in names(markers)) pm[[n]] <- sc(markers[[n]])
  for (g in unique(unlist(markers))) if (g %in% rownames(Xp)) pm[[paste0("g_", g)]] <- Xp[g, ]
  for (n in names(sets)) pm[[n]] <- sc(sets[[n]])
  pm$subcluster_source <- unname(sc_src[pn_cells])
  exp_sc <- unlist(rm_$PN_L6_Htr2c$subclusters)
  got_sc <- setNames(as.integer(table(factor(pm$subcluster, c("0", "1", "2", "3")))), paste0("sc", 0:3))
  dr_check(all(got_sc[names(exp_sc)] == exp_sc), "sub-cluster counts differ from the run manifest")
  write.csv(pm, dr_out("PN_L6_Htr2c_subclusters_markers_modules.csv"), row.names = FALSE)         # DR 1
  print(table(pm$subcluster, pm$Condition))
}
dr_session()
cat("done\n")
