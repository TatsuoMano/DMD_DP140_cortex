#!/usr/bin/env Rscript
# L15: cluster markers of the display clusters (RERUN_PLAN.md 5-1 L15, 2-1; addendum 2 B5). Retargeted copy of section 1 of
# 04_mouse_processing/sci3_project/040_marker_identification.R (ncnp-linux project root; FindAllMarkers only.pos, min.pct 0.25,
# logfc.threshold 0.25, assay RNA). Stage 2 wave 2, 2026-10-21. The FeaturePlot sections (1 and 2) are not run.
# Used by: Supplementary Data 4, cluster-markers sheet only.
#
# Changes from 040 (marked "# DR"):
#   - object: DR_OBJ (the analysis object, step table object = analysis) instead of R_output/seurat_object_afterQC.rds
#   - groups: Idents set explicitly to display_cluster (A<new_cluster> for the six design-A types, the old 42-cluster number
#     for the 14 design-B types). The analysis object's default Idents are cell_type, so they are never relied on.
#     The 14-type nuclei whose old cluster is NA (the reinstated nuclei without a consistent transferred cluster; 40 in
#     main) are left out of this table only (B5); they stay in every other analysis. Their number is written out.
#   - per-type scope (2-1, C06-02): only nuclei with cell_type in DR_ALLOWED_TYPES are grouped and tested; the excluded
#     types and their nuclei are written out (none in main at the time of writing: all 20 types usable)
#   - replay: the old object has no display_cluster; the groups are seurat_clusters (the old 42 clusters). To reproduce the
#     2025-10-15 table (R_output/Plots/ClusterMarkers/cluster_marker_table.csv), run with DR_OBJ = the old afterQC object
#     (84,157 nuclei, read only), as 040 did.
#   - the marker search is the loop that FindAllMarkers (Seurat 4.3.0.1) runs, written out so that a subset of groups can
#     be tested (test hook DR_L15_TEST_GROUPS, replay only): per group FindMarkers(ident.1 = group, ident.2 = NULL,
#     only.pos, min.pct 0.25, logfc.threshold 0.25, assay RNA), rows ordered by p_val then -avg_log2FC, rows with
#     p_val >= 0.01 dropped (FindAllMarkers return.thresh), columns cluster and gene added, positive avg_log2FC kept. Groups
#     in the factor level order, as FindAllMarkers (numeric old clusters, then A<n>). The parallel workers (future multicore, DR_WORKERS) split genes inside
#     FindMarkers; the result does not depend on their number.
#   - fold change (integration 2026-10-21): mean.fxn = the LogNormalize mean (log2 of the mean of expm1 + 1), passed
#     explicitly and checked per group, as cellwise/_common.R run_fm (fix of 2026-10-21); the 06 objects have no
#     NormalizeData record, so Seurat's default would shrink avg_log2FC and change the logfc.threshold filter
#   - errors (audit wave-2 review F04, 2026-10-21): a FindMarkers error in any group stops the step (no NULL substitution, so
#     a failed group can never pass as "0 markers"). A genuine zero is recorded per group in L15_group_status.tsv: Seurat
#     4.3.0.1 returns an empty table with a warning when no feature passes min.pct or logfc.threshold ("zero: no feature
#     passed ..."), and a group whose rows all have p_val >= 0.01 is "zero: none below return.thresh 0.01"; neither is a
#     failure. L15_summary.json records groups_failed (always 0 when the step completes) and the counts by status.
#   - all groups zero (audit recheck R02, 2026-10-22): when no group has a marker, cluster_marker_table.csv is written with the
#     marker columns and no row (never a missing file or an error); the step checks that the table has exactly the marker
#     columns and that its rows equal the sum of the per-group markers in L15_group_status.tsv (the driver and M00 again)
#   - output to DR_STEP_OUT: cluster_marker_table.csv (old columns + cluster_gene), L15_groups.tsv (per group: nuclei,
#     design, cell-type composition), L15_group_status.tsv, L15_summary.json
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
suppressPackageStartupMessages({ library(Seurat); library(future) })

dr_check(DR$mode %in% c("main", "replay"), "L15 runs for main and replay only; mode is ", DR$mode)
TEST_GROUPS <- dr_split(Sys.getenv("DR_L15_TEST_GROUPS"))
dr_check(length(TEST_GROUPS) == 0 || DR$mode == "replay", "DR_L15_TEST_GROUPS is a replay-only test hook")
dr_check(length(TEST_GROUPS) == 0 || Sys.getenv("DR_DRIVER_RUN") != "1", "DR_L15_TEST_GROUPS is refused in a driver run (F03)")
workers <- as.integer(Sys.getenv("DR_WORKERS", "1")); if (is.na(workers) || workers < 1) workers <- 1L
dr_check(workers <= 8, "DR_WORKERS above 8")

o <- dr_read_obj(DR$obj)
md <- o@meta.data
if (DR$mode == "replay" && !DR$ct_col %in% colnames(md)) {
  # the afterQC object (2025-10-15) predates the cell-type labels: map its clusters with the frozen Cluster2Celltype table
  c2c <- read.csv(dr_env("DR_C2C"), stringsAsFactors = FALSE)
  map <- setNames(as.character(c2c[[2]]), as.character(c2c[[1]]))
  md[[DR$ct_col]] <- unname(map[as.character(md$seurat_clusters)])
  o@meta.data[[DR$ct_col]] <- md[[DR$ct_col]]
  dr_log("replay: cell_type taken from the frozen Cluster2Celltype table (", dr_env("DR_C2C"), ")")
}
ct <- dr_celltype(o)
dr_check(!anyNA(ct), "the L15 object holds NA in ", DR$ct_col, " (it must be the analysis object)")
allowed <- dr_allowed_types()
if (DR$mode == "main") {
  rm_ <- dr_run_manifest()
  dr_check(ncol(o) == rm_$nuclei$analysis_total, "object holds ", ncol(o), " nuclei, the run manifest says ", rm_$nuclei$analysis_total)
  dr_check("display_cluster" %in% colnames(md), "display_cluster is missing (2-1)")
  grp <- as.character(md$display_cluster)
} else {
  grp <- as.character(md$seurat_clusters)
  dr_log("replay: groups = seurat_clusters;", ncol(o), "nuclei; active ident equals seurat_clusters:",
         identical(as.character(Idents(o)), grp))
}
in_type <- ct %in% allowed
na_grp <- in_type & is.na(grp)
keep <- in_type & !is.na(grp)
dr_log("nuclei:", ncol(o), "| in allowed types:", sum(in_type), "| left out (group NA, B5):", sum(na_grp), "| tested:", sum(keep))
if (DR$mode == "main") {
  # B5: the NA groups must be 14-type nuclei (design B) only
  dr_check(all(md$design[na_grp] %in% "B"), "nuclei with display_cluster NA outside the design-B types")
}
excluded_types <- sort(setdiff(unique(ct), allowed))
o <- subset(o, cells = colnames(o)[keep])
grp <- grp[keep]; ct_k <- ct[keep]
# group order: FindAllMarkers (Seurat 4.3.0.1) loops over sort(unique(Idents)), i.e. the factor level order; the 2025 table
# follows the numeric order of seurat_clusters (0, 1, 2, ..., 41). Levels here: old-cluster numbers in numeric order, then
# the design-A groups A<n> in numeric order of n (replay check 2026-10-21: character order put cluster 10 after 1).
u <- unique(grp); isA <- startsWith(u, "A")
lev <- c(u[!isA][order(as.numeric(u[!isA]))], u[isA][order(as.numeric(sub("^A", "", u[isA])))])
dr_check(!anyNA(suppressWarnings(as.numeric(sub("^A", "", lev)))), "group labels are not numbers or A<number>")
Idents(o) <- factor(grp, levels = lev)
groups_all <- levels(Idents(o))
groups <- if (length(TEST_GROUPS)) { dr_check(all(TEST_GROUPS %in% groups_all), "test groups not in the data"); groups_all[groups_all %in% TEST_GROUPS] } else groups_all
dr_log(length(groups_all), "groups;", length(groups), "tested", if (length(TEST_GROUPS)) "(TEST HOOK: subset of groups; replay only)" else "")

comp <- as.data.frame.matrix(table(group = grp, cell_type = ct_k))
gtab <- data.frame(group = rownames(comp), n_nuclei = rowSums(comp),
                   majority_cell_type = colnames(comp)[max.col(comp, ties.method = "first")],
                   majority_fraction = apply(comp, 1, max) / rowSums(comp),
                   cell_types = apply(comp, 1, function(r) paste(sprintf("%s:%d", names(r)[r > 0], r[r > 0]), collapse = ";")),
                   design = if (DR$mode == "main") ifelse(startsWith(rownames(comp), "A"), "A", "B") else "old", stringsAsFactors = FALSE)
gtab <- gtab[match(groups_all, gtab$group), ]
dr_write_tsv(gtab, "L15_groups.tsv")

# DR (integration 2026-10-21): the LogNormalize fold-change mean is passed explicitly, as cellwise/_common.R run_fm does since
# the fold-change fix of 2026-10-21. Seurat 4.3 FindMarkers takes the mean from the NormalizeData command record; the
# stage-1 and 06 objects carry none, so the default would average log values, shrink avg_log2FC and so change which genes
# pass logfc.threshold 0.25. The old afterQC object carries the record, so the replay is unchanged. Every group is checked
# against a direct computation (stops above 1e-8).
LOGNORM_MEAN_FXN <- function(x) log(x = Matrix::rowMeans(x = expm1(x = x)) + 1, base = 2)
check_fc_group <- function(o, g, k, n = 25) {
  if (is.null(g) || nrow(g) == 0) return(invisible(0))
  gg <- head(rownames(g)[order(-abs(g$avg_log2FC))], n)
  m <- GetAssayData(o, assay = "RNA", slot = "data")[gg, , drop = FALSE]
  in1 <- as.character(Idents(o)) == k
  man <- LOGNORM_MEAN_FXN(m[, in1, drop = FALSE]) - LOGNORM_MEAN_FXN(m[, !in1, drop = FALSE])
  dev <- max(abs(man - g[gg, "avg_log2FC"]))
  if (!is.finite(dev) || dev > 1e-8) stop("group ", k, ": avg_log2FC differs from the LogNormalize fold change (max ", dev, ")")
  invisible(dev)
}
options(future.globals.maxSize = 64 * 1024^3)
if (workers > 1) plan(multicore, workers = workers) else plan(sequential)
t0 <- Sys.time(); res <- list(); gstat <- list()
for (k in groups) {
  tk <- Sys.time(); warns <- character(0)
  # DR (F04, 2026-10-21): no tryCatch. An error stops the step (the driver writes no ok row); warnings are kept to tell a
  # genuine zero (Seurat's "No features pass ...; returning empty data.frame") from a group with markers
  g <- withCallingHandlers(
    FindMarkers(o, assay = "RNA", ident.1 = k, ident.2 = NULL, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE,
                mean.fxn = LOGNORM_MEAN_FXN),   # DR (integration 2026-10-21)
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  dr_check(is.data.frame(g), "group ", k, ": FindMarkers returned ", class(g)[1], ", not a data frame")
  check_fc_group(o, g, k)   # DR (integration 2026-10-21): a fold-change mismatch stops the step
  n_raw <- nrow(g); n_kept <- 0L
  if (n_raw > 0) {
    g <- g[order(g$p_val, -g[, 2]), ]
    g <- subset(g, subset = p_val < 0.01)
    n_kept <- nrow(g)
    if (n_kept > 0) { g$cluster <- k; g$gene <- rownames(g); res[[k]] <- g }
  }
  nopass <- grep("^No features pass", warns, value = TRUE)
  status <- if (n_kept > 0) "markers" else if (n_raw == 0) paste0("zero: ", if (length(nopass)) sub("; returning empty data.frame", "", nopass[1]) else "empty result")
            else "zero: none below return.thresh 0.01"
  gstat[[k]] <- data.frame(group = k, status = status, markers = n_kept, rows_before_return_thresh = n_raw,
                           warnings = paste(unique(warns), collapse = " | "), seconds = round(as.numeric(difftime(Sys.time(), tk, units = "secs")), 1))
  dr_log("group", k, ":", n_kept, "markers (", status, "),", gstat[[k]]$seconds, "s")
}
gst <- do.call(rbind, unname(gstat))
dr_check(identical(as.character(gst$group), groups), "group status table does not cover every tested group")
dr_write_tsv(gst, "L15_group_status.tsv")
plan(sequential)
# DR (R02, 2026-10-22): the FindMarkers columns (Seurat 4.3.0.1, only.pos, one ident) plus cluster and gene; with no marker
# in any group the table is these columns with no row
MARKER_COLS <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene")
all.markers <- if (length(res)) do.call(rbind, unname(res)) else
  data.frame(p_val = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0), pct.2 = numeric(0), p_val_adj = numeric(0),
             cluster = character(0), gene = character(0), stringsAsFactors = FALSE)
dr_check(identical(colnames(all.markers), MARKER_COLS), "marker table columns ", paste(colnames(all.markers), collapse = ","))
all.markers <- all.markers[all.markers$avg_log2FC > 0, , drop = FALSE]
all.markers$cluster_gene <- if (nrow(all.markers)) paste0(all.markers$cluster, "_", all.markers$gene) else character(0)   # paste0 of empty vectors gives "_"
dr_check(nrow(all.markers) == sum(gst$markers), "marker table rows ", nrow(all.markers), " differ from the group status sum ", sum(gst$markers))
dr_write_csv(all.markers, "cluster_marker_table.csv")
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
dr_write_json(list(step = "L15", variant = DR$variant, mode = DR$mode, object = list(path = DR$obj, md5 = dr_md5(DR$obj), nuclei = length(keep)),
                   seurat = as.character(packageVersion("Seurat")), workers = workers,
                   groups_total = length(groups_all), groups_tested = length(groups), test_hook_groups = TEST_GROUPS,
                   groups_failed = 0L, groups_with_markers = sum(gst$status == "markers"),
                   groups_zero_markers = sum(startsWith(gst$status, "zero")),
                   nuclei_tested = sum(keep), nuclei_left_out_group_na = sum(na_grp), excluded_types = excluded_types,
                   nuclei_excluded_types = sum(!in_type), allowed_types = allowed, markers = nrow(all.markers), seconds = secs,
                   settings = list(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, assay = "RNA", return.thresh = 0.01,
                                   mean.fxn = "LogNormalize mean, explicit (integration 2026-10-21)")),
              "L15_summary.json")
dr_session()
dr_log("L15 COMPLETE:", nrow(all.markers), "markers in", length(groups), "groups,", round(secs / 60, 1), "min")
