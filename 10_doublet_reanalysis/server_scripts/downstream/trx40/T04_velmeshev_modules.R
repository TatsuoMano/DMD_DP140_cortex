#!/usr/bin/env Rscript
# T04: module scores of the mouse gene sets in the Velmeshev 2019 L5/6 nuclei (stage 3, decision D3, 2026-10-22).
# Retargeted copy of part 3 ("Velmeshev L5/6 subset") of
#   04_mouse_processing/full_reaudit_L_panel_data/extract_panel_data.R (code release; ncnp-trx40
#   ~/projects/DMD-research/reaudit_2026-09-03/extract_panel_data.R, run 2026-09-04 07:36, log extract_panel_data.log),
# which wrote Analysis/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv (md5 3f891df5...) with the six
# old sets CW_Down113, CW_Up23, PB_Down31, PB_step17, PB_top12_by_padj and PB_Up19. Read by M07h (S13B donor test) and M08e
# (G6 donor tests: Supplementary Fig. 13b, Supplementary Data 6 "Modules per donor"). Parts 1 and 2 of the original (human
# FCtx UMAP, mouse UMAP) are not repeated here (the FCtx part is human only; the mouse UMAP is L01).
# Runs with /usr/bin/Rscript on ncnp-trx40 (R 4.5.2, Seurat 5.3.1, SeuratObject 5.2.0, Matrix 1.7.4), as T01.
#
# The computation is the original's, unchanged: the Velmeshev L5/6 object (output001_subset_L56_obj_clustered.obj, md5
# pinned), RNA assay, data layer; each set is read with readLines and upper-cased (toupper of the mouse symbol, NOT the MGI
# strict 1:1 map; G6 audits the mapping locally); score = Matrix::colMeans over the upper-cased genes found in the rownames,
# in the order of the set file; HTR2C = the data value of HTR2C; the object's meta.data plus cell, the set columns and HTR2C,
# written with write.csv(row.names = FALSE).
#
# Changes (marked "# DR"):
#   - sets: the L06 gene-set files of the variant, relayed from ncnp-linux to $DR_STAGE1_DIR/L06_<variant>/ by
#     rerun/relay/T00s_relay_via_mac.sh (checked by T_inputs_check.py against the relay record, outputs.sha256 and the ok
#     rows of the ncnp-linux steps.tsv). The six frozen old sets are the L06 copies <old>_old.txt, each md5 pinned below
#     (= the files of reaudit_2026-09-03/genesets that the original read, = inputs_frozen/genesets_K_pb_modules)
#   - columns (RERUN_PLAN 3-2): replay writes the six old sets under their old names in the column order of the 2026-09-04
#     file (it must reproduce that file byte for byte); main writes the six new sets (CW_Down, CW_Up, PB_Down, PB_Up,
#     PB_step, PB_top12; L06 order) followed by the six old sets with the suffix _old. An empty new set (L06 status "not
#     scorable: empty set") is written as an NA column and marked in T04_set_status.tsv
#   - check of the old sets in every mode: the old sets scored here, written in the old column names and order, must give
#     the md5 of the 2026-09-04 file (replay: the output itself; main: velmeshev_L56_modules_old_format.csv). The original
#     output on ncnp-trx40 (reaudit_2026-09-03/panel_data/velmeshev_L56_modules.csv, md5 pinned) is read only to report
#     where the two differ if they ever do
#   - added outputs: T04_set_status.tsv (per set: kind, genes, genes present), T04_gene_presence.tsv (per set and gene: the
#     upper-cased symbol and whether it is a rowname of the object), velmeshev_L56_features.txt (the rownames of the object,
#     read by G6 for the strict-ortholog symbols), T04_summary.json, T04_inputs.json, sessionInfo_T04.txt
# Outputs (DR_STEP_OUT): velmeshev_L56_modules.csv, T04_set_status.tsv, T04_gene_presence.tsv, velmeshev_L56_features.txt,
# T04_summary.json, T04_inputs.json, sessionInfo_T04.txt; main also velmeshev_L56_modules_old_format.csv.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "..", "_dr_env.R"))
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
dr_check(DR$mode %in% c("main", "replay"), "T04 runs for main and replay only; mode is ", DR$mode)
T_HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))

VOBJ <- paste0(Sys.getenv("AUCELL_ROOT"), "/autism_Science_2019/output001_subset_L56_obj_clustered.obj")   # ${AUCELL_ROOT} of the package
VOBJ_MD5 <- "553b93ed891f928a2969ebc152f06959"
OLD_TABLE <- path.expand("~/projects/DMD-research/reaudit_2026-09-03/panel_data/velmeshev_L56_modules.csv")   # read only
OLD_TABLE_MD5 <- "3f891df53692f84f0d1ecb5b53fdb887"   # = Analysis/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv
# the six old sets in the column order of the 2026-09-04 file (list.files order on ncnp-trx40 then), md5 of the files read
OLD_SETS <- c(CW_Down113 = "786e5255b6394c215ae12df6c385a800", CW_Up23 = "4bffbd0e2f33a52ead86bb87a071cbeb",
              PB_Down31 = "f5bb8795288d56a0ff5080e128fe0b35", PB_step17 = "1f19d76c862f5c3fb6d5fbc20efd26d2",
              PB_top12_by_padj = "f08c1f054e351ad2390edf86301ebca3", PB_Up19 = "49534f3e359f6a84e2fe471e70296c0a")
NEW_SETS <- c("CW_Down", "CW_Up", "PB_Down", "PB_Up", "PB_step", "PB_top12")   # L06 order

# DR: derivation of the relayed L00 and L06 folders up to the approved 06 manifest and gate (main) or the frozen old object
# (replay); writes T04_inputs.json with the md5 of every file consumed
chk <- system2("python3", c(file.path(T_HERE, "T_inputs_check.py"), "--step", "T04", "--variant", DR$variant, "--mode", DR$mode,
                            "--inputs", DR$stage1_dir, "--steps", "L00,L06", "--out", file.path(DR$out, "T04_inputs.json"),
                            "--consumed", VOBJ, OLD_TABLE))
dr_check(identical(as.integer(chk), 0L), "T04 inputs do not derive from the approved inputs (T_inputs_check.py exit ", chk, ")")
if (!nzchar(DR$run_manifest) || !file.exists(DR$run_manifest)) DR$run_manifest <- file.path(DR$stage1_dir, paste0("L00_", DR$variant), "dr_manifest.json")
rm_ <- dr_run_manifest()
dr_check(dr_md5(VOBJ) == VOBJ_MD5, "the Velmeshev L5/6 object differs from the pinned md5: ", VOBJ)
dr_check(dr_md5(OLD_TABLE) == OLD_TABLE_MD5, "the 2026-09-04 Velmeshev module table on ncnp-trx40 differs from the pinned md5")

# ---- gene sets (DR)
inp <- file.path(DR$stage1_dir, paste0("L06_", DR$variant))
sz <- read.delim(file.path(inp, "L06_set_sizes.tsv"), stringsAsFactors = FALSE)
gfile <- function(n) file.path(inp, "genesets", paste0(n, ".txt"))
for (o in names(OLD_SETS)) dr_check(dr_md5(gfile(paste0(o, "_old"))) == OLD_SETS[[o]], "L06 copy of the old set ", o, " differs from the pinned md5")
want <- if (DR$mode == "replay") names(OLD_SETS) else c(NEW_SETS, paste0(names(OLD_SETS), "_old"))
src <- setNames(if (DR$mode == "replay") paste0(names(OLD_SETS), "_old") else want, want)   # column name -> L06 file
dr_check(setequal(sz$set, c(NEW_SETS, paste0(names(OLD_SETS), "_old"))), "L06_set_sizes.tsv does not list the 12 sets")
sets <- list(); kind <- c(); status <- c()
for (n in want) {
  f <- gfile(src[[n]]); dr_check(file.exists(f), "gene set not relayed: ", f)
  sets[[n]] <- toupper(readLines(f))                                                       # as the original
  r <- sz[sz$set == src[[n]], ]
  dr_check(nrow(r) == 1 && r$n_genes == length(sets[[n]][nzchar(sets[[n]])]), "L06_set_sizes.tsv and ", f, " differ")
  kind[n] <- r$kind; status[n] <- r$status
}

# ---- scoring (the original's code; part 3 of extract_panel_data.R)
cat("start", format(Sys.time()), "\n")
v <- readRDS(VOBJ)
cat("Velmeshev L56 cells", ncol(v), "meta:", paste(colnames(v@meta.data), collapse = ","), "\n")
print(table(v$seurat_clusters))
Xv <- GetAssayData(v, assay = "RNA", layer = "data")
present <- list()
sc <- function(g) { g <- intersect(g, rownames(Xv)); cat(length(g), "genes present\n"); Matrix::colMeans(Xv[g, , drop = FALSE]) }
dv <- v@meta.data; dv$cell <- rownames(dv)
for (n in names(sets)) {
  present[[n]] <- intersect(sets[[n]], rownames(Xv))
  if (length(present[[n]]) == 0) {                                                           # DR: an empty new set
    dr_check(DR$mode == "main" && n %in% NEW_SETS, "set ", n, " has no gene in the object (only an empty new set may)")
    cat(n, ": not scorable (", status[[n]], "); NA column\n"); dv[[n]] <- NA_real_
  } else dv[[n]] <- sc(sets[[n]])
}
dv$HTR2C <- if ("HTR2C" %in% rownames(Xv)) as.numeric(Xv["HTR2C", ]) else NA
f_main <- dr_write_csv(dv, "velmeshev_L56_modules.csv")                                      # DR: dr_write_csv = write.csv(row.names = FALSE)

# ---- the old sets in the old format must reproduce the 2026-09-04 file (DR)
if (DR$mode == "replay") {
  f_old <- f_main
} else {
  dold <- dv[, c(colnames(v@meta.data), "cell", paste0(names(OLD_SETS), "_old"), "HTR2C")]
  colnames(dold) <- c(colnames(v@meta.data), "cell", names(OLD_SETS), "HTR2C")
  f_old <- dr_write_csv(dold, "velmeshev_L56_modules_old_format.csv")
}
same_old <- identical(dr_md5(f_old), OLD_TABLE_MD5)
cmp <- list(identical_md5 = same_old)
if (!same_old) {   # where they differ (report only; the step fails below)
  a <- read.csv(f_old, stringsAsFactors = FALSE); b <- read.csv(OLD_TABLE, stringsAsFactors = FALSE)
  cmp$same_shape <- identical(dim(a), dim(b)) && identical(colnames(a), colnames(b))
  if (isTRUE(cmp$same_shape)) cmp$max_abs_diff <- setNames(lapply(names(OLD_SETS), function(s) max(abs(a[[s]] - b[[s]]))), names(OLD_SETS))
  print(cmp)
}

# ---- records (DR)
st <- data.frame(set = names(sets), kind = unname(kind[names(sets)]), source_file = paste0("L06_", DR$variant, "/genesets/", src[names(sets)], ".txt"),
                 n_genes = vapply(sets, function(g) sum(nzchar(g)), 0L), n_present = vapply(present, length, 0L),
                 status = ifelse(vapply(present, length, 0L) == 0, "not scorable: no gene present", "scored"), stringsAsFactors = FALSE)
dr_write_tsv(st, "T04_set_status.tsv")
gp <- do.call(rbind, lapply(names(sets), function(n) { g <- sets[[n]][nzchar(sets[[n]])]
  if (!length(g)) return(NULL)
  m <- readLines(gfile(src[[n]])); m <- m[nzchar(m)]
  data.frame(set = n, mouse_gene = m, uppercase = g, present_in_velmeshev = g %in% rownames(Xv), stringsAsFactors = FALSE) }))
dr_write_tsv(gp, "T04_gene_presence.tsv")
ff <- dr_out("velmeshev_L56_features.txt"); writeLines(rownames(Xv), ff)
h <- dv$HTR2C > 0
summ <- list(step = "T04", variant = DR$variant, mode = DR$mode, completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
             object = list(file = VOBJ, md5 = VOBJ_MD5, n_nuclei = ncol(v), n_features = nrow(Xv), n_HTR2C_positive = sum(h, na.rm = TRUE)),
             individuals = length(unique(v$individual)), donors_HTR2C_positive = as.list(table(unique(dv[which(h), c("individual", "diagnosis")])$diagnosis)),
             sets = lapply(setNames(names(sets), names(sets)), function(n) list(kind = kind[[n]], file = src[[n]], md5 = dr_md5(gfile(src[[n]])),
                                                                              n_genes = sum(nzchar(sets[[n]])), n_present = length(present[[n]]))),
             columns = colnames(dv), output = list(file = basename(f_main), md5 = dr_md5(f_main)),
             old_sets_check = c(list(file = basename(f_old), reference = OLD_TABLE, reference_md5 = OLD_TABLE_MD5), cmp),
             old_sets_reproduce_old_table = same_old,
             run_manifest_md5 = dr_md5(DR$run_manifest), inputs_record_md5 = dr_md5(file.path(DR$out, "T04_inputs.json")),
             versions = list(R = R.version.string, Seurat = as.character(packageVersion("Seurat")),
                             SeuratObject = as.character(packageVersion("SeuratObject")), Matrix = as.character(packageVersion("Matrix"))))
dr_write_json(summ, "T04_summary.json")
dr_session()
dr_check(same_old, "the old sets scored here do not reproduce the 2026-09-04 table (md5 ", dr_md5(f_old), " vs ", OLD_TABLE_MD5, ")")
cat("old sets reproduce the 2026-09-04 table byte for byte (md5 ", OLD_TABLE_MD5, ")\n", sep = "")
cat("done", format(Sys.time()), "\n")
