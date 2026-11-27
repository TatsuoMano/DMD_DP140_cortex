#!/usr/bin/env Rscript
# Merge the three per-genotype CellChat objects and export the differential
# interaction matrices that Figure S10 C1-C6 draws. Run after all three
# cellchat_one_genotype.R jobs have finished.
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-1 L10): retargeted copy of the ncnp-linux original
# ${DMD_SCI3_ROOT}/cellchat_rerun_2026-09-07/cellchat_merge_export.R (md5 53a7a9b887ba2ecdce7fb3a0c413289c,
# kept in downstream/_orig/cellchat/). Edits, each marked "# DR":
#   1. objects are read from, and every output written to, DR_STEP_OUT (dr_out(), never overwriting)
#   2. the three objects must have the same idents levels, equal to DR_ALLOWED_TYPES (sorted)
#   3. L10_types.tsv joins the three per-genotype type tables (included and excluded types, nuclei per genotype), and
#      L10_run.json records the permission list, the excluded types, the target, the CellChat version, the seed and the
#      md5 of every table and object of the step (the md5 of the object read is in the step log and in steps.tsv)
#   4. notify() only logs (run_downstream.sh notifies)
source(file.path(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))), "_dr_env.R"))  # DR
suppressPackageStartupMessages({ library(CellChat) })
OUT_DIR <- DR$out                                                                                       # DR 1
CONDS <- c("WT", "mdx23", "mdx52")
LEVELS <- sort(dr_allowed_types())                                                                       # DR 2

chats <- lapply(CONDS, function(c) readRDS(file.path(OUT_DIR, "objects", sprintf("cellchat_%s.rds", c))))
names(chats) <- CONDS
for (c in CONDS) dr_check(identical(levels(chats[[c]]@idents), LEVELS), "idents of ", c, " differ from DR_ALLOWED_TYPES")  # DR 2
merged <- mergeCellChat(chats, add.names = CONDS)
saveRDS(merged, dr_out(file.path("objects", "cellchat_merged.rds")))                                    # DR 1

# net.diff = net(a) - net(b) for the contrast "a vs b".
for (ct in list(c("mdx23", "WT"), c("mdx52", "WT"), c("mdx52", "mdx23"))) {
  a <- ct[1]; b <- ct[2]
  for (measure in c("count", "weight")) {
    d <- chats[[a]]@net[[measure]] - chats[[b]]@net[[measure]]
    write.csv(d, dr_out(file.path("matrices", sprintf("diff_%s_vs_%s_%s.csv", a, b, measure))))       # DR 1
  }
}
# DR 3: type table of the step and the run record
tt <- do.call(rbind, lapply(CONDS, function(c) read.delim(file.path(OUT_DIR, sprintf("L10_types_%s.tsv", c)), stringsAsFactors = FALSE)))
w <- reshape(tt[, c("genotype", "cell_type", "status", "n_nuclei", "is_target")], idvar = c("cell_type", "status", "is_target"),
             timevar = "genotype", direction = "wide")
names(w) <- sub("^n_nuclei\\.", "n_nuclei_", names(w))
dr_write_tsv(w[order(w$cell_type), ], "L10_types.tsv")
files <- list.files(OUT_DIR, recursive = TRUE, pattern = "\\.(csv|rds|tsv)$")
dr_write_json(list(step = DR$step, mode = DR$mode, variant = DR$variant, object = DR$obj, target = HTR2C,
                   allowed_cell_types = LEVELS, excluded_cell_types = DR$excluded, zero_animal_types = DR$zero_animal,
                   excluded_rule = "types outside DR_ALLOWED_TYPES are left out of the fit; no row, column or zero is written for them",
                   cellchat_version = as.character(packageVersion("CellChat")), seed = "set.seed(1); computeCommunProb seed.use = 1L",
                   min_cells = 10, db = "CellChatDB.mouse (full)",
                   n_interactions = as.list(sapply(CONDS, function(c) nrow(subsetCommunication(chats[[c]])))),
                   md5 = as.list(setNames(unname(tools::md5sum(file.path(OUT_DIR, files))), files))), "L10_run.json")
dr_log("notify (sent by run_downstream.sh, not here): CellChat merge + diff matrices written")       # DR 4
cat("done\n")
