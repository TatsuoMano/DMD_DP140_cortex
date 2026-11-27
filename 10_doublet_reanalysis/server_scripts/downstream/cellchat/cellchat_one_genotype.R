#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Build ONE genotype's CellChat object and save it.  Usage: Rscript this.R <WT|mdx23|mdx52>
#
# Split out of cellchat_rerun_export.R so the three genotypes run as three
# concurrent processes. CellChat's computeCommunProb calls future_sapply once per
# ligand-receptor pair, which parallelises the 100 permutations of that pair and
# nothing else, so a single run leaves this 128-core machine at a load of about 2
# whatever the worker count. Running the genotypes side by side is where the
# speed-up actually is. The backend does not affect the result: future_sapply
# runs under future.seed, whose L'Ecuyer-CMRG streams are per element.
#
# Why the rerun exists at all: the 2025-10 run saved no CellChat objects, so the
# 20 x 20 matrices behind Figure S10 C1-C6 could not be recovered and the panels
# could not be re-rendered. This script saves them.
# ---------------------------------------------------------------------------
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-1 L10, 2-1): retargeted copy of the ncnp-linux
# original ${DMD_SCI3_ROOT}/cellchat_rerun_2026-09-07/cellchat_one_genotype.R (md5 a39f444b392f5e7efd99d69a2c310f0a,
# kept in downstream/_orig/cellchat/ for the diff; same as the code-release copy apart from the three path lines).
# run_downstream.sh calls it once per genotype, one after another (step L10), with the step environment. Edits, each marked
# "# DR" below:
#   1. object: DR_OBJ (the analysis object: analysis_eligible nuclei, NA in cell_type refused) instead of R_output/;
#      outputs under DR_STEP_OUT (objects/, matrices/, tables/) through dr_out(), which never overwrites
#   2. groups: the CellChat levels are the permission list DR_ALLOWED_TYPES (sorted), never the types found in the data
#      (2-1, audit C06-02). Nuclei whose cell type is not in the list (main: types that are pending or unevaluated, listed
#      in DR_EXCLUDED_TYPES) are left out of the object before the fit, so an excluded type is neither a sender nor a
#      receiver and has no row or column in any matrix; nothing is filled with zeros. In replay the list is the old 20
#      types, which equals sort(unique(cell_type)) of the old object (checked), so the fit is the 2026-09-07 one.
#      The target of the receiver analysis, PN_L6_Htr2c, must be in the list, else the step stops.
#   3. L10_types_<genotype>.tsv: every type of the permission list and of the old 20 with its status (included,
#      excluded, not in the analysis object) and its nuclei in this genotype; cellchat_merge_export.R joins the three
#   4. workers: future multicore with DR_WORKERS (8 = the step's threads; BLAS threads 1). The old run used 8 workers
#      per genotype; the result does not depend on the worker count (future.seed streams are per element)
#   5. notify() only logs: run_downstream.sh sends the start and end of each genotype and the 30-minute progress
#   6. sessionInfo file name keeps the genotype (sessionInfo_<genotype>.txt), as before
# CellChat calls, seed (set.seed(1), computeCommunProb seed.use = 1L), CellChatDB.mouse and min.cells = 10 are unchanged.
source(file.path(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))), "_dr_env.R"))  # DR
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(future) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: cellchat_one_genotype.R <WT|mdx23|mdx52>")
COND <- args[1]
dr_check(COND %in% GENOTYPES3, "genotype must be one of ", paste(GENOTYPES3, collapse = ", "), ", not ", COND)   # DR

IN_RDS  <- DR$obj                                                                                       # DR 1
OUT_DIR <- DR$out                                                                                       # DR 1
dr_check(DR$role == "analysis", "L10 reads the analysis object (DR_OBJ_ROLE analysis), not ", DR$role)  # DR 1
TARGET <- HTR2C
LEVELS <- sort(dr_allowed_types())                                                                       # DR 2
dr_check(TARGET %in% LEVELS, "the receiver ", TARGET, " is not in DR_ALLOWED_TYPES; L10 cannot run")    # DR 2
WORKERS <- as.integer(dr_env("DR_WORKERS", FALSE, "8"))                                                  # DR 4
dr_check(!is.na(WORKERS) && WORKERS >= 1 && WORKERS <= 8, "DR_WORKERS must be 1-8")

notify <- function(msg) dr_log("notify (sent by run_downstream.sh, not here):", msg)                   # DR 5

set.seed(1)
options(future.globals.maxSize = 32 * 1024^3)
future::plan("multicore", workers = WORKERS)                                                            # DR 4

notify(sprintf("[DMD-research] CellChat rerun: %s started", COND))
t0 <- Sys.time()

seu <- dr_read_obj(IN_RDS)                                                                               # DR 1
dr_assert_no_na_types(seu, "the analysis object")                                                       # DR 1
ct_all <- dr_celltype(seu)
if (DR$mode == "replay")                                                                                 # DR 2
  dr_check(identical(LEVELS, sort(unique(ct_all))), "replay: the permission list differs from the 20 types of the old object")
keep <- ct_all %in% LEVELS                                                                               # DR 2
dr_log("nuclei of the permission list:", sum(keep), "of", length(keep), "; left out (types not in the list):",
       if (any(!keep)) paste(names(table(ct_all[!keep])), table(ct_all[!keep]), sep = "=", collapse = ",") else "none")
if (!all(keep)) seu <- seu[, keep]                                                                       # DR 2 (no-op in replay)
stopifnot(COND %in% unique(as.character(seu$Condition)))
sub <- subset(seu, subset = Condition == COND)
# A cell type present in one genotype but not another would give matrices of
# different dimension and silently misalign the contrasts; hold the full level set.
sub$cell_type <- factor(as.character(sub$cell_type), levels = LEVELS)
rm(seu); gc()
cat(COND, "cells:", ncol(sub), "\n")

# DR 3: the types of this fit and the ones left out (never zero-filled)
n_g <- table(factor(as.character(sub$cell_type), levels = LEVELS))
all_types <- sort(unique(c(OLD20_TYPES, LEVELS, DR$excluded)))
types_tab <- data.frame(genotype = COND, cell_type = all_types,
                        status = ifelse(all_types %in% LEVELS, "included (sender and receiver)",
                                 ifelse(all_types %in% DR$excluded, "excluded (DR_EXCLUDED_TYPES; not filled with zeros)",
                                        "not in the permission list")),
                        n_nuclei = ifelse(all_types %in% LEVELS, as.integer(n_g[all_types]), NA_integer_),
                        is_target = all_types == TARGET, stringsAsFactors = FALSE)
dr_check(n_g[[TARGET]] > 0, "no ", TARGET, " nucleus in ", COND)
dr_write_tsv(types_tab, sprintf("L10_types_%s.tsv", COND))

chat <- createCellChat(sub, group.by = "cell_type")
chat@DB <- CellChatDB.mouse
chat <- subsetData(chat)
chat <- identifyOverExpressedGenes(chat)
chat <- identifyOverExpressedInteractions(chat)
cat("LR pairs to score:", nrow(chat@LR$LRsig), "\n")
chat <- computeCommunProb(chat)                  # seed.use = 1L by default
chat <- filterCommunication(chat, min.cells = 10)
chat <- computeCommunProbPathway(chat)
chat <- aggregateNet(chat)
chat <- netAnalysis_computeCentrality(chat)
dr_check(identical(levels(chat@idents), LEVELS), "CellChat idents differ from the permission list")    # DR 2

saveRDS(chat, dr_out(file.path("objects", sprintf("cellchat_%s.rds", COND))))                           # DR 1
for (measure in c("count", "weight"))
  write.csv(chat@net[[measure]], dr_out(file.path("matrices", sprintf("net_%s_%s.csv", COND, measure))))   # DR 1
write.csv(data.frame(cell_type = names(table(chat@idents)), n_cells = as.numeric(table(chat@idents))),
          dr_out(file.path("matrices", sprintf("groupsize_%s.csv", COND))), row.names = FALSE)          # DR 1
df <- subsetCommunication(chat); df$dataset <- COND
write.csv(df, dr_out(file.path("tables", sprintf("communication_%s.csv", COND))), row.names = FALSE)   # DR 1
writeLines(capture.output(sessionInfo()), dr_out(sprintf("sessionInfo_%s.txt", COND)))                 # DR 6

notify(sprintf("[DMD-research] CellChat rerun: %s COMPLETE (%.0f min)", COND,
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("done\n")
