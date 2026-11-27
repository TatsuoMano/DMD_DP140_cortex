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
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(future) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: cellchat_one_genotype.R <WT|mdx23|mdx52>")
COND <- args[1]

IN_RDS  <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/R_output/seurat_object_withCelltype.rds")
OUT_DIR <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/cellchat_rerun_2026-09-07")
NOTIFY  <- paste0(Sys.getenv("SERVER_HOME"), "/", "bin/notify_telegram.sh")
for (d in c("objects", "matrices", "tables")) dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)

notify <- function(msg) { cat("[notify]", msg, "\n")
  try(system2(NOTIFY, shQuote(msg), stdout = NULL, stderr = NULL), silent = TRUE) }

set.seed(1)
options(future.globals.maxSize = 32 * 1024^3)
future::plan("multicore", workers = 8)

notify(sprintf("[DMD-research] CellChat rerun: %s started", COND))
t0 <- Sys.time()

seu <- readRDS(IN_RDS)
LEVELS <- sort(unique(as.character(seu$cell_type)))
stopifnot(COND %in% unique(as.character(seu$Condition)))
sub <- subset(seu, subset = Condition == COND)
# A cell type present in one genotype but not another would give matrices of
# different dimension and silently misalign the contrasts; hold the full level set.
sub$cell_type <- factor(as.character(sub$cell_type), levels = LEVELS)
rm(seu); gc()
cat(COND, "cells:", ncol(sub), "\n")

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

saveRDS(chat, file.path(OUT_DIR, "objects", sprintf("cellchat_%s.rds", COND)))
for (measure in c("count", "weight"))
  write.csv(chat@net[[measure]], file.path(OUT_DIR, "matrices", sprintf("net_%s_%s.csv", COND, measure)))
write.csv(data.frame(cell_type = names(table(chat@idents)), n_cells = as.numeric(table(chat@idents))),
          file.path(OUT_DIR, "matrices", sprintf("groupsize_%s.csv", COND)), row.names = FALSE)
df <- subsetCommunication(chat); df$dataset <- COND
write.csv(df, file.path(OUT_DIR, "tables", sprintf("communication_%s.csv", COND)), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, sprintf("sessionInfo_%s.txt", COND)))

notify(sprintf("[DMD-research] CellChat rerun: %s COMPLETE (%.0f min)", COND,
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("done\n")
