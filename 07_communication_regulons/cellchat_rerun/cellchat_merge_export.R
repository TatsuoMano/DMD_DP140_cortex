#!/usr/bin/env Rscript
# Merge the three per-genotype CellChat objects and export the differential
# interaction matrices that Figure S10 C1-C6 draws. Run after all three
# cellchat_one_genotype.R jobs have finished.
suppressPackageStartupMessages({ library(CellChat) })
OUT_DIR <- paste0(Sys.getenv("DMD_SCI3_ROOT"), "/cellchat_rerun_2026-09-07")
NOTIFY  <- paste0(Sys.getenv("SERVER_HOME"), "/", "bin/notify_telegram.sh")
CONDS <- c("WT", "mdx23", "mdx52")

chats <- lapply(CONDS, function(c) readRDS(file.path(OUT_DIR, "objects", sprintf("cellchat_%s.rds", c))))
names(chats) <- CONDS
merged <- mergeCellChat(chats, add.names = CONDS)
saveRDS(merged, file.path(OUT_DIR, "objects", "cellchat_merged.rds"))

# net.diff = net(a) - net(b) for the contrast "a vs b".
for (ct in list(c("mdx23", "WT"), c("mdx52", "WT"), c("mdx52", "mdx23"))) {
  a <- ct[1]; b <- ct[2]
  for (measure in c("count", "weight")) {
    d <- chats[[a]]@net[[measure]] - chats[[b]]@net[[measure]]
    write.csv(d, file.path(OUT_DIR, "matrices", sprintf("diff_%s_vs_%s_%s.csv", a, b, measure)))
  }
}
try(system2(NOTIFY, shQuote("[DMD-research] CellChat rerun: merge + diff matrices written")), silent = TRUE)
cat("done\n")
