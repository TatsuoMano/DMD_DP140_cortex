#!/usr/bin/env Rscript
# L11_seed_sweep_limma.R <sweep folder>: the Fig. 7 limma (as downstream/scenic/F6_limma_dp140.R: per-animal mean AUCell,
# mdx23 vs mdx52, coefficient mdx23 - mdx52, lmFit + eBayes) on every seed<N>/F6C_per_mouse_AUC.csv of the AUCell seed sweep
# of the replay loom (wave2/L11_seed_sweep_replay.sh). Writes seed<N>/F6_limma_dp140_regulon_stats.csv and
# seed_sweep_limma_long.tsv (seed, regulon, logFC, t, P.Value, adj.P.Val). Record only, not a plan step.
suppressMessages(library(limma))
d <- commandArgs(TRUE)[1]
stopifnot(dir.exists(d))
res <- list()
for (sd in sort(list.files(d, pattern = "^seed[0-9]+$"))) {
  auc <- read.csv(file.path(d, sd, "F6C_per_mouse_AUC.csv"), check.names = FALSE)
  regs <- setdiff(colnames(auc), c("Sample", "Condition")); stopifnot(length(regs) == 192)
  sub <- auc[auc$Condition %in% c("mdx23", "mdx52"), ]; stopifnot(nrow(sub) == 8)
  grp <- factor(sub$Condition, levels = c("mdx52", "mdx23"))
  mat <- t(as.matrix(sub[, regs])); colnames(mat) <- sub$Sample
  fit <- eBayes(lmFit(mat, model.matrix(~grp)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none"); tt$regulon <- rownames(tt)
  f <- file.path(d, sd, "F6_limma_dp140_regulon_stats.csv"); stopifnot(!file.exists(f))
  write.csv(tt[, c("regulon", "logFC", "t", "P.Value", "adj.P.Val")], f, row.names = FALSE)
  res[[sd]] <- data.frame(seed = sub("seed", "", sd), tt[, c("regulon", "logFC", "t", "P.Value", "adj.P.Val")], d0 = fit$df.prior)
  cat(sd, "d0", round(fit$df.prior, 2), "nominal", sum(tt$P.Value < 0.05), "\n")
}
long <- do.call(rbind, res)
f <- file.path(d, "seed_sweep_limma_long.tsv"); stopifnot(!file.exists(f))
write.table(long, f, sep = "\t", quote = FALSE, row.names = FALSE)
