# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-1 L11, 6 N4): retargeted copy of code release
# 07_communication_regulons/results_inventory_F6_SCENIC/F6_limma_dp140.R (md5 e037aa110b1578c6f07ba2c48849fe7e, copy in
# downstream/_orig/scenic/), the Fig. 7 test: limma lmFit + eBayes on the per-animal mean AUCell, mdx23 vs mdx52 (4 vs 4
# animals), coefficient = mdx23 - mdx52. Edits, each marked "# DR":
#   1. input: DR_STEP_OUT/F6C_per_mouse_AUC.csv (written by L11_scenic_aucell.sh) instead of /tmp/F6C_per_mouse_AUC.csv
#   2. output: DR_STEP_OUT/F6_limma_dp140_regulon_stats.csv (the name C1 item 7 and M00 expect; dr_out(), no overwrite)
#      instead of /tmp/F6_limma_dp140_out.csv; columns regulon, logFC, t, P.Value, adj.P.Val as before
#   3. checks: 192 regulons, four animals in each of mdx23 and mdx52, finite values (a missing animal stops the step)
# The model, the coefficient and the printed lines are unchanged.
source(file.path(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))), "_dr_env.R"))  # DR
suppressMessages(library(limma))
auc <- read.csv(file.path(DR$out, "F6C_per_mouse_AUC.csv"), check.names=FALSE)                           # DR 1
regs <- setdiff(colnames(auc), c("Sample","Condition"))
sub <- auc[auc$Condition %in% c("mdx23","mdx52"),]
dr_check(length(regs) == 192 && all(grepl("\\(\\+\\)$", regs)), "F6C_per_mouse_AUC.csv must hold 192 regulons")   # DR 3
dr_check(identical(sort(sub$Sample), sort(c(paste0("mdx23_", 1:4), paste0("mdx52_", 1:4)))), "the eight mdx23 and mdx52 animals are not all present")  # DR 3
dr_check(all(is.finite(as.matrix(sub[, regs]))), "non-finite per-animal AUCell")                         # DR 3
grp <- factor(sub$Condition, levels=c("mdx52","mdx23"))   # coef2 = mdx23 - mdx52
mat <- t(as.matrix(sub[,regs])); colnames(mat) <- sub$Sample
fit <- eBayes(lmFit(mat, model.matrix(~grp)))
tt <- topTable(fit, coef=2, number=Inf, sort.by="none"); tt$regulon <- rownames(tt)
sig <- tt[tt$P.Value < 0.05,]
cat("limma prior.df(d0):", round(fit$df.prior,2), " s0^2:", format(fit$s2.prior,digits=3), "\n")
cat("N candidate (p<0.05):", nrow(sig), "\n")
cat("regulons:", paste(sort(sub("\\(\\+\\)","",sig$regulon)), collapse=", "), "\n")
for(tf in c("Zfp148(+)","Hivep2(+)","Klf7(+)","Thra(+)","Elk3(+)","Hdac2(+)")){
  r <- tt[tt$regulon==tf,]
  cat(sprintf("  %-11s logFC=%+.4f t=%+.2f P=%.4f adjP=%.3f\n", sub("\\(\\+\\)","",tf), r$logFC, r$t, r$P.Value, r$adj.P.Val))}
write.csv(tt[,c("regulon","logFC","t","P.Value","adj.P.Val")], dr_out("F6_limma_dp140_regulon_stats.csv"), row.names=FALSE)   # DR 2
