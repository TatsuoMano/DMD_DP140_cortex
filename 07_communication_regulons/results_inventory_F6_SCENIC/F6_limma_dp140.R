suppressMessages(library(limma))
auc <- read.csv("/tmp/F6C_per_mouse_AUC.csv", check.names=FALSE)
regs <- setdiff(colnames(auc), c("Sample","Condition"))
sub <- auc[auc$Condition %in% c("mdx23","mdx52"),]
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
write.csv(tt[,c("regulon","logFC","t","P.Value","adj.P.Val")], "/tmp/F6_limma_dp140_out.csv", row.names=FALSE)
