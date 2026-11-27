# Short-read per-nucleus QC of FCtx1 and FCtx2 from the annotated Seurat object (ncnp-trx40).
suppressMessages(library(Seurat))
o <- readRDS(paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/short-read/output/033_seurat_obj_annotated.obj"))
md <- o@meta.data; md$cell <- rownames(md)
if (!"sample" %in% colnames(md)) md$sample <- sub(".*-", "", md$cell)
if (!"orig.ident" %in% colnames(md)) md$orig.ident <- md$sample
print(table(md$orig.ident))
keep <- intersect(c("cell","orig.ident","sample","nCount_RNA","nFeature_RNA","percent.mt","percent.mt.","percent.ribo","percent.rb","celltype","cell_type","seurat_clusters"), colnames(md))
write.csv(md[, keep], paste0(Sys.getenv("ISOFORM_BRAIN_TRX_ROOT"), "/depth_stats/fctx_shortread_percell_qc.csv"), row.names = FALSE)
cat("written\n")
