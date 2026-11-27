# Recovered on 2026-09-29 from the local command log of 2026-04-28 (record of 2026-04-28 14:40:16 JST).
# The script ran on ncnp-linux from /tmp and was lost with it. Text as logged, not re-run.

cat > /tmp/F6_production_mouse_grn.sh <<'EOF'
#!/bin/bash
# F6 production: Mouse SCENIC with HVG filtering
# Pre-filter highly variable genes to reduce GRNBoost2 runtime
set -e
. ~/anaconda3/etc/profile.d/conda.sh
conda activate pyscenic_env
WORK=${DMD_SCI3_ROOT}/F6_production_mouse
mkdir -p $WORK
cd $WORK

# Step 1: Export full PN_L6_Htr2c with HVG filtering
Rscript -e '
suppressPackageStartupMessages({library(Seurat); library(SeuratDisk)})
sobj <- readRDS("${DMD_SCI3_ROOT}/R_output/seurat_object_withCelltype.rds")
htr <- subset(sobj, cell_type == "PN_L6_Htr2c")
cat("PN_L6_Htr2c:", ncol(htr), "cells
")
# Find HVG (top 5000)
htr <- NormalizeData(htr, verbose=FALSE)
htr <- FindVariableFeatures(htr, nfeatures=5000, verbose=FALSE)
hvg <- VariableFeatures(htr)
cat("HVG:", length(hvg), "
")
# TFs always include (regardless of variability)
tf_list <- readLines("${SERVER_MNT}/NAS/database/scenic/tf_lists/allTFs_mm.txt")
tf_in_data <- intersect(tf_list, rownames(htr))
cat("TFs in data:", length(tf_in_data), "
")
# Final feature set = HVG ∪ TFs
keep <- unique(c(hvg, tf_in_data))
cat("Total features for SCENIC:", length(keep), "
")
htr_filt <- subset(htr, features=keep)
cat("Filtered Seurat:", ncol(htr_filt), "cells x", nrow(htr_filt), "genes
")
SaveLoom(htr_filt, "${DMD_SCI3_ROOT}/F6_production_mouse/mouse_full.loom", verbose=FALSE)
' 2>&1 | tail -10

ls -lh mouse_full.loom

# Step 2: pyscenic grn
echo "=== grn (HVG-filtered, 5000-7000 features) ==="
TF=${SERVER_MNT}/NAS/database/scenic/tf_lists/allTFs_mm.txt
time pyscenic grn mouse_full.loom $TF \
  --num_workers 16 \
  --output mouse_adjacencies.tsv \
  --transpose 2>&1 | tail -20

# Step 3: ctx
echo "=== ctx (cisTarget) ==="
DB=${SERVER_MNT}/NAS/database/scenic/mm10/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
ANNOT=${SERVER_MNT}/NAS/database/scenic/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
time pyscenic ctx mouse_adjacencies.tsv $DB \
  --annotations_fname $ANNOT \
  --expression_mtx_fname mouse_full.loom \
  --output mouse_regulons.csv \
  --mask_dropouts \
  --num_workers 16 \
  --transpose 2>&1 | tail -10

# Step 4: aucell
echo "=== aucell ==="
time pyscenic aucell mouse_full.loom mouse_regulons.csv \
  --output mouse_auc.loom \
  --num_workers 16 \
  --transpose 2>&1 | tail -5

date
EOF
echo "Production script saved at /tmp/F6_production_mouse_grn.sh (待機中、pilot 完了次第使用)"
