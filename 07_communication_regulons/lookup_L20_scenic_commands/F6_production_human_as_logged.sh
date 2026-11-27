# Recovered on 2026-09-29 from the local command log of 2026-04-28 (record of 2026-04-28 15:00:09 JST).
# The script ran on ncnp-linux from /tmp and was lost with it. Text as logged, not re-run.

# Run Velmeshev export + pyscenic on ncnp-linux
cat > /tmp/F6_human_v2.sh <<'EOF'
#!/bin/bash
set -e
. ~/anaconda3/etc/profile.d/conda.sh
conda activate pyscenic_env
WORK=${SERVER_MNT}/HDD2/F6_production_human
mkdir -p $WORK
cd $WORK

# Step 1: Velmeshev loom export from copied obj
Rscript -e '
suppressPackageStartupMessages({library(Seurat); library(SeuratDisk)})
sobj <- readRDS("${SERVER_MNT}/NAS/project/Isoform_Brain/velmeshev_L56_clustered.obj")
htr <- subset(sobj, seurat_clusters == 1)
cat("HTR2C+ cells:", ncol(htr), "
")
print(table(htr$diagnosis))
htr <- NormalizeData(htr, verbose=FALSE)
htr <- FindVariableFeatures(htr, nfeatures=5000, verbose=FALSE)
hvg <- VariableFeatures(htr)
tf_list <- readLines("${SERVER_MNT}/NAS/database/scenic/tf_lists/allTFs_hg38.txt")
tf_in_data <- intersect(tf_list, rownames(htr))
keep <- unique(c(hvg, tf_in_data))
htr_filt <- subset(htr, features=keep)
cat("Filtered:", ncol(htr_filt), "x", nrow(htr_filt), "
")
SaveLoom(htr_filt, "${SERVER_MNT}/HDD2/F6_production_human/human.loom", verbose=FALSE)
' 2>&1 | tail -15
ls -lh human.loom

# Step 2: pyscenic grn
TF=${SERVER_MNT}/NAS/database/scenic/tf_lists/allTFs_hg38.txt
DB=${SERVER_MNT}/NAS/database/scenic/hg38/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
ANNOT=${SERVER_MNT}/NAS/database/scenic/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl

echo "=== Human grn ==="
time pyscenic grn human.loom $TF \
  --num_workers 16 \
  --output human_adjacencies.tsv \
  --transpose 2>&1 | tail -10

echo "=== Human ctx ==="
time pyscenic ctx human_adjacencies.tsv $DB \
  --annotations_fname $ANNOT \
  --expression_mtx_fname human.loom \
  --output human_regulons.csv \
  --mask_dropouts \
  --num_workers 16 \
  --transpose 2>&1 | tail -10

echo "=== Human aucell ==="
time pyscenic aucell human.loom human_regulons.csv \
  --output human_auc.loom \
  --num_workers 16 \
  --transpose 2>&1 | tail -5

date
~/bin/notify_telegram.sh "[DMD-research] F6 Human SCENIC done" 2>/dev/null
EOF
scp -q /tmp/F6_human_v2.sh ncnp-linux:/tmp/
ssh ncnp-linux 'nohup bash /tmp/F6_human_v2.sh > /tmp/F6_human.log 2>&1 &
echo "Human SCENIC PID: $!"'
