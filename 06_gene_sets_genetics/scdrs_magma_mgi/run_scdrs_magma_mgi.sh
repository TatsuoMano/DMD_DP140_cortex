#!/usr/bin/env bash
# scDRS and MAGMA rerun with the MGI strict one-to-one human-mouse ortholog map.
#
# Author decision 2026-09-24. The scDRS gene set of the manuscript was built with
# a mygene.info HomoloGene first-hit map (build_ortho.py, 2026-06-12, not limited
# to 1:1) and the 136-gene MAGMA set with uppercase mouse symbols matched to the
# NCBI37.3 symbols (magma_136.sh, 2026-06-16, 132/136). Both are rebuilt here from
# the MGI strict 1:1 map used by the other gene-set analyses. Nothing else moves:
#
#   scDRS   top 500 genes of the mapped MAGMA z scores (munge-gs --weight zscore
#           --n-max 500), 10,000 control gene sets, tl0234.h5ad, 20 cell types,
#           the same compute-score / perform-downstream flags as the reported
#           condition g500_c10000 of analysis_2026-09-15_scdrs_precision
#           (run_scdrs_conditions.sh). scDRS 1.0.2 fixes random_seed=0 internally.
#           Then the class-level test (six PN_* types against the other fourteen,
#           analysis_class_level_test.py, unchanged) and the per-type MC p.
#   MAGMA   gene-set test of the 136-gene cell-wise DP140 signature and of its
#           Down/Up parts, human Entrez IDs of the strict orthologs, on the same
#           asd_gene.genes.raw (MAGMA v1.10, NCBI37.3, g1000_eur).
#
# Everything (scripts, inputs, intermediates, logs, results) stays in
# ~/projects/DMD-research/server_analysis_2026-09-24_scdrs_mgi/. Nothing in /tmp.
# Threads are capped at 48, the DMD-research budget on this machine.
# Start it with launch_scdrs_magma_mgi.sh, which does the RAM and lock checks.
set -Eeuo pipefail

PROJ=$HOME/projects/DMD-research
HERE=$PROJ/server_analysis_2026-09-24_scdrs_mgi
SCR=$HERE/scripts
IN=$HERE/inputs
RES=$HERE/results
WORK=$HERE/work
LOGS=$HERE/logs
MAINLOG=$LOGS/run_scdrs_magma_mgi.log      # launch_scdrs_magma_mgi.sh sends stdout/stderr here
B1=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA
OLD=$PROJ/analysis_2026-09-15_scdrs_precision
H5AD=$B1/tl0234.h5ad
N_GENE=500
N_CTRL=10000
TAG=g${N_GENE}_c${N_CTRL}
THREADS=48
LOCK=$PROJ/scdrs_mgi.lock
mkdir -p "$RES" "$WORK" "$LOGS"

export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS \
       NUMEXPR_NUM_THREADS=$THREADS NUMEXPR_MAX_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS \
       VECLIB_MAXIMUM_THREADS=$THREADS

# Telegram. Quiet hours 23:00-06:00 JST: messages are held and sent together at
# 06:00, except errors, which always go out at once.
notify () {
  local msg="$1" h now target
  h=$(TZ=Asia/Tokyo date +%H); h=$((10#$h))
  if [ "${2:-}" = error ] || { [ "$h" -ge 6 ] && [ "$h" -lt 23 ]; }; then
    ~/bin/notify_telegram.sh "$msg" || true
    return 0
  fi
  echo "$msg" >> "$LOGS/telegram_deferred.txt"
  if [ ! -e "$LOGS/telegram_deferred.pid" ]; then
    now=$(date +%s); target=$(TZ=Asia/Tokyo date -d 'today 06:00' +%s)
    [ "$target" -le "$now" ] && target=$((target + 86400))
    nohup bash -c "sleep $((target - now)); ~/bin/notify_telegram.sh \"\$(cat '$LOGS/telegram_deferred.txt')\"; rm -f '$LOGS/telegram_deferred.pid'" \
      > /dev/null 2>&1 < /dev/null &
    echo $! > "$LOGS/telegram_deferred.pid"
  fi
}
stamp () { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/timing.txt"; }
on_err () {
  local rc=$1 line=$2
  stamp "ERROR at line $line (exit $rc)"
  notify "[DMD-research] ERROR: scDRS/MAGMA MGI-strict rerun failed at line $line (exit $rc). Log: $MAINLOG" error
  exit "$rc"
}
trap 'on_err $? $LINENO' ERR
trap 'stamp "killed by signal"; notify "[DMD-research] ERROR: scDRS/MAGMA MGI-strict rerun killed by a signal. Log: $MAINLOG" error; exit 143' TERM INT

exec 9> "$LOCK"
flock -n 9 || { echo "another run holds $LOCK"; exit 1; }
echo "pid $$ host $(hostname) started $(date -Is) dir $HERE (scDRS+MAGMA MGI strict, $THREADS threads)" >&9
trap 'rm -f "$LOCK"' EXIT

stamp "start  pid $$  threads $THREADS"
echo "ram-offline.service: $(systemctl is-active ram-offline.service || true); $(grep HardwareCorrupted /proc/meminfo)"
md5sum "$SCR"/* "$IN"/* | tee "$RES/input_and_script_md5.txt"

source ~/miniforge3/etc/profile.d/conda.sh && conda activate scdrs
# scdrs 1.0.2 calls np.float_, removed in NumPy 2.0; ~/.local carries 2.2.6 and
# user site-packages would win, killing the group analysis after the scoring.
export PYTHONNOUSERSITE=1
python -c "import numpy,sys; sys.exit(numpy.__version__.startswith('2.'))" \
  || { echo "numpy 2.x on the path; group analysis would fail"; false; }
python -c "import scdrs, numpy, scanpy, anndata, pandas; print('python', __import__('sys').version.split()[0], 'scdrs', scdrs.__version__, 'numpy', numpy.__version__, 'pandas', pandas.__version__, 'anndata', anndata.__version__)" 2>/dev/null

# ---- 1. mapping: MAGMA gene z -> h5ad genes, 136-gene set -> human Entrez ----
stamp "1 mapping"
python "$SCR/analysis_build_mgi_inputs.py" \
  --map "$IN/orthology_map.tsv" --hgnc "$IN/hgnc_complete_set.txt" \
  --magma-genes "$B1/asd_gene.genes.out" --h5ad-genes "$B1/genes.txt" \
  --gene-loc "$B1/magma/NCBI37.3.gene.loc" --set136 "$PROJ/server_analysis_2026-06-19/F3_v5_DP140_effect_136.csv" \
  --old-zscore "$B1/asd_zscore_mouse.tsv" --old-set "$B1/dp140_136.set" \
  --n-top "$N_GENE" --outdir "$RES" > "$LOGS/01_mapping.log" 2>&1
grep -E '"(mapped_strict_entrez|mapped_strict|max_P|strict_entrez_in_gene_loc|top_overlap_with_new)"' "$LOGS/01_mapping.log"

# ---- 2. scDRS gene set ----
stamp "2 munge-gs"
GS=$RES/asd_top${N_GENE}_mgi.gs
scdrs munge-gs "$GS" --zscore-file "$RES/asd_zscore_mouse_mgi.tsv" --weight zscore --n-max "$N_GENE" \
  > "$LOGS/02_munge_gs.log" 2>&1
n_gs=$(awk -F'\t' 'NR==2{print split($2, a, ",")}' "$GS")
echo "gene set $GS: $n_gs genes"
[ "$n_gs" = "$N_GENE" ] || { echo "gene set has $n_gs genes, expected $N_GENE"; false; }

# ---- 3. scDRS scores (the long step, about 1.3 h at 10,000 controls) ----
stamp "3 compute-score $TAG"
D=$WORK/$TAG; mkdir -p "$D"
scdrs compute-score \
  --h5ad-file "$H5AD" --h5ad-species mouse --cov-file None \
  --gs-file "$GS" --gs-species mouse \
  --ctrl-match-opt mean_var --weight-opt vs --adj-prop None \
  --flag-filter-data True --flag-raw-count True --n-ctrl "$N_CTRL" \
  --flag-return-ctrl-raw-score False --flag-return-ctrl-norm-score True \
  --out-folder "$D" > "$LOGS/03_compute_${TAG}.log" 2>&1
grep -a -E "^Trait=|n_cell=" "$LOGS/03_compute_${TAG}.log" | tee "$RES/scdrs_compute_summary_${TAG}.txt"

# ---- 4. group analysis on the 20 cell types (about 1.5 h at 10,000 controls) ----
stamp "4 perform-downstream $TAG"
scdrs perform-downstream \
  --h5ad-file "$H5AD" --score-file "$D/ASD.full_score.gz" \
  --group-analysis cell_type --flag-filter-data True --flag-raw-count True \
  --out-folder "$D" > "$LOGS/04_downstream_${TAG}.log" 2>&1
[ -s "$D/ASD.scdrs_group.cell_type" ] || { echo "no group table for $TAG"; false; }
cp "$D/ASD.scdrs_group.cell_type" "$RES/group_${TAG}_mgi.tsv"
cp "$D/ASD.score.gz" "$RES/ASD_${TAG}_mgi.score.gz"
# ASD.full_score.gz (per-cell control scores, several GB) stays in $D for any
# later downstream analysis; delete it once the results are accepted.

# ---- 5. class-level test and comparison with the HomoloGene-map run ----
stamp "5 class-level test"
python "$SCR/analysis_class_level_test.py" "$RES/group_${TAG}_mgi.tsv" "$OLD/group_g500_c10000.tsv" \
  | tee "$RES/class_level_test_${TAG}.txt"
python "$SCR/analysis_compare_scdrs.py" --new "$RES/group_${TAG}_mgi.tsv" --old "$OLD/group_g500_c10000.tsv" \
  --out "$RES/scdrs_old_vs_mgi_${TAG}.tsv"
stamp "scDRS complete"
notify "[DMD-research] Step 2/3: scDRS complete"

# ---- 6. MAGMA gene-set test, 136 genes by strict Entrez ----
stamp "6 MAGMA"
"$B1/magma/magma" --gene-results "$B1/asd_gene.genes.raw" --set-annot "$RES/dp140_136_mgi.set" \
  --out "$RES/asd_136set_mgi" > "$LOGS/05_magma_136set.log" 2>&1
"$B1/magma/magma" --gene-results "$B1/asd_gene.genes.raw" --set-annot "$RES/dp140_136_dirs_mgi.set" \
  --out "$RES/asd_136dirs_mgi" > "$LOGS/06_magma_136dirs.log" 2>&1
[ -s "$RES/asd_136set_mgi.gsa.out" ] && [ -s "$RES/asd_136dirs_mgi.gsa.out" ] || { echo "MAGMA wrote no gsa.out"; false; }
echo "=== MAGMA 136 set (MGI strict) ==="; cat "$RES/asd_136set_mgi.gsa.out"
echo "=== MAGMA Down/Up (MGI strict) ==="; cat "$RES/asd_136dirs_mgi.gsa.out"
echo "=== old (uppercase symbols, 132 genes) ==="; cat "$B1/asd_136set.gsa.out"

stamp "ALL COMPLETE"
date -Is > "$RES/DONE"
notify "[DMD-research] Step 3/3: MAGMA complete → results in $RES"
