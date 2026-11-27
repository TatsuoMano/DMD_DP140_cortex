#!/usr/bin/env bash
# Rerun of the scDRS gene sets with the extended MHC region excluded (chr6:25-34 Mb, NCBI37), for ASD, SCZ and BD alike
# (2026-10-05 23:20; the SCZ top-500 set held 145 MHC-region genes and the BD set 90, which inflates the correlated MHC
# gene z scores into the set). Everything else as run_scdrs_scz_bd.sh: MGI strict 1:1 map, top 500 genes, 10,000 controls,
# tl0234.h5ad, 20 cell types. The 136-gene MAGMA tests are repeated with the MHC genes excluded from the background.
set -Eeuo pipefail
PROJ=$HOME/projects/DMD-research; HERE=$PROJ/server_analysis_2026-10-05_scdrs_scz_bd
SCR=$HERE/scripts; RES=$HERE/results_noMHC; WORK=$HERE/work_noMHC; LOGS=$HERE/logs_noMHC
B1=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA; MGI=$PROJ/server_analysis_2026-09-24_scdrs_mgi; MAGMA=$B1/magma/magma; H5AD=$B1/tl0234.h5ad
N_GENE=500; N_CTRL=10000; TAG=g${N_GENE}_c${N_CTRL}; THREADS=48; LOCK=$PROJ/scdrs_noMHC.lock
mkdir -p "$RES" "$WORK" "$LOGS"
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS NUMEXPR_NUM_THREADS=$THREADS NUMEXPR_MAX_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS
notify () { local msg="$1" h; h=$(TZ=Asia/Tokyo date +%H); h=$((10#$h)); if [ "${2:-}" = error ] || { [ "$h" -ge 6 ] && [ "$h" -lt 23 ]; }; then ~/bin/notify_telegram.sh "$msg" || true; else echo "$(date -Is) $msg" >> "$LOGS/telegram_deferred.txt"; fi; }
stamp () { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/timing.txt"; }
on_err () { stamp "ERROR at line $2 (exit $1)"; notify "[DMD-research] ERROR: scDRS noMHC rerun failed at line $2 (exit $1). Log: $LOGS/run.log" error; exit "$1"; }
trap 'on_err $? $LINENO' ERR
exec 9> "$LOCK"; flock -n 9 || { echo "another run holds $LOCK"; exit 1; }; trap 'rm -f "$LOCK"' EXIT
stamp "start pid $$ threads $THREADS"
hc=$(awk '/HardwareCorrupted/{print $2}' /proc/meminfo); [ "${hc:-0}" -ge 160 ] || { echo "bad RAM pages not retired"; false; }
source ~/miniforge3/etc/profile.d/conda.sh && conda activate scdrs; export PYTHONNOUSERSITE=1
python -c "import numpy,sys; sys.exit(numpy.__version__.startswith('2.'))"
declare -A GOUT=( [ASD]=$B1/asd_gene.genes.out [SCZ]=$HERE/work/SCZ_gene.genes.out [BD]=$HERE/work/BD_gene.genes.out )
declare -A GRAW=( [ASD]=$B1/asd_gene.genes.raw [SCZ]=$HERE/work/SCZ_gene.genes.raw [BD]=$HERE/work/BD_gene.genes.raw )
# ---- 1. drop the extended MHC genes from each gene analysis, record the counts ----
stamp "1 MHC exclusion"
for T in ASD SCZ BD; do
  awk 'NR==1{print; next} !($2=="6" && $3>=25000000 && $3<=34000000)' "${GOUT[$T]}" > "$WORK/${T}_gene_noMHC.genes.out"
  awk 'NR>1 && $2=="6" && $3>=25000000 && $3<=34000000{print $1}' "${GOUT[$T]}" > "$WORK/${T}_mhc_entrez.txt"
  echo "$T: genes $(($(wc -l < "${GOUT[$T]}")-1)) -> $(($(wc -l < "$WORK/${T}_gene_noMHC.genes.out")-1)) after removing $(wc -l < "$WORK/${T}_mhc_entrez.txt") MHC-region genes"
done
# ---- 2. mapping and gene sets ----
stamp "2 mapping"
for T in ASD SCZ BD; do
  D=$WORK/map_$T; mkdir -p "$D"
  python "$MGI/scripts/analysis_build_mgi_inputs.py" --map "$MGI/inputs/orthology_map.tsv" --hgnc "$MGI/inputs/hgnc_complete_set.txt" \
    --magma-genes "$WORK/${T}_gene_noMHC.genes.out" --h5ad-genes "$B1/genes.txt" --gene-loc "$B1/magma/NCBI37.3.gene.loc" \
    --set136 "$PROJ/server_analysis_2026-06-19/F3_v5_DP140_effect_136.csv" --n-top "$N_GENE" --outdir "$D" > "$LOGS/02_mapping_${T}.log" 2>&1
  awk -v t="$T" 'NR==1{print "GENE\t" t; next} {print}' "$D/asd_zscore_mouse_mgi.tsv" > "$RES/${T}_zscore_mouse_mgi_noMHC.tsv"
  cp "$D/mapping_summary.json" "$RES/${T}_mapping_summary_noMHC.json"
done
python - "$RES" <<'PY'
import sys, csv, os
R=sys.argv[1]; d={}
for T in ("ASD","SCZ","BD"): d[T]={r["GENE"]: r[T] for r in csv.DictReader(open(f"{R}/{T}_zscore_mouse_mgi_noMHC.tsv"), delimiter="\t")}
genes=[g for g in d["ASD"] if g in d["SCZ"] and g in d["BD"]]
with open(f"{R}/ASD_SCZ_BD_zscore_mouse_mgi_noMHC.tsv","w") as o:
    o.write("GENE\tASD\tSCZ\tBD\n"); [o.write(f"{g}\t{d['ASD'][g]}\t{d['SCZ'][g]}\t{d['BD'][g]}\n") for g in genes]
print("genes with all three z:", len(genes))
PY
GS=$RES/asd_scz_bd_top${N_GENE}_mgi_noMHC.gs
scdrs munge-gs "$GS" --zscore-file "$RES/ASD_SCZ_BD_zscore_mouse_mgi_noMHC.tsv" --weight zscore --n-max "$N_GENE" > "$LOGS/02_munge_gs.log" 2>&1
awk -F'\t' 'NR>1{print $1, split($2, a, ",")}' "$GS"
# ---- 3. scDRS ----
stamp "3 compute-score $TAG (3 traits)"
D=$WORK/$TAG; mkdir -p "$D"
scdrs compute-score --h5ad-file "$H5AD" --h5ad-species mouse --cov-file None --gs-file "$GS" --gs-species mouse \
  --ctrl-match-opt mean_var --weight-opt vs --adj-prop None --flag-filter-data True --flag-raw-count True --n-ctrl "$N_CTRL" \
  --flag-return-ctrl-raw-score False --flag-return-ctrl-norm-score True --out-folder "$D" > "$LOGS/03_compute_${TAG}.log" 2>&1
grep -a -E "^Trait=|n_cell=" "$LOGS/03_compute_${TAG}.log" | tee "$RES/scdrs_compute_summary_${TAG}.txt"
notify "[DMD-research] noMHC: scDRS scores done (ASD, SCZ, BD); group analyses running"
for T in ASD SCZ BD; do
  stamp "4 perform-downstream $T"
  scdrs perform-downstream --h5ad-file "$H5AD" --score-file "$D/${T}.full_score.gz" --group-analysis cell_type --flag-filter-data True --flag-raw-count True --out-folder "$D" > "$LOGS/04_downstream_${T}.log" 2>&1
  cp "$D/${T}.scdrs_group.cell_type" "$RES/group_${TAG}_${T}_noMHC.tsv"; cp "$D/${T}.score.gz" "$RES/${T}_${TAG}_mgi_noMHC.score.gz"
  python "$MGI/scripts/analysis_class_level_test.py" "$RES/group_${TAG}_${T}_noMHC.tsv" "$MGI/results/group_${TAG}_mgi.tsv" | tee "$RES/class_level_test_${T}_noMHC.txt"
done
# ---- 5. MAGMA 136 with MHC genes excluded from the background ----
stamp "5 MAGMA 136 noMHC"
for T in ASD SCZ BD; do
  "$MAGMA" --gene-results "${GRAW[$T]}" --set-annot "$MGI/results/dp140_136_dirs_mgi.set" --settings gene-exclude="$WORK/${T}_mhc_entrez.txt" --out "$RES/${T}_136dirs_mgi_noMHC" > "$LOGS/05_magma_136dirs_${T}.log" 2>&1
  "$MAGMA" --gene-results "${GRAW[$T]}" --set-annot "$MGI/results/dp140_136_mgi.set" --settings gene-exclude="$WORK/${T}_mhc_entrez.txt" --out "$RES/${T}_136set_mgi_noMHC" > "$LOGS/05_magma_136set_${T}.log" 2>&1
  echo "=== $T noMHC ==="; grep -E "^DP140" "$RES/${T}_136set_mgi_noMHC.gsa.out" "$RES/${T}_136dirs_mgi_noMHC.gsa.out"
done
stamp "ALL COMPLETE"; date -Is > "$RES/DONE"
notify "[DMD-research] noMHC: scDRS/MAGMA rerun ALL COMPLETE -> $RES"
