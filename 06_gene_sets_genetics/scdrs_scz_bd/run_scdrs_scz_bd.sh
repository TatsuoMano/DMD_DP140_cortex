#!/usr/bin/env bash
# scDRS and MAGMA for schizophrenia (PGC3, Trubetskoy 2022) and bipolar disorder (PGC3, Mullins 2021), run exactly as the
# ASD analysis of 2026-09-24 (server_analysis_2026-09-24_scdrs_mgi/scripts/run_scdrs_magma_mgi.sh): MAGMA v1.10 gene analysis
# on g1000_eur with the NCBI37.3 annotation (window 10 kb upstream, 1.5 kb downstream), MGI strict 1:1 orthologs, scDRS 1.0.2
# with the top 500 genes and 10,000 control sets on tl0234.h5ad (20 cell types), and the MAGMA gene-set test of the 136-gene
# cell-wise DP140 signature. Author's request of 2026-10-05 (revision round 5, decision F2).
#
#   bash ~/projects/DMD-research/server_analysis_2026-10-05_scdrs_scz_bd/scripts/run_scdrs_scz_bd.sh
#
# Everything stays in ~/projects/DMD-research/server_analysis_2026-10-05_scdrs_scz_bd/ (nothing in /tmp). Threads 48.
set -Eeuo pipefail
PROJ=$HOME/projects/DMD-research
HERE=$PROJ/server_analysis_2026-10-05_scdrs_scz_bd
SCR=$HERE/scripts; IN=$HERE/inputs; RES=$HERE/results; WORK=$HERE/work; LOGS=$HERE/logs
B1=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA
MGI=$PROJ/server_analysis_2026-09-24_scdrs_mgi
MAGMA=$B1/magma/magma
H5AD=$B1/tl0234.h5ad
N_GENE=500; N_CTRL=10000; TAG=g${N_GENE}_c${N_CTRL}; THREADS=48
LOCK=$PROJ/scdrs_scz_bd.lock
mkdir -p "$IN" "$RES" "$WORK" "$LOGS"
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS NUMEXPR_NUM_THREADS=$THREADS NUMEXPR_MAX_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS
notify () { local msg="$1" h; h=$(TZ=Asia/Tokyo date +%H); h=$((10#$h)); if [ "${2:-}" = error ] || { [ "$h" -ge 6 ] && [ "$h" -lt 23 ]; }; then ~/bin/notify_telegram.sh "$msg" || true; else echo "$msg" >> "$LOGS/telegram_deferred.txt"; fi; }
stamp () { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/timing.txt"; }
on_err () { stamp "ERROR at line $2 (exit $1)"; notify "[DMD-research] ERROR: scDRS SCZ/BD failed at line $2 (exit $1). Log: $LOGS/run.log" error; exit "$1"; }
trap 'on_err $? $LINENO' ERR
exec 9> "$LOCK"; flock -n 9 || { echo "another run holds $LOCK"; exit 1; }
trap 'rm -f "$LOCK"' EXIT

stamp "start pid $$ threads $THREADS"
echo "ram-offline.service: $(systemctl is-active ram-offline.service || true); $(grep HardwareCorrupted /proc/meminfo)"
hc=$(awk '/HardwareCorrupted/{print $2}' /proc/meminfo); [ "${hc:-0}" -ge 160 ] || { echo "bad RAM pages not retired"; false; }
source ~/miniforge3/etc/profile.d/conda.sh && conda activate scdrs
export PYTHONNOUSERSITE=1
python -c "import numpy,sys; sys.exit(numpy.__version__.startswith('2.'))" || { echo "numpy 2.x on the path"; false; }
notify "[DMD-research] Step 1/5: scDRS SCZ/BD started (download, MAGMA, scDRS 500 genes / 10k controls)"

# ---- 1. summary statistics (public, CC BY 4.0, figshare) ----
stamp "1 download"
declare -A URL=( [SCZ]=https://ndownloader.figshare.com/files/34517861 [BD]=https://ndownloader.figshare.com/files/26603681 )
declare -A FILE=( [SCZ]=PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv.gz [BD]=pgc-bip2021-all.vcf.tsv.gz )
for T in SCZ BD; do
  [ -s "$IN/${FILE[$T]}" ] || curl -sSL -o "$IN/${FILE[$T]}" "${URL[$T]}"
  gzip -t "$IN/${FILE[$T]}"
done
md5sum "$IN"/*.gz "$SCR"/* | tee "$RES/input_and_script_md5.txt"

# ---- 2. MAGMA per trait: SNP file (SNP, P, N per SNP = NCAS+NCON), annotation, gene analysis ----
for T in SCZ BD; do
  stamp "2 MAGMA $T"
  python "$SCR/prepare_pgc_vcf_tsv.py" "$IN/${FILE[$T]}" "$WORK/${T}.pval.txt" "$WORK/${T}.snploc" > "$LOGS/02_prepare_${T}.log" 2>&1
  tail -3 "$LOGS/02_prepare_${T}.log"
  "$MAGMA" --annotate window=10,1.5 --snp-loc "$WORK/${T}.snploc" --gene-loc "$B1/magma/NCBI37.3.gene.loc" --out "$WORK/${T}_annot" > "$LOGS/02_annot_${T}.log" 2>&1
  "$MAGMA" --bfile "$B1/magma/g1000_eur" --pval "$WORK/${T}.pval.txt" use=SNP,P ncol=N --gene-annot "$WORK/${T}_annot.genes.annot" --out "$WORK/${T}_gene" > "$LOGS/02_gene_${T}.log" 2>&1
  [ -s "$WORK/${T}_gene.genes.out" ] || { echo "MAGMA gene analysis wrote nothing for $T"; false; }
  cp "$WORK/${T}_gene.genes.out" "$WORK/${T}_gene.genes.raw" "$RES/"
  grep -E "genes|SNPs" "$WORK/${T}_gene.log" | head -5
done
notify "[DMD-research] Step 2/5: MAGMA gene analyses done (SCZ, BD)"

# ---- 3. z scores -> mouse genes (MGI strict 1:1), same script and map as the ASD rerun ----
stamp "3 mapping"
for T in SCZ BD; do
  D=$WORK/map_$T; mkdir -p "$D"
  python "$MGI/scripts/analysis_build_mgi_inputs.py" --map "$MGI/inputs/orthology_map.tsv" --hgnc "$MGI/inputs/hgnc_complete_set.txt" \
    --magma-genes "$WORK/${T}_gene.genes.out" --h5ad-genes "$B1/genes.txt" --gene-loc "$B1/magma/NCBI37.3.gene.loc" \
    --set136 "$PROJ/server_analysis_2026-06-19/F3_v5_DP140_effect_136.csv" --n-top "$N_GENE" --outdir "$D" > "$LOGS/03_mapping_${T}.log" 2>&1
  # the script names the column ASD; rename to the trait
  awk -v t="$T" 'NR==1{print "GENE\t" t; next} {print}' "$D/asd_zscore_mouse_mgi.tsv" > "$RES/${T}_zscore_mouse_mgi.tsv"
  cp "$D/mapping_summary.json" "$RES/${T}_mapping_summary.json"
done
# one z-score table with both traits (same gene order from MAGMA; join on GENE to be safe)
python - "$RES/SCZ_zscore_mouse_mgi.tsv" "$RES/BD_zscore_mouse_mgi.tsv" "$RES/SCZ_BD_zscore_mouse_mgi.tsv" <<'PY'
import sys, csv
a = {r["GENE"]: r["SCZ"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
b = {r["GENE"]: r["BD"] for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
genes = [g for g in a if g in b]
with open(sys.argv[3], "w") as o:
    o.write("GENE\tSCZ\tBD\n")
    for g in genes: o.write(f"{g}\t{a[g]}\t{b[g]}\n")
print("genes with both z:", len(genes), "SCZ only:", len(set(a)-set(b)), "BD only:", len(set(b)-set(a)))
PY

# ---- 4. scDRS: gene sets, scores, group analysis ----
stamp "4 munge-gs"
GS=$RES/scz_bd_top${N_GENE}_mgi.gs
scdrs munge-gs "$GS" --zscore-file "$RES/SCZ_BD_zscore_mouse_mgi.tsv" --weight zscore --n-max "$N_GENE" > "$LOGS/04_munge_gs.log" 2>&1
awk -F'\t' 'NR>1{print $1, split($2, a, ",")}' "$GS"
stamp "4 compute-score $TAG"
D=$WORK/$TAG; mkdir -p "$D"
scdrs compute-score --h5ad-file "$H5AD" --h5ad-species mouse --cov-file None --gs-file "$GS" --gs-species mouse \
  --ctrl-match-opt mean_var --weight-opt vs --adj-prop None --flag-filter-data True --flag-raw-count True --n-ctrl "$N_CTRL" \
  --flag-return-ctrl-raw-score False --flag-return-ctrl-norm-score True --out-folder "$D" > "$LOGS/04_compute_${TAG}.log" 2>&1
grep -a -E "^Trait=|n_cell=" "$LOGS/04_compute_${TAG}.log" | tee "$RES/scdrs_compute_summary_${TAG}.txt"
notify "[DMD-research] Step 3/5: scDRS scores done (SCZ, BD); group analysis running"
for T in SCZ BD; do
  stamp "4 perform-downstream $T"
  scdrs perform-downstream --h5ad-file "$H5AD" --score-file "$D/${T}.full_score.gz" --group-analysis cell_type \
    --flag-filter-data True --flag-raw-count True --out-folder "$D" > "$LOGS/04_downstream_${T}.log" 2>&1
  [ -s "$D/${T}.scdrs_group.cell_type" ] || { echo "no group table for $T"; false; }
  cp "$D/${T}.scdrs_group.cell_type" "$RES/group_${TAG}_${T}.tsv"; cp "$D/${T}.score.gz" "$RES/${T}_${TAG}_mgi.score.gz"
  python "$MGI/scripts/analysis_class_level_test.py" "$RES/group_${TAG}_${T}.tsv" "$MGI/results/group_${TAG}_mgi.tsv" | tee "$RES/class_level_test_${T}.txt"
done
notify "[DMD-research] Step 4/5: scDRS group analyses done (SCZ, BD)"

# ---- 5. MAGMA gene-set test of the 136 genes (strict Entrez sets of the ASD rerun) ----
stamp "5 MAGMA 136"
for T in SCZ BD; do
  "$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$MGI/results/dp140_136_mgi.set" --out "$RES/${T}_136set_mgi" > "$LOGS/05_magma_136set_${T}.log" 2>&1
  "$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$MGI/results/dp140_136_dirs_mgi.set" --out "$RES/${T}_136dirs_mgi" > "$LOGS/05_magma_136dirs_${T}.log" 2>&1
  echo "=== $T 136 set ==="; cat "$RES/${T}_136set_mgi.gsa.out"; echo "=== $T Down/Up ==="; cat "$RES/${T}_136dirs_mgi.gsa.out"
done
stamp "ALL COMPLETE"; date -Is > "$RES/DONE"
notify "[DMD-research] Step 5/5: scDRS/MAGMA SCZ+BD ALL COMPLETE -> $RES"
