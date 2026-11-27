#!/usr/bin/env bash
# Schizophrenia with the European-ancestry PGC3 summary statistics (PGC3_SCZ_wave3.european.autosome.public.v3, figshare file
# 34517828, md5 6ebe2376f5cda972d37efa0f214c4df0), 2026-10-06. The first run used the "primary" file, which also holds East Asian,
# African American, and Latino cohorts (about 80% European), whereas the MAGMA LD reference is g1000_eur and the ASD (Grove 2019)
# and BD (Mullins 2021) statistics are European. Everything else as run_scdrs_scz_bd.sh + run_scdrs_noMHC.sh +
# run_magma_controls_noMHC.sh: N per SNP = NCAS+NCON, window 10 kb / 1.5 kb, the extended MHC region (the same 266 Entrez) removed
# before the mapping, MGI strict 1:1, top 500 genes, 10,000 controls, tl0234.h5ad, class test, MAGMA 136 with the MHC genes
# excluded, and the three controls (expressed background, conditional on EXPRESSED, 1,000 detection-matched random sets).
set -Eeuo pipefail
PROJ=$HOME/projects/DMD-research; HERE=$PROJ/server_analysis_2026-10-05_scdrs_scz_bd
SCR=$HERE/scripts; IN=$HERE/inputs; RES=$HERE/results_scz_eur; WORK=$HERE/work_scz_eur; LOGS=$HERE/logs_scz_eur; C=$HERE/ctrl_noMHC
B1=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA; MGI=$PROJ/server_analysis_2026-09-24_scdrs_mgi; MAGMA=$B1/magma/magma; H5AD=$B1/tl0234.h5ad
MHC=$HERE/work_noMHC/ASD_mhc_entrez.txt; T=SCZEUR
N_GENE=500; N_CTRL=10000; TAG=g${N_GENE}_c${N_CTRL}; THREADS=48; LOCK=$PROJ/scdrs_scz_eur.lock
mkdir -p "$RES" "$WORK" "$LOGS"
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS NUMEXPR_NUM_THREADS=$THREADS NUMEXPR_MAX_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS
notify () { local msg="$1" h; h=$(TZ=Asia/Tokyo date +%H); h=$((10#$h)); if [ "${2:-}" = error ] || { [ "$h" -ge 6 ] && [ "$h" -lt 23 ]; }; then ~/bin/notify_telegram.sh "$msg" || true; else echo "$(date -Is) $msg" >> "$LOGS/telegram_deferred.txt"; fi; }
stamp () { echo "[$(date '+%F %T')] $*" | tee -a "$LOGS/timing.txt"; }
on_err () { stamp "ERROR at line $2 (exit $1)"; notify "[DMD-research] ERROR: SCZ European rerun failed at line $2 (exit $1). Log: $LOGS/run.log" error; exit "$1"; }
trap 'on_err $? $LINENO' ERR
exec 9> "$LOCK"; flock -n 9 || { echo "another run holds $LOCK"; exit 1; }; trap 'rm -f "$LOCK"' EXIT
stamp "start pid $$ threads $THREADS"
hc=$(awk '/HardwareCorrupted/{print $2}' /proc/meminfo); [ "${hc:-0}" -ge 160 ] || { echo "bad RAM pages not retired"; false; }
source ~/miniforge3/etc/profile.d/conda.sh && conda activate scdrs; export PYTHONNOUSERSITE=1
python -c "import numpy,sys; sys.exit(numpy.__version__.startswith('2.'))"
notify "[DMD-research] SCZ-EUR 1/4: started (download, MAGMA, scDRS 500 genes / 10k controls, controls)"
F=PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz
stamp "1 download"
[ -s "$IN/$F" ] || curl -sSL -o "$IN/$F" https://ndownloader.figshare.com/files/34517828
[ "$(md5sum "$IN/$F" | cut -d' ' -f1)" = 6ebe2376f5cda972d37efa0f214c4df0 ] || { echo "md5 mismatch"; false; }
md5sum "$IN/$F" "$SCR/run_scdrs_scz_eur.sh" "$SCR/prepare_pgc_vcf_tsv.py" "$MHC" | tee "$RES/input_and_script_md5.txt"
stamp "2 MAGMA"
python "$SCR/prepare_pgc_vcf_tsv.py" "$IN/$F" "$WORK/$T.pval.txt" "$WORK/$T.snploc" > "$LOGS/02_prepare.log" 2>&1; tail -3 "$LOGS/02_prepare.log"
"$MAGMA" --annotate window=10,1.5 --snp-loc "$WORK/$T.snploc" --gene-loc "$B1/magma/NCBI37.3.gene.loc" --out "$WORK/${T}_annot" > "$LOGS/02_annot.log" 2>&1
"$MAGMA" --bfile "$B1/magma/g1000_eur" --pval "$WORK/$T.pval.txt" use=SNP,P ncol=N --gene-annot "$WORK/${T}_annot.genes.annot" --out "$WORK/${T}_gene" > "$LOGS/02_gene.log" 2>&1
[ -s "$WORK/${T}_gene.genes.out" ] || { echo "MAGMA gene analysis wrote nothing"; false; }
grep -E "genes|SNPs" "$WORK/${T}_gene.log" | head -5
awk 'NR==1{print; next} !($2=="6" && $3>=25000000 && $3<=34000000)' "$WORK/${T}_gene.genes.out" > "$WORK/${T}_gene_noMHC.genes.out"
echo "genes $(($(wc -l < "$WORK/${T}_gene.genes.out")-1)) -> $(($(wc -l < "$WORK/${T}_gene_noMHC.genes.out")-1)) after MHC removal"
cp "$WORK/${T}_gene.genes.out" "$WORK/${T}_gene.genes.raw" "$RES/"
stamp "3 mapping"
D=$WORK/map; mkdir -p "$D"
python "$MGI/scripts/analysis_build_mgi_inputs.py" --map "$MGI/inputs/orthology_map.tsv" --hgnc "$MGI/inputs/hgnc_complete_set.txt" \
  --magma-genes "$WORK/${T}_gene_noMHC.genes.out" --h5ad-genes "$B1/genes.txt" --gene-loc "$B1/magma/NCBI37.3.gene.loc" \
  --set136 "$PROJ/server_analysis_2026-06-19/F3_v5_DP140_effect_136.csv" --n-top "$N_GENE" --outdir "$D" > "$LOGS/03_mapping.log" 2>&1
awk -v t="$T" 'NR==1{print "GENE\t" t; next} {print}' "$D/asd_zscore_mouse_mgi.tsv" > "$RES/${T}_zscore_mouse_mgi_noMHC.tsv"
cp "$D/mapping_summary.json" "$RES/${T}_mapping_summary_noMHC.json"
GS=$RES/scz_eur_top${N_GENE}_mgi_noMHC.gs
scdrs munge-gs "$GS" --zscore-file "$RES/${T}_zscore_mouse_mgi_noMHC.tsv" --weight zscore --n-max "$N_GENE" > "$LOGS/03_munge_gs.log" 2>&1
stamp "3 compute-score $TAG"
D=$WORK/$TAG; mkdir -p "$D"
scdrs compute-score --h5ad-file "$H5AD" --h5ad-species mouse --cov-file None --gs-file "$GS" --gs-species mouse \
  --ctrl-match-opt mean_var --weight-opt vs --adj-prop None --flag-filter-data True --flag-raw-count True --n-ctrl "$N_CTRL" \
  --flag-return-ctrl-raw-score False --flag-return-ctrl-norm-score True --out-folder "$D" > "$LOGS/03_compute_${TAG}.log" 2>&1
grep -a -E "^Trait=|n_cell=" "$LOGS/03_compute_${TAG}.log" | tee "$RES/scdrs_compute_summary_${TAG}.txt"
notify "[DMD-research] SCZ-EUR 2/4: scDRS scores done; group analysis running"
stamp "4 perform-downstream"
scdrs perform-downstream --h5ad-file "$H5AD" --score-file "$D/$T.full_score.gz" --group-analysis cell_type --flag-filter-data True --flag-raw-count True --out-folder "$D" > "$LOGS/04_downstream.log" 2>&1
cp "$D/$T.scdrs_group.cell_type" "$RES/group_${TAG}_${T}_noMHC.tsv"; cp "$D/$T.score.gz" "$RES/${T}_${TAG}_mgi_noMHC.score.gz"
python "$MGI/scripts/analysis_class_level_test.py" "$RES/group_${TAG}_${T}_noMHC.tsv" | tee "$RES/class_level_test_${T}_noMHC.txt"
notify "[DMD-research] SCZ-EUR 3/4: group analysis done; MAGMA set tests and controls running"
stamp "5 MAGMA 136 and controls"
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$MGI/results/dp140_136_mgi.set" --settings gene-exclude="$MHC" --out "$RES/${T}_136set_mgi_noMHC" > "$LOGS/05_136set.log" 2>&1
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$MGI/results/dp140_136_dirs_mgi.set" --settings gene-exclude="$MHC" --out "$RES/${T}_136dirs_mgi_noMHC" > "$LOGS/05_136dirs.log" 2>&1
CO=$RES/ctrl; mkdir -p "$CO"
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$C/sets_observed.set" --settings gene-include="$C/expressed_entrez.txt" --out "$CO/${T}_observed_bgExpressed" > "$CO/${T}_observed_bgExpressed.log" 2>&1
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$C/sets_observed.set" --model condition=EXPRESSED --settings gene-exclude="$MHC" --out "$CO/${T}_observed_condExpressed" > "$CO/${T}_observed_condExpressed.log" 2>&1
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$C/sets_random_136.set" --settings gene-exclude="$MHC" --out "$CO/${T}_random_136" > "$CO/${T}_random_136.log" 2>&1
"$MAGMA" --gene-results "$WORK/${T}_gene.genes.raw" --set-annot "$C/sets_random_113.set" --settings gene-exclude="$MHC" --out "$CO/${T}_random_113" > "$CO/${T}_random_113.log" 2>&1
grep -hE "^DP140" "$RES/${T}_136set_mgi_noMHC.gsa.out" "$RES/${T}_136dirs_mgi_noMHC.gsa.out"
stamp "ALL COMPLETE"; date -Is > "$RES/DONE"
notify "[DMD-research] SCZ-EUR 4/4: ALL COMPLETE -> $RES"
