#!/usr/bin/env bash
# L14: genetic background on the new nucleus whitelist (RERUN_PLAN.md 5-1 L14; addendum 1 A6 D-f). Stage 2 wave 2, 2026-10-21.
# Retargeted from 04_mouse_processing/mouse_genetic_background/allele_pileup_per_animal.sh, allele_pileup_by_chr.sh and
# allele_pileup_chr4_split.sh (ncnp-linux ~/projects/DMD-research/substrain_check_2026-10-15/, 2026-10-15), which read the
# whitelist from R_output/seurat_object_withCelltype.rds: tag_rg.py drops the reads of nuclei outside the whitelist, so the
# old pileup never saw the reads of the 793 nuclei the 2025 run excluded, and it counted the reads of nuclei now called
# doublets. Here the whitelist is the all-nuclei object of the variant (DR_OBJ, step table object = all; main = all of S,
# 73,336 nuclei, unassigned and pending nuclei included: the pileup is by animal, never by type, so DR_ALLOWED_TYPES never
# drops a nucleus; C06-02).
#
# Stages (DR_L14_STAGES, default all four, in this order):
#   whitelist  cells_animal.tsv from DR_OBJ (header cell, animal; one row per nucleus), count checked against the run manifest
#   tag        tag_rg_dr.py on the 96 per-PCR-well SAMs of output_full/rmdup_sam_2 (63 GB, read only): RG = animal, reads of
#              nuclei outside the whitelist dropped, sorted and indexed BAM per well in bam_rg/ (about 12 GB)
#   pileup     bcftools 1.13 mpileup at the MGP REL-1505 C57BL/10J and C57BL/6NJ sites (sites_positions.tsv of 2026-10-15,
#              md5 pinned), the settings of 2026-10-15 unchanged (-a FORMAT/AD,FORMAT/DP -q 255 -Q 20 --max-depth 1000000, mm10),
#              split from the start into PILEUP_CHUNKS consecutive chunks of the site list (the 2026-10-15 single run reached
#              chr4:128 Mb after 5 h and was split by hand); chunks run DR_WORKERS at a time, one thread each, then
#              bcftools concat in site-list order -> allele_pileup.vcf.gz (+ .csi)
#   pb         pb_per_animal_segment_genes.R and pb_all_nuclei_positions.R (retargeted copies) on DR_OBJ
# Threads: tag runs DR_WORKERS/2 wells at a time (python + samtools sort -@ 1 each), pileup DR_WORKERS chunks of one thread,
# so the step stays within its DR_THREADS (8). Telegram comes from the driver (start, end, every 30 min, errors).
#
# Test hooks (replay only, refused otherwise): DR_L14_TEST_WELLS=TM3486[,..] limits the tag stage to those wells;
# DR_L14_BAMS_DIR=<dir> takes the BAMs of an existing folder (read only, e.g. the 2026-10-15 bam_rg) instead of bam_rg/;
# DR_L14_TEST_SITES=<chr>:<first>-<last line> limits the pileup to those lines of the site list (e.g. chr19:1-2000).
# DR_L14_DRYRUN=1 (any mode) checks the inputs and prints the plan (wells, chunks, threads, runtime estimate); it computes
# nothing beyond the whitelist count and writes nothing (audit wave-2 review F03, 2026-10-21). Every hook, DR_L14_STAGES and
# the dry run are refused in a driver run (DR_DRIVER_RUN=1, F03); the driver accepts the step only when L14_summary.json
# names all four stages, 96 wells and no test hook.
#
# Outputs (DR_STEP_OUT): inputs/ (pinned copies of sites_positions.tsv and gencode_vM23_genes.tsv), cells_animal.tsv,
# bam_rg/, bams.txt, chunks/ (site lists, chunk VCFs and logs), allele_pileup.vcf.gz(.csi), pb_counts_{all,PN_L6_Htr2c}.tsv.gz,
# pb_all_{mdx52_vs_mdx23,mdx23_vs_WT,mdx52_vs_WT}.tsv, L14_summary.json. Nothing outside DR_STEP_OUT is written.
set -Eeuo pipefail
export TZ=Asia/Tokyo
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${DR_OBJ:?}" "${DR_MODE:?}" "${VARIANT:?}" "${DR_RUN_MANIFEST:?}"
SCI3=${DMD_SCI3_ROOT}
SAMDIR=$SCI3/output_full/rmdup_sam_2
OLDW=$HOME/projects/DMD-research/substrain_check_2026-10-15                 # the 2026-10-15 run (read only)
REF=${SERVER_MNT}/NAS/database/UCSC_genome/mm10/mm10.fa
SITES_MD5=dae52dee4e2b18d71c8eeb3071d575fc                                  # sites_positions.tsv (354,472 positions)
GENCODE_MD5=63c943203f1b7337cb0239b56ff01de5                                # gencode_vM23_genes.tsv
WORKERS=${DR_WORKERS:-8}; [[ $WORKERS =~ ^[1-8]$ ]] || { echo "DR_WORKERS must be 1-8" >&2; exit 64; }
TAG_P=$(( WORKERS / 2 )); (( TAG_P >= 1 )) || TAG_P=1
PILEUP_CHUNKS=${PILEUP_CHUNKS:-96}
STAGES=${DR_L14_STAGES:-whitelist,tag,pileup,pb}
OUT=$(readlink -f "$DR_STEP_OUT")
case "$OUT" in "$SCI3"/doublet_reanalysis_2026-10-20/downstream/*) ;; *) echo "DR_STEP_OUT $OUT is not a downstream step folder" >&2; exit 64 ;; esac
case "$DR_MODE" in main|replay) ;; *) echo "L14 runs for main and replay only (mode $DR_MODE)" >&2; exit 64 ;; esac
for h in DR_L14_TEST_WELLS DR_L14_BAMS_DIR DR_L14_TEST_SITES; do
  [[ -z ${!h:-} || $DR_MODE == replay ]] || { echo "test hook $h is replay-only" >&2; exit 64; }
done
if [[ ${DR_DRIVER_RUN:-0} == 1 ]]; then   # F03
  for h in DR_L14_DRYRUN DR_L14_STAGES DR_L14_TEST_WELLS DR_L14_BAMS_DIR DR_L14_TEST_SITES; do
    [[ -z ${!h:-} ]] || { echo "$h is a test or shortcut variable; refused in a driver run" >&2; exit 64; }
  done
fi
log() { echo "$(date '+%F %T') | L14 | $*"; }
has_stage() { [[ ",$STAGES," == *",$1,"* ]]; }
md5of() { md5sum "$1" | cut -d' ' -f1; }
[[ -e $OUT/L14_summary.json ]] && { echo "$OUT already holds an L14 run" >&2; exit 65; }
log "variant $VARIANT mode $DR_MODE object $DR_OBJ stages $STAGES workers $WORKERS (tag $TAG_P wells at a time, pileup $WORKERS chunks)"

# ---- dry run: read only, writes nothing (F03) -------------------------------------------------------------------------
if [[ ${DR_L14_DRYRUN:-0} == 1 ]]; then
  for f in sites_positions.tsv:$SITES_MD5 gencode_vM23_genes.tsv:$GENCODE_MD5; do
    [[ $(md5of "$OLDW/${f%%:*}") == "${f##*:}" ]] || { echo "${f%%:*} md5 differs from the 2026-10-15 file" >&2; exit 66; }
  done
  nsam=$(ls "$SAMDIR"/*.sam | wc -l)
  nwl=$(OMP_NUM_THREADS=1 /usr/bin/Rscript --vanilla -e 'suppressMessages(library(Seurat)); a <- commandArgs(TRUE); o <- readRDS(a[1])
    m <- jsonlite::fromJSON(a[2]); stopifnot(ncol(o) == m$nuclei$all_total, !anyNA(o$Sample)); cat(ncol(o))' "$DR_OBJ" "$DR_RUN_MANIFEST")
  WELLS=$(ls "$SAMDIR"/*.sam | xargs -n1 basename | sed 's/\.sam$//'); [[ -n ${DR_L14_TEST_WELLS:-} ]] && WELLS=$(tr ',' '\n' <<< "$DR_L14_TEST_WELLS")
  nw=$(wc -w <<< "$WELLS")
  if [[ -n ${DR_L14_TEST_SITES:-} ]]; then
    c=${DR_L14_TEST_SITES%%:*}; r=${DR_L14_TEST_SITES#*:}; a=${r%-*}; b=${r#*-}
    ns=$(awk -F'\t' -v c="$c" '$1 == c' "$OLDW/sites_positions.tsv" | sed -n "${a},${b}p" | wc -l)
  else ns=$(wc -l < "$OLDW/sites_positions.tsv"); fi
  sam_gb=$(du -sbc $(sed "s|^|$SAMDIR/|; s|$|.sam|" <<< "$WELLS") | tail -1 | awk '{printf "%.1f", $1/1e9}')
  cat <<EOP
L14 DRY RUN (read only; nothing written)
  whitelist     $nwl nuclei from $DR_OBJ (SAMs: $nsam)
  tag           $nw wells ($sam_gb GB of SAM), $TAG_P at a time, samtools sort -@ 1 -> $OUT/bam_rg/
                estimate: 4 s for TM3486 alone (replay test 2026-10-21), about 3 min per well with 24 wells at once on
                2026-10-15 (disk contention) -> about $(( (nw + TAG_P - 1) / TAG_P / 6 + 1 ))-$(( (nw + TAG_P - 1) / TAG_P / 2 + 1 )) min
  pileup        $ns sites in $PILEUP_CHUNKS chunks of about $(( (ns + PILEUP_CHUNKS - 1) / PILEUP_CHUNKS )) sites, $WORKERS at a time, 1 thread each
                estimate: 2026-10-15 rates 430-860 sites/min per process (dense chr4 and chr8 slowest; chr19 test
                2026-10-21: 421 sites in 4 chunks in about 15 s) -> about
                $(( ns / 700 / WORKERS )) min if the chunks balance, up to $(( ns / 430 / WORKERS + 20 )) min
  pb            pb_per_animal_segment_genes.R, pb_all_nuclei_positions.R (about 5-10 min)
  threads       at most $WORKERS (tag: $TAG_P x (python + sort -@ 1); pileup: $WORKERS x 1)
EOP
  exit 0
fi

# ---- inputs: pinned copies -------------------------------------------------------------------------------------------
mkdir -p "$OUT/inputs"
for f in sites_positions.tsv:$SITES_MD5 gencode_vM23_genes.tsv:$GENCODE_MD5; do
  n=${f%%:*}; m=${f##*:}
  [[ -e $OUT/inputs/$n ]] || cp "$OLDW/$n" "$OUT/inputs/$n"
  [[ $(md5of "$OUT/inputs/$n") == "$m" ]] || { echo "$n md5 differs from the 2026-10-15 file" >&2; exit 66; }
done
[[ -r $REF && -r $REF.fai ]] || { echo "reference $REF missing" >&2; exit 66; }
nsam=$(ls "$SAMDIR"/*.sam | wc -l); (( nsam == 96 )) || { echo "expected 96 SAMs in $SAMDIR, found $nsam" >&2; exit 66; }
command -v bcftools > /dev/null && command -v samtools > /dev/null || { echo "bcftools/samtools missing" >&2; exit 66; }
log "bcftools $(bcftools --version | head -1 | cut -d' ' -f2), samtools $(samtools --version | head -1 | cut -d' ' -f2), SAMs $nsam, sites $(wc -l < "$OUT/inputs/sites_positions.tsv")"

# ---- whitelist -------------------------------------------------------------------------------------------------------
if has_stage whitelist; then
  OMP_NUM_THREADS=1 /usr/bin/Rscript --vanilla -e '
    suppressMessages(library(Seurat)); a <- commandArgs(TRUE); o <- readRDS(a[1])
    m <- jsonlite::fromJSON(a[3]); stopifnot(ncol(o) == m$nuclei$all_total, !anyNA(o$Sample))
    stopifnot(!file.exists(a[2]))
    write.table(data.frame(cell = colnames(o), animal = o$Sample), a[2], sep = "\t", quote = FALSE, row.names = FALSE)
    cat("cells_animal:", ncol(o), "nuclei (run manifest all_total", m$nuclei$all_total, ")\n")' \
    "$DR_OBJ" "$OUT/cells_animal.tsv" "$DR_RUN_MANIFEST"
  log "whitelist written: $(( $(wc -l < "$OUT/cells_animal.tsv") - 1 )) nuclei"
fi
[[ -r $OUT/cells_animal.tsv ]] || { echo "cells_animal.tsv missing (stage whitelist)" >&2; exit 66; }

# ---- plan and dry run --------------------------------------------------------------------------------------------------
WELLS=$(ls "$SAMDIR"/*.sam | xargs -n1 basename | sed 's/\.sam$//')
[[ -n ${DR_L14_TEST_WELLS:-} ]] && WELLS=$(tr ',' '\n' <<< "$DR_L14_TEST_WELLS")
nw=$(wc -w <<< "$WELLS")
SITES=$OUT/inputs/sites_positions.tsv
if [[ -n ${DR_L14_TEST_SITES:-} ]]; then
  c=${DR_L14_TEST_SITES%%:*}; r=${DR_L14_TEST_SITES#*:}; a=${r%-*}; b=${r#*-}
  awk -F'\t' -v c="$c" '$1 == c' "$OUT/inputs/sites_positions.tsv" | sed -n "${a},${b}p" > "$OUT/inputs/sites_test.tsv"
  SITES=$OUT/inputs/sites_test.tsv
fi
ns=$(wc -l < "$SITES")
# ---- tag ------------------------------------------------------------------------------------------------------------
BAMDIR=$OUT/bam_rg
if [[ -n ${DR_L14_BAMS_DIR:-} ]]; then
  BAMDIR=$(readlink -f "$DR_L14_BAMS_DIR"); log "using existing BAMs (read only, test hook): $BAMDIR"
elif has_stage tag; then
  mkdir -p "$BAMDIR"
  log "tag: $nw wells, $TAG_P at a time"
  printf '%s\n' $WELLS | sed "s|^|$SAMDIR/|; s|$|.sam|" | \
    xargs -P "$TAG_P" -I{} python3 "$HERE/tag_rg_dr.py" {} "$OUT/cells_animal.tsv" "$BAMDIR" 1
  nb=$(ls "$BAMDIR"/*.bam | wc -l); (( nb == nw )) || { echo "tag: $nb BAMs for $nw wells" >&2; exit 67; }
  for w in $WELLS; do [[ -s $BAMDIR/$w.bam.bai ]] || { echo "tag: no index for $w" >&2; exit 67; }; done
  log "tag done: $nb BAMs, $(du -sh "$BAMDIR" | cut -f1)"
fi
ls "$BAMDIR"/*.bam > "$OUT/bams.txt"

# ---- pileup ---------------------------------------------------------------------------------------------------------
if has_stage pileup; then
  mkdir -p "$OUT/chunks"
  per=$(( (ns + PILEUP_CHUNKS - 1) / PILEUP_CHUNKS )); (( per >= 1 )) || per=1
  split -l "$per" -d -a 3 "$SITES" "$OUT/chunks/sites_"
  for f in "$OUT"/chunks/sites_???; do mv "$f" "$f.tsv"; done
  nc=$(ls "$OUT"/chunks/sites_*.tsv | wc -l)
  log "pileup: $ns sites in $nc chunks of up to $per, $WORKERS at a time"
  export REF OUT
  ls "$OUT"/chunks/sites_*.tsv | xargs -P "$WORKERS" -I{} bash -c '
    f={}; c=${f%.tsv}; c=${c##*/sites_}
    bcftools mpileup -f "$REF" -R "$f" -b "$OUT/bams.txt" -a FORMAT/AD,FORMAT/DP -q 255 -Q 20 --max-depth 1000000 \
      -Oz -o "$OUT/chunks/chunk_$c.vcf.gz" > "$OUT/chunks/chunk_$c.log" 2>&1 || { echo "chunk $c failed" >&2; exit 255; }
    echo "$(date "+%F %T") chunk $c done" >> "$OUT/chunks/progress.log"'
  ls "$OUT"/chunks/chunk_*.vcf.gz | sort > "$OUT/chunks/concat_order.txt"
  (( $(wc -l < "$OUT/chunks/concat_order.txt") == nc )) || { echo "pileup: missing chunk VCFs" >&2; exit 68; }
  bcftools concat -f "$OUT/chunks/concat_order.txt" -Oz -o "$OUT/allele_pileup.vcf.gz"
  bcftools index "$OUT/allele_pileup.vcf.gz"
  nrec=$(bcftools view -H "$OUT/allele_pileup.vcf.gz" | wc -l)
  log "pileup done: $nrec records for $ns sites"
fi

# ---- pseudo-bulk ----------------------------------------------------------------------------------------------------
if has_stage pb; then
  OMP_NUM_THREADS=1 /usr/bin/Rscript "$HERE/pb_per_animal_segment_genes.R" "$OUT"
  OMP_NUM_THREADS=1 /usr/bin/Rscript "$HERE/pb_all_nuclei_positions.R" "$OUT" "$OUT/inputs/gencode_vM23_genes.tsv"
  log "pseudo-bulk done"
fi

# ---- summary --------------------------------------------------------------------------------------------------------
python3 - "$OUT" "$VARIANT" "$DR_MODE" "$DR_OBJ" "$STAGES" "$nw" "$ns" "${DR_L14_TEST_WELLS:-}" "${DR_L14_TEST_SITES:-}" "${DR_L14_BAMS_DIR:-}" <<'PY'
import json, os, sys, hashlib
out, var, mode, obj, stages, nw, ns, tw, ts, bd = sys.argv[1:]
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
files = {f: md5(os.path.join(out, f)) for f in sorted(os.listdir(out)) if os.path.isfile(os.path.join(out, f))}
json.dump({"step": "L14", "variant": var, "mode": mode, "object": obj, "stages": stages.split(","), "wells": int(nw), "sites": int(ns),
           "test_hooks": {"wells": tw, "sites": ts, "bams_dir": bd}, "files_md5": files}, open(os.path.join(out, "L14_summary.json"), "w"), indent=1)
PY
log "L14 COMPLETE"
