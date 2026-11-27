#!/bin/bash
# FCtx ONT rescue of the DMD locus (GSE178175 ONT PromethION libraries, same 10x nuclei as the PacBio halves).
# v3, 2026-09-06. Runs on ncnp-trx40.
#
# Why v2: v1 mapped each 40-70 M-read run in one minimap2 | samtools stream. Two failures (SRR14808747,
# twice, deterministically at the same point) each destroyed ~70 min of mapping and left nothing to
# inspect. v2 splits every run into fixed-size chunks and maps them independently, so
#   - a failure costs one chunk, not a whole run,
#   - the failing chunk is identified and kept for inspection instead of being retried blindly,
#   - the whole pipeline is restartable: anything with a .ok marker is skipped.
# It also verifies the dumped read count against the SRA spot count, which v1 did not do.
#
# Out: dmd/<run>.dmd.bam (+ .bai) = alignments overlapping chrX:31,117,222-33,341,388
#      log/<run>.samstats.txt      = records / primary / primary_mapped, summed over chunks
#      log/<run>.chunkstate.tsv    = per-chunk outcome (ok / failed), so gaps are never silent
set -uo pipefail
W=${ISOFORM_BRAIN_TRX_ROOT}/ONT; mkdir -p $W/{fastq,dmd,log,sra,chunks}; cd $W
REF=${SERVER_MNT}/NAS/database/UCSC_genome/hg38/hg38.fa
NOTIFY=~/bin/notify_telegram.sh
THREADS=96
CHUNK_READS=4000000                       # 16 M lines per chunk; ~15 chunks for the largest run
declare -A RUNS=( [FCtx2]="SRR14808747" [FCtx1]="SRR14808743 SRR14808744 SRR14808745" )
declare -A SPOTS=( [SRR14808743]=18668000 [SRR14808744]=65880057 [SRR14808745]=71328400
                   [SRR14808746]=44079800 [SRR14808747]=61576667 )   # from the SRA runinfo
printf "chrX\t31117222\t33341388\n" > dmd_locus.bed

quiet() { h=$(date +%H); [ "$h" -ge 23 ] || [ "$h" -lt 6 ]; }
note() { echo "$(date '+%F %T') $1" >> log/pipeline.log; quiet || $NOTIFY "$1" >/dev/null 2>&1; }

# ---- one chunk: FASTA -> minimap2 -> pass-through stats -> DMD-locus BAM ---------------------------
map_chunk() {
  local cf=$1 out=$2 st=$3
  # GNU sed handles arbitrary line lengths; FASTA drops the quality string, which samtools 1.13
  # rejects on some SRA-dumped ONT records ("invalid QUAL character") and which nothing downstream uses.
  # Sanitise while converting: a handful of records in the SRA-dumped ONT FASTQ carry raw binary bytes
  # in the sequence line (7 of 4,000,000 in SRR14808747 chunk 003). minimap2 turns those into malformed
  # SAM (10 fields instead of 11, CIGAR query length 912 against SEQ length 361) and samtools aborts the
  # whole stream on the first one, which is what cost two chunks of SRR14808747 and the whole run under
  # v1. Anything outside ACGTN becomes N; the read is kept rather than dropped so counts stay exact.
  # LC_ALL=C so sed works byte-wise: the corrupt bytes are invalid UTF-8 and a multibyte locale
  # silently fails to match them (verified on the three bad lines of chunk 003).
  LC_ALL=C sed -n '1~4{s/^@/>/;p}; 2~4{s/[^ACGTNacgtn]/N/g; s/.*/\U&/; p}' "$cf" \
    | minimap2 -t $THREADS -ax splice -ub -k14 --secondary=no $REF - 2>> log/minimap2.err \
    | awk -v S="$st" '/^@/{print; next}
          {n++; um=int($2/4)%2; sec=int($2/256)%2; sup=int($2/2048)%2;
           if(sec==0 && sup==0){p++; if(um==0) pm++}
           print}
          END{printf "records %d\nprimary %d\nprimary_mapped %d\n", n, p, pm > S}' \
    | samtools view -@ 8 -b -h -L dmd_locus.bed -o "$out" -
  # every stage must have succeeded and the stats file must exist
  local rc=("${PIPESTATUS[@]}")
  for c in "${rc[@]}"; do [ "$c" -eq 0 ] || return 1; done
  [ -s "$st" ] || return 1
  return 0
}

for S in FCtx2 FCtx1; do
  for r in ${RUNS[$S]}; do
    [ -f dmd/$r.dmd.bam.ok ] && { note "[DMD-research] ONT $S $r already done, skipping"; continue; }

    # ---- 1. download + dump, verified against the SRA spot count ---------------------------------
    if [ ! -f fastq/$r.fastq.ok ]; then
      note "[DMD-research] ONT $S $r: download started"
      ( while true; do sleep 1800; quiet || $NOTIFY "[DMD-research] ONT $r downloading: $(du -sh sra/$r 2>/dev/null | cut -f1)" >/dev/null 2>&1; done ) & WD=$!
      for try in 1 2 3 4 5 6 7 8; do
        prefetch --max-size 200G -O sra $r >> log/$r.prefetch.log 2>&1 && break
        sleep 120
      done
      kill $WD 2>/dev/null
      [ -f sra/$r/$r.sra ] || { note "[DMD-research] ONT ERROR: prefetch failed for $r"; continue; }
      rm -f fastq/$r.fastq
      fasterq-dump -e 16 -p --outdir fastq -o $r.fastq sra/$r/$r.sra > log/$r.fasterq.log 2>&1 \
        || { note "[DMD-research] ONT ERROR: fasterq-dump failed for $r"; continue; }
      n=$(( $(wc -l < fastq/$r.fastq) / 4 ))
      if [ "$n" -ne "${SPOTS[$r]}" ]; then
        note "[DMD-research] ONT ERROR: $r dumped $n reads, SRA says ${SPOTS[$r]} - re-dumping once"
        rm -f fastq/$r.fastq
        fasterq-dump -e 16 -p --outdir fastq -o $r.fastq sra/$r/$r.sra > log/$r.fasterq2.log 2>&1
        n=$(( $(wc -l < fastq/$r.fastq) / 4 ))
        [ "$n" -eq "${SPOTS[$r]}" ] || { note "[DMD-research] ONT ERROR: $r still $n of ${SPOTS[$r]} reads, skipping run"; continue; }
      fi
      touch fastq/$r.fastq.ok
      note "[DMD-research] ONT $S $r: dumped and verified ($n reads = SRA spot count)"
    fi

    # ---- 2. split into chunks --------------------------------------------------------------------
    if [ ! -f chunks/$r.split.ok ]; then
      rm -f chunks/${r}_part_*
      split -l $((CHUNK_READS * 4)) -d -a 3 fastq/$r.fastq chunks/${r}_part_ || { note "[DMD-research] ONT ERROR: split failed for $r"; continue; }
      touch chunks/$r.split.ok
    fi
    parts=(chunks/${r}_part_*); nparts=${#parts[@]}
    note "[DMD-research] ONT Step: $S $r mapping $nparts chunks of $CHUNK_READS reads ($THREADS threads)"

    # ---- 3. map each chunk independently ----------------------------------------------------------
    : > log/$r.chunkstate.tsv
    nok=0; nfail=0
    for cf in "${parts[@]}"; do
      tag=$(basename "$cf"); cb=dmd/chunk_$tag.bam; cs=log/chunk_$tag.samstats
      if [ -f "$cb.ok" ]; then nok=$((nok+1)); echo -e "$tag\tok(cached)" >> log/$r.chunkstate.tsv; continue; fi
      if map_chunk "$cf" "$cb" "$cs"; then
        touch "$cb.ok"; nok=$((nok+1)); echo -e "$tag\tok" >> log/$r.chunkstate.tsv
        rm -f "$cf"                                  # reclaim disk as we go
      else
        nfail=$((nfail+1)); echo -e "$tag\tFAILED" >> log/$r.chunkstate.tsv
        note "[DMD-research] ONT WARNING: chunk $tag failed; kept at $cf for inspection"
      fi
      if [ $(( (nok+nfail) % 5 )) -eq 0 ]; then
        note "[DMD-research] ONT $S $r: $((nok+nfail))/$nparts chunks ($nfail failed)"
      fi
    done

    # ---- 4. merge, index, summarise ---------------------------------------------------------------
    # gather every chunk BAM belonging to this run. Using "${parts[@]}" here was wrong on a restart:
    # mapped chunks are deleted as they succeed, so a second pass would have merged only the chunks that
    # had previously FAILED and silently dropped the ones that had worked.
    ok_bams=(); for b in dmd/chunk_${r}_part_*.bam; do [ -f "$b.ok" ] && ok_bams+=("$b"); done
    nparts=$(( ${#ok_bams[@]} + $(ls chunks/${r}_part_* 2>/dev/null | wc -l) ))
    [ ${#ok_bams[@]} -gt 0 ] || { note "[DMD-research] ONT ERROR: no chunk succeeded for $r"; continue; }
    samtools merge -@ 8 -f -o dmd/$r.dmd.unsorted.bam "${ok_bams[@]}" \
      && samtools sort -@ 8 -o dmd/$r.dmd.bam dmd/$r.dmd.unsorted.bam \
      && samtools index dmd/$r.dmd.bam && rm -f dmd/$r.dmd.unsorted.bam
    awk '{a[$1]+=$2} END{for(k in a) print k, a[k]}' log/chunk_${r}_part_*.samstats > log/$r.samstats.txt
    cov=$(awk -v n=$nok -v t=$nparts 'BEGIN{printf "%.1f", 100*n/t}')
    note "[DMD-research] ONT $S $r DONE: $nok/$nparts chunks ok (${cov}% of reads), $nfail failed | $(tr '\n' ' ' < log/$r.samstats.txt) | DMD-locus reads $(samtools view -c -F 0x900 dmd/$r.dmd.bam) | DP140 exon window $(samtools view -c -F 0x900 dmd/$r.dmd.bam chrX:32155365-32155474)"
    if [ "$nfail" -eq 0 ]; then
      touch dmd/$r.dmd.bam.ok
      rm -f fastq/$r.fastq sra/$r/$r.sra chunks/$r.split.ok
    else
      note "[DMD-research] ONT $r: $nfail chunk(s) failed, inputs kept for a second pass"
    fi
  done
done
note "[DMD-research] ONT ALL RUNS COMPLETE"
