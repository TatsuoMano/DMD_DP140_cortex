#!/bin/bash
# PacBio counterpart of ont_dmd_pipeline_v3.sh, so that the two technologies can be compared under one
# calling rule. Everything is deliberately identical except the minimap2 preset (`splice:hq -uf` for
# PacBio CCS, as in the study's own 050_mapping.sh) and the input locations: the FCtx1 CCS FASTQs are
# already on this host, the FCtx2 .sra files are already in ${SERVER_MNT}/NAS/SRA.
#
# The manuscript's PacBio isoform calls use a first-exon *window* rule. On the ONT data that rule
# over-calls DP427 by roughly 25-fold, so comparing ONT-junction numbers with PacBio-window numbers
# would not be like for like. This pipeline re-derives the PacBio alignments so the same
# canonical-junction caller (ont_dmd_barcodes_v2.py) can be run on both.
set -uo pipefail
W=${ISOFORM_BRAIN_TRX_ROOT}/PB; mkdir -p $W/{fastq,dmd,log,chunks}; cd $W
REF=${SERVER_MNT}/NAS/database/UCSC_genome/hg38/hg38.fa
SRADIR=${SERVER_MNT}/NAS/SRA
FQ1=${ISOFORM_BRAIN_TRX_ROOT}/long-read/FCtx1_PacBio/fastq
NOTIFY=~/bin/notify_telegram.sh
THREADS=96
CHUNK_READS=1000000          # runs are 0.2-3.2 M reads, so this keeps 1-4 chunks each
declare -A RUNS=( [FCtx1]="SRR14808728 SRR14808729 SRR14808730 SRR14808731 SRR14808732 SRR14808733 SRR14808734 SRR14808735"
                  [FCtx2]="SRR14808736 SRR14808737 SRR14808738 SRR14808739 SRR14808740 SRR14808741 SRR14808742" )
declare -A SPOTS=( [SRR14808728]=1994964 [SRR14808729]=2913665 [SRR14808730]=2559272 [SRR14808731]=3219346
                   [SRR14808732]=2447659 [SRR14808733]=2334405 [SRR14808734]=2731126 [SRR14808735]=2013024
                   [SRR14808736]=1069301 [SRR14808737]=297808  [SRR14808738]=549338  [SRR14808739]=402627
                   [SRR14808740]=1557832 [SRR14808741]=754952  [SRR14808742]=194487 )
printf "chrX\t31117222\t33341388\n" > dmd_locus.bed
quiet() { h=$(date +%H); [ "$h" -ge 23 ] || [ "$h" -lt 6 ]; }
note() { echo "$(date '+%F %T') $1" >> log/pipeline.log; quiet || $NOTIFY "$1" >/dev/null 2>&1; }

map_chunk() {
  local cf=$1 out=$2 st=$3
  LC_ALL=C sed -n '1~4{s/^@/>/;p}; 2~4{s/[^ACGTNacgtn]/N/g; s/.*/\U&/; p}' "$cf" \
    | minimap2 -t $THREADS -ax splice:hq -uf --secondary=no $REF - 2>> log/minimap2.err \
    | awk -v S="$st" '/^@/{print; next}
          {n++; um=int($2/4)%2; sec=int($2/256)%2; sup=int($2/2048)%2;
           if(sec==0 && sup==0){p++; if(um==0) pm++}
           print}
          END{printf "records %d\nprimary %d\nprimary_mapped %d\n", n, p, pm > S}' \
    | samtools view -@ 8 -b -h -L dmd_locus.bed -o "$out" -
  local rc=("${PIPESTATUS[@]}")
  for c in "${rc[@]}"; do [ "$c" -eq 0 ] || return 1; done
  [ -s "$st" ] || return 1
  return 0
}

for S in FCtx1 FCtx2; do
  for r in ${RUNS[$S]}; do
    [ -f dmd/$r.dmd.bam.ok ] && { note "[DMD-research] PB $S $r already done, skipping"; continue; }
    # ---- obtain the FASTQ, verified against the SRA spot count -------------------------------------
    if [ ! -f fastq/$r.fastq.ok ]; then
      rm -f fastq/$r.fastq
      if [ -f $FQ1/$r.fastq.gz ]; then pigz -dc $FQ1/$r.fastq.gz > fastq/$r.fastq
      elif [ -f $SRADIR/$r/$r.sra ]; then fasterq-dump -e 16 -p --outdir fastq -o $r.fastq $SRADIR/$r/$r.sra > log/$r.fasterq.log 2>&1
      else prefetch --max-size 200G -O sra $r >> log/$r.prefetch.log 2>&1 && fasterq-dump -e 16 -p --outdir fastq -o $r.fastq sra/$r/$r.sra > log/$r.fasterq.log 2>&1; fi
      n=$(( $(wc -l < fastq/$r.fastq) / 4 ))
      [ "$n" -eq "${SPOTS[$r]}" ] || { note "[DMD-research] PB ERROR: $r has $n reads, SRA says ${SPOTS[$r]}"; continue; }
      touch fastq/$r.fastq.ok
      note "[DMD-research] PB $S $r: FASTQ ready and verified ($n reads = SRA spot count)"
    fi
    # ---- chunk and map ----------------------------------------------------------------------------
    if [ ! -f chunks/$r.split.ok ]; then
      rm -f chunks/${r}_part_*
      split -l $((CHUNK_READS * 4)) -d -a 3 fastq/$r.fastq chunks/${r}_part_ || { note "[DMD-research] PB ERROR: split failed for $r"; continue; }
      touch chunks/$r.split.ok
    fi
    parts=(chunks/${r}_part_*)
    : > log/$r.chunkstate.tsv
    nfail=0
    for cf in "${parts[@]}"; do
      tag=$(basename "$cf"); cb=dmd/chunk_$tag.bam; cs=log/chunk_$tag.samstats
      [ -f "$cb.ok" ] && { echo -e "$tag\tok(cached)" >> log/$r.chunkstate.tsv; continue; }
      if map_chunk "$cf" "$cb" "$cs"; then touch "$cb.ok"; echo -e "$tag\tok" >> log/$r.chunkstate.tsv; rm -f "$cf"
      else nfail=$((nfail+1)); echo -e "$tag\tFAILED" >> log/$r.chunkstate.tsv
           note "[DMD-research] PB WARNING: chunk $tag failed; kept at $cf"; fi
    done
    ok_bams=(); for b in dmd/chunk_${r}_part_*.bam; do [ -f "$b.ok" ] && ok_bams+=("$b"); done
    [ ${#ok_bams[@]} -gt 0 ] || { note "[DMD-research] PB ERROR: no chunk succeeded for $r"; continue; }
    samtools merge -@ 8 -f -o dmd/$r.dmd.unsorted.bam "${ok_bams[@]}" \
      && samtools sort -@ 8 -o dmd/$r.dmd.bam dmd/$r.dmd.unsorted.bam \
      && samtools index dmd/$r.dmd.bam && rm -f dmd/$r.dmd.unsorted.bam
    awk '{a[$1]+=$2} END{for(k in a) print k, a[k]}' log/chunk_${r}_part_*.samstats > log/$r.samstats.txt
    note "[DMD-research] PB $S $r DONE: ${#ok_bams[@]} chunks, $nfail failed | $(tr '\n' ' ' < log/$r.samstats.txt) | DMD-locus $(samtools view -c -F 0x900 dmd/$r.dmd.bam) | DP140 window $(samtools view -c -F 0x900 dmd/$r.dmd.bam chrX:32155365-32155474)"
    if [ "$nfail" -eq 0 ]; then touch dmd/$r.dmd.bam.ok; rm -f fastq/$r.fastq chunks/$r.split.ok; fi
  done
  # ---- per-sample merge so the caller gets one BAM per sample, as for ONT --------------------------
  sb=(); for r in ${RUNS[$S]}; do [ -f dmd/$r.dmd.bam.ok ] && sb+=("dmd/$r.dmd.bam"); done
  if [ ${#sb[@]} -gt 0 ]; then
    samtools merge -@ 8 -f -o dmd/${S}_PacBio.unsorted.bam "${sb[@]}" \
      && samtools sort -@ 8 -o dmd/${S}_PacBio.dmd.bam dmd/${S}_PacBio.unsorted.bam \
      && samtools index dmd/${S}_PacBio.dmd.bam && rm -f dmd/${S}_PacBio.unsorted.bam
    note "[DMD-research] PB $S merged ${#sb[@]}/$(echo ${RUNS[$S]} | wc -w) runs | DMD-locus $(samtools view -c -F 0x900 dmd/${S}_PacBio.dmd.bam) | DP140 window $(samtools view -c -F 0x900 dmd/${S}_PacBio.dmd.bam chrX:32155365-32155474)"
  fi
done
note "[DMD-research] PB ALL RUNS COMPLETE"
