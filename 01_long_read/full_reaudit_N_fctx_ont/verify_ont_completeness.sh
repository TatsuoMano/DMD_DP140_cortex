#!/bin/bash
# Audit of the ONT DMD pipeline: proves that no read was silently lost.
#
# The decisive check is that the number of primary alignments counted in the mapping stream equals the
# SRA spot count for that run. A dropped chunk, a truncated dump or a stream that died half way through
# all show up as a shortfall here, so this is what "complete" is allowed to mean.
# Also reports the per-chunk ledger and any chunk input still on disk (= not yet recovered).
cd ${ISOFORM_BRAIN_TRX_ROOT}/ONT || exit 1
declare -A SPOTS=( [SRR14808743]=18668000 [SRR14808744]=65880057 [SRR14808745]=71328400
                   [SRR14808746]=44079800 [SRR14808747]=61576667 )
declare -A SAMPLE=( [SRR14808743]=FCtx1 [SRR14808744]=FCtx1 [SRR14808745]=FCtx1
                    [SRR14808746]=FCtx2 [SRR14808747]=FCtx2 )
printf "%-13s %-6s %12s %12s %9s  %-8s %6s %8s  %s\n" run sample SRA_spots primary_seen shortfall chunks failed leftover verdict
fail_any=0
for r in SRR14808743 SRR14808744 SRR14808745 SRR14808746 SRR14808747; do
  spots=${SPOTS[$r]}
  seen=$(awk '/^primary /{print $2}' log/$r.samstats.txt 2>/dev/null)
  [ -n "$seen" ] || seen=$(awk '/primary$/{print $1}' dmd/$r.flagstat.txt 2>/dev/null | head -1)
  [ -n "$seen" ] || seen=0
  nok=$(ls dmd/chunk_${r}_part_*.bam.ok 2>/dev/null | wc -l)   # 0 for SRR14808746, mapped in one stream before chunking existed
  nfail=$(grep -c FAILED log/$r.chunkstate.tsv 2>/dev/null); nfail=${nfail:-0}
  left=$(ls chunks/${r}_part_* 2>/dev/null | wc -l)
  short=$(( spots - seen ))
  if [ ! -f dmd/$r.dmd.bam.ok ]; then v="NOT DONE"; [ "$left" -gt 0 -o "$seen" -eq 0 ] && v="IN PROGRESS"
  elif [ "$short" -eq 0 ] && [ "$left" -eq 0 ]; then v="PASS"
  else v="INCOMPLETE"; fail_any=1; fi
  printf "%-13s %-6s %12d %12d %9d  %-8s %6s %8s  %s\n" "$r" "${SAMPLE[$r]}" "$spots" "$seen" "$short" "${nok:-0}" "$nfail" "$left" "$v"
done
echo
echo "DMD-locus reads recovered per run:"
for r in SRR14808743 SRR14808744 SRR14808745 SRR14808746 SRR14808747; do
  [ -f dmd/$r.dmd.bam ] || continue
  printf "  %-13s locus %7d   DP140 first-exon window %5d\n" "$r" \
    "$(samtools view -c -F 0x900 dmd/$r.dmd.bam)" \
    "$(samtools view -c -F 0x900 dmd/$r.dmd.bam chrX:32155365-32155474)"
done
echo
[ "$fail_any" -eq 0 ] && echo "AUDIT: every finished run accounts for all of its reads." \
                      || echo "AUDIT: at least one finished run is short - do not treat it as complete."
