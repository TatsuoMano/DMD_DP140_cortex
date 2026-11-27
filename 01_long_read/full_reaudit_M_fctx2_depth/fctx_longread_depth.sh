#!/bin/bash
# FCtx1 long-read depth from the minimap2 BAM on ncnp-trx40 (FCtx1 only; the FCtx2 BAM is on ncnp-linux).
# Read names carry the scisorseqr tags: <SRR>.<n>_CB:<16nt>_UMI:<10nt>. Outputs per-cell read/UMI counts.
set -euo pipefail
cd ${ISOFORM_BRAIN_TRX_ROOT}
OUT=${ISOFORM_BRAIN_TRX_ROOT}/depth_stats; mkdir -p $OUT
WL=short-read/output/FCtx1_barcode_celltype_assignments.txt
# per-cell: reads and unique UMIs among primary mapped alignments (flag 0x904 excludes unmapped/secondary/supplementary)
samtools view -F 0x904 mapping/sorted_aligned_reads.bam | cut -f1 | \
  awk -F'_CB:' '{split($2,a,"_UMI:"); cb=a[1]; umi=a[2]; r[cb]++; if(!((cb SUBSEP umi) in u)){u[cb SUBSEP umi]=1; m[cb]++}} END{for(c in r) print c"\t"r[c]"\t"m[c]}' > $OUT/FCtx1_percell_reads_umis.tsv
# DMD-locus reads per cell (chrX:31117222-33341388) and DP140 first-exon window reads (chrX:32155365-32155474)
samtools view -F 0x904 mapping/sorted_aligned_reads.bam chrX:31117222-33341388 | cut -f1 | awk -F'_CB:' '{split($2,a,"_UMI:"); r[a[1]]++} END{for(c in r) print c"\t"r[c]}' > $OUT/FCtx1_percell_DMD_reads.tsv
samtools view -F 0x904 mapping/sorted_aligned_reads.bam chrX:32155365-32155474 | cut -f1 | awk -F'_CB:' '{split($2,a,"_UMI:"); r[a[1]]++} END{for(c in r) print c"\t"r[c]}' > $OUT/FCtx1_percell_DP140exon_reads.tsv
samtools flagstat mapping/sorted_aligned_reads.bam > $OUT/FCtx1_flagstat.txt
cp $WL $OUT/FCtx1_whitelist.txt
echo DONE > $OUT/DONE
