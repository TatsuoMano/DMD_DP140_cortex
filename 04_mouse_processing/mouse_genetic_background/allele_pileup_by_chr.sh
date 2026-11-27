#!/bin/bash
# (2026-10-15 06:17) The single mpileup over all sites (allele_pileup_per_animal.sh) had reached chr4:128,036,475 after 5 h.
# Its output up to that point was kept as partial.vcf.gz, and the remaining sites were split by chromosome and run in parallel:
# chrX, chr5, chr6, chr7, chr8, chr9, and chr4 beyond 128,036,475 (chr4b). Site lists: by_chr/sites_<c>.tsv (from sites_positions.tsv).
cd ~/projects/DMD-research/substrain_check_2026-10-15
for c in chrX chr4b chr5 chr6 chr7 chr8 chr9; do
  nohup bcftools mpileup -f ${SERVER_MNT}/NAS/database/UCSC_genome/mm10/mm10.fa -R by_chr/sites_$c.tsv -b bams.txt \
    -a FORMAT/AD,FORMAT/DP -q 255 -Q 20 --max-depth 1000000 -Oz -o by_chr/$c.vcf.gz > by_chr/$c.log 2>&1 &
done
wait
