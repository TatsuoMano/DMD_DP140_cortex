#!/bin/bash
# (2026-10-15 07:12) The chr4 job beyond 128 Mb (chr4b) ran at about 430 sites/min, 35% done after 53 min (dense C57BL/10
# region). It is stopped here, its output up to the last complete record is kept as chr4b_part1.vcf.gz, and the remaining
# sites are split into six chunks run in parallel (same mpileup settings as allele_pileup_by_chr.sh).
set -u
cd ~/projects/DMD-research/substrain_check_2026-10-15/by_chr
pid=$(pgrep -f "^bcftools mpileup .*sites_chr4b.tsv")
[ -n "$pid" ] && kill $pid && sleep 3
mv chr4b.vcf.gz chr4b_part1.vcf.gz
last=$(zcat chr4b_part1.vcf.gz 2>/dev/null | grep -v '^#' | awk -F'\t' 'NF==21' | tail -1 | cut -f2)
echo "chr4b stopped; last complete record chr4:$last"
awk -F'\t' -v p=$last '$2>p' sites_chr4b.tsv > sites_chr4c.tsv
n=$(wc -l < sites_chr4c.tsv); per=$(( (n + 5) / 6 )); echo "remaining sites: $n, $per per chunk"
split -l $per -d -a 1 sites_chr4c.tsv sites_chr4c_
for f in sites_chr4c_?; do
  c=${f#sites_}; mv $f $f.tsv
  nohup bcftools mpileup -f ${SERVER_MNT}/NAS/database/UCSC_genome/mm10/mm10.fa -R $f.tsv -b ../bams.txt \
    -a FORMAT/AD,FORMAT/DP -q 255 -Q 20 --max-depth 1000000 -Oz -o $c.vcf.gz > $c.log 2>&1 &
done
sleep 2; pgrep -af "bcftools mpileup" | grep -o "sites_[a-z0-9_]*"
