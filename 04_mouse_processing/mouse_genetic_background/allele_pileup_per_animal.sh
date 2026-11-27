#!/bin/bash
# (2026-10-15) Allele counts per animal at C57BL/10J and C57BL/6NJ SNP sites (MGP REL-1505, GRCm38; PASS, homozygous alt) in the
# mouse sci-RNA-seq3 reads, to test whether the mdx23 colony carries C57BL/10 segments or is on C57BL/6N.
# Run on ncnp-linux in ~/projects/DMD-research/substrain_check_2026-10-15/ (inputs: sites_positions.tsv, sites_B10_6NJ.tsv).
set -euo pipefail
W=$(pwd); P=${DMD_SCI3_ROOT}/output_full/rmdup_sam_2
mkdir -p $W/bam_rg
Rscript -e 'suppressMessages(library(Seurat)); o <- readRDS("${DMD_SCI3_ROOT}/R_output/seurat_object_withCelltype.rds"); write.table(data.frame(cell = colnames(o), animal = o$Sample), "cells_animal.tsv", sep = "\t", quote = FALSE, row.names = FALSE)'
echo "$(date) cells_animal written: $(wc -l < cells_animal.tsv)"
ls $P/*.sam | xargs -P 24 -I{} python3 $W/tag_rg.py {} $W/cells_animal.tsv $W/bam_rg
ls $W/bam_rg/*.bam > bams.txt
echo "$(date) BAMs: $(wc -l < bams.txt)"
bcftools mpileup -f ${SERVER_MNT}/NAS/database/UCSC_genome/mm10/mm10.fa -R sites_positions.tsv -b bams.txt -a FORMAT/AD,FORMAT/DP -q 255 -Q 20 --max-depth 1000000 --threads 16 -Oz -o allele_pileup.vcf.gz
bcftools index allele_pileup.vcf.gz
echo "$(date) pileup done"
