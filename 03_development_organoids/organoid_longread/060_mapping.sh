#!/bin/bash
target_dir=long-read/mapping
mkdir -p ${target_dir}
line="tagged"

# Map the long-read fastq.gz file to the reference genome using Minimap2

minimap2 -t 96 -ax splice:hq -uf ${SERVER_MNT}/NAS/database/UCSC_genome/hg38/hg38.fa \
   long-read/${line}_reads.fastq.gz\
   >${target_dir}/${line}_aligned_reads.sam

# Convert the SAM output to a BAM file using Samtools
samtools view -@ 96 -S -b ${target_dir}/${line}_aligned_reads.sam > ${target_dir}/${line}_aligned_reads.bam

# Sort the BAM file using Samtools
samtools sort  -@ 96 ${target_dir}/${line}_aligned_reads.bam -o ${target_dir}/${line}_sorted_aligned_reads.bam

# Index the sorted BAM file using Samtools
samtools index -@ 96 ${target_dir}/${line}_sorted_aligned_reads.bam
