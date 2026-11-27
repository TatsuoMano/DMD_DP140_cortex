#!/bin/bash
target_dir=long-read/mapping
mkdir -p ${target_dir}
# Map the long-read fastq.gz file to the reference genome using Minimap2
minimap2 -t 96 -ax splice:hq -uf ${SERVER_MNT}/NAS/database/UCSC_genome/hg38/hg38.fa \
	 long-read/FCtx1/FCtx1_merged.fastq.gz\
	 >${target_dir}/FCtx1_aligned_reads.sam

# Convert the SAM output to a BAM file using Samtools
samtools view -@ 48 -S -b ${target_dir}/FCtx1_aligned_reads.sam > ${target_dir}/FCtx1_aligned_reads.bam

# Sort the BAM file using Samtools
samtools sort  -@ 48 ${target_dir}/FCtx1_aligned_reads.bam -o ${target_dir}/FCtx1_sorted_aligned_reads.bam

# Index the sorted BAM file using Samtools
samtools index -@ 48 ${target_dir}/FCtx1_sorted_aligned_reads.bam


# Map the long-read fastq.gz file to the reference genome using Minimap2
minimap2 -t 96 -ax splice:hq -uf ${SERVER_MNT}/NAS/database/UCSC_genome/hg38/hg38.fa \
	 long-read/FCtx2/FCtx2_merged.fastq.gz\
	 >${target_dir}/FCtx2_aligned_reads.sam

# Convert the SAM output to a BAM file using Samtools
samtools view -@ 48 -S -b ${target_dir}/FCtx2_aligned_reads.sam > ${target_dir}/FCtx2_aligned_reads.bam

# Sort the BAM file using Samtools
samtools sort -@ 48 ${target_dir}/FCtx2_aligned_reads.bam -o ${target_dir}/FCtx2_sorted_aligned_reads.bam

# Index the sorted BAM file using Samtools
samtools index -@ 48 ${target_dir}/FCtx2_sorted_aligned_reads.bam
