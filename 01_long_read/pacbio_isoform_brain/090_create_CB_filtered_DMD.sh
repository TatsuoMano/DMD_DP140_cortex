#!/bin/bash

# Define the region of interest. For example, chr1:1000-2000
GENE="DMD"
REGION="chrX:31117222-33341388"

# Sample name (replicate)
SAMPLE="FCtx1"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/sorted/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all bam files with the specified naming format
for BAM in ${INPUT}/*.sorted.bam; do
    # Check if the bam file has reads for the specific region
    if samtools view $BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi
done

# Define the region of interest. For example, chr1:1000-2000
GENE="Dp427"
REGION="chrX:32155500-33341388" 

# Sample name (replicate)
SAMPLE="FCtx1"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/sorted/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all bam files with the specified naming format
for BAM in ${INPUT}/*.sorted.bam; do
    # Check if the bam file has reads for the specific region
    if samtools view $BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi
done


# Define the region of interest. For example, chr1:1000-2000
GENE="Dp140"
REGION="chrX:32155365-32155474"

# Sample name (replicate)
SAMPLE="FCtx1"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/sorted/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all bam files with the specified naming format
for BAM in ${INPUT}/*.sorted.bam; do
    # Check if the bam file has reads for the specific region
    if samtools view $BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi
done


# Define the region of interest. For example, chr1:1000-2000
GENE="Dp70"
REGION="chrX:31266800-31266970" 
# Sample name (replicate)
SAMPLE="FCtx1"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/sorted/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all bam files with the specified naming format
for BAM in ${INPUT}/*.sorted.bam; do
    # Check if the bam file has reads for the specific region
    if samtools view $BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi
done


