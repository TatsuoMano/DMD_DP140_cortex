#!/bin/bash

mkdir long-read/cellular_barcode

# Define the region of interest. For example, chr1:1000-2000
GENE="NOTCH2NLC"
REGION="chr1:149373921-149475336"

# Sample name (replicate)
SAMPLE="tagged"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/split_bam_files/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all BAM files with the specified naming format
for BAM in ${INPUT}/*.bam; do
    # Define temporary sorted BAM file and index
    SORTED_BAM="${BAM%.bam}.sorted.bam"
    
    # Sort and index the BAM file
    samtools sort -o $SORTED_BAM $BAM
    samtools index $SORTED_BAM

    # Check if the sorted BAM file has reads for the specific region
    if samtools view $SORTED_BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi

    # Remove temporary sorted BAM file and its index to save space
    rm $SORTED_BAM $SORTED_BAM.bai
done

# Define the region of interest. For example, chr1:1000-2000
GENE="DMD"
REGION="chrX:31117222-33341388"

# Sample name (replicate)
SAMPLE="tagged"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/split_bam_files/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all BAM files with the specified naming format
for BAM in ${INPUT}/*.bam; do
    # Define temporary sorted BAM file and index
    SORTED_BAM="${BAM%.bam}.sorted.bam"
    
    # Sort and index the BAM file
    samtools sort -o $SORTED_BAM $BAM
    samtools index $SORTED_BAM

    # Check if the sorted BAM file has reads for the specific region
    if samtools view $SORTED_BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi

    # Remove temporary sorted BAM file and its index to save space
    rm $SORTED_BAM $SORTED_BAM.bai
done

# Define the region of interest. For example, chr1:1000-2000
GENE="Dp427"
REGION="chrX:32155500-33341388" 

# Sample name (replicate)
SAMPLE="tagged"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/split_bam_files/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all BAM files with the specified naming format
for BAM in ${INPUT}/*.bam; do
    # Define temporary sorted BAM file and index
    SORTED_BAM="${BAM%.bam}.sorted.bam"
    
    # Sort and index the BAM file
    samtools sort -o $SORTED_BAM $BAM
    samtools index $SORTED_BAM

    # Check if the sorted BAM file has reads for the specific region
    if samtools view $SORTED_BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi

    # Remove temporary sorted BAM file and its index to save space
    rm $SORTED_BAM $SORTED_BAM.bai
done


# Define the region of interest. For example, chr1:1000-2000
GENE="Dp140"
REGION="chrX:32155365-32155474"

# Sample name (replicate)
SAMPLE="tagged"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/split_bam_files/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all BAM files with the specified naming format
for BAM in ${INPUT}/*.bam; do
    # Define temporary sorted BAM file and index
    SORTED_BAM="${BAM%.bam}.sorted.bam"
    
    # Sort and index the BAM file
    samtools sort -o $SORTED_BAM $BAM
    samtools index $SORTED_BAM

    # Check if the sorted BAM file has reads for the specific region
    if samtools view $SORTED_BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi

    # Remove temporary sorted BAM file and its index to save space
    rm $SORTED_BAM $SORTED_BAM.bai
done


# Define the region of interest. For example, chr1:1000-2000
GENE="Dp70"
REGION="chrX:31266800-31266970" 

# Sample name (replicate)
SAMPLE="tagged"

# Output file
OUTPUT="long-read/cellular_barcode/barcodes_${GENE}_${SAMPLE}.txt"

# Split bams
INPUT="long-read/split_bam_files/${SAMPLE}"

# Clear any existing output file
> $OUTPUT

# Loop over all BAM files with the specified naming format
for BAM in ${INPUT}/*.bam; do
    # Define temporary sorted BAM file and index
    SORTED_BAM="${BAM%.bam}.sorted.bam"
    
    # Sort and index the BAM file
    samtools sort -o $SORTED_BAM $BAM
    samtools index $SORTED_BAM

    # Check if the sorted BAM file has reads for the specific region
    if samtools view $SORTED_BAM $REGION | grep -q .; then
        # Extract the filename without path
        FILENAME=$(basename $BAM)
        # Extract the cellular barcode from the filename
        BARCODE=$(echo $FILENAME | cut -d'_' -f1)
        echo $BARCODE >> $OUTPUT
    fi

    # Remove temporary sorted BAM file and its index to save space
    rm $SORTED_BAM $SORTED_BAM.bai
done

