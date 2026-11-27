#!/bin/bash
outdir="cellranger_output"
mkdir ${outdir}
while read line
do
    cellranger count --output-dir ${outdir}/${line}\
	       --id ${line} \
	       --transcriptome ${SERVER_MNT}/NAS/database/scRNA-ref/refdata-gex-GRCh38-2020-A\
	       --fastqs fastq/${line} \
	       --create-bam true
done < SRR_Acc_List_paired.txt

