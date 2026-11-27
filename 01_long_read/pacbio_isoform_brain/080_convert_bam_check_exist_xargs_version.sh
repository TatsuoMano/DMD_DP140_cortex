#!/bin/bash

base="long-read/split_bam_files"
sorted="long-read/sorted"
out="long-read/bw"


rep="FCtx1"
if [ ! -f ${out}/${rep} ]; then
	mkdir -p ${out}/${rep}
fi
if [ ! -f ${sorted}/${rep} ]; then
	mkdir -p ${sorted}/${rep}
fi
if [ ! -f list_${rep}.txt ]; then
	ls ${base}/${rep} > list_${rep}.txt
fi

function func(){
	i=${1}

	bam=$(basename ${i} .bam)
	ncores=2
	base="long-read/split_bam_files"
	sorted="long-read/sorted"
	out="long-read/bw"
	rep="FCtx1"
        		
	samtools sort -@ ${ncores} ${base}/${rep}/${bam}.bam -o ${sorted}/${rep}/${bam}.sorted.bam
	samtools index -@ ${ncores} ${sorted}/${rep}/${bam}.sorted.bam
	bamCoverage -b ${sorted}/${rep}/${bam}.sorted.bam -o ${out}/${rep}/${bam}.bw -of bigwig --binSize 1 --smoothLength 1 --numberOfProcessors $ncores
}

export -f func
cat list_${rep}.txt | xargs -P48 -I % bash -c "func %"


rep="FCtx2"
if [ ! -f ${out}/${rep} ]; then
	mkdir -p ${out}/${rep}
fi
if [ ! -f ${sorted}/${rep} ]; then
	mkdir -p ${sorted}/${rep}
fi
if [ ! -f list_${rep}.txt ]; then
	ls ${base}/${rep} > list_${rep}.txt
fi

function func(){
	i=${1}

	bam=$(basename ${i} .bam)
	ncores=2
	base="long-read/split_bam_files"
	sorted="long-read/sorted"
	out="long-read/bw"
	rep="FCtx2"
        		
	samtools sort -@ ${ncores} ${base}/${rep}/${bam}.bam -o ${sorted}/${rep}/${bam}.sorted.bam
	samtools index -@ ${ncores} ${sorted}/${rep}/${bam}.sorted.bam
	bamCoverage -b ${sorted}/${rep}/${bam}.sorted.bam -o ${out}/${rep}/${bam}.bw -of bigwig --binSize 1 --smoothLength 1 --numberOfProcessors $ncores
}

export -f func
cat list_${rep}.txt | xargs -P48 -I % bash -c "func %"

