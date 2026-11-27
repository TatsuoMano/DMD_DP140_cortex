#!/bin/bash
sradir="${SERVER_MNT}/NAS/SRA"
fastqdir="long-read/FCtx1/fastq"
mkdir -p ${sradir}
mkdir -p ${fastqdir}

function convert_file {
    line=$1
    FILE_FASTQ=${fastqdir}/${line}.fastq.gz
    if [ -f "${FILE_FASTQ}" ]; then
        echo "${FILE_FASTQ} exists."
    else
        fasterq-dump ${line} \
                     -S --include-technical -e 16 -p \
                     --outdir ${fastqdir}
        pigz -p 16 ${fastqdir}/${line}.fastq
    fi
}

while read line
do
    echo "Processing sample is ${line}"

    FILE_SRA=${sradir}/${line}/${line}.sra
    FILE_SRALITE=${sradir}/${line}/${line}.sralite
    FILE_FASTQ=${fastqdir}/${line}.fastq.gz

    if [ -f "${FILE_SRA}" ] || [ -f "${FILE_SRALITE}" ]; then
        if [ -f "${FILE_FASTQ}" ]; then
            echo "${FILE_FASTQ} exists."
        else
            echo "Start conversion for ${line}"
            convert_file ${line} &
        fi
    else
        echo "${line}.sra or ${line}.sralite does not exist. Start download ${line}.sra"
        prefetch ${line} \
                 --max-size 50GB \
                 --output-directory ${sradir}
        echo "Start conversion for ${line}"
        convert_file ${line} &
    fi
done < sample_list/FCtx1_PacBio_list.txt

# wait for all background processes to complete
wait

sradir="${SERVER_MNT}/NAS/SRA"
fastqdir="long-read/FCtx2/fastq"
mkdir -p ${sradir}
mkdir -p ${fastqdir}

function convert_file {
    line=$1
    FILE_FASTQ=${fastqdir}/${line}.fastq.gz
    if [ -f "${FILE_FASTQ}" ]; then
        echo "${FILE_FASTQ} exists."
    else
        fasterq-dump ${line} \
                     -S --include-technical -e 16 -p \
                     --outdir ${fastqdir}
        pigz -p 16 ${fastqdir}/${line}.fastq
    fi
}

while read line
do
    echo "Processing sample is ${line}"

    FILE_SRA=${sradir}/${line}/${line}.sra
    FILE_SRALITE=${sradir}/${line}/${line}.sralite
    FILE_FASTQ=${fastqdir}/${line}.fastq.gz

    if [ -f "${FILE_SRA}" ] || [ -f "${FILE_SRALITE}" ]; then
        if [ -f "${FILE_FASTQ}" ]; then
            echo "${FILE_FASTQ} exists."
        else
            echo "Start conversion for ${line}"
            convert_file ${line} &
        fi
    else
        echo "${line}.sra or ${line}.sralite does not exist. Start download ${line}.sra"
        prefetch ${line} \
                 --max-size 50GB \
                 --output-directory ${sradir}
        echo "Start conversion for ${line}"
        convert_file ${line} &
    fi
done < sample_list/FCtx2_PacBio_list.txt

# wait for all background processes to complete
wait
