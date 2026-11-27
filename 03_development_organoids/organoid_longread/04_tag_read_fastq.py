from Bio import SeqIO
import pandas as pd
import gzip
import os

# Specify the folder where fastq.gz files are located
input_folder = (os.environ["ORGANOID_LR_ROOT"] + "/fastq/long-read")
# Sepcify the output fastq.gz
output_fastq = "./long-read/tagged_reads.fastq.gz"  # Adjust the folder name if necessary
# Sepcify the csv(tsv) file including Name(readname), barcode, UMI
matrix_file = (os.environ["ORGANOID_LR_ROOT"] + "/long-read/output/OutputFiltered/FilteredDeconvBC_AllFiles.csv")

# Create the output folder if it doesn't exist
#os.makedirs(output_folder, exist_ok=True)

# Load the matrix containing read names, barcodes, and UMIs
matrix = pd.read_csv(matrix_file, sep='\t')  # Ensure the file is read as tab-separated
matrix.set_index("Name", inplace=True)  # Use the correct column name for read names

def get_barcode_umi(readname):
    try:
        barcode = matrix.loc['@' + readname, "Barcodes"]
        umi = matrix.loc['@' + readname, "UMI"]
        return barcode, umi
    except KeyError:
        return None, None

def process_fastq_file(input_fastq, output_handle):
    with gzip.open(input_fastq, "rt") as input_handle:
        for record in SeqIO.parse(input_handle, "fastq"):
            barcode, umi = get_barcode_umi(record.id)
            if barcode and umi:
                record.id = f"{record.id}_CB:{barcode}_UMI:{umi}"
                record.description = ""
                SeqIO.write(record, output_handle, "fastq")

# Process all the .fastq.gz files in the input folder and append their output to the merged output file
with gzip.open(output_fastq, "wt") as output_handle:
    for file_name in os.listdir(input_folder):
        if file_name.endswith(".fastq.gz"):
            input_fastq = os.path.join(input_folder, file_name)
            process_fastq_file(input_fastq, output_handle)
