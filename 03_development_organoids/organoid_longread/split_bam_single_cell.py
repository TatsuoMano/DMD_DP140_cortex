import os
import pysam
from multiprocessing import Pool

# List of sample names
samples = [
    "SRR23933212", "SRR23933213", "SRR23933214",
    "SRR23933215", "SRR25656345", "SRR25656346", "SRR25656347"
]
samples=["tagged"]
# Specify the barcode list
barcode_list = (os.environ["ORGANOID_LR_ROOT"] + "/seurat_out/bc_celltype_assignments.txt")

# Load the barcode-cell type map
barcode_dict = {}
with open(barcode_list, "r") as f:
    for line in f:
        barcode, cell_type = line.strip().split("\t")
        barcode_dict[barcode] = cell_type

# Define a function to process one barcode for a given sample
def process_barcode(args):
    sample_name, barcode_cell_type = args
    barcode, cell_type = barcode_cell_type
    
    input_bam = f"long-read/mapping/{sample_name}_sorted_aligned_reads.bam"
    output_dir = f"long-read/split_bam_files/{sample_name}"
    os.makedirs(output_dir, exist_ok=True)

    # Open the input BAM file
    infile = pysam.AlignmentFile(input_bam, "rb")

    # Open the BAM file for this cell
    outfile = pysam.AlignmentFile(f"{output_dir}/{barcode}_{cell_type}.bam", "wb", header=infile.header)

    # Iterate over the reads in the BAM file
    for read in infile:
        # Check if the read name has the expected format
        if "_" in read.qname and ":" in read.qname.split("_")[1]:
            # Extract the barcode from the read name
            read_barcode = read.qname.split("_")[1].split(":")[1]

            # Skip the read if its barcode is not the current barcode
            if read_barcode != barcode:
                continue

            # Write the read to the BAM file
            outfile.write(read)
        else:
            print(f"Warning: Unexpected format in read name {read.qname}")

    # Close the BAM files
    infile.close()
    outfile.close()

# Process each sample with a pool of workers
for sample_name in samples:
    # Prepare arguments for each barcode-cell type combination
    args = [(sample_name, (barcode, cell_type)) for barcode, cell_type in barcode_dict.items()]
    
    # Use a pool of workers to process the barcodes concurrently
    with Pool() as p:
        p.map(process_barcode, args)
