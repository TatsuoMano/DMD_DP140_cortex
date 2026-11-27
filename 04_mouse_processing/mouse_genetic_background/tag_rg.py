"""Tag each read of one per-PCR-well SAM with its animal (RG) from the cell barcode, drop reads of nuclei not in the analyzed
object, and write a coordinate-sorted, indexed BAM. Usage: tag_rg.py <well.sam> <cells_animal.tsv> <outdir>"""
import os, subprocess, sys
sam, mapf, outdir = sys.argv[1:4]
well = os.path.basename(sam)[:-4]
cell2a = {}
for line in open(mapf):
    c, a = line.rstrip("\n").split("\t")
    if c.startswith(well + "."):
        cell2a[c[len(well) + 1:]] = a
animals = sorted({"WT_1", "WT_2", "WT_3", "WT_4", "mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4", "mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"})
out = f"{outdir}/{well}.bam"
p = subprocess.Popen(["samtools", "sort", "-@", "2", "-m", "1G", "-o", out, "-"], stdin=subprocess.PIPE, text=True)
w = p.stdin
for line in open(sam):
    if line.startswith("@"):
        if line.startswith("@PG") or line.startswith("@CO"):
            continue
        w.write(line); continue
    if not hasattr(w, "_rg"):
        for a in animals:
            w.write(f"@RG\tID:{a}\tSM:{a}\n")
        w._rg = True
    a = cell2a.get(line.split(",", 1)[0])
    if a is None:
        continue
    w.write(line.rstrip("\n") + f"\tRG:Z:{a}\n")
w.close(); p.wait()
subprocess.run(["samtools", "index", out], check=True)
