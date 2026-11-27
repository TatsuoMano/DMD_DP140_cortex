"""Tag each read of one per-PCR-well SAM with its animal (RG) from the cell barcode, drop reads of nuclei not in the analyzed
object, and write a coordinate-sorted, indexed BAM. Usage: tag_rg.py <well.sam> <cells_animal.tsv> <outdir>
DR (stage 2 wave 2, 2026-10-21): copy of 04_mouse_processing/mouse_genetic_background/tag_rg.py for L14 with one change: an
optional 4th argument sets the samtools sort threads (default 2 as before; L14 passes 1 so that the step stays within its
8 threads with 4 wells at a time). The whitelist is the cells_animal.tsv that L14 writes from the all-nuclei object."""
import os, subprocess, sys
sam, mapf, outdir = sys.argv[1:4]
sort_threads = sys.argv[4] if len(sys.argv) > 4 else "2"   # DR
well = os.path.basename(sam)[:-4]
cell2a = {}
for line in open(mapf):
    c, a = line.rstrip("\n").split("\t")
    if c.startswith(well + "."):
        cell2a[c[len(well) + 1:]] = a
animals = sorted({"WT_1", "WT_2", "WT_3", "WT_4", "mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4", "mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"})
out = f"{outdir}/{well}.bam"
p = subprocess.Popen(["samtools", "sort", "-@", sort_threads, "-m", "1G", "-o", out, "-"], stdin=subprocess.PIPE, text=True)   # DR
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
if p.returncode != 0:                                       # DR: a failed sort must stop the step
    sys.exit(f"samtools sort failed for {well} (exit {p.returncode})")
subprocess.run(["samtools", "index", out], check=True)
