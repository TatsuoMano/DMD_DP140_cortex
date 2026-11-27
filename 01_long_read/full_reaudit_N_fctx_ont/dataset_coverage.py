#!/usr/bin/env python3
"""Per-dataset DMD-locus coverage for FCtx1/FCtx2 x PacBio/Nanopore.

Figure S1 showed FCtx1 with both platforms pooled. This script shows every
dataset separately, and to see the DP140 first exon closely enough to judge it:
at the 2 kb binning of the existing panel a 100 bp exon is one bin.

Writes, per dataset, coverage over the whole locus at 2 kb and over a window
around the DP140 first exon at fine resolution. Coverage is accumulated from the
aligned blocks, so an intron is not counted as covered.

    python3 dataset_coverage.py --dataset FCtx1_ONT --bam a.bam b.bam \
        --whitelist wl.tsv --out FCtx1_ONT
"""
import argparse, collections
import numpy as np, pysam

LOCUS = (31117222, 33341388)          # chrX, hg38, as used by the pipeline
DP140_EX1 = (32155371, 32155469)      # hg38 first exon of DP140
WIN = 6000                            # +/- around it for the fine panel

ap = argparse.ArgumentParser()
ap.add_argument("--dataset", required=True)
ap.add_argument("--bam", nargs="+", required=True)
ap.add_argument("--reads", required=True,
                help="the pipeline's per-read table; barcodes are read from the sequence, "
                     "not from a tag, so the assignment is joined by read name")
ap.add_argument("--out", required=True)
ap.add_argument("--bin", type=int, default=2000)
ap.add_argument("--finebin", type=int, default=25)
A = ap.parse_args()

# The 10x barcode sits in the read sequence, not in a BAM tag, so it cannot be read
# back from the alignment. Reuse the assignment the pipeline already made and
# validated, joined on read name.
import csv
assign = {}
with open(A.reads) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for row in rd:
        cb = (row.get("cb") or "").strip()
        if cb:
            assign[row["read"]] = (cb.split("-")[0], (row.get("celltype") or "").strip())
print(f"{A.dataset}: {len(assign)} reads carry a barcode assignment")

NB = (LOCUS[1] - LOCUS[0]) // A.bin + 1
FS, FE = DP140_EX1[0] - WIN, DP140_EX1[1] + WIN
NF = (FE - FS) // A.finebin + 1
cov = collections.defaultdict(lambda: np.zeros(NB, dtype=np.int32))
ctype = {}
fine = collections.defaultdict(lambda: np.zeros(NF, dtype=np.int32))
n_read = n_kept = 0

for bamf in A.bam:
    for r in pysam.AlignmentFile(bamf, check_sq=False):
        n_read += 1
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        hit = assign.get(r.query_name)
        if hit is None:
            continue
        bc, ct = hit
        ctype[bc] = ct
        n_kept += 1
        for s, e in r.get_blocks():                 # blocks, so introns stay empty
            if e <= LOCUS[0] or s >= LOCUS[1]:
                continue
            i0 = max(0, (max(s, LOCUS[0]) - LOCUS[0]) // A.bin)
            i1 = min(NB - 1, (min(e, LOCUS[1]) - LOCUS[0]) // A.bin)
            cov[bc][i0:i1 + 1] += 1
            if e > FS and s < FE:
                j0 = max(0, (max(s, FS) - FS) // A.finebin)
                j1 = min(NF - 1, (min(e, FE) - FS) // A.finebin)
                fine[bc][j0:j1 + 1] += 1

bcs = sorted(cov)
print(f"  reads {n_read}, assigned to a whitelist barcode {n_kept}, barcodes with coverage {len(bcs)}")
np.savez_compressed(
    A.out + ".npz",
    dataset=A.dataset,
    barcodes=np.array(bcs, dtype="U20"),
    celltype=np.array([ctype.get(b, "") for b in bcs], dtype="U32"),
    bins=np.arange(LOCUS[0], LOCUS[1] + 1, A.bin)[:NB],
    cov=np.vstack([cov[b] for b in bcs]).astype(np.int16) if bcs else np.zeros((0, NB), np.int16),
    finebins=np.arange(FS, FE + 1, A.finebin)[:NF],
    fine=np.vstack([fine[b] for b in bcs]).astype(np.int16) if bcs else np.zeros((0, NF), np.int16),
    binsize=A.bin, finebinsize=A.finebin, dp140_ex1=np.array(DP140_EX1))
print(f"  wrote {A.out}.npz")
