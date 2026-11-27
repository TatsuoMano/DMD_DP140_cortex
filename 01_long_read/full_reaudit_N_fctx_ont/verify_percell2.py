"""Re-derive the published per-cell isoform calls straight from the per-barcode BAMs.

The per-cell BAMs carry no index, so reads are streamed rather than queried by region; each file holds
only a few thousand alignments. Both the window test that produced the frozen barcode lists and the
canonical-junction test used in this study's re-analysis are evaluated on the same reads, so the two
rules can be compared on identical input.
"""
import os, sys, glob, csv
import pysam
S = sys.argv[1]
D = f"{os.environ['ISOFORM_BRAIN_ROOT']}/long-read/split_bam_files/{S}"
WIN = {"DP140": (32155365, 32155474), "Dp71": (31266800, 31266970),
       "DP427": (32155500, 33341388), "DMD": (31117222, 33341388)}
JUNC = {"DP427": 33020200, "DP140": 31968514, "Dp71": 31261016}
FE = {"DP427": (33339258, 33339388), "DP140": (32155370, 32155469), "Dp71": (31266809, 31266954)}
TOL = 12
bams = sorted(glob.glob(f"{D}/*.bam"))
print(f"{S}: {len(bams)} per-cell BAMs", file=sys.stderr, flush=True)
rows = []
for k, f in enumerate(bams):
    if k % 2000 == 0: print(f"  {k}", file=sys.stderr, flush=True)
    bc = os.path.basename(f)[:-4].split("_")[0]
    c = {f"{w}_win": 0 for w in WIN}; c.update({f"{w}_junc": 0 for w in JUNC}); c["chrX_reads"] = 0
    for r in pysam.AlignmentFile(f, "rb", check_sq=False):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        if r.reference_name != "chrX": continue
        c["chrX_reads"] += 1
        bl = r.get_blocks()
        for w, (lo, hi) in WIN.items():
            if any(b[0] < hi and b[1] > lo for b in bl): c[f"{w}_win"] += 1
        for w, don in JUNC.items():
            lo = FE[w][0]
            if any(abs(bl[i][1] - don) <= TOL and abs(bl[i + 1][0] - lo) <= TOL for i in range(len(bl) - 1)):
                c[f"{w}_junc"] += 1
    rows.append(dict(barcode=bc, **c))
out = f"/tmp/{S}_percell_calls.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
n = lambda k: sum(1 for r in rows if r[k] > 0)
print(f"{S} window rule: DMD+ {n('DMD_win')}, DP427+ {n('DP427_win')}, DP140+ {n('DP140_win')}, Dp71+ {n('Dp71_win')}", file=sys.stderr)
print(f"{S} junction rule: DP427+ {n('DP427_junc')}, DP140+ {n('DP140_junc')}, Dp71+ {n('Dp71_junc')}", file=sys.stderr)
print(f"wrote {out}", file=sys.stderr)
