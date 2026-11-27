"""Which read filter reproduces the published per-isoform barcode lists?

My re-derivation counts primary alignments only and lands about 8-12% below the published lists across
every call, which is the signature of a filter difference rather than of a coordinate difference. This
counts the same windows under three filters on the whole sample.
"""
import glob, os, sys, csv
import pysam
S = sys.argv[1]
D = f"{os.environ['ISOFORM_BRAIN_ROOT']}/long-read/split_bam_files/{S}"
WIN = {"DP140": (32155365, 32155474), "Dp71": (31266800, 31266970),
       "DP427": (32155500, 33341388), "DMD": (31117222, 33341388)}
MODES = ["primary_only", "primary_plus_supplementary", "all_alignments"]
pos = {m: {w: set() for w in WIN} for m in MODES}
for f in sorted(glob.glob(f"{D}/*.bam")):
    bc = os.path.basename(f)[:-4].split("_")[0]
    for r in pysam.AlignmentFile(f, "rb", check_sq=False):
        if r.is_unmapped or r.reference_name != "chrX": continue
        ms = ["all_alignments"]
        if not r.is_secondary: ms.append("primary_plus_supplementary")
        if not r.is_secondary and not r.is_supplementary: ms.append("primary_only")
        bl = r.get_blocks()
        for w, (lo, hi) in WIN.items():
            if any(b[0] < hi and b[1] > lo for b in bl):
                for m in ms: pos[m][w].add(bc)
PUB = {"FCtx1": {"DMD": 2106, "DP427": 1533, "DP140": 191, "Dp71": 64},
       "FCtx2": {"DMD": 655, "DP427": 511, "DP140": 13, "Dp71": 6}}[S]
print(f"{S}  published: " + ", ".join(f"{w} {PUB[w]}" for w in WIN))
for m in MODES:
    print(f"  {m:<28} " + ", ".join(f"{w} {len(pos[m][w])}" for w in WIN))
import json
json.dump({m: {w: sorted(pos[m][w]) for w in WIN} for m in MODES}, open(f"/tmp/{S}_filtertest.json", "w"))
