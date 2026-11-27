"""How far is the nearest alignment from the diagnostic window, in the cells the published lists call
positive but whose per-cell BAM has no alignment inside that window? If the distances are small and
similar, the window used to build the lists was wider than the one documented."""
import os  # code release: paths read from the environment (EDITS.md)
import glob, sys, json
import pysam
S = "FCtx1"
WIN = {"DP140": (32155365, 32155474), "Dp71": (31266800, 31266970)}
EXTRA = {"DP140": ["CTACTATTCTCAACCC"],
         "Dp71": ["AACGAAACACCGTCTT","AGCCACGCATAGGCGA","AGTTCCCAGGGACTGT","CCTTTGGTCGTTCCCA",
                  "GAGTTTGGTACCACGC","GTCATTTTCCCGAATA","GTTGTGAAGGCGATAC","TCCTGCAAGGCGACAT"]}
for iso, bcs in EXTRA.items():
    lo, hi = WIN[iso]
    print(f"\n{iso}  documented window chrX:{lo:,}-{hi:,}")
    for bc in bcs:
        g = glob.glob(f"{os.environ['ISOFORM_BRAIN_ROOT']}/long-read/split_bam_files/{S}/{bc}_*.bam")
        best = None
        for r in pysam.AlignmentFile(g[0], "rb", check_sq=False):
            if r.is_unmapped or r.reference_name != "chrX": continue
            for b0, b1 in r.get_blocks():
                d = 0 if (b0 < hi and b1 > lo) else (lo - b1 if b1 <= lo else b0 - hi)
                if best is None or d < best[0]: best = (d, b0, b1)
        print(f"  {bc}  nearest aligned block {best[0]:>7,} bp away  (chrX:{best[1]:,}-{best[2]:,})")
