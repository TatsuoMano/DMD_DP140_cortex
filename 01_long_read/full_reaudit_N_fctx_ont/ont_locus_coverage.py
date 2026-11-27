#!/usr/bin/env python3
"""Per-nucleus coverage of the DMD locus, for the Figure S1 coverage panels.

The original panels were rendered by Millefy from per-cell bigwig files on a host that is unavailable,
and their cell-type labels came from an annotation baked into the bigwig filenames rather than from the
annotation the rest of the paper uses. This rebuilds the same quantity from the alignments produced by
this study's own pipeline: every primary alignment overlapping the locus is assigned to a nucleus by the
same barcode rule as the isoform caller, and coverage is accumulated per nucleus in fixed bins.
"""
import sys, argparse, csv, collections
import numpy as np, pysam
PRIMER = "CTACACGACGCTCTTCCGATCT"; CBL = 16; SEARCH = 200; MAXED = 5
LOCUS = (31117222, 33341388)
COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
def semiglobal(p, t):
    n, m = len(p), len(t); prev = [0] * (m + 1)
    for i in range(1, n + 1):
        cur = [i] + [0] * m; pi = p[i - 1]
        for j in range(1, m + 1):
            cur[j] = min(prev[j - 1] + (pi != t[j - 1]), prev[j] + 1, cur[j - 1] + 1)
        prev = cur
    j = min(range(m + 1), key=lambda k: prev[k]); return prev[j], j
ap = argparse.ArgumentParser()
ap.add_argument("--bam", nargs="+", required=True); ap.add_argument("--whitelist", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--bin", type=int, default=2000)
A = ap.parse_args()
wl = {}
for l in open(A.whitelist):
    f = l.rstrip("\n").split("\t")
    if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
wl1 = {}
for b in wl:
    for i in range(CBL):
        for c in "ACGT":
            if c != b[i]:
                v = b[:i] + c + b[i + 1:]; wl1[v] = None if (v in wl1 and wl1[v] != b) else b
wl1 = {k: v for k, v in wl1.items() if v}
NB = (LOCUS[1] - LOCUS[0]) // A.bin + 1
cov = collections.defaultdict(lambda: np.zeros(NB, dtype=np.int32))
st = collections.Counter()
for bamf in A.bam:
    for r in pysam.AlignmentFile(bamf):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        blocks = [b for b in r.get_blocks() if b[0] < LOCUS[1] and b[1] > LOCUS[0]]
        if not blocks: continue
        st["locus"] += 1
        seq = r.query_sequence or ""
        if len(seq) < 100: continue
        best = None
        for s_ in (seq, rc(seq)):
            d, end = semiglobal(PRIMER, s_[:SEARCH])
            if d <= MAXED and (best is None or d < best[0]): best = (d, end, s_)
        if not best: continue
        st["primer"] += 1
        cb = None; d, end, s_ = best
        for off in (0, -1, 1):
            cand = s_[end + off: end + off + CBL]
            if len(cand) == CBL:
                if cand in wl: cb = cand
                elif cand in wl1: cb = wl1[cand]
                if cb: break
        if not cb: continue
        st["assigned"] += 1
        v = cov[cb]
        for b0, b1 in blocks:
            i0 = max(0, (b0 - LOCUS[0]) // A.bin); i1 = min(NB - 1, (b1 - LOCUS[0]) // A.bin)
            v[i0:i1 + 1] += 1
print(f"locus reads {st['locus']:,}; primer found {st['primer']:,}; assigned to a nucleus {st['assigned']:,} "
      f"({100*st['assigned']/max(st['locus'],1):.1f}%); nuclei with coverage {len(cov):,}", file=sys.stderr)
np.savez_compressed(A.out, barcodes=np.array(sorted(cov)), bins=np.arange(NB) * A.bin + LOCUS[0],
                    cov=np.vstack([cov[b] for b in sorted(cov)]).astype(np.int16), binsize=A.bin)
print(f"wrote {A.out}.npz", file=sys.stderr)
