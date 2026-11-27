#!/usr/bin/env python3
"""Assign 10x nuclei to ONT DMD reads and call isoforms, v2 (2026-09-05).

Changes from v1, both from the independent audit run on FCtx2 SRR14808746 (audit/REPORT.md):

 1. The UMI is 12 nt, not 10. Hardwick et al. sequenced 28 cycles of Read 1 (16 nt barcode + 12 nt UMI,
    i.e. 10x v3), and in these reads the poly(T) starts modally 12 nt after the barcode. v1 read 10 nt,
    which corrupted every UMI and so every duplicate estimate. The barcode precedes the UMI and was
    unaffected.
 2. An isoform now requires the exact RefSeq junction from the next common exon into the unique first
    exon, not merely coverage of the first exon. On FCtx2 run 746 the naive window rule added 62 false
    DP427 nuclei (170 non-canonical primary overlaps against 7 canonical reads). Both calls are emitted
    so the difference stays visible: `<iso>_win` (v1 rule) and `<iso>` (junction rule).

Both rules are reported per nucleus so that the manuscript's existing PacBio window-based numbers stay
comparable with the stricter ONT numbers.
"""
import sys, argparse, collections, csv
import pysam

PRIMER = "CTACACGACGCTCTTCCGATCT"; CBL = 16; UMIL = 12; SEARCH = 250; MAXED = 5; JTOL = 12
# (first-exon low, first-exon high, required junction donor = end of the next common exon), BAM 0-based
ISO = {"DP427": (33339258, 33339388, 33020200),
       "DP140": (32155370, 32155469, 31968514),
       "Dp71":  (31266809, 31266954, 31261016)}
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
ap.add_argument("--out", required=True); ap.add_argument("--pacbio_dir"); ap.add_argument("--sample", default="FCtx2")
A = ap.parse_args()

wl = {}
for l in open(A.whitelist):
    f = l.rstrip("\n").split("\t")
    if f and f[0] and f[0] != "barcode":
        wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
wl1 = {}
for b in wl:
    for i in range(CBL):
        for c in "ACGT":
            if c != b[i]:
                v = b[:i] + c + b[i + 1:]
                wl1[v] = None if (v in wl1 and wl1[v] != b) else b
wl1 = {k: v for k, v in wl1.items() if v}
print(f"whitelist {len(wl):,}; unique Hamming-1 neighbours {len(wl1):,}", file=sys.stderr)

rows = []; st = collections.Counter()
for bamf in A.bam:
    for r in pysam.AlignmentFile(bamf):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        st["primary"] += 1
        blocks = r.get_blocks()
        if not any(b[0] < LOCUS[1] and b[1] > LOCUS[0] for b in blocks):
            continue
        st["dmd"] += 1
        hits = {}
        for k, (lo, hi, don) in ISO.items():
            hits[k + "_win"] = int(any(b[0] < hi and b[1] > lo for b in blocks))
            # canonical junction: consecutive blocks (donor_end, first_exon_start) within JTOL
            hits[k] = int(any(abs(blocks[i][1] - don) <= JTOL and abs(blocks[i + 1][0] - lo) <= JTOL
                              for i in range(len(blocks) - 1)))
        if not any(hits.values()):
            continue
        seq = r.query_sequence or ""; best = None
        for ori, s_ in (("fwd", seq), ("rev", rc(seq))):
            d, end = semiglobal(PRIMER, s_[:SEARCH])
            if d <= MAXED and (best is None or d < best[0]):
                best = (d, end, ori, s_)
        cb = umi = None; dist = None
        if best:
            st["primer"] += 1; d, end, ori, s_ = best
            for off in (0, -1, 1):
                cand = s_[end + off: end + off + CBL]
                if len(cand) == CBL:
                    if cand in wl: cb, dist = cand, 0
                    elif cand in wl1: cb, dist = wl1[cand], 1
                    if cb:
                        umi = s_[end + off + CBL: end + off + CBL + UMIL]; break
        if cb: st["assigned"] += 1
        rows.append(dict(run=bamf.split("/")[-1].split(".")[0], read=r.query_name, mapq=r.mapping_quality,
                         orientation=best[2] if best else "", primer_ed=best[0] if best else "",
                         cb=cb or "", cb_dist=dist if dist is not None else "", umi=umi or "",
                         celltype=wl.get(cb, "") if cb else "", ref_start=r.reference_start, ref_end=r.reference_end, **hits))
print(f"primary {st['primary']:,}; DMD-locus {st['dmd']:,}; isoform-informative {len(rows):,}; "
      f"primer {st['primer']:,}; barcode assigned {st['assigned']:,}", file=sys.stderr)
if not rows:
    sys.exit("no isoform-informative reads")
with open(f"{A.out}_reads.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)

KEYS = [k for k in list(ISO) + [k + "_win" for k in ISO]]
per = collections.defaultdict(collections.Counter); umis = collections.defaultdict(lambda: collections.defaultdict(set))
for x in rows:
    if not x["cb"]: continue
    per[x["cb"]]["reads"] += 1
    if x["cb_dist"] == 0: per[x["cb"]]["exact"] += 1
    for k in KEYS:
        if x[k]:
            per[x["cb"]][k] += 1
            umis[x["cb"]][k].add(x["umi"])
cells = [dict(cb=cb, celltype=wl.get(cb, ""), reads=c["reads"], exact_barcode_reads=c["exact"],
              **{f"{k}_reads": c[k] for k in KEYS},
              **{f"{k}_umis": len(umis[cb][k]) for k in KEYS},
              **{f"{k}_pos": int(c[k] > 0) for k in KEYS}) for cb, c in per.items()]
with open(f"{A.out}_cells.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(cells[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(cells)
print("\nnuclei positive by each rule (barcode exact or Hamming-1):", file=sys.stderr)
for k in ISO:
    j = sum(x[f"{k}_pos"] for x in cells); wq = sum(x[f"{k}_win_pos"] for x in cells)
    je = sum(1 for x in cells if x[f"{k}_pos"] and x["exact_barcode_reads"] > 0)
    print(f"  {k:6s} junction rule {j:5d} (exact-barcode {je:5d})   window rule {wq:5d}   "
          f"window-only false calls {wq - j:5d}", file=sys.stderr)
if A.pacbio_dir:
    print("\nagainst the PacBio sets:", file=sys.stderr)
    for iso, fn in (("DP427", "Dp427"), ("DP140", "Dp140"), ("Dp71", "Dp70")):
        try:
            pb = {l.strip().split("\t")[0].split("-")[0] for l in open(f"{A.pacbio_dir}/barcodes_{fn}_{A.sample}.txt") if l.strip()} & set(wl)
        except FileNotFoundError:
            continue
        ont = {x["cb"] for x in cells if x[f"{iso}_pos"]}
        print(f"  {iso:6s} PacBio {len(pb):5d}  ONT {len(ont):5d}  both {len(pb & ont):4d}  "
              f"ONT-only {len(ont - pb):5d}  PacBio-only {len(pb - ont):5d}", file=sys.stderr)
