"""Reliability and cell-type distribution of the ONT DP140 calls in FCtx2 (run SRR14808746).

Three questions:
 1. Is the barcode assignment specific? Negative control: pull the 16-mer from a position 30 nt further
    into the insert (where no cell barcode can be) and ask how often it matches the whitelist.
 2. How much read support does each positive nucleus carry, and does requiring a spliced first-exon read
    (analysis_ont_splice_structure.py) change the set?
 3. Where do the DP140+ nuclei sit: cell type, and HTR2C status (the claim the paper rests on).
"""
import os, csv, collections, random
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
READS = f"{HERE}/data/run746/FCtx2_run746_reads.tsv"
CELLS = f"{HERE}/data/run746/FCtx2_run746_cells.tsv"
BAM = f"{HERE}/audit_input/SRR14808746.dmd.bam"
WL = f"{HERE}/audit_input/FCtx2_barcode_celltype_assignments.txt"
PB = f"{HERE}/audit_input/barcodes_Dp140_FCtx2.txt"
HTR = (os.environ["DMD_ROOT"] + "/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv")
out = []
def p(s=""):
    print(s); out.append(s)

wl = {}
for l in open(WL):
    f = l.rstrip("\n").split("\t")
    if f and f[0] and f[0] != "barcode":
        wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
wl1 = {}
for b in wl:
    for i in range(16):
        for c in "ACGT":
            if c != b[i]:
                v = b[:i] + c + b[i + 1:]
                wl1[v] = None if (v in wl1 and wl1[v] != b) else b
wl1 = {k: v for k, v in wl1.items() if v}
rows = list(csv.DictReader(open(READS), delimiter="\t"))
p("# ONT FCtx2 DP140 calls: reliability and cell-type distribution (run SRR14808746)\n")

# ---- 1. barcode specificity: shifted-window negative control -------------------------------------
PRIMER = "CTACACGACGCTCTTCCGATCT"; COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
def semiglobal(pr, t):
    n, m = len(pr), len(t); prev = list(range(0, 1)) + [0] * m
    prev = [0] * (m + 1)
    for i in range(1, n + 1):
        cur = [i] + [0] * m; pi = pr[i - 1]
        for j in range(1, m + 1):
            cur[j] = min(prev[j - 1] + (pi != t[j - 1]), prev[j] + 1, cur[j - 1] + 1)
        prev = cur
    j = min(range(m + 1), key=lambda k: prev[k]); return prev[j], j
seqs = {r.query_name: r.query_sequence for r in pysam.AlignmentFile(BAM)
        if not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.query_sequence}
hit_real = hit_shift = n_primer = 0
for x in rows:
    if not x["primer_ed"]:
        continue
    s = seqs.get(x["read"])
    if not s:
        continue
    s_ = s if x["orientation"] == "fwd" else rc(s)
    d, end = semiglobal(PRIMER, s_[:250])
    if d > 5:
        continue
    n_primer += 1
    for off, tag in ((0, "real"), (30, "shift")):
        cand = s_[end + off: end + off + 16]
        ok = len(cand) == 16 and (cand in wl or cand in wl1)
        if tag == "real" and ok: hit_real += 1
        if tag == "shift" and ok: hit_shift += 1
p("## 1. Barcode specificity")
p(f"reads with the R1 primer found: {n_primer:,}")
p(f"  16-mer at the primer end matches the {len(wl):,}-barcode whitelist (exact or Hamming-1): {hit_real:,} ({100*hit_real/n_primer:.1f}%)")
p(f"  16-mer 30 nt further into the insert (negative control):                                 {hit_shift:,} ({100*hit_shift/n_primer:.2f}%)")
p(f"  -> specificity ratio {hit_real/max(hit_shift,1):.0f}x; the false-assignment floor is {100*hit_shift/n_primer:.2f}%\n")

# ---- 2. read support ------------------------------------------------------------------------------
spl = {}
if os.path.exists(f"{HERE}/RESULTS_splice_structure.md"):
    pass
lo, hi, TOL = 32155371, 32155469, 20
bam = pysam.AlignmentFile(BAM)
for r in bam.fetch("chrX", lo, hi):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    blocks = r.get_blocks()
    spl[r.query_name] = any(abs(b[0] - lo) <= TOL and b[0] > min(x[0] for x in blocks) for b in blocks)
dp = [x for x in rows if x["hit_DP140"] == "1" and x["cb"]]
per = collections.Counter(x["cb"] for x in dp)
per_spl = collections.Counter(x["cb"] for x in dp if spl.get(x["read"]))
umi = collections.defaultdict(set)
for x in dp:
    umi[x["cb"]].add(x["umi"])
p("## 2. Read support per DP140+ nucleus")
p(f"DP140-window reads carrying a barcode: {len(dp):,} in {len(per):,} nuclei "
  f"(median {sorted(per.values())[len(per)//2]} reads, {sum(1 for v in per.values() if v == 1)} nuclei on a single read)")
p(f"distinct UMIs per nucleus: median {sorted(len(v) for v in umi.values())[len(umi)//2]}, "
  f"{sum(1 for v in umi.values() if len(v) == 1)} nuclei on a single UMI")
p(f"nuclei keeping a SPLICED first-exon read: {len(per_spl):,} of {len(per):,}\n")

# ---- 3. cell type and HTR2C ----------------------------------------------------------------------
pb = {l.strip().split("\t")[0].split("-")[0] for l in open(PB) if l.strip()}
ont = set(per_spl)
htr = {}
if os.path.exists(HTR):
    for x in csv.DictReader(open(HTR)):
        if x.get("sample") == "FCtx2" or x["cell"].endswith("FCtx2"):
            htr[x["cell"].split("-")[0]] = float(x["HTR2C"])
p("## 3. Cell type of the DP140+ nuclei (spliced-read set)")
ct_all = collections.Counter(wl.values())
ct_ont = collections.Counter(wl.get(c, "?") for c in ont)
ct_pb = collections.Counter(wl.get(c, "?") for c in pb & set(wl))
p(f"{'cell type':<22}{'nuclei':>8}{'ONT DP140+':>12}{'rate %':>9}{'PacBio DP140+':>15}")
for ct, n in sorted(ct_all.items(), key=lambda kv: -100 * ct_ont[kv[0]] / max(kv[1], 1)):
    if n < 25:
        continue
    p(f"{ct:<22}{n:>8}{ct_ont[ct]:>12}{100*ct_ont[ct]/n:>9.1f}{ct_pb[ct]:>15}")
p(f"{'TOTAL':<22}{sum(ct_all.values()):>8}{len(ont):>12}{100*len(ont)/len(wl):>9.1f}{len(pb & set(wl)):>15}")
if htr:
    hp = {c for c, v in htr.items() if v > 0}
    a = len(ont & hp); b = len(ont) - a; c_ = len(hp) - a; d = len(wl) - len(hp) - b
    from math import comb
    p(f"\nHTR2C+ nuclei in FCtx2: {len(hp):,} of {len(htr):,} ({100*len(hp)/len(htr):.1f}%)")
    p(f"ONT DP140+ that are HTR2C+: {a} of {len(ont)} ({100*a/max(len(ont),1):.1f}%)  -> "
      f"{(a/max(len(ont),1))/(len(hp)/len(htr)):.2f}-fold over the sample rate")
    try:
        from scipy.stats import fisher_exact
        orr, pv = fisher_exact([[a, b], [c_, d]], alternative="greater")
        p(f"Fisher exact (one-sided, DP140+ enriched among HTR2C+): OR={orr:.2f}, p={pv:.2g}")
    except Exception as e:
        p(f"(scipy unavailable: {e})")
open(f"{HERE}/RESULTS_ont_qc.md", "w").write("\n".join(out) + "\n")
