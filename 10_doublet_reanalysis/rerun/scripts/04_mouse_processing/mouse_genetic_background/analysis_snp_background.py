"""Genetic background of the three mouse groups from their own reads (2026-10-15).
Input: results/allele_pileup.vcf.gz (bcftools mpileup per animal at MGP REL-1505 sites, server_scripts/allele_pileup_per_animal.sh)
and results/sites_B10_6NJ.tsv (site, ref, alt, strain: C57BL_10J or C57BL_6NJ; PASS, homozygous alt against the C57BL/6J reference).
Per animal and site: reads with the reference (C57BL/6J) allele and with the strain allele. A site counts as typed in an animal
at >=4 reads. Questions: (1) does any animal carry C57BL/10 alleles, and where (10-Mb windows, the Dmd region)? (2) does the
mdx23 colony carry C57BL/6N alleles? The wild-type mice (purchased C57BL/6J) give the background rate of non-reference reads."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import gzip, os, sys
from collections import defaultdict
import numpy as np, pandas as pd
import drsets as DS   # retargeted (wave 2)
H = os.path.dirname(os.path.abspath(__file__)); R = DR.out("2026-10-15_mouse_substrain_check/results")   # L14 inputs and M14 outputs in the mirror
PUB = DR.orig("2026-10-15_mouse_substrain_check/results")   # public inputs of the same folder: sites_B10_6NJ.tsv (MGP REL-1505), gencode_vM23_genes.tsv
sites = pd.read_csv(f"{PUB}/sites_B10_6NJ.tsv", sep="\t", header=None, names=["chr", "pos", "ref", "alt", "strain"])
key = {}
for r in sites.itertuples():   # a position in both lists (same alleles) is labelled "both"; 9,737 such positions
    k = (r.chr, r.pos)
    key[k] = (r.ref, r.alt, "both") if k in key and key[k][:2] == (r.ref, r.alt) else key.get(k, (r.ref, r.alt, r.strain))
rows = []
import glob, zlib
VCFS = sorted(glob.glob(f"{R}/allele_pileup_part*.vcf.gz"))   # the first full run (stopped part way) and the per-chromosome runs


def lines(path):
    """Read a bgzip VCF that may be truncated (copied while being written): stop at the last complete block."""
    try:
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.endswith("\n"):
                    yield line
    except (EOFError, zlib.error, OSError):
        return


for path in VCFS:
    for line in lines(path):
        if line.startswith("##"):
            continue
        c = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            samples = c[9:]; continue
        k = (c[0], int(c[1]))
        if k not in key:
            continue
        ref, alt, strain = key[k]
        if c[3] != ref:
            continue
        alts = c[4].split(",")
        fmt = c[8].split(":"); ia = fmt.index("AD")
        j = alts.index(alt) + 1 if alt in alts else None
        for s, v in zip(samples, c[9:]):
            ad = v.split(":")[ia].split(",")
            if ad[0] == ".":
                continue
            nr = int(ad[0]); na = int(ad[j]) if j is not None and j < len(ad) else 0
            if nr + na > 0:
                rows.append((s, c[0], int(c[1]), strain, nr, na))
d = pd.DataFrame(rows, columns=["animal", "chr", "pos", "strain", "ref_reads", "alt_reads"])
d = d.drop_duplicates(["animal", "chr", "pos"])   # a site at the boundary of two part files is counted once
d["group"] = d.animal.str.split("_").str[0]
d["depth"] = d.ref_reads + d.alt_reads
d.to_csv(f"{R}/snp_allele_counts.tsv.gz", sep="\t", index=False, compression="gzip")
t = d[d.depth >= 4].copy(); t["alt_frac"] = t.alt_reads / t.depth
t["alt_call"] = t.alt_frac >= 0.8; t["ref_call"] = t.alt_frac <= 0.2
summ = t.groupby(["strain", "animal"]).agg(typed=("pos", "size"), alt_homozygous=("alt_call", "sum"), ref=("ref_call", "sum")).reset_index()
summ["alt_pct"] = (100 * summ.alt_homozygous / summ.typed).round(2)
summ.to_csv(f"{R}/snp_summary_per_animal.tsv", sep="\t", index=False)
print(summ.to_string(index=False))
# sites typed in all twelve animals: the cleanest comparison
for strain in ("C57BL_10J", "C57BL_6NJ"):
    s = t[t.strain == strain]
    piv = s.pivot_table(index=["chr", "pos"], columns="animal", values="alt_frac")
    full = piv.dropna()
    print(f"\n{strain}: sites typed in all 12 animals: {len(full)}")
    if len(full):
        grp = {a: a.split("_")[0] for a in full.columns}
        calls = (full >= 0.8)
        by = calls.T.groupby(grp).mean().T
        pattern = by.apply(lambda r: "".join("A" if r[g] == 1 else ("r" if r[g] == 0 else "m") for g in ("WT", "mdx23", "mdx52")), axis=1)
        print("pattern WT/mdx23/mdx52 (A = all animals alt, r = all ref, m = mixed):", pattern.value_counts().to_dict())
        sel = full[pattern != "rrr"]
        if len(sel):
            out = sel.round(2).reset_index()
            out.to_csv(f"{R}/snp_{strain}_nonref_sites.tsv", sep="\t", index=False)
            print(out.head(40).to_string(index=False))
# 10-Mb windows: share of typed B10 sites carrying the B10 allele, per group
b = t[t.strain == "C57BL_10J"].copy(); b["win"] = (b.pos // 10_000_000) * 10
w = b.groupby(["chr", "win", "group"]).agg(typed=("pos", "size"), alt=("alt_call", "sum")).reset_index()
w["alt_pct"] = 100 * w.alt / w.typed
wp = w.pivot_table(index=["chr", "win"], columns="group", values=["typed", "alt_pct"]).round(1)
wp.to_csv(f"{R}/snp_B10_windows.tsv", sep="\t")
flag = wp[(wp[("alt_pct", "mdx23")] >= 30) | (wp[("alt_pct", "mdx52")] >= 30) | (wp[("alt_pct", "WT")] >= 30)]
print("\n10-Mb windows where any group carries the C57BL/10 allele at >=30% of typed sites:")
print(flag.to_string() if len(flag) else "none")
x = wp.loc["chrX"] if "chrX" in wp.index.get_level_values(0) else None
print("\nchrX windows:"); print(x.to_string() if x is not None else "no chrX sites typed")
