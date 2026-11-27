"""Non-C57BL/6J segments carried by each mouse line, from the animals' own snRNA-seq reads (2026-10-15; rule revised after the
independent check of the same day).
Input: results/snp_allele_counts.tsv.gz (analysis_snp_background.py). Sites are taken in two separate lists, so that a site of
one strain never bounds or breaks a segment of the other: B10 = positions where C57BL/10J differs from the reference (C57BL_10J
and both), 6N = positions where only C57BL/6NJ differs (C57BL_6NJ). An animal is typed at a site at >=4 reads. A site is
informative for a line when >=1 wild-type animal and >=1 animal of the line are typed and every typed wild-type animal carries
the reference allele (<0.1); sites where the purchased C57BL/6J mice themselves carry the other allele (reference-private
alleles, colony drift) are not informative. Sites within 1 kb are merged into one locus (they come from the same reads); a locus
is marked when an animal of the line carries the other allele at >=0.3. Segments are runs of marked loci, broken by two
consecutive informative unmarked loci. Inner bounds: first and last marked locus; outer bounds: the neighbouring informative
unmarked loci (or the chromosome end). Per animal: the informative sites typed inside the inner bounds and the median allele
fraction over them (hom >=0.8, het 0.3-0.8, ref <0.1). A segment is line-wide when every animal of the line is typed in it and
homozygous. Output: results/snp_segments.tsv, one row per segment with >=1 marked locus (n_loci gives the size; the report
treats >=3 loci as a segment and 1-2 as isolated sites), and the genes inside the inner and the outer bounds."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os
import numpy as np, pandas as pd
import drsets as DS   # retargeted (wave 2)
H = os.path.dirname(os.path.abspath(__file__)); R = DR.out("2026-10-15_mouse_substrain_check/results")   # L14 inputs and M14 outputs in the mirror
PUB = DR.orig("2026-10-15_mouse_substrain_check/results")   # public inputs of the same folder: sites_B10_6NJ.tsv (MGP REL-1505), gencode_vM23_genes.tsv
CW = DR.mirror("2026-09-29_cellwise_primary/results/server")   # L05b of the variant
A = ["WT_1", "WT_2", "WT_3", "WT_4", "mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4", "mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"]
d = pd.read_csv(f"{R}/snp_allele_counts.tsv.gz", sep="\t")
t = d[d.depth >= 4].copy(); t["af"] = t.alt_reads / t.depth
LISTS = {"B10": ("C57BL_10J", "both"), "6N": ("C57BL_6NJ",)}
genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\t")
pc = genes[genes.gene_type == "protein_coding"]
g136 = set(pd.read_csv(f"{CW}/cw136_mixed_model.csv").gene)
pb = {c: pd.read_csv(f"{R}/pb_all_{c}.tsv", sep="\t") for c in ["mdx52_vs_mdx23", "mdx23_vs_WT", "mdx52_vs_WT"]}
chr_end = genes.groupby("chr").end.max()
segs = []
for lst, strains in LISTS.items():
    u = t[t.strain.isin(strains)]
    wt = u[u.group == "WT"].groupby(["chr", "pos"]).af.max()
    wt_ok = set(wt[wt < 0.1].index)
    for line in ("mdx23", "mdx52"):
        ln = u[u.group == line]
        ln = ln[np.array([k in wt_ok for k in zip(ln.chr, ln.pos)], dtype=bool)]
        site = ln.groupby(["chr", "pos"]).af.max().rename("mx").reset_index().sort_values(["chr", "pos"])
        for c, x in site.groupby("chr"):
            x = x.reset_index(drop=True)
            locus = (x.pos.diff().fillna(1e9) > 1000).cumsum()          # merge sites within 1 kb
            L = x.groupby(locus).agg(start=("pos", "min"), end=("pos", "max"), mx=("mx", "max")).reset_index(drop=True)
            L["mark"] = L.mx >= 0.3
            i = 0
            while i < len(L):
                if not L.mark[i]:
                    i += 1; continue
                j, last, gap = i, i, 0
                while j + 1 < len(L):
                    j += 1
                    if L.mark[j]:
                        last, gap = j, 0
                    else:
                        gap += 1
                        if gap >= 2:
                            break
                run = L.iloc[i:last + 1]
                lo = int(L.end[i - 1]) if i > 0 else 0
                hi = int(L.start[last + 1]) if last + 1 < len(L) else int(chr_end.get(c, L.end[last]))
                segs.append(dict(list=lst, line=line, chr=c, first_site=int(L.start[i]), last_site=int(L.end[last]),
                                 outer_start=lo, outer_end=hi, informative_loci=len(run), n_loci=int(run.mark.sum())))
                i = last + 1
S = pd.DataFrame(segs)
for k, r in S.iterrows():
    u = t[t.strain.isin(LISTS[r.list]) & (t.chr == r.chr) & (t.pos >= r.first_site) & (t.pos <= r.last_site)]
    wt = u[u.group == "WT"].groupby("pos").af.max(); u = u[u.pos.isin(wt[wt < 0.1].index)]
    for a in A:
        y = u[u.animal == a]
        if len(y) == 0:
            S.loc[k, a] = "-"; continue
        m = y.af.median()
        S.loc[k, a] = ("hom" if m >= 0.8 else "het" if m >= 0.3 else "ref" if m < 0.1 else "?") + f"({len(y)})"
    cols = [a for a in A if a.startswith(r.line)]
    S.loc[k, "line_wide"] = all(str(S.loc[k, a]).startswith("hom") for a in cols)
for k, r in S.iterrows():
    for lab, a, b in [("inner", r.first_site, r.last_site), ("outer", r.outer_start, r.outer_end)]:
        gg = pc[(pc.chr == r.chr) & (pc.end >= a) & (pc.start <= b)]
        S.loc[k, f"n_genes_{lab}"] = len(gg)
        S.loc[k, f"in_136_{lab}"] = ",".join(sorted(set(gg.gene_name) & g136)) or "-"
    gg = pc[(pc.chr == r.chr) & (pc.end >= r.first_site) & (pc.start <= r.last_site)]
    for c, p in pb.items():
        q = p[p.gene.isin(gg.gene_name) & (p.padj < 0.05)]
        S.loc[k, f"pb_{c}"] = ",".join(sorted(q.gene)) or "-"
S["inner_Mb"] = S.apply(lambda r: f"{r.chr}:{r.first_site/1e6:.2f}-{r.last_site/1e6:.2f}", axis=1)
S["outer_Mb"] = S.apply(lambda r: f"{r.chr}:{r.outer_start/1e6:.2f}-{r.outer_end/1e6:.2f}", axis=1)
S = S.sort_values(["line", "chr", "first_site"])
DS.relabel_frame(S.copy()).to_csv(f"{R}/snp_segments.tsv", sep="\t", index=False)   # retargeted: in_136_* -> in_* in new-data mirrors
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 60)
big = S[S.n_loci >= 3]
print(f"runs with >=1 marked locus: {len(S)}; with >=3 loci (segments): {len(big)}")
print(big[["list", "line", "inner_Mb", "outer_Mb", "informative_loci", "n_loci", "line_wide"] + A].to_string(index=False))
print(big[["list", "line", "inner_Mb", "n_genes_inner", "in_136_inner", "in_136_outer", "pb_mdx52_vs_mdx23"]].to_string(index=False))
small = S[S.n_loci < 3]
print(f"\nisolated (1-2 loci): {len(small)}")
print(small[["list", "line", "inner_Mb", "n_loci", "line_wide"] + [a for a in A if not a.startswith('WT')]].to_string(index=False))
