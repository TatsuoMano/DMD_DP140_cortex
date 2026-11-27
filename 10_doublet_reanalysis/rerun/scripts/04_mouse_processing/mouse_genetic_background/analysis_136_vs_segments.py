"""The 136 cell-wise genes against the non-C57BL/6J segments (2026-10-15; revised after the independent check).
Segments and loci from results/snp_segments.tsv (analysis_snp_segments.py). For each gene (GENCODE vM23 gene body):
  inside  the gene overlaps the inner span (first to last marked locus) of a segment with >=3 marked loci;
  near    a marked locus of either line lies within 3 Mb of the gene body.
Expression: per-animal log2 CPM in PN_L6_Htr2c (pseudo-bulk, server_scripts/pb_per_animal_segment_genes.R). The line apart
from wild type is the one whose mean differs more from the wild-type mean. A background effect can only produce the 136 call
when the line apart from wild type carries the non-B6J allele at or near the gene. For those genes, the animals of that line
are split into carriers (allele fraction >=0.3 at a marked site within the window, or hom/het in the segment that contains the
gene) and typed non-carriers (<0.1 at every typed marked site, or ref in that segment); the gene follows the line, not the
segment, when a typed non-carrier stands apart from wild type in the same direction by at least half of the line's mean
difference. Otherwise it is undetermined."""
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
LISTS = {"B10": ("C57BL_10J", "both"), "6N": ("C57BL_6NJ",)}
genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name")
g136 = pd.read_csv(f"{CW}/cw136_mixed_model.csv").query("contrast == 'mdx23_vs_mdx52'")[["gene", "canon_dir"]].drop_duplicates("gene")
seg = pd.read_csv(f"{R}/snp_segments.tsv", sep="\t")
d = pd.read_csv(f"{R}/snp_allele_counts.tsv.gz", sep="\t"); t = d[d.depth >= 4].copy(); t["af"] = t.alt_reads / t.depth
# marked sites: per list, wild type all <0.1 and an animal of the line >=0.3
marked = []
for lst, strains in LISTS.items():
    u = t[t.strain.isin(strains)]
    wt = u[u.group == "WT"].groupby(["chr", "pos"]).af.max(); ok = set(wt[wt < 0.1].index)
    u = u[np.array([k in ok for k in zip(u.chr, u.pos)], dtype=bool)]
    for line in ("mdx23", "mdx52"):
        mx = u[u.group == line].groupby(["chr", "pos"]).af.max()
        for (c, p) in mx[mx >= 0.3].index:
            marked.append((lst, line, c, p))
M = pd.DataFrame(marked, columns=["list", "line", "chr", "pos"])
x = pd.read_csv(f"{R}/pb_counts_PN_L6_Htr2c.tsv.gz", sep="\t").set_index("gene")[A]
cpm = np.log2(1 + 1e6 * x / x.sum())
rows = []
for gname, cdir in zip(g136.gene, g136.canon_dir):
    if gname not in genes.index or gname not in cpm.index:
        continue
    c, st, en = genes.loc[gname, ["chr", "start", "end"]]
    big = seg[(seg.n_loci >= 3) & (seg.chr == c) & (seg.first_site <= en) & (seg.last_site >= st)]
    inside = "; ".join(f"{r.line} {r.list} {r.inner_Mb} (line-wide {r.line_wide})" for r in big.itertuples())
    e = cpm.loc[gname]; m = {g: e[[a for a in A if a.startswith(g)]].mean() for g in ("WT", "mdx23", "mdx52")}
    apart = "mdx52" if abs(m["mdx52"] - m["WT"]) > abs(m["mdx23"] - m["WT"]) else "mdx23"
    near = M[(M.chr == c) & (M.pos >= st - 3e6) & (M.pos <= en + 3e6)]
    lines_near = sorted(set(near.line))
    status, detail = "none", ""
    if apart in lines_near or any(r.line == apart for r in big.itertuples()):
        y = t[(t.chr == c) & t.pos.isin(near[near.line == apart].pos)]
        carriers = {a for a in y[(y.animal.str.startswith(apart)) & (y.af >= 0.3)].animal}
        typed = {a for a in y[y.animal.str.startswith(apart)].animal}
        noncar = {a for a in typed if a not in carriers and (y[y.animal == a].af < 0.1).all()}
        for r in big[big.line == apart].itertuples():      # inside a segment: the segment's per-animal status decides
            for a in [a for a in A if a.startswith(apart)]:
                s = str(getattr(r, a))
                if s.startswith(("hom", "het")):
                    carriers.add(a); noncar.discard(a)
                elif s.startswith("ref") and a not in carriers:
                    noncar.add(a)
        carriers, noncar = sorted(carriers), sorted(noncar)
        diff = m[apart] - m["WT"]
        follows = [a for a in noncar if np.sign(e[a] - m["WT"]) == np.sign(diff) and abs(e[a] - m["WT"]) >= abs(diff) / 2]
        status = "follows line" if follows else "undetermined"
        detail = f"carriers {','.join(carriers) or '-'}; typed non-carriers {','.join(noncar) or '-'}; non-carriers apart {','.join(follows) or '-'}"
    elif lines_near or len(big):
        status = "near, other line"
    rows.append(dict(gene=gname, canon_dir=cdir, chr=c, start_Mb=round(st / 1e6, 2), end_Mb=round(en / 1e6, 2), inside_segment=inside or "-",
                     marked_loci_3Mb=",".join(f"{l}:{n}" for l, n in near.groupby("line").pos.nunique().items()) or "-",
                     WT=round(m["WT"], 2), mdx23=round(m["mdx23"], 2), mdx52=round(m["mdx52"], 2), apart_from_WT=apart, status=status, detail=detail,
                     **{a: round(e[a], 2) for a in A}))
o = pd.DataFrame(rows)
o.to_csv(f"{R}/genes136_vs_segments.tsv", sep="\t", index=False)
print("136 genes:", len(o), "| status:", o.status.value_counts().to_dict(), "| apart from WT:", o.apart_from_WT.value_counts().to_dict())
print("inside a >=3-locus segment:", (o.inside_segment != "-").sum())
pd.set_option("display.width", 320); pd.set_option("display.max_colwidth", 110)
print(o[o.status != "none"][["gene", "chr", "start_Mb", "inside_segment", "marked_loci_3Mb", "WT", "mdx23", "mdx52", "apart_from_WT", "status", "detail"]].to_string(index=False))
