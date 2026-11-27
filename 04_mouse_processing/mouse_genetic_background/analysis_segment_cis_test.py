"""Cis test inside the non-C57BL/6J segments found from the reads (2026-10-15). For each segment that every animal of one
line carries and no wild-type animal does, the share of genes differentially expressed (all-nuclei pseudo-bulk, padj<0.05)
in the two contrasts that involve the carrier line, against the genome-wide share in that contrast (one-sided binomial).
The contrast between the other two groups is the internal control (neither carries the segment)."""
import os
import pandas as pd
from scipy.stats import binomtest
H = os.path.dirname(os.path.abspath(__file__)); R = f"{H}/results"
seg = pd.read_csv(f"{R}/snp_segments.tsv", sep="\t")
SEG = [(r.line, r.chr, r.first_site, r.last_site, f"{r.list}-type, all four {r.line}, {r.n_loci} loci")   # line-wide, >=3 loci
       for r in seg[(seg.n_loci >= 3) & seg.line_wide].itertuples()]
SEG += [("both", "chrX", 82.0e6, 84.0e6, "non-B6J around Dmd, both lines (sparse)")]
pb = {c: pd.read_csv(f"{R}/pb_all_{c}.tsv", sep="\t").dropna(subset=["padj", "chr"]) for c in ["mdx52_vs_mdx23", "mdx23_vs_WT", "mdx52_vs_WT"]}
rows = []
for line, ch, a, b, note in SEG:
    for c, d in pb.items():
        rate = (d.padj < 0.05).mean()
        x = d[(d.chr == ch) & (d.end >= a) & (d.start <= b)]
        k = int((x.padj < 0.05).sum())
        p = binomtest(k, len(x), rate, alternative="greater").pvalue if len(x) else float("nan")
        role = "control" if (line != "both" and line not in c) else "carrier involved"
        rows.append(dict(segment=f"{ch}:{a/1e6:.1f}-{b/1e6:.1f}", carrier=line, note=note, contrast=c, role=role, tested=len(x),
                         significant=k, expected=round(len(x) * rate, 1), p=p, genes=",".join(x[x.padj < 0.05].gene)))
o = pd.DataFrame(rows)
o.to_csv(f"{R}/segment_cis_test.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(o.to_string(index=False))
