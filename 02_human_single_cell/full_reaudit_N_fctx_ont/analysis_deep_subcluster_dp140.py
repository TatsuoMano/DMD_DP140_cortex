"""DP140 within the deep-layer sub-clusters, checked in each donor and on each platform separately.

The sub-clusters are derived once from the short-read data of both donors together (server_scripts/
fctx_deep_subcluster.R, 255 Ex_Neuron_L56 nuclei, resolution 0.4), then each of the four long-read
datasets is scored against that fixed partition. Sub-cluster 0 is the near-projecting-like population:
TSHZ2 in 99% of its nuclei and HTR2C in 97%, against SYT6 17% and RORB 6%.
"""
import csv, collections, os
import numpy as np
from scipy import stats
H = os.path.dirname(os.path.abspath(__file__))
sub = list(csv.DictReader(open(f"{H}/data/subcluster/FCtx_L56_subclusters.csv")))
for r in sub: r["bc"] = r["cell"].split("-")[0]
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
DP = {k: {x["cb"] for x in csv.DictReader(open(f"{H}/{v}"), delimiter="\t")
          if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0} for k, v in SRC.items()}
CL = sorted(set(r["seurat_clusters"] for r in sub), key=int)
out = []
def p(s=""):
    print(s); out.append(s)

p("# DP140 in the deep-layer sub-clusters, each donor and platform separately\n")
p("Sub-cluster 0 is TSHZ2 99% / HTR2C 97% / SYT6 17% / RORB 6% (near-projecting-like);")
p("sub-cluster 2 is RORB 55% / HTR2C 11% (intratelencephalic-like).\n")
p(f"{'dataset':<15}" + "".join(f"{'sub '+c:>16}" for c in CL) + f"{'sub0 vs rest':>28}")
res = {}
for sample in ["FCtx1", "FCtx2"]:
    for tech in ["PacBio", "ONT"]:
        dp = DP[(sample, tech)]
        cells = {c: [r for r in sub if r["seurat_clusters"] == c and r["sample"] == sample] for c in CL}
        row = ""
        tab = {}
        for c in CL:
            n = len(cells[c]); k = sum(1 for r in cells[c] if r["bc"] in dp); tab[c] = (k, n)
            row += f"{f'{k}/{n}' if n else '-':>9}{f'{100*k/n:.0f}%' if n else '':>7}"
        a = tab["0"]; rest = (sum(tab[c][0] for c in CL[1:]), sum(tab[c][1] for c in CL[1:]))
        orr, pv = stats.fisher_exact([[a[0], a[1] - a[0]], [rest[0], rest[1] - rest[0]]])
        res[(sample, tech)] = (a, rest, orr, pv)
        p(f"{sample+' '+tech:<15}{row}{f'OR={orr:.2f}, p={pv:.3f}':>28}")

p("\nSame, with the two donors pooled (the partition is shared, so this is the primary test):")
for tech in ["PacBio", "ONT"]:
    dp = DP[("FCtx1", tech)] | DP[("FCtx2", tech)]
    tab = {}
    for c in CL:
        cs = [r for r in sub if r["seurat_clusters"] == c]
        k = sum(1 for r in cs if (r["bc"] in DP[(r["sample"], tech)])); tab[c] = (k, len(cs))
    obs = np.array([[tab[c][0], tab[c][1] - tab[c][0]] for c in CL])
    chi2, pc, _, _ = stats.chi2_contingency(obs)
    a = tab["0"]; rest = (sum(tab[c][0] for c in CL[1:]), sum(tab[c][1] for c in CL[1:]))
    orr, pv = stats.fisher_exact([[a[0], a[1] - a[0]], [rest[0], rest[1] - rest[0]]])
    p(f"  {tech:<7} " + " ".join(f"sub{c} {tab[c][0]}/{tab[c][1]} ({100*tab[c][0]/tab[c][1]:.0f}%)" for c in CL))
    p(f"  {'':<7} 5x2 chi-square p={pc:.3g};  sub0 {a[0]}/{a[1]} ({100*a[0]/a[1]:.1f}%) vs rest "
      f"{rest[0]}/{rest[1]} ({100*rest[0]/rest[1]:.1f}%), OR={orr:.2f}, Fisher p={pv:.3g}")

p("\nDonor-level Mantel-Haenszel over sub0-vs-rest, per platform (donors as strata):")
for tech in ["PacBio", "ONT"]:
    num = den = sa = e = v = 0.0
    for sample in ["FCtx1", "FCtx2"]:
        (ka, na), (kb, nb), _, _ = res[(sample, tech)]
        A, B, C, D = ka, na - ka, kb, nb - kb; N = na + nb
        if N < 2: continue
        num += A * D / N; den += B * C / N; sa += A
        e += (A + B) * (A + C) / N
        v += (A + B) * (C + D) * (A + C) * (B + D) / (N * N * (N - 1))
    z = (abs(sa - e) - 0.5) / np.sqrt(v)
    p(f"  {tech:<7} OR_MH={num/den:.2f}, p={2*(1-stats.norm.cdf(z)):.3f}")

p("\nCaveat: the partition is derived from both donors together and FCtx1 supplies 184 of the 255 nuclei,")
p("so FCtx2 contributes only 16 nuclei to sub-cluster 0 and 3 to sub-cluster 1. The donor-level rows are")
p("reported for transparency; only the pooled rows have the numbers to support a test.")
open(f"{H}/RESULTS_deep_subcluster.md", "w").write("\n".join(out) + "\n")
