"""Where DP140 sits, stated as a hierarchy of cell classes, and whether it is isoform-specific.

Two questions the "deep-layer" claim has to survive:
 1. Is the ordering excitatory > inhibitory > non-neuronal, and within excitatory L5/6 > L4 > L2/3?
 2. Is it specific to DP140, or do deep-layer neurons simply carry more DMD? The second is tested by
    conditioning on nuclei that have any DMD coverage (the published DMD+ barcode list) and asking
    whether DP140 is still more frequent in the deep layer among those.
"""
import csv, os, collections
import numpy as np
from scipy import stats
H = os.path.dirname(os.path.abspath(__file__)); ROOT = (os.environ["DMD_ROOT"])
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
BCD = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
out = []
def p(s=""):
    print(s); out.append(s)
def ann(sample):
    if sample == "FCtx1":
        meta = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
        return {r[""].split("-")[0]: r["celltype"] for r in meta}
    wl = {}
    for l in open(f"{H}/audit_input/FCtx2_barcode_celltype_assignments.txt"):
        f = l.rstrip("\n").split("\t")
        if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
    return wl
CLASS = lambda t: "excitatory" if t.startswith("Ex_") else ("inhibitory" if t.startswith("In_") else "non-neuronal")

p("# DP140 by cell class and cortical layer, and whether the layer effect is DP140-specific\n")
p("## 1. Class hierarchy (junction rule, exact barcode)\n")
p(f"{'dataset':<16}{'excitatory':>12}{'inhibitory':>12}{'non-neuronal':>14}   {'Ex vs In':>18}{'In vs glia':>16}")
for sample in ["FCtx1", "FCtx2"]:
    wl = ann(sample)
    for tech in ["PacBio", "ONT"]:
        cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
        dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
        g = collections.defaultdict(lambda: [0, 0])
        for c, t in wl.items():
            g[CLASS(t)][1] += 1
            if c in dp: g[CLASS(t)][0] += 1
        f = lambda k: f"{100*g[k][0]/g[k][1]:.1f}% ({g[k][0]}/{g[k][1]})"
        o1, p1 = stats.fisher_exact([[g['excitatory'][0], g['excitatory'][1]-g['excitatory'][0]],
                                     [g['inhibitory'][0], g['inhibitory'][1]-g['inhibitory'][0]]])
        o2, p2 = stats.fisher_exact([[g['inhibitory'][0], g['inhibitory'][1]-g['inhibitory'][0]],
                                     [g['non-neuronal'][0], g['non-neuronal'][1]-g['non-neuronal'][0]]])
        p(f"{sample+' '+tech:<16}{f('excitatory'):>12}{f('inhibitory'):>12}{f('non-neuronal'):>14}   "
          f"OR={o1:>5.2f} p={p1:<8.1e}OR={o2:>5.2f} p={p2:.1e}")

p("\n## 2. Is the layer gradient specific to DP140, or does the whole locus follow it?\n")
p("Restricted to nuclei on the published DMD+ list, i.e. nuclei with any coverage of the locus.\n")
p(f"{'dataset':<16}{'layer':<16}{'DMD+ nuclei':>12}{'of which DP140+':>17}{'rate':>8}")
for sample in ["FCtx1", "FCtx2"]:
    wl = ann(sample)
    dmd = {l.strip() for l in open(f"{BCD}/barcodes_DMD_{sample}.txt") if l.strip()} & set(wl)
    for tech in ["ONT"]:
        cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
        dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
        tab = []
        for ct in ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]:
            cs = [c for c, t in wl.items() if t == ct and c in dmd]
            k = sum(1 for c in cs if c in dp); tab.append((k, len(cs)))
            p(f"{sample+' '+tech:<16}{ct:<16}{len(cs):>12}{k:>17}{100*k/max(len(cs),1):>7.1f}%")
        a = np.array([[k, n-k] for k, n in tab]); lvl = np.array([0, 1, 2])
        nk = a[:, 0]; nn = a.sum(1); pb = nk.sum()/nn.sum()
        T = np.sum(lvl*(nk-nn*pb)); V = pb*(1-pb)*(np.sum(nn*lvl**2)-np.sum(nn*lvl)**2/nn.sum())
        z = T/np.sqrt(V)
        p(f"{'':<16}{'-> trend among DMD+ nuclei: z=%.2f, p=%.2g' % (z, 2*(1-stats.norm.cdf(abs(z)))):<60}\n")
p("Reference: the published window-rule calls give DMD detection of 61.0%, 58.0% and 63.6% across")
p("L2/3, L4 and L5/6 in FCtx1, i.e. near-uniform, while DP427 falls (48.0%, 43.8%, 35.3%).")
open(f"{H}/RESULTS_dp140_hierarchy.md", "w").write("\n".join(out) + "\n")
