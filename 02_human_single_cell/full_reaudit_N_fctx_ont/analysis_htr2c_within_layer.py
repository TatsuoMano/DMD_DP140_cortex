"""Is DP140 associated with HTR2C *within* the deep layer, or only with deep-layer identity?

The manuscript's claim is that DP140 sits in HTR2C-marked deep-layer projection neurons. That phrasing
can be read two ways, and the two are separable:
  (a) DP140 is enriched in deep-layer excitatory neurons, which HTR2C also marks; or
  (b) among deep-layer neurons, the HTR2C+ ones are the DP140-carrying ones.
(b) is tested by restricting to Ex_Neuron_L56 and comparing HTR2C+ with HTR2C-. The converse test is
whether the other HTR2C-high population, VIP interneurons, carries DP140 at all.
"""
import csv, os
import numpy as np
from scipy import stats

H = os.path.dirname(os.path.abspath(__file__))
ROOT = (os.environ["DMD_ROOT"])
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
out = []
def p(s=""):
    print(s); out.append(s)

def ann(sample):
    if sample == "FCtx1":
        meta = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
        return ({r[""].split("-")[0]: r["celltype"] for r in meta},
                {r[""].split("-")[0] for r in meta if r["HTR2C_pos"] == "TRUE"})
    wl = {}
    for l in open(f"{H}/audit_input/FCtx2_barcode_celltype_assignments.txt"):
        f = l.rstrip("\n").split("\t")
        if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
    htr = {x["cell"].split("-")[0]: float(x["HTR2C"])
           for x in csv.DictReader(open(f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"))
           if x["cell"].endswith("FCtx2")}
    return wl, {c for c, v in htr.items() if v > 0}

p("# Does HTR2C predict DP140 within the deep layer, or is the signal layer identity?\n")
p("## 1. Within Ex_Neuron_L56 only: DP140+ rate in HTR2C+ against HTR2C- nuclei\n")
p(f"{'dataset':<16}{'HTR2C+ L5/6':>13}{'DP140+':>8}{'rate':>8}   {'HTR2C- L5/6':>12}{'DP140+':>8}{'rate':>8}{'OR':>7}{'Fisher p':>10}")
for sample in ["FCtx1", "FCtx2"]:
    wl, hp = ann(sample)
    for tech in ["PacBio", "ONT"]:
        cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
        dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
        l56 = [c for c, t in wl.items() if t == "Ex_Neuron_L56"]
        a = [c for c in l56 if c in hp]; b = [c for c in l56 if c not in hp]
        ka = sum(1 for c in a if c in dp); kb = sum(1 for c in b if c in dp)
        orr, pv = stats.fisher_exact([[ka, len(a) - ka], [kb, len(b) - kb]])
        p(f"{sample+' '+tech:<16}{len(a):>13}{ka:>8}{100*ka/max(len(a),1):>7.1f}%   {len(b):>12}{kb:>8}"
          f"{100*kb/max(len(b),1):>7.1f}%{orr:>7.2f}{pv:>10.3f}")

p("\n## 2. The other HTR2C-high population: are VIP interneurons DP140+?\n")
p(f"{'dataset':<16}{'cell type':<18}{'n':>7}{'HTR2C+ %':>10}{'DP140+':>8}{'DP140+ %':>10}")
for sample in ["FCtx1", "FCtx2"]:
    wl, hp = ann(sample)
    for tech in ["PacBio", "ONT"]:
        cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
        dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
        for ct in ["Ex_Neuron_L56", "In_Neuron_VIP"]:
            cs = [c for c, t in wl.items() if t == ct]
            k = sum(1 for c in cs if c in dp); h = sum(1 for c in cs if c in hp)
            p(f"{sample+' '+tech:<16}{ct:<18}{len(cs):>7}{100*h/len(cs):>9.1f}%{k:>8}{100*k/len(cs):>9.1f}%")
    p()

p("## 3. Splitting all nuclei four ways by layer identity and HTR2C (deepest dataset of each donor)\n")
for sample, tech in [("FCtx1", "ONT"), ("FCtx2", "ONT")]:
    wl, hp = ann(sample)
    cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
    dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
    p(f"{sample} {tech}:")
    p(f"  {'group':<34}{'n':>7}{'DP140+':>8}{'rate':>9}")
    groups = [("deep-layer excitatory (L5/6), HTR2C+", lambda c: wl[c] == "Ex_Neuron_L56" and c in hp),
              ("deep-layer excitatory (L5/6), HTR2C-", lambda c: wl[c] == "Ex_Neuron_L56" and c not in hp),
              ("other excitatory (L2/3, L4), HTR2C+", lambda c: wl[c] in ("Ex_Neuron_L23", "Ex_Neuron_L4") and c in hp),
              ("other excitatory (L2/3, L4), HTR2C-", lambda c: wl[c] in ("Ex_Neuron_L23", "Ex_Neuron_L4") and c not in hp),
              ("interneurons, HTR2C+", lambda c: wl[c].startswith("In_") and c in hp),
              ("interneurons, HTR2C-", lambda c: wl[c].startswith("In_") and c not in hp),
              ("non-neuronal, HTR2C+", lambda c: not wl[c].startswith(("Ex_", "In_")) and c in hp),
              ("non-neuronal, HTR2C-", lambda c: not wl[c].startswith(("Ex_", "In_")) and c not in hp)]
    for name, f_ in groups:
        cs = [c for c in wl if f_(c)]; k = sum(1 for c in cs if c in dp)
        p(f"  {name:<34}{len(cs):>7}{k:>8}{100*k/max(len(cs),1):>8.1f}%")
    p()
open(f"{H}/RESULTS_htr2c_within_layer.md", "w").write("\n".join(out) + "\n")
