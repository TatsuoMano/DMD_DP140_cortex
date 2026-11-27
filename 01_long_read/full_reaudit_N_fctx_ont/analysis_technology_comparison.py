"""DP140 in human cortex: both donors x both long-read technologies, under one calling rule.

The manuscript's published PacBio calls use a first-exon *window* rule. On these data that rule
over-calls DP427 badly, so ONT-junction numbers could not be compared with PacBio-window numbers. Here
the PacBio reads are re-mapped and re-called by exactly the pipeline used for ONT (same chunking, same
sanitiser, same canonical-junction caller, same barcode assignment), differing only in the minimap2
preset, so the four cells of the table are like for like.

Sanity check on the re-derivation: in FCtx1 the re-called PacBio set is 190 nuclei against the 192 in the
published per-isoform barcode list, sharing 184. The two pipelines are independent, so this is a check on
the whole chain, not only on the caller.
"""
import csv, collections, os
import numpy as np
from scipy import stats

H = os.path.dirname(os.path.abspath(__file__))
ROOT = (os.environ["DMD_ROOT"])
LAYERS = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
READS = {("FCtx1", "PacBio"): (20213461, 8929), ("FCtx1", "ONT"): (155876457, 71390),
         ("FCtx2", "PacBio"): (4826345, 2092), ("FCtx2", "ONT"): (105656467, 51046)}
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
out = []
def p(s=""):
    print(s); out.append(s)

def ann(sample):
    if sample == "FCtx1":
        meta = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
        wl = {r[""].split("-")[0]: r["celltype"] for r in meta}
        hp = {r[""].split("-")[0] for r in meta if r["HTR2C_pos"] == "TRUE"}
        pub = {l.strip().split("\t")[0].split("-")[0] for l in open(f"{H}/fctx1_input/barcodes_Dp140_FCtx1.txt") if l.strip()} & set(wl)
    else:
        wl = {}
        for l in open(f"{H}/audit_input/FCtx2_barcode_celltype_assignments.txt"):
            f = l.rstrip("\n").split("\t")
            if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
        htr = {x["cell"].split("-")[0]: float(x["HTR2C"])
               for x in csv.DictReader(open(f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"))
               if x["cell"].endswith("FCtx2")}
        hp = {c for c, v in htr.items() if v > 0}
        pub = {l.strip().split("\t")[0].split("-")[0] for l in open(f"{H}/audit_input/barcodes_Dp140_FCtx2.txt") if l.strip()} & set(wl)
    return wl, hp, pub

def trend(tab):
    a = np.array([[k, n - k] for k, n in tab]); lvl = np.array([0, 1, 2])
    nk = a[:, 0]; nn = a.sum(1); pb = nk.sum() / nn.sum()
    T = np.sum(lvl * (nk - nn * pb))
    V = pb * (1 - pb) * (np.sum(nn * lvl ** 2) - np.sum(nn * lvl) ** 2 / nn.sum())
    z = T / np.sqrt(V); return z, 2 * (1 - stats.norm.cdf(abs(z)))

def cmh(dp, hp, wl):
    sa = e = v = 0.0; num = den = 0.0
    for ct in set(wl.values()):
        cs = [c for c, t in wl.items() if t == ct]
        A = sum(1 for c in cs if c in dp and c in hp); B = sum(1 for c in cs if c in dp and c not in hp)
        C = sum(1 for c in cs if c not in dp and c in hp); D = len(cs) - A - B - C; N = len(cs)
        if N < 2 or (A + B) == 0 or (A + C) == 0: continue
        num += A * D / N; den += B * C / N; sa += A
        e += (A + B) * (A + C) / N
        v += (A + B) * (C + D) * (A + C) * (B + D) / (N * N * (N - 1))
    z = (abs(sa - e) - 0.5) / np.sqrt(v) if v > 0 else float("nan")
    return (num / den if den else float("nan")), 2 * (1 - stats.norm.cdf(z))

p("# DP140 in human cortex: two donors x two long-read technologies, one calling rule\n")
p("Rule: a primary alignment crossing the exact RefSeq junction into the DP140 first exon, plus a 10x")
p("barcode matching the sample whitelist exactly. PacBio was re-mapped and re-called by the ONT pipeline")
p("so the four cells are comparable; only the minimap2 preset differs (splice:hq -uf against splice -ub).\n")
p(f"{'sample':<8}{'tech':<8}{'reads':>13}{'DMD locus':>11}{'DP140+':>9}{'of nuclei':>11}"
  f"{'L2/3':>8}{'L4':>8}{'L5/6':>8}{'trend p':>10}{'HTR2C p':>9}{'CMH p':>8}")
rows = []
for sample in ["FCtx1", "FCtx2"]:
    wl, hp, pub = ann(sample)
    for tech in ["PacBio", "ONT"]:
        cells = list(csv.DictReader(open(f"{H}/{SRC[(sample, tech)]}"), delimiter="\t"))
        dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
        tab = []
        for ct in LAYERS:
            cs = [c for c, t in wl.items() if t == ct]
            tab.append((sum(1 for c in cs if c in dp), len(cs)))
        z, pt = trend(tab)
        A = len(dp & hp); B = len(dp) - A; C = len(hp) - A; D = len(wl) - A - B - C
        _, p2 = stats.fisher_exact([[A, B], [C, D]])
        _, pm = cmh(dp, hp, wl)
        nr, nl = READS[(sample, tech)]
        p(f"{sample:<8}{tech:<8}{nr:>13,}{nl:>11,}{len(dp):>9}{100*len(dp)/len(wl):>10.1f}%"
          f"{100*tab[0][0]/tab[0][1]:>7.1f}%{100*tab[1][0]/tab[1][1]:>7.1f}%{100*tab[2][0]/tab[2][1]:>7.1f}%"
          f"{pt:>10.1e}{p2:>9.3f}{pm:>8.3f}")
        rows.append(dict(sample=sample, tech=tech, reads=nr, dmd_locus=nl, dp140=len(dp),
                         L23=100*tab[0][0]/tab[0][1], L4=100*tab[1][0]/tab[1][1], L56=100*tab[2][0]/tab[2][1],
                         trend_p=pt, htr2c_p=p2, cmh_p=pm, overlap_published=len(dp & pub), published=len(pub)))
p(f"\n{'nuclei per sample:':<20}FCtx1 8,055, FCtx2 7,075.  L2/3 / L4 / L5/6 nuclei: FCtx1 985 / 464 / 184, FCtx2 1,661 / 555 / 71.")
p("\nAgreement with the published PacBio DP140 barcode list:")
for r in rows:
    p(f"  {r['sample']} {r['tech']:<7} {r['overlap_published']:>4} of {r['published']} recovered "
      f"({100*r['overlap_published']/r['published']:.0f}%), set size {r['dp140']}")
p("""
Reading the table
- Within a sample the two technologies agree on the gradient and disagree only on absolute rate, which
  scales with depth because a first-exon call is a detection: FCtx1 ONT has 8 times the DMD-locus reads
  of FCtx1 PacBio and about twice the detection rate.
- FCtx2 PacBio is the cell where the library cannot answer the question: 4.83 M reads give 2,092
  DMD-locus reads and 11 DP140+ nuclei, so no layer comparison is possible. FCtx2 ONT supplies it.
- The HTR2C columns behave the same way in every cell that has power: an unstratified association that
  does not survive stratification by cell type, which is what Figure 1E concludes.""")
import json
json.dump(rows, open(f"{H}/technology_comparison.json", "w"), indent=1)
open(f"{H}/RESULTS_technology_comparison.md", "w").write("\n".join(out) + "\n")
