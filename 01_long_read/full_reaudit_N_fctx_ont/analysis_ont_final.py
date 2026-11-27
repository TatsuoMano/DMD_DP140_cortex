"""Final ONT analysis of both human cortex samples: FCtx1 (validation) and FCtx2 (the new result).

FCtx1 is where the PacBio library is deep (20.2 M CCS reads, 192 DP140+ nuclei), so it tests whether the
ONT calling rule finds what PacBio found. FCtx2 is where PacBio was too shallow to resolve anything
(4.83 M reads, 13 DP140+ nuclei), so it is where ONT adds evidence.

Calls: server_scripts/ont_dmd_barcodes_v2.py, canonical RefSeq first-exon junction + 10x barcode.
Cell types: FCtx1 from 09_FCtx1_meta_full.csv and HTR2C from its HTR2C_pos column (DATA_CONTRACT C1);
FCtx2 from the barcode-celltype table and the HTR2C values extracted for Figure 1B.
"""
import csv, collections, os
import numpy as np
from scipy import stats

H = os.path.dirname(os.path.abspath(__file__))
ROOT = (os.environ["DMD_ROOT"])
LAYERS = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
out = []
def p(s=""):
    print(s); out.append(s)

def load(sample):
    cells = list(csv.DictReader(open(f"{H}/data/{sample}_combined/{sample}_ONT_cells.tsv"), delimiter="\t"))
    if sample == "FCtx1":
        meta = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
        wl = {r[""].split("-")[0]: r["celltype"] for r in meta}
        hp = {r[""].split("-")[0] for r in meta if r["HTR2C_pos"] == "TRUE"}
        pb = {l.strip().split("\t")[0].split("-")[0] for l in open(f"{H}/fctx1_input/barcodes_Dp140_FCtx1.txt") if l.strip()} & set(wl)
    else:
        wl = {}
        for l in open(f"{H}/audit_input/FCtx2_barcode_celltype_assignments.txt"):
            f = l.rstrip("\n").split("\t")
            if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
        htr = {x["cell"].split("-")[0]: float(x["HTR2C"])
               for x in csv.DictReader(open(f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"))
               if x["cell"].endswith("FCtx2")}
        hp = {c for c, v in htr.items() if v > 0}
        pb = {l.strip().split("\t")[0].split("-")[0] for l in open(f"{H}/audit_input/barcodes_Dp140_FCtx2.txt") if l.strip()} & set(wl)
    return cells, wl, hp, pb

def wilson(k, n):
    if n == 0: return (0.0, 0.0)
    z = 1.96; ph = k / n; d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))

def trend(tab):
    a = np.array([[k, n - k] for k, n in tab]); lvl = np.array([0, 1, 2])
    nk = a[:, 0]; nn = a.sum(1); pb_ = nk.sum() / nn.sum()
    T = np.sum(lvl * (nk - nn * pb_))
    V = pb_ * (1 - pb_) * (np.sum(nn * lvl ** 2) - np.sum(nn * lvl) ** 2 / nn.sum())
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

p("# ONT analysis of the human cortex samples, complete libraries\n")
p("Reads mapped: FCtx1 155,876,457 (3 runs); FCtx2 105,656,467 (2 runs). Every run's primary alignment")
p("count equals its SRA spot count (server_scripts/verify_ont_completeness.sh).\n")
PB_FC1 = {"Ex_Neuron_L23": (38, 985), "Ex_Neuron_L4": (45, 464), "Ex_Neuron_L56": (27, 184)}
for sample in ["FCtx1", "FCtx2"]:
    cells, wl, hp, pb = load(sample)
    dp = {x["cb"] for x in cells if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
    p(f"## {sample}: {len(dp)} DP140+ nuclei of {len(wl):,} (junction rule + exact barcode)")
    rec = len(dp & pb); exp = len(pb) * len(dp) / len(wl)
    pv = stats.hypergeom.sf(rec - 1, len(wl), len(pb), len(dp))
    p(f"PacBio DP140+ {len(pb)}; ONT recovers {rec} ({100*rec/max(len(pb),1):.1f}%), "
      f"{exp:.1f} expected by chance, hypergeometric p={pv:.2g}\n")
    p(f"{'layer':<16}{'n':>7}{'DP140+':>8}{'rate %':>9}{'95% CI':>16}" + f"{'PacBio, FCtx1':>21}")
    tab = []
    for ct in LAYERS:
        cs = [c for c, t in wl.items() if t == ct]
        k = sum(1 for c in cs if c in dp); tab.append((k, len(cs)))
        lo, hi = wilson(k, len(cs)); k1, n1 = PB_FC1[ct]
        ref = f"{100*k1/n1:.1f}% ({k1}/{n1})" if sample == "FCtx1" else f"{100*k1/n1:.1f}%"
        p(f"{ct:<16}{len(cs):>7}{k:>8}{100*k/len(cs):>9.1f}{f'{lo:.1f}-{hi:.1f}':>16}{ref:>21}")
    z, pt = trend(tab)
    orr, pf = stats.fisher_exact([[tab[2][0], tab[2][1] - tab[2][0]], [tab[0][0], tab[0][1] - tab[0][0]]])
    p(f"  Cochran-Armitage trend: z={z:.2f}, p={pt:.2g};  L5/6 vs L2/3 OR={orr:.2f}, Fisher p={pf:.4f}")
    A = len(dp & hp); B = len(dp) - A; C = len(hp) - A; D = len(wl) - A - B - C
    o2, p2 = stats.fisher_exact([[A, B], [C, D]])
    om, pm = cmh(dp, hp, wl)
    p(f"  HTR2C+: {A}/{len(dp)} ({100*A/max(len(dp),1):.1f}%) vs {100*len(hp)/len(wl):.1f}% background; "
      f"unstratified OR={o2:.2f} p={p2:.3g}; stratified by cell type OR_MH={om:.2f} CMH p={pm:.3f}\n")
open(f"{H}/RESULTS_ont_final.md", "w").write("\n".join(out) + "\n")
