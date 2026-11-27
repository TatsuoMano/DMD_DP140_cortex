#!/usr/bin/env python3
"""Cross-species SCENIC comparison under MGI curated 1:1 orthology, computed from the source file.

The manuscript states a common universe of 47 transcription factors and a Spearman rho of -0.02
under MGI curated orthology. Neither the MGI homology file nor an output carrying those values was
in the repository: the MGI run on the analysis host wrote C2 and C3 but left
C4_TF_overlap_concordance.csv empty and F6_SUMMARY.md at zero bytes. This script downloads nothing
at run time; it reads the MGI report now stored under public_gene_lists/MGI/ and recomputes the
mapping, the universe and the correlation, so the numbers are reproducible and depositable.

A 1:1 orthology class is a DB Class Key containing exactly one mouse and one human symbol.
Uppercase conversion is reported alongside, because it is what the archived C1_tf_orthology.csv
used and it disagrees with the curated mapping for part of the Zfp-to-ZNF family.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import csv, os, re, collections
from scipy.stats import spearmanr

ROOT = (os.environ["DMD_ROOT"])
RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"
MGI = DR.orig("2026-04-27_results_inventory/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt")

OUT = DR.out("2026-09-01_crossspecies_mgi/results")

# ---- curated 1:1 mouse-human pairs ----
byclass = collections.defaultdict(lambda: {"mouse": [], "human": []})
with open(MGI, encoding="utf-8", errors="replace") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        org = r["Common Organism Name"]
        sym = (r["Symbol"] or "").strip()
        if not sym:
            continue
        if org.startswith("mouse"):
            byclass[r["DB Class Key"]]["mouse"].append(sym)
        elif org.startswith("human"):
            byclass[r["DB Class Key"]]["human"].append(sym)

one2one = {v["mouse"][0]: v["human"][0] for v in byclass.values()
           if len(v["mouse"]) == 1 and len(v["human"]) == 1}
print(f"MGI classes {len(byclass):,}; curated 1:1 mouse-human pairs {len(one2one):,}")

# ---- SCENIC tables ----
strip = lambda s: re.sub(r"\(\+\)$", "", s.strip('"'))
# The section this feeds is about the DP140-loss step, so the mouse effect must come from the
# mdx23-versus-mdx52 contrast, not from mdx52 versus wild type, which also carries DP427 loss.
# limma reports logFC as mdx23 minus mdx52, so the DP140-loss direction is its negation. The
# WT-referenced effect is kept for comparison because it is what C2 stores.
mouse = {strip(r["regulon"]): -float(r["logFC"])
         for r in csv.DictReader(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")))}
mouse_vs_wt = {strip(r["TF"]): float(r["d_mdx52_vs_WT"])
               for r in csv.DictReader(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/C2_mouse_diff_regulon_perm.csv")))}
human = {r["TF"]: float(r["d_ASD_vs_Ctrl"])
         for r in csv.DictReader(open(DR.frozen("2026-04-27_results_inventory/F6_SCENIC/C3_human_diff.csv")))}
print(f"mouse regulons {len(mouse)}; human regulons {len(human)}")

def universe(mapfn, label, src=None):
    src = mouse if src is None else src
    pairs = []
    for m, dm in src.items():
        h = mapfn(m)
        if h and h in human:
            pairs.append((m, h, dm, human[h]))
    rho = spearmanr([p[2] for p in pairs], [p[3] for p in pairs])
    print(f"{label:<22} common TFs {len(pairs):>3}   Spearman rho={rho.statistic:+.4f}  p={rho.pvalue:.3f}")
    return pairs, rho

print("mouse effect = DP140-loss step (mdx23 vs mdx52):")
curated, rho_c = universe(lambda m: one2one.get(m), "  MGI curated 1:1")
upper, rho_u = universe(lambda m: m.upper(), "  uppercase conversion")
print("mouse effect = mdx52 vs wild type (DP427+DP140 loss), for comparison:")
universe(lambda m: one2one.get(m), "  MGI curated 1:1", mouse_vs_wt)
universe(lambda m: m.upper(), "  uppercase conversion", mouse_vs_wt)

# ---- where the two mappings disagree, among mouse regulons that MGI maps at all ----
mapped = [m for m in mouse if m in one2one]
disagree = [(m, m.upper(), one2one[m]) for m in mapped if m.upper() != one2one[m]]
print(f"\nmouse regulons with a curated 1:1 ortholog: {len(mapped)} of {len(mouse)}")
print(f"uppercase disagrees with the curated symbol for {len(disagree)} of them")
for m, u, c in sorted(disagree)[:12]:
    print(f"    {m:<10} uppercase {u:<10} curated {c}")

with open(f"{OUT}/C4_TF_overlap_concordance.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["mouse_TF", "human_TF", "d_mouse_DP140_loss_step", "d_human_ASD_vs_Ctrl",
                "same_direction"])
    for m, h, dm, dh in sorted(curated):
        w.writerow([m, h, f"{dm:.6f}", f"{dh:.6f}", int((dm > 0) == (dh > 0))])
with open(f"{OUT}/C1_tf_orthology_mgi.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["mouse_TF", "mgi_curated_human", "uppercase_human", "agrees"])
    for m in sorted(mouse):
        c = one2one.get(m, "")
        w.writerow([m, c, m.upper(), int(bool(c) and c == m.upper())])
with open(f"{OUT}/summary.txt", "w") as fh:
    fh.write(f"curated 1:1 pairs in MGI report: {len(one2one)}\n"
             f"mouse regulons: {len(mouse)}; human regulons: {len(human)}\n"
             f"MGI curated common universe: {len(curated)}; "
             f"Spearman rho={rho_c.statistic:.4f}, p={rho_c.pvalue:.4f}\n"
             f"uppercase common universe: {len(upper)}; "
             f"Spearman rho={rho_u.statistic:.4f}, p={rho_u.pvalue:.4f}\n"
             f"mouse regulons with a curated ortholog: {len(mapped)}; "
             f"uppercase disagrees for {len(disagree)}\n")
conc = sum(1 for m, h, dm, dh in curated if (dm > 0) == (dh > 0))
print(f"\ndirectional concordance in the curated universe: {conc}/{len(curated)}")
