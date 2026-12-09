#!/usr/bin/env python3
"""[PB50 version of _F4A_membership_136.py, 2026-09-03] Figure 4A: how the 50-gene set distributes across the curated databases.

Replaces an 80-row by 4-column membership matrix. That matrix carried one row per annotated gene,
which made it 80 rows tall for a main-figure panel and showed co-membership only by eye. The same
content is 15 distinct database combinations, so an intersection plot says it in a fifth of the
height and shows the structure directly: which resources flag the same genes, and how many genes
sit in more than one.

The eight genes that all four resources flag are named, because they are the convergence the
Results section rests on.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F4B_membership_PB50.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import csv, os, sys, collections
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov, argparse
_ap = argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args(); _A.out = drfig.panel(_A.out)

ROOT = (os.environ["DMD_ROOT"])
RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"
OUT = None   # R17: --out required
TIERS = DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")

# stage 3 (2026-10-22): membership by the g9 rule of Figure 5b (LB1 analysis_g9_memberships.py): SFARI Score 1+2, SynGO, GenCC
# (neurodevelopmental titles) and the Gene2Phenotype developmental-disorder (DD) panel, matched on the HGNC ID of the MGI strict
# one-to-one human ortholog. The sets below hold the uppercase symbols (the keys of pb_tiers.csv) of the members.
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))
from analysis_01_reference_sets import hgnc_sets, HGNC as HGNC_TXT, PGL
PBT = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
ORTHO = DR.mirror("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv")
G9 = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")          # check only
COMP = DR.mirror("2026-09-24_mgi_strict_orthology/results/composition_50.tsv")           # check only
HS = hgnc_sets()
_om = pd.read_csv(ORTHO, sep="\t", dtype=str, keep_default_na=False).set_index("gene")
MOUSE = {g.upper(): g for g in pd.read_csv(PBT).drop_duplicates("gene").gene.astype(str)}
_hk = {G: (_om.at[g, "strict_human_hgnc"] if g in _om.index else "") for G, g in MOUSE.items()}
_mem = lambda key: {G for G, h in _hk.items() if h and h in HS[key]}
SFARI, SYNGO, GENCC, G2P, G2P_ALL = _mem("SFARI"), _mem("SynGO"), _mem("GENCC"), _mem("G2P_DD"), _mem("G2P_all")

# 2026-09-03 restructure: the set is the 50 per-mouse pseudobulk DESeq2 genes (padj<0.05); positive
# log2FC in the mdx23-vs-mdx52 table = down on DP140 loss
tiers = list(csv.DictReader(open(TIERS)))
DIR = {x["gene"].upper(): ("DP140_loss_Down" if float(x["PB_log2FC_mdx23_vs_mdx52"]) > 0 else "DP140_loss_Up") for x in tiers}

assert set(DIR) <= set(MOUSE), sorted(set(DIR) - set(MOUSE))
# stage 3: the g9 rule reproduced (Figure 5b table for the shared genes; composition_50.tsv strict_keepU for the PB set)
_g9 = pd.read_csv(G9, sep="\t", dtype=str, keep_default_na=False).set_index("gene")
_sh = [MOUSE[G] for G in DIR if MOUSE[G] in _g9.index]
assert _sh
for _S, _c in ((SFARI, "SFARI"), (SYNGO, "SynGO"), (GENCC, "GENCC"), (G2P, "G2P_DD"), (G2P_ALL, "G2P_all")):
    assert [g.upper() in _S for g in _sh] == [_g9.at[g, _c] == "True" for g in _sh], _c
_cp = pd.read_csv(COMP, sep="\t").set_index("mode").loc["strict_keepU"]
assert [sum(G in _S for G in DIR) for _S in (SFARI, SYNGO, GENCC, G2P_ALL)] == [int(_cp[c]) for c in ("SFARI_n", "SynGO_n", "GENCC_n", "G2P_all_n")]
print(f"g9 rule checked: {len(_sh)} PB genes shared with the cell-wise table; G2P DD {sum(G in G2P for G in DIR)}, G2P all panels {sum(G in G2P_ALL for G in DIR)}")
REFS = [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P DD", G2P)]   # stage 3: the G2P DD panel, labeled as in Figure 5b
combos, members = collections.Counter(), collections.defaultdict(list)
for g, d in DIR.items():
    key = tuple(n for n, r in REFS if g in r)
    if key:
        combos[key] += 1
        members[key].append((g, d))
order = sorted(combos, key=lambda k: (-len(k), -combos[k]))
n_ann = sum(combos.values())

COL_D, COL_U = "#E69F00", "#009E73"   # direction pair shared with Figure 3B (r4 PD-r4-389)
figprov.apply_arial()
fig = plt.figure(figsize=tuple(_A.figsize) if _A.figsize else (6.6, 3.5))
ax_b = fig.add_axes([0.26, 0.50, 0.71, 0.38])     # intersection sizes
ax_m = fig.add_axes([0.26, 0.16, 0.71, 0.30])     # membership dots
ax_s = fig.add_axes([0.02, 0.16, 0.07, 0.30])   # R24 (R-L2-30): per-resource totals moved left, room for "GenCC NDD"

x = np.arange(len(order))
down = [sum(1 for _, d in members[k] if d == "DP140_loss_Down") for k in order]
upn = [combos[k] - d for k, d in zip(order, down)]
ax_b.bar(x, down, color=COL_D, edgecolor="black", linewidth=0.35, label="lower in mdx52")   # R22 (R-L2-58): counts of all 40 dropped; the bars hold 21
ax_b.bar(x, upn, bottom=down, color=COL_U, edgecolor="black", linewidth=0.35, label="higher in mdx52")   # R22 (R-L2-58)
for xi, k in zip(x, order):
    ax_b.text(xi, combos[k] + 0.6, str(combos[k]), ha="center", fontsize=7)
ax_b.set_ylim(0, max(combos.values()) * 1.28)
import matplotlib.ticker as _mt; ax_b.yaxis.set_major_locator(_mt.MaxNLocator(nbins=3, integer=True, steps=[1, 2, 5, 10]))   # stage 3: integer ticks for gene counts
ax_b.set_ylabel("genes", fontsize=7); ax_b.tick_params(labelsize=6.5)   # R23 (RV-53): sizes of Fig. 5b
ax_b.set_xlim(-0.6, len(order) - 0.4); ax_b.set_xticks([])
for sp in ("top", "right", "bottom"):
    ax_b.spines[sp].set_visible(False)
ax_b.legend(fontsize=6.5, frameon=False, loc="upper left", ncol=1)
ax_b.set_title(f"{n_ann} of {len(DIR)} genes in at least one resource, {len(order)} combinations", fontsize=7, loc="left")   # R23 (RV-53)

names = [n for n, _ in REFS]
ax_m.set_ylim(-0.6, len(names) - 0.4); ax_m.set_xlim(-0.6, len(order) - 0.4)
for j in range(len(names)):
    ax_m.axhspan(j - 0.5, j + 0.5, color="#f2f4f7" if j % 2 == 0 else "white", zorder=0)
for xi, k in zip(x, order):
    idx = [names.index(n) for n in k]
    ax_m.plot([xi, xi], [min(idx), max(idx)], color="#34495e", lw=1.2, zorder=1)
    for j, n in enumerate(names):
        ax_m.plot(xi, j, "o", ms=5.5, zorder=2,
                  color="#34495e" if n in k else "#d5dae1")
ax_m.set_yticks(range(len(names)))
ax_m.set_yticklabels([{"SFARI": "SFARI 1+2", "GenCC": "GenCC NDD"}.get(n, n) for n in names], fontsize=7)   # R24 (R-L2-30): the names of panel a
ax_m.tick_params(axis="y", length=0, pad=6)
ax_m.set_xticks([]); ax_m.invert_yaxis()
for sp in ax_m.spines.values():
    sp.set_visible(False)

tot = [len([1 for g in DIR if g in r]) for _, r in REFS]
ax_s.barh(range(len(names)), tot, color="#8d99a6", edgecolor="black", linewidth=0.3, height=0.55)
for j, v in enumerate(tot):
    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7)   # R23 (RV-53)
ax_s.set_ylim(-0.6, len(names) - 0.4); ax_s.invert_yaxis(); ax_s.invert_xaxis()
ax_s.set_yticks([]); ax_s.set_xticks([])
ax_s.set_xlim(max(tot) * 1.45, 0)   # stage 3: as Figure 5b
ax_s.set_xlabel("set size", fontsize=7, labelpad=2)
for sp in ax_s.spines.values():
    sp.set_visible(False)

quad = [k for k in order if len(k) == 4]
if quad:
    genes = ", ".join(sorted(g[0] + g[1:].lower() for g, _ in members[quad[0]]))   # mouse symbol style (Camk2a)
    _t4 = fig.text(0.24, 0.02, "all four: ", fontsize=6.5, color="#34495e", ha="left")   # R22 (R-L2-54): gene symbols in italics
    ax_b.annotate(genes, xy=(1, 0), xycoords=_t4, ha="left", va="bottom", fontsize=6.5, color="#34495e", fontstyle="italic", annotation_clip=False)

figprov.save_figure(
    fig, _A.out or OUT, savefig_kwargs={"bbox_inches": None},
    inputs=[TIERS, PBT, ORTHO, HGNC_TXT,   # stage 3: the g9 rule (orthology map of the mirror, HGNC table, the four public lists)
            f"{PGL}/SFARI/sfari_gene_20260428.csv",
            f"{PGL}/SynGO_extracted/genes.xlsx",
            f"{PGL}/GENCC/gencc_submissions_20260428.csv",
            f"{PGL}/DDG2P/G2P_all_2026-04-28.csv"],
    script=__file__,
    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S20B: membership of the {len(DIR)} PB genes in SFARI 1+2, SynGO, GenCC and the G2P DD panel (MGI strict one-to-one ortholog, HGNC ID key: the g9 rule of Figure 5b); {n_ann} annotated in {len(order)} combinations.")
print(f"{n_ann} annotated genes in {len(order)} combinations")
for k in order:
    print(f"  {'∩'.join(k):<26}{combos[k]:>3}")
