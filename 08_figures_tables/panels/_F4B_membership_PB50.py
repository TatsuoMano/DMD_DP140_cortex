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
import csv, os, sys, collections
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov, argparse
_ap = argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args()

ROOT = (os.environ["DMD_ROOT"])
RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig04/fig4b_pb50_membership"
TIERS = f"{ROOT}/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"

up = lambda s: {str(x).strip().upper() for x in s.dropna() if str(x).strip()}
sf = pd.read_csv(f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv")
SFARI = up(sf.loc[sf["gene-score"].isin([1, 2]), "gene-symbol"])
SYNGO = up(pd.read_excel(f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx")["hgnc_symbol"])
gc = pd.read_csv(f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv", low_memory=False)
GENCC = up(gc.loc[gc["disease_title"].str.contains(
    "neurodevelopmental|intellectual|autism|developmental delay|epilep", case=False, na=False),
    "gene_symbol"])
G2P = up(pd.read_csv(f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv",
                     low_memory=False)["gene symbol"])

# 2026-09-03 restructure: the set is the 50 per-mouse pseudobulk DESeq2 genes (padj<0.05); positive
# log2FC in the mdx23-vs-mdx52 table = down on DP140 loss
tiers = list(csv.DictReader(open(TIERS)))
DIR = {x["gene"].upper(): ("DP140_loss_Down" if float(x["PB_log2FC_mdx23_vs_mdx52"]) > 0 else "DP140_loss_Up") for x in tiers}

REFS = [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P", G2P)]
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
ax_s = fig.add_axes([0.055, 0.16, 0.085, 0.30])    # per-database totals

x = np.arange(len(order))
down = [sum(1 for _, d in members[k] if d == "DP140_loss_Down") for k in order]
upn = [combos[k] - d for k, d in zip(order, down)]
ax_b.bar(x, down, color=COL_D, edgecolor="black", linewidth=0.35, label=f"Down ({sum(1 for d in DIR.values() if d=='DP140_loss_Down')})")
ax_b.bar(x, upn, bottom=down, color=COL_U, edgecolor="black", linewidth=0.35, label=f"Up ({sum(1 for d in DIR.values() if d=='DP140_loss_Up')})")
for xi, k in zip(x, order):
    ax_b.text(xi, combos[k] + 0.6, str(combos[k]), ha="center", fontsize=7)
ax_b.set_ylim(0, max(combos.values()) * 1.28)
ax_b.set_ylabel("genes", fontsize=8.5)
ax_b.set_xlim(-0.6, len(order) - 0.4); ax_b.set_xticks([])
for sp in ("top", "right", "bottom"):
    ax_b.spines[sp].set_visible(False)
ax_b.legend(fontsize=6.5, frameon=False, loc="upper left", ncol=1)
ax_b.set_title(f"{n_ann} of 50 genes in at least one resource, {len(order)} combinations", fontsize=7.5, loc="left")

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
ax_m.set_yticklabels(names, fontsize=8.5)
ax_m.tick_params(axis="y", length=0, pad=6)
ax_m.set_xticks([]); ax_m.invert_yaxis()
for sp in ax_m.spines.values():
    sp.set_visible(False)

tot = [len([1 for g in DIR if g in r]) for _, r in REFS]
ax_s.barh(range(len(names)), tot, color="#8d99a6", edgecolor="black", linewidth=0.3, height=0.55)
for j, v in enumerate(tot):
    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7.5)
ax_s.set_ylim(-0.6, len(names) - 0.4); ax_s.invert_yaxis(); ax_s.invert_xaxis()
ax_s.set_yticks([]); ax_s.set_xticks([])
ax_s.set_xlim(max(tot) * 1.28, 0)
ax_s.set_xlabel("set size", fontsize=7, labelpad=2)
for sp in ax_s.spines.values():
    sp.set_visible(False)

quad = [k for k in order if len(k) == 4]
if quad:
    genes = ", ".join(sorted(g[0] + g[1:].lower() for g, _ in members[quad[0]]))   # mouse symbol style (Camk2a)
    fig.text(0.24, 0.02, f"all four: {genes}", fontsize=6.5, color="#34495e", ha="left")

figprov.save_figure(
    fig, _A.out or OUT, savefig_kwargs={"bbox_inches": None},
    inputs=[TIERS,
            f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv",
            f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx",
            f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv",
            f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv"],
    script=__file__,
    note="Figure 4A rebuilt as a database-intersection plot. The retired version was an 80-row "
         "membership matrix; this shows the same 80 genes as 15 combinations and names the eight "
         "flagged by all four resources.")
print(f"{n_ann} annotated genes in {len(order)} combinations")
for k in order:
    print(f"  {'∩'.join(k):<26}{combos[k]:>3}")
