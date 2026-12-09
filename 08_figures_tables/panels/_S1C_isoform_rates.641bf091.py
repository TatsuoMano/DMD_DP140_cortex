#!/usr/bin/env python3
"""Supplementary Figure S1 panel C: isoform-positive fraction per cell type in FCtx1.

The point of the panel is isoform specificity. Coverage across the DMD locus as a whole is
near-uniform across the excitatory layers, and DP427 detection falls with cortical depth, while
DP140 rises. The deep-layer signal is therefore a property of the DP140 isoform and not of overall
DMD-locus expression.

Calls come from the per-cell first-exon window test (see STAR Methods). The isoform-positive
barcode lists are authoritative; `09_FCtx1_meta_full.csv` carries five cells the lists do not, so
the lists are used here.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, os, sys, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
META = f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
BCD  = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
OUT  = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig01/sfig1c_isoform_rate_by_celltype"

rows = list(csv.DictReader(open(META)))
for r in rows:
    r["bc"] = r[""].split("-")[0]

lists = {}
for label, fname in [("DMD", "barcodes_DMD_FCtx1"), ("DP427", "barcodes_Dp427_FCtx1"),
                     ("DP140", "barcodes_Dp140_FCtx1"), ("DP71", "barcodes_Dp70_FCtx1")]:
    lists[label] = {l.strip() for l in open(f"{BCD}/{fname}.txt") if l.strip()}

ORDER = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56",
         "In_Neuron_PVALB", "In_Neuron_SST", "In_Neuron_VIP", "In_Neuron_LAMP5", "In_Neuron_ID2",
         "Astrocyte", "Oligodendrocytes", "OPC", "Microglia"]
NICE = {"Ex_Neuron_L23": "Ex L2/3", "Ex_Neuron_L4": "Ex L4", "Ex_Neuron_L56": "Ex L5/6",
        "In_Neuron_PVALB": "In PVALB", "In_Neuron_SST": "In SST", "In_Neuron_VIP": "In VIP",
        "In_Neuron_LAMP5": "In LAMP5", "In_Neuron_ID2": "In ID2",
        "Astrocyte": "Astrocyte", "Oligodendrocytes": "Oligodendrocyte",
        "OPC": "OPC", "Microglia": "Microglia"}
NICE = {c: c for c in NICE}   # R22 (R-L2-64): the annotation names of Supplementary Fig. 1 and the legend

tot = collections.Counter(r["celltype"] for r in rows)
rate = {iso: [100 * sum(1 for r in rows if r["celltype"] == ct and r["bc"] in s) / tot[ct]
              for ct in ORDER] for iso, s in lists.items()}

import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize); OUT = A_.out
figprov.apply_arial()
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
fig, axes = plt.subplots(1, 4, figsize=FS, sharey=True, constrained_layout=True)   # Figure S1D (isoform rates), 3x1 cell
COL = {"DMD": "#34495e", "DP427": "#2e86c1", "DP140": "#c0392b", "DP71": "#CC79A7"}   # isoform colours of S1D, S2B, S3C (r4 PD-r4-406)
# R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
TITLE = {"DMD": "$\\mathit{DMD}$ locus\n(any read)", "DP427": "Dp427\n(region 5′ proxy)",
         "DP140": "Dp140\n(first exon)", "DP71": "Dp71\n(first exon)"}
y = np.arange(len(ORDER))
for ax, iso in zip(axes, ["DMD", "DP427", "DP140", "DP71"]):
    v = rate[iso]
    ax.barh(y, v, color=COL[iso], edgecolor="black", linewidth=0.3, height=0.72)
    ax.set_title(TITLE[iso], fontsize=7)
    ax.set_xlabel("", fontsize=6.5)
    ax.tick_params(labelsize=6)
    ax.invert_yaxis()
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for yi, val in zip(y, v):
        if val > 0:
            ax.text(val + max(v) * 0.02, yi, f"{val:.1f}", va="center", fontsize=6)
    ax.set_xlim(0, max(v) * 1.22)
    # mark the three excitatory layers, which carry the specificity argument
    for yi in (0, 1, 2):
        ax.get_yticklabels()
fig.supxlabel("isoform-positive nuclei (%)", fontsize=6.5)   # R22 (R-L2-45)
axes[0].set_yticks(y)
axes[0].set_yticklabels([NICE[c] for c in ORDER], fontsize=6)
for yi in (0, 1, 2):
    axes[0].get_yticklabels()[yi].set_fontweight("bold")
fig.suptitle("Isoform-positive fraction by cell type (FCtx1, n=8,055 nuclei)", fontsize=7)

figprov.save_figure(
    fig, OUT,
    inputs=[META] + [f"{BCD}/{f}.txt" for f in
                     ["barcodes_DMD_FCtx1", "barcodes_Dp427_FCtx1", "barcodes_Dp140_FCtx1", "barcodes_Dp70_FCtx1"]],
    script=__file__, savefig_kwargs={"bbox_inches": None},
    note=f"figsize={FS}. S1 isoform-rate panel (panel D after the 2026-09-04 re-layout). Isoform calls taken from the per-isoform barcode lists, which are the output of the "
         "first-exon window test; the metadata table carries five cells the lists do not and was "
         "not used for the calls.")
for iso in ["DMD", "DP427", "DP140", "DP71"]:
    print(iso, {NICE[c]: round(v, 2) for c, v in zip(ORDER, rate[iso]) if c.startswith("Ex_")})
