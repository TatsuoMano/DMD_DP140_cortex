#!/usr/bin/env python3
"""Supplementary Figure S4 panels D and E: is the layer gradient a read-depth effect?

A detection call rises with sequencing depth, so these panels test whether the depth
ordering across cortical layers is simply the deeper libraries finding more. These two
panels answer it by subsampling.

(D) Discovery of DP140+ nuclei against the fraction of DP140-calling reads retained, for
    each of the four libraries. None of the curves has flattened at full depth, which is
    why the text reports the ordering across datasets rather than the absolute rates.
(E) The same subsampling applied within FCtx1 Nanopore, split by cortical layer. The three
    curves do not cross at any depth: the L2/3 < L4 < L5/6 ordering is present in the
    shallowest subsample as well as at full depth, so it is not produced by depth.

Subsampling each calling read independently with probability f is the same operation as
sequencing the library to a fraction f of its depth, because a nucleus is called when at
least one of its calling reads survives. The denominators are the short-read cell-type
assignments and do not change with f.

    --panel D | E | both      (the composite labels the panels, so no letter is drawn)
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell
import csv, os, sys, argparse, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
ONT  = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont/data"
ASSIGN = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
OUTDIR = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig13"

DATASETS = [
    ("FCtx1 Nanopore", f"{ONT}/FCtx1_combined/FCtx1_ONT_reads.tsv", "#c0392b", "-"),
    ("FCtx1 PacBio",   f"{ONT}/FCtx1_PB/FCtx1_PB_reads.tsv",        "#c0392b", "--"),
    ("FCtx2 Nanopore", f"{ONT}/FCtx2_combined/FCtx2_ONT_reads.tsv", "#3b6db5", "-"),
    ("FCtx2 PacBio",   f"{ONT}/FCtx2_PB/FCtx2_PB_reads.tsv",        "#3b6db5", "--"),
]
LAYERS = [("Ex_Neuron_L23", "L2/3", "#8fbcd4"),
          ("Ex_Neuron_L4",  "L4",   "#3d7ea6"),
          ("Ex_Neuron_L56", "L5/6", "#0b3954")]
FRACS = np.round(np.arange(0.05, 1.0001, 0.05), 3)
NREP, SEED = 200, 20260909
INPUTS = [p for _, p, _, _ in DATASETS] + [f"{ASSIGN}/FCtx1_barcode_celltype_assignments.txt"]


def calling_reads(path):
    """DP140 junction reads carrying an exact-match barcode: (barcode, celltype) per read."""
    return [(r["cb"], r["celltype"])
            for r in csv.DictReader(open(path), delimiter="\t")
            if r["DP140"] == "1" and r["cb"] and r["cb_dist"] == "0"]


def denominators(donor):
    c = collections.Counter()
    for ln in open(f"{ASSIGN}/{donor}_barcode_celltype_assignments.txt"):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 2:
            c[p[1]] += 1
    return c


def subsample(reads, rng, keep_if=lambda r: True):
    """Distinct nuclei recovered at each fraction, NREP replicates."""
    sel = [r for r in reads if keep_if(r)]
    if not sel:
        return np.zeros((len(FRACS), NREP))
    codes = {b: k for k, b in enumerate(sorted({b for b, _ in sel}))}
    cell_of = np.array([codes[b] for b, _ in sel])
    res = np.zeros((len(FRACS), NREP))
    for fi, f in enumerate(FRACS):
        for rep in range(NREP):
            keep = rng.random(cell_of.size) < f
            res[fi, rep] = np.unique(cell_of[keep]).size if keep.any() else 0
    return res


def band(ax, res, colour, **kw):
    m = res.mean(axis=1)
    ax.plot(FRACS, m, color=colour, **kw)
    ax.fill_between(FRACS, np.percentile(res, 2.5, axis=1), np.percentile(res, 97.5, axis=1),
                    color=colour, alpha=0.14, linewidth=0)
    return m


def tidy(ax):
    ax.tick_params(labelsize=6)
    ax.set_xlabel("fraction of DP140-calling reads retained", fontsize=6.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def draw_D(ax, _rng=None):
    rng = np.random.default_rng(SEED)   # per panel, so --panel D and --panel both agree
    rows = []
    for label, path, colour, ls in DATASETS:
        reads = calling_reads(path)
        m = band(ax, subsample(reads, rng), colour, linestyle=ls, linewidth=1.1, label=label)
        rows.append((label, len(reads), m[-1], (m[-1] - m[-5]) / m[-1] if m[-1] else 0.0))
    ax.set_ylabel("DP140+ nuclei recovered", fontsize=6.5)
    ax.set_title("DP140+ nucleus discovery against depth", fontsize=7, loc="left")
    ax.legend(fontsize=6, frameon=False, loc="upper left")
    tidy(ax)
    return rows


def draw_E(ax, _rng=None):
    rng = np.random.default_rng(SEED + 1)
    den = denominators("FCtx1")
    reads = calling_reads(f"{ONT}/FCtx1_combined/FCtx1_ONT_reads.tsv")
    curves = {}
    for ct, lab, colour in LAYERS:
        pct = 100.0 * subsample(reads, rng, lambda r, c=ct: r[1] == c) / den[ct]
        curves[lab] = band(ax, pct, colour, linewidth=1.2, label=f"{lab} (n={den[ct]})")
    ax.set_ylabel("DP140+ nuclei (%)", fontsize=6.5)
    ax.set_title("DP140 detection under subsampling, by layer", fontsize=7, loc="left")
    ax.legend(fontsize=6, frameon=False, loc="upper left",
              title="FCtx1 Nanopore", title_fontsize=6)
    tidy(ax)
    return curves


ap = argparse.ArgumentParser()
ap.add_argument("--panel", choices=["D", "E", "both"], default="both")
ap.add_argument("--figsize", nargs=2, type=float, default=None)
ap.add_argument("--out", default=None)
A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else (cell(3, 2, cols=6) if A_.panel != "both"
                                           else cell(3, 1))
OUT = A_.out or f"{OUTDIR}/sfig13{A_.panel.lower()}_saturation"

figprov.apply_arial()
rng = np.random.default_rng(SEED)
if A_.panel == "both":
    fig, (axD, axE) = plt.subplots(1, 2, figsize=FS, constrained_layout=True)
    rows, curves = draw_D(axD, rng), draw_E(axE, rng)
else:
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    rows = draw_D(ax, rng) if A_.panel == "D" else None
    curves = draw_E(ax, rng) if A_.panel == "E" else None

if curves:
    L23, L4, L56 = (curves[k] for k in ("L2/3", "L4", "L5/6"))
    breaks = int(np.sum(~((L23 < L4) & (L4 < L56))))
    print(f"fractions where L2/3 < L4 < L5/6 fails: {breaks} of {len(FRACS)}")
    print(f"  f={FRACS[0]}: {L23[0]:.2f}%, {L4[0]:.2f}%, {L56[0]:.2f}%   "
          f"f=1.0: {L23[-1]:.2f}%, {L4[-1]:.2f}%, {L56[-1]:.2f}%")
if rows:
    for lab, n, nf, tail in rows:
        print(f"  {lab:16} calling reads={n:5}  nuclei={nf:6.1f}  "
              f"last 20% of depth adds {100*tail:.1f}%")

figprov.save_figure(
    fig, OUT, savefig_kwargs={"bbox_inches": None}, inputs=INPUTS, script=__file__,
    note=(f"Figure S4 panel {A_.panel}. Binomial subsampling of the DP140 junction reads that "
          f"carry an exact-match barcode, {NREP} replicates per fraction, seed {SEED}; bands are "
          "the 2.5th to 97.5th percentile. Denominators are the short-read cell-type assignments "
          f"and are unaffected by subsampling. figsize={FS}"))
