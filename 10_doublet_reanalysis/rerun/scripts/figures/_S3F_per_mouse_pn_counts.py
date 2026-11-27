#!/usr/bin/env python3
"""Figure S3F: PN_L6_Htr2c nuclei per animal by genotype (replaces the panel from
_generate_new_panels_DEPRECATED_87.py, which had no provenance sidecar). Input:
Analysis/2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S3F_per_mouse_pn_counts.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, os, sys, argparse, numpy as np
from scipy import stats
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"])
SRC = DR.mirror("2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv")
OUT = "v4_s10a_per_mouse_pn_counts"
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(1, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
FS = tuple(A_.figsize)
by = {"WT": [], "mdx23": [], "mdx52": []}
for r in csv.DictReader(open(SRC)):
    if r["Condition"] in by: by[r["Condition"]].append(int(r["n_cells"]))
kw = stats.kruskal(*by.values()).pvalue
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}
figprov.apply_arial()
fig, ax = plt.subplots(figsize=FS, constrained_layout=True)   # Figure S3F, 1x1 cell
for i, (k, ys) in enumerate(by.items()):
    xs = np.full(len(ys), i) + np.random.default_rng(42 + i).uniform(-0.12, 0.12, len(ys))
    ax.scatter(xs, ys, color=COL[k], s=22, edgecolor="black", lw=0.4, zorder=3)
    ax.hlines(np.mean(ys), i - 0.25, i + 0.25, color="black", lw=1.2, zorder=2)
    ax.text(i, max(ys) + 25, f"{sum(ys):,}", ha="center", fontsize=6)
ax.set_xticks(range(3)); ax.set_xticklabels(by.keys(), fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_ylabel("PN_L6_Htr2c nuclei per animal", fontsize=6.5)
ax.set_title(f"Per-animal cell number (total above)\nKruskal–Wallis p={kw:.2f}, n=4 per genotype", fontsize=7)
ax.set_ylim(0, max(max(v) for v in by.values()) * 1.2)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
figprov.save_figure(fig, A_.out, inputs=[SRC], script=__file__, savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10A per-animal PN_L6_Htr2c counts (total {sum(sum(v) for v in by.values()):,}); figsize={FS}")
print({k: (sum(v), np.mean(v)) for k, v in by.items()}, f"KW p={kw:.3f}")
