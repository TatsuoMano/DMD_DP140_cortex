#!/usr/bin/env python3
"""Figure 3B (round 5, 2026-10-05): UMAP of the 3,482 PN_L6_Htr2c nuclei colored by sub-cluster (sc0-sc3).
Coordinates: data/PN_L6_Htr2c_subcluster_umap.csv (ncnp-trx40, server_scripts/subcluster_umap.R).
Labels: Analysis/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv (the sc0-sc3 of the paper),
joined by cell barcode; the re-derived labels of the UMAP run are compared and reported.
    python3 plot_subcluster_umap.py --figsize 2.205 2.767 --out <stem>
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-10-05_htr2c_subcluster_umap/plot_subcluster_umap.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"])
HERE = os.path.dirname(os.path.abspath(__file__))
UM = DR.mirror("2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv")
LAB = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv")
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=(2.205, 2.767)); ap.add_argument("--out", default="v4_fig3b_subcluster_umap")
A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
um = pd.read_csv(UM); lab = pd.read_csv(LAB)[["cell", "subcluster"]]
d = um.merge(lab, on="cell", how="inner"); assert len(d) == len(um) == len(lab), (len(um), len(lab), len(d))
ct = pd.crosstab(d.subcluster_rederived.astype(str), d.subcluster.astype(str)); print("re-derived (rows) vs paper (cols):\n", ct.to_string())
agree = sum(ct.max(axis=1)) / len(d); print(f"label agreement after best matching: {agree:.4f}")
figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
COL = {0: "#e08a1e", 1: "#c0392b", 2: "#7b241c", 3: "#f1948a"}   # R24 (R-L2-28): IT-like in the orange and NP-like in the reds of the human sub-clusters of Figure 1d (IT-like #e08a1e, NP-like #c0392b)
NAME = {0: "sc0 (IT-like)", 1: "sc1 (NP-like)", 2: "sc2 (NP-like)", 3: "sc3 (NP-like)"}
fig = plt.figure(figsize=tuple(A_.figsize))
ax = fig.add_axes([0.21, 0.13, 0.76, 0.76])
rng = np.random.default_rng(0); order = rng.permutation(len(d))
ax.scatter(d.UMAP_1.values[order], d.UMAP_2.values[order], s=1.2, c=[COL[int(s)] for s in d.subcluster.values[order]], edgecolor="none", rasterized=True)
_SIDE = {0: "left", 1: "above", 2: "above", 3: "above"}   # R24 (R-L2-23): each label beside its own cloud (was on the cluster median, over the points)
for s in sorted(d.subcluster.unique()):
    q = d[d.subcluster == s]
    if _SIDE.get(int(s), "above") == "left":
        _x, _y, _ha, _va = q.UMAP_1.quantile(0.005) - 0.4, q.UMAP_2.median(), "right", "center"
    else:
        _x, _y, _ha, _va = q.UMAP_1.median(), q.UMAP_2.quantile(0.995) + 0.4, "center", "bottom"
    ax.text(_x, _y, f"sc{int(s)}", ha=_ha, va=_va, fontsize=6.5, fontweight="bold")
ax.set_aspect("equal"); ax.set_xlabel("UMAP 1", fontsize=6.5); ax.set_ylabel("UMAP 2", fontsize=6.5); ax.tick_params(labelsize=6)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"PN_L6_Htr2c sub-clusters (n={len(d):,})", fontsize=7, loc="left")
from matplotlib.lines import Line2D
h = [Line2D([0], [0], marker="o", ls="none", ms=4, color=COL[s], label=NAME[s]) for s in sorted(COL)]
ax.legend(handles=h, fontsize=6, frameon=False, loc="center right", bbox_to_anchor=(1.02, 0.47), handletextpad=0.3, labelspacing=0.3, borderaxespad=0.2)   # inside, the centre-right region holds no points; counts are in the legend text
figprov.save_figure(fig, A_.out, inputs=[UM, LAB], script=__file__, note=f"Figure 3b (R17, {DR.VARIANT} mirror, n={len(d):,}): PN_L6_Htr2c sub-cluster UMAP, labels from K_pb_modules, agreement {agree:.3f}; figsize={tuple(A_.figsize)}", savefig_kwargs={"bbox_inches": None, "dpi": 600})
