#!/usr/bin/env python3
"""Applies the cluster categories written by hand in annotation.tsv (the basis of each category is in its basis column, from
cluster_marker_detection.tsv and the top genes) to the per-cell table of composition.py (cell_metadata.tsv.gz), and writes the
composition and the regional marker detection of each run and a composition figure.

Inputs: results/cell_metadata.tsv.gz of composition.py, annotation.tsv beside this script, and the Cell Ranger matrices under
${ORGANOID_LR_ROOT}/cellranger_output/ (marker detection per cell).
Quality control: the strict set of composition.py (300 to 5,000 detected genes, mitochondrial fraction below 5%). A composition
restricted to cells with at least 1,000 detected genes checks that cells with few UMIs do not drive the composition.
Outputs in the results directory (first argument, default results/): composition_manual_strict_counts.tsv,
composition_manual_strict_fraction.tsv, composition_manual_genes1000_fraction.tsv, region_marker_detection_by_sample.tsv
(regional marker detection per run, the marker columns of the organoid rows of Supplementary Data 3, sheet Regional check),
summary_manual_by_sample.tsv; the figure (not part of the article) in the figure directory (second argument, default figures/).
"""
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
FIG = sys.argv[2] if len(sys.argv) > 2 else "figures"
os.makedirs(FIG, exist_ok=True)
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = (os.environ["ORGANOID_LR_ROOT"] + "/cellranger_output")

ORDER = ["28126_D84", "19101_D137", "21792_D145", "21792_D89", "19101_D81", "28126_D154"]
ISOSEQ = {"28126_D84", "19101_D137", "21792_D145"}  # source study: "balanced cell types and cell numbers"
RUN_OF = {"28126_D84": "SRR23933209", "28126_D154": "SRR23933208", "19101_D81": "SRR23933211",
          "19101_D137": "SRR23933210", "21792_D89": "SRR25656343", "21792_D145": "SRR25656344"}
CATS = ["Dorsal telencephalic", "Ventral telencephalic", "Forebrain cycling progenitors",
        "Low-UMI neural", "Mixed glial progenitors", "Neurons, region unclear",
        "RELN+ ZIC1+ neurons", "Non-telencephalic (FOXG1-)", "Stressed", "Non-neural"]
COLORS = ["#2F6FB0", "#7FB3E0", "#9C88C9", "#C9C9C9", "#B8A27A", "#8C8C8C",
          "#E6B33C", "#D2652D", "#A23B5A", "#2E8B57"]
REGION = ["FOXG1", "EMX2", "LHX2", "DLX5", "EN2", "GBX2", "LHX1", "TFAP2B", "PAX2", "CA8",
          "TAGLN", "KRT18", "FLT1", "COL1A1", "DCN"]

meta = pd.read_csv(f"{RES}/cell_metadata.tsv.gz", sep="\t", index_col=0)
ann = pd.read_csv(f"{HERE}/annotation.tsv", sep="\t")
meta["category"] = meta["leiden"].map(dict(zip(ann.leiden, ann.category)))
assert meta["category"].notna().all(), "unannotated cluster"

st = meta[meta["qc_strict"]]
counts = pd.crosstab(st["sample"], st["category"]).reindex(index=ORDER, columns=CATS, fill_value=0)
frac = counts.div(counts.sum(axis=1), axis=0)
counts.to_csv(f"{RES}/composition_manual_strict_counts.tsv", sep="\t")
frac.round(4).to_csv(f"{RES}/composition_manual_strict_fraction.tsv", sep="\t")

hi = st[st["n_genes_by_counts"] >= 1000]
frac_hi = pd.crosstab(hi["sample"], hi["category"]).reindex(index=ORDER, columns=CATS, fill_value=0)
n_hi = frac_hi.sum(axis=1)
frac_hi = frac_hi.div(n_hi, axis=0)
frac_hi.round(4).to_csv(f"{RES}/composition_manual_genes1000_fraction.tsv", sep="\t")

# regional marker detection per sample over strict-QC cells (raw counts > 0)
det_rows = {}
for s in ORDER:
    a = sc.read_10x_h5(f"{BASE}/{RUN_OF[s]}/outs/filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()
    a.obs_names = [f"{RUN_OF[s]}_{b}" for b in a.obs_names]
    keep = st.index[st["sample"] == s]
    a = a[keep, [g for g in REGION if g in a.var_names]]
    det_rows[s] = pd.Series(np.asarray((a.X > 0).mean(axis=0)).ravel(), index=a.var_names)
det = pd.DataFrame(det_rows).T.reindex(ORDER).round(3)
det.to_csv(f"{RES}/region_marker_detection_by_sample.tsv", sep="\t")

summ = pd.DataFrame(index=ORDER)
summ["selected_for_isoseq"] = [s in ISOSEQ for s in ORDER]
summ["cells_strict"] = counts.sum(axis=1)
summ["dorsal_telencephalic"] = frac["Dorsal telencephalic"].round(3)
summ["telencephalic_all"] = frac[["Dorsal telencephalic", "Ventral telencephalic",
                                  "Forebrain cycling progenitors"]].sum(axis=1).round(3)
summ["non_telencephalic"] = frac[["Non-telencephalic (FOXG1-)", "RELN+ ZIC1+ neurons"]].sum(axis=1).round(3)
summ["non_neural"] = frac["Non-neural"].round(3)
summ["stressed"] = frac["Stressed"].round(3)
summ["cells_genes1000"] = n_hi
summ["non_neural_genes1000"] = frac_hi["Non-neural"].round(3)
summ["dorsal_telencephalic_genes1000"] = frac_hi["Dorsal telencephalic"].round(3)
summ["FOXG1_detection"] = det["FOXG1"]
summ.to_csv(f"{RES}/summary_manual_by_sample.tsv", sep="\t")
print(summ.to_string())
print()
print(det.to_string())

# --- figure: stacked composition per sample
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "font.size": 7})

fig = plt.figure(figsize=(6.3, 2.6))
ax = fig.add_axes([0.08, 0.2, 0.5, 0.68])
x = np.arange(len(ORDER))
bottom = np.zeros(len(ORDER))
for c, col in zip(CATS, COLORS):
    v = frac[c].to_numpy()
    ax.bar(x, v, bottom=bottom, color=col, width=0.72, edgecolor="white", linewidth=0.3, label=c)
    bottom += v
labels = [f"{s.replace('_', ' ')}\n(n={counts.loc[s].sum():,})" for s in ORDER]
ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=6)
ax.set_ylabel("Fraction of cells")
ax.set_ylim(0, 1)
ax.set_xlim(-0.6, len(ORDER) - 0.4)
ax.spines[["top", "right"]].set_visible(False)
ax.plot([-0.4, 2.4], [1.04, 1.04], color="black", lw=0.6, clip_on=False)
ax.text(1.0, 1.06, "Selected for Iso-Seq", ha="center", va="bottom", fontsize=6.5)
ax.plot([2.6, 5.4], [1.04, 1.04], color="black", lw=0.6, clip_on=False)
ax.text(4.0, 1.06, "Not selected", ha="center", va="bottom", fontsize=6.5)
handles, labs = ax.get_legend_handles_labels()
fig.legend(handles[::-1], labs[::-1], loc="center left", bbox_to_anchor=(0.6, 0.54), frameon=False,
           fontsize=6.5, handlelength=1.2)
figprov.save_figure(fig, f"{FIG}/yang2023_composition_by_sample",
                    inputs=[f"{RES}/cell_metadata.tsv.gz", f"{HERE}/annotation.tsv"],
                    script=__file__,
                    note="Yang 2023 (PRJNA947248) cerebral organoid scRNA-seq, 6 runs, strict QC; manual cluster categories")
print("DONE")
