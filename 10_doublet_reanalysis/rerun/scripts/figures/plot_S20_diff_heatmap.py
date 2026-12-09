"""Supplementary Figure S20 (author decision 2026-10-14: differential heatmaps replace the circle plots).

Six panels, one file each, identical canvas and axes rectangle: A-C interaction count, D-F interaction weight, for
mdx23 - WT (A, D), mdx52 - WT (B, E) and mdx52 - mdx23 (C, F). Rows are sending and columns receiving cell types,
ordered as excitatory projection neurons, interneurons, glia and vascular cells; the PN_L6_Htr2c receiver column is
outlined. One color scale per measure, shared by its three panels, drawn as two separate files (cbar_count, cbar_weight)
for the unlabeled column of the composite. Inputs: the 20 x 20 matrices exported from the CellChat objects of this run
(data/matrices/net_<genotype>_<count|weight>.csv; rows senders, columns receivers).
    python3 plot_S20_diff_heatmap.py            # writes figures/S20/S20_<A..F>.pdf/.png and S20_cbar_<count|weight>.pdf/.png
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-07_cellchat_rerun/plot_S20_diff_heatmap.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
plt.rcParams.update({"pdf.fonttype": 42})
HERE = os.path.dirname(os.path.abspath(__file__))
M, OUT = DR.mirror("2026-09-07_cellchat_rerun/data/matrices"), drfig.PANELS
ORDER = ["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_IT", "PN_L6_Htr2c", "PN_L6_CT", "IN_Pvalb", "IN_Sst", "IN_Vip", "IN_Lamp5", "IN_Cck",
         "Astrocyte", "ODC", "OPC", "Microglia", "Endothelial", "Pericyte", "Fibroblast", "Meningeal", "Ependymal"]
CON = [("mdx23", "WT"), ("mdx52", "WT"), ("mdx52", "mdx23")]
PANELS = [("A", "count", 0), ("B", "count", 1), ("C", "count", 2), ("D", "weight", 0), ("E", "weight", 1), ("F", "weight", 2)]
# Geometry (mm), matched to Manuscript/Figures/composite_nc_trial_v4/FigureS17.yaml: 180 mm, cols 10, gutter 2, one group
# per row with A/D at 4 units and the others at 3, children 1 mm apart, colour bar 9 mm on the right. Children widths:
# inner = 180 - (9 + 2) - 2 x 1 = 167 mm; 3 units = 50.1 mm, 4 units = 66.8 mm. Every heatmap is the same square; the
# left panels carry the sender names in their extra unit and the bottom panels the receiver names below.
INNER = 180.0 - (9.0 + 2.0) - 2 * 1.0
W3, W4 = INNER * 3 / 10, INNER * 4 / 10
H = W3 - 2.0                      # heatmap side
TOP, BOT_LAB = 5.0, 17.5          # title band; receiver-name band of the bottom row
def canvas(lab):
    left = 1.0 + (W4 - W3 if lab in "AD" else 0.0)
    w = W4 if lab in "AD" else W3
    bottom = BOT_LAB if lab in "DEF" else 1.0
    h = TOP + H + bottom
    return w, h, [left / w, bottom / h, H / w, H / h]


def mat(g, k):
    p = f"{M}/net_{g}_{k}.csv"
    d = pd.read_csv(p, index_col=0)
    assert sorted(d.index) == sorted(ORDER) and sorted(d.columns) == sorted(ORDER)
    return d.loc[ORDER, ORDER].values.astype(float), p


VMAX = {}
for k in ("count", "weight"):
    VMAX[k] = max(np.abs(mat(a, k)[0] - mat(b, k)[0]).max() for a, b in CON)
print("shared scales:", VMAX)

for lab, k, c in PANELS:
    a, b = CON[c]
    (xa, pa), (xb, pb) = mat(a, k), mat(b, k)
    x = xa - xb
    w, h, rect = canvas(lab)
    fig = plt.figure(figsize=(w / 25.4, h / 25.4))
    ax = fig.add_axes(rect)
    ax.pcolormesh(np.arange(21) - 0.5, np.arange(21) - 0.5, x, cmap="RdBu_r", vmin=-VMAX[k], vmax=VMAX[k], shading="flat", edgecolors="face", linewidth=0, rasterized=False)
    ax.set_xlim(-0.5, 19.5); ax.set_ylim(19.5, -0.5); ax.set_aspect("equal")
    ax.set_xticks(range(20)); ax.set_yticks(range(20))
    ax.set_xticklabels(ORDER if lab in "DEF" else [], rotation=90, fontsize=6)
    ax.set_yticklabels(ORDER if lab in "AD" else [], fontsize=6)
    for tl in ax.get_xticklabels() + ax.get_yticklabels():
        if tl.get_text() == "PN_L6_Htr2c":
            tl.set_fontweight("bold")
    ax.tick_params(length=1.5, width=0.4, pad=1)
    for s in ax.spines.values():
        s.set_linewidth(0.4)
    i = ORDER.index("PN_L6_Htr2c")
    ax.add_patch(plt.Rectangle((i - 0.5, -0.5), 1, 20, fill=False, lw=0.7, ec="k"))
    ax.set_title(f"{a} \u2212 {b}, interaction {k}", fontsize=6.5, pad=3)
    if lab in "AD":
        ax.set_ylabel("Sender", fontsize=6, labelpad=1)
    if lab in "DEF":
        ax.set_xlabel("Receiver", fontsize=6, labelpad=1)
    figprov.save_figure(fig, drfig.panel(f"v4_s17_{lab}"), inputs=[pa, pb], script=__file__,
                        note=f"R17 {DR.VARIANT} mirror. Supplementary build key S17{lab}: {a} minus {b}, interaction {k}; shared scale \u00b1{VMAX[k]:g}",
                        extra={"panel": lab, "measure": k, "contrast": f"{a}-{b}", "canvas_mm": [round(w, 2), round(h, 2)], "heatmap_mm": round(H, 2),
                               "colorbar": {"cmap": "RdBu_r", "vmin": -float(VMAX[k]), "vmax": float(VMAX[k]), "units": f"difference in interaction {k}"}},
                        savefig_kwargs={"bbox_inches": None})
    plt.close(fig)

for k, row_lab in (("count", "B"), ("weight", "E")):
    _, h, rect = canvas(row_lab)
    fig = plt.figure(figsize=(9.0 / 25.4, h / 25.4))
    cax = fig.add_axes([0.02, rect[1], 0.18, rect[3]])   # same height and position as the heatmaps of the row; R23 (RV-50): x 0.06 -> 0.02
    cb = fig.colorbar(ScalarMappable(norm=Normalize(-VMAX[k], VMAX[k]), cmap="RdBu_r"), cax=cax)
    cb.ax.tick_params(labelsize=6, length=1.5, width=0.4, pad=1.5); cb.outline.set_linewidth(0.4)   # R23 (RV-50): tick-label pad 3.5 -> 1.5 pt
    cb.solids.set_rasterized(False); cb.solids.set_edgecolor("face")
    cb.set_label(f"\u0394 {k}", fontsize=6, labelpad=0.5)   # R23 (RV-50): "\u0394 count" ended 2.4 pt past the 9 mm page
    figprov.save_figure(fig, drfig.panel(f"v4_s17_cbar_{k}"), inputs=[mat(a, k)[1] for a, _ in CON] + [mat("WT", k)[1]], script=__file__,
                        note=f"R17 {DR.VARIANT} mirror. Supplementary build key S17 color scale, interaction {k} (\u00b1{VMAX[k]:g})",
                        extra={"colorbar": {"cmap": "RdBu_r", "vmin": -float(VMAX[k]), "vmax": float(VMAX[k]), "units": f"difference in interaction {k}"}},
                        savefig_kwargs={"bbox_inches": None})
    plt.close(fig)
print("vmax", VMAX)
