"""Figure S12A (v4): Pearson correlation of the CW Down-113, CW Up-23 and PB Down-31 module scores with log10 UMI, mitochondrial fraction and the
IEG score over PN_L6_Htr2c nuclei. Replaces the S4 correlation heatmap on its page size and axes rectangle (the counterpart is 4 x 4, this one 3 x 3;
the matrix shows only the module-by-covariate correlations the table holds). Per-cell p values are not drawn."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_s12a_cw_qc_corr.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
t = pd.read_csv(f"{LA}/G3b_cell_correlations.tsv", sep="\t")
SETS = [DS.mod(s) for s in ["CW_Down113", "CW_Up23", "PB_Down31"]]; SL = [f"Down-{NC['cw_down']}", f"Up-{NC['cw_up']}", f"Down-{NC['pb_down']}\n(animal-level)"]
COV = ["log_nCount", "percent.mt", "IEG"]; CL = ["log10 UMI", "mitochondrial\nfraction", "IEG score"]   # R22 (R-L2-74): the legend term
M = np.array([[t[(t.set == s) & (t.covariate == c)].pearson_r.iloc[0] for c in COV] for s in SETS])
n = int(t[(t.set == SETS[0]) & (t.covariate == "log_nCount")].n_cells.iloc[0]); assert n == NC["pn"]
FS = (2.2047, 2.2047); RECT = [0.29149, 0.28611, 0.51965, 0.51965]; CB = [0.82673, 0.37861, 0.0239, 0.33466]
fig, ax = fixed_fig(FS, RECT)
im = ax.imshow(M, cmap="coolwarm", vmin=-1, vmax=1, aspect="equal")
ax.set_xticks(range(3)); ax.set_yticks(range(3)); ax.set_xticklabels(CL, rotation=35, ha="right", fontsize=6.5); ax.set_yticklabels(SL, fontsize=6.5)
for i in range(3):
    for j in range(3): ax.text(j, i, f"{M[i, j]:.2f}".replace("-", "−"), ha="center", va="center", fontsize=6, color="white" if abs(M[i, j]) > 0.6 else "black")
cax = fig.add_axes(CB); cb = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1]); cb.set_label("Pearson r", fontsize=6); cb.ax.tick_params(labelsize=6, length=2); cb.ax.set_yticklabels(["−1", "0", "1"])
ax.set_title(f"Per-nucleus correlations\nPN_L6_Htr2c (n={n:,})", fontsize=7, loc="left")
save(fig, "v4_s12a_cw_qc_corr", [f"{LA}/G3b_cell_correlations.tsv"], __file__, f"R17 {DR.VARIANT} mirror. S12A per-cell module-covariate correlations (n={n:,}); figsize={FS}; axes rect {RECT} from S4 heatmap")
print(pd.DataFrame(M, index=SL, columns=CL).round(3).to_string(), "n", n)
