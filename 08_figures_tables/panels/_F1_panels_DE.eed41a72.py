#!/usr/bin/env python
"""Fig1 panels D (HTR2C x DP140 co-expression heatmap) and E (HTR2C+ enrichment bar).

Data: Analysis/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv
Isoform membership comes from the per-isoform barcode lists, not the metadata table, per
Manuscript/Doc/DATA_CONTRACT.md C1. DP140+ = 191 cells.
 D: DP140+ detection rate (%) within HTR2C+ vs HTR2C- cells, across excitatory subtypes.
 E: HTR2C+ fraction among DP140+ cells vs the whole-dataset background.
"""
import os  # code release: paths read from the environment (EDITS.md)
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext
import matplotlib as _mpl; _mpl.rcParams["mathtext.sf"] = "Arial:italic"   # R24 (R-L2-42): \mathsf = italic Arial with italic digits (\mathit sets the 2 of HTR2C upright), as R23 did for Fig. 3c
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import argparse as _argparse
_ap = _argparse.ArgumentParser(); _ap.add_argument("--panel", default="both", choices=["D", "E", "both"]); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args()
import sys as _fp_s, os as _fp_o; _fp_s.path.insert(0, _fp_o.path.expanduser("~/bin")); import figprov

matplotlib.rcParams.update({
    "font.family": "Arial", "font.size": 8, "savefig.dpi": 300,
    "savefig.bbox": None, "pdf.fonttype": 42,
})

RI = (os.environ["DMD_ROOT"] + "/Analysis/2026-06-12_server_analysis/fctx_results")
OUT = (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final/Fig01")
df = pd.read_csv(f"{RI}/01_FCtx1_HTR2C_DP140_celltype_frozen.csv")

# ---- Panel D: DP140+ rate within HTR2C+ vs HTR2C-, excitatory subtypes ----
ex = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
rows = []
for ct in ex:
    r = df[df["celltype"] == ct].iloc[0]
    n_pos = r["n_HTR2C_pos"]; n_neg = r["n_total"] - r["n_HTR2C_pos"]
    rate_pos = 100 * r["n_DP140_HTR2C_pos"] / n_pos if n_pos else 0
    rate_neg = 100 * r["n_DP140_HTR2C_neg"] / n_neg if n_neg else 0
    rows.append([rate_pos, rate_neg])
M = np.array(rows)                       # subtypes x [HTR2C+, HTR2C-]
fig, ax = plt.subplots(figsize=(tuple(_A.figsize) if (_A.figsize and _A.panel == "D") else cell(1, 1)), constrained_layout=True)
im = ax.imshow(M, cmap="Reds", aspect="auto", vmin=0, vmax=max(20, M.max()))
ax.set_xticks([0, 1]); ax.set_xticklabels([r"$\mathsf{HTR2C}$+", r"$\mathsf{HTR2C}$−"])   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
ax.set_yticks(range(len(ex))); ax.set_yticklabels([{"Ex_Neuron_L23": "L2/3", "Ex_Neuron_L4": "L4", "Ex_Neuron_L56": "L5/6"}[e] for e in ex])
for i in range(len(ex)):
    for j in range(2):
        ax.text(j, i, f"{M[i, j]:.1f}%", ha="center", va="center",
                color="white" if M[i, j] > M.max() * 0.55 else "black", fontsize=6.5)
ax.set_title("Dp140+ rate by $\\mathsf{HTR2C}$ status\n(excitatory subtypes)", fontsize=7); ax.tick_params(labelsize=6.5)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.set_label("Dp140+ rate (%)", fontsize=6.5); cb.ax.tick_params(labelsize=6)
if _A.panel in ("D", "both"): figprov.save_figure(fig, (_A.out if _A.panel == "D" and _A.out else f"{OUT}/fig1d_htr2c_dp140_coexpr"), inputs=[f"{RI}/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note="Figure S5B DP140+ rate by HTR2C status in the three excitatory layer classes (FCtx1)")
plt.close(fig)
print("wrote fig1d_htr2c_dp140_coexpr")

# ---- Panel E: HTR2C and DP140, unstratified and stratified by cell type ----
# The whole-dataset enrichment is a property of cell-type composition: HTR2C marks 43.5% of
# Ex_Neuron_L56, the class with the highest DP140 rate. Cochran-Mantel-Haenszel across cell types
# and the within-L5/6 Fisher test are shown next to the unstratified odds ratios.
# Re-audit 2026-09-03 (Analysis/2026-09-03_full_reaudit/A_htr2c_stratified).
import numpy as np
from scipy.stats import fisher_exact, hypergeom as _hg
from statsmodels.stats.contingency_tables import StratifiedTable, Table2x2

def t22(sub):
    a = int(sub["n_DP140_HTR2C_pos"].sum()); b = int(sub["n_HTR2C_pos"].sum()) - a
    c = int(sub["n_DP140"].sum()) - a; d = int(sub["n_total"].sum()) - a - b - c
    return np.array([[a, b], [c, d]])
def or_ci(tab):
    tt = Table2x2(tab); lo, hi = tt.oddsratio_confint(); return tt.oddsratio, lo, hi
rows = []
T_all = t22(df); o, lo, hi = or_ci(T_all)
n_dp140 = int(df["n_DP140"].sum()); n_dp140_htr2c = int(df["n_DP140_HTR2C_pos"].sum())
n_htr2c = int(df["n_HTR2C_pos"].sum()); n_all = int(df["n_total"].sum())
pval = _hg.sf(n_dp140_htr2c - 1, n_all, n_htr2c, n_dp140)
frac_in_dp140 = 100 * n_dp140_htr2c / n_dp140; bg = 100 * n_htr2c / n_all; fold = frac_in_dp140 / bg
rows.append(("all nuclei, unstratified\n(hypergeometric " + pfmt(pval) + ")", o, lo, hi))   # the axis is the odds ratio; the %.2f-fold share is reported in the legend text
strata = [t22(df[df["celltype"] == ct]) for ct in df["celltype"] if (df.loc[df["celltype"] == ct, "n_HTR2C_pos"].iloc[0] > 0 and df.loc[df["celltype"] == ct, "n_DP140"].iloc[0] > 0)]
st = StratifiedTable(strata); lo, hi = st.oddsratio_pooled_confint()
rows.append(("all nuclei, stratified by cell type\n(CMH over %d types, p=%.2f)" % (len(strata), st.test_null_odds().pvalue), st.oddsratio_pooled, lo, hi))
exc = df[df["celltype"].isin(ex)]
o, lo, hi = or_ci(t22(exc)); pf = fisher_exact(t22(exc))[1]
rows.append(("excitatory neurons, unstratified\n(Fisher p=%.3f)" % pf, o, lo, hi))
st_e = StratifiedTable([t22(df[df["celltype"] == ct]) for ct in ex]); lo, hi = st_e.oddsratio_pooled_confint()
rows.append(("excitatory neurons, stratified by layer\n(CMH p=%.2f)" % st_e.test_null_odds().pvalue, st_e.oddsratio_pooled, lo, hi))
T56 = t22(df[df["celltype"] == "Ex_Neuron_L56"]); o, lo, hi = or_ci(T56); pf = fisher_exact(T56)[1]
rows.append(("Ex_Neuron_L56 only\n(%d/%d vs %d/%d, Fisher p=%.2f)" % (T56[0,0], T56[0].sum(), T56[1,0], T56[1].sum(), pf), o, lo, hi))

fig, ax = plt.subplots(figsize=(tuple(_A.figsize) if (_A.figsize and _A.panel == "E") else cell(2, 1)), constrained_layout=True)
y = np.arange(len(rows))[::-1]
for yi, (lab, o, lo, hi) in zip(y, rows):
    col = "#c0392b" if "unstratified" in lab else "#2c3e50"
    ax.errorbar([o], [yi], xerr=[[o - lo], [hi - o]], fmt="o", color=col, ms=4.5, capsize=3, lw=1)
ax.axvline(1, color="#888888", lw=0.8, ls="--")
ax.set_xscale("log"); ax.set_xlim(0.3, 8)
ax.set_xticks([0.5, 1, 2, 4, 8]); ax.set_xticklabels(["0.5", "1", "2", "4", "8"])
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=6.5); ax.tick_params(axis="x", labelsize=6.5)
ax.set_xlabel(r"odds ratio, Dp140+ given $\mathsf{HTR2C}$+ (95% CI)", fontsize=7)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
ax.set_title(r"Odds of Dp140 detection given $\mathsf{HTR2C}$, unstratified and stratified", fontsize=7)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
for sp in ["top", "right"]:
    ax.spines[sp].set_visible(False)
if _A.panel in ("E", "both"): figprov.save_figure(fig, (_A.out if _A.panel == "E" and _A.out else f"{OUT}/fig1e_htr2c_enrichment"), inputs=[f"{RI}/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"], script=__file__, savefig_kwargs={"bbox_inches": None}, note="Figure S5C odds of DP140 detection given HTR2C, unstratified and stratified (FCtx1)")
plt.close(fig)
for lab, o, lo, hi in rows:
    print("  Panel E: %-60s OR=%.2f [%.2f, %.2f]" % (lab.replace(chr(10), " "), o, lo, hi))
print(f"wrote fig1e_htr2c_enrichment  (whole-dataset {fold:.2f}-fold, p={pval:.2e})")
