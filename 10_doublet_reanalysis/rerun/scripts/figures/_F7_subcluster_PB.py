#!/usr/bin/env python3
"""Figure 7 (2026-09-03 restructure): the four PN_L6_Htr2c subclusters re-derived on ncnp-trx40
(identical sizes to the original sc0-sc3), their subclass identity from reference markers, and the
PB Down-31 module by genotype and subcluster.
 A: fraction of cells expressing subclass markers (NP: Tshz2/Cpne7/Etv1; IT: Rorb/Satb2; ET/PT: Fezf2/Bcl11b/Crym; CT: Syt6/Foxp2) and Htr2c
 B: PB Down-31 module by genotype in each subcluster (cell-level means, WT = 1)
 C: the two genotype steps (WT - mdx23 and mdx23 - mdx52) per subcluster
Data: Analysis/2026-09-03_full_reaudit/K_pb_modules/data/{PN_L6_Htr2c_extra_genes.csv, PN_L6_Htr2c_subclusters_markers_modules.csv}
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F7_subcluster_PB.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"]); K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data")
OUT = None   # R17: --out is required (panel folder only)
ex = pd.read_csv(f"{K}/PN_L6_Htr2c_extra_genes.csv"); pm = pd.read_csv(f"{K}/PN_L6_Htr2c_subclusters_markers_modules.csv")
REFCSV = DR.mirror("2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv")   # the same markers scored over the 20 cell types
REF = pd.read_csv(REFCSV).set_index("cell_type"); REFROWS = ["PN_L6_CT"]
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out")
ap.add_argument("--no-ref-rows", action="store_true", help="omit the PN_L6_CT reference row (revision round 5, 2026-10-05)")
ap.add_argument("--only", choices=["a", "b", "c"], help="save only this panel, to --out exactly (no suffix)")
A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
PBD = DS.mod("PB_Down31")
if A_.no_ref_rows: REFROWS = []
FS = tuple(A_.figsize) if A_.figsize else (12.2, 3.6)
figprov.apply_arial()
sys.path.insert(0, f"{ROOT}/Manuscript/Figures/figures_for_final"); from _pfmt import arial_mathtext; arial_mathtext()
plt.rcParams["mathtext.sf"] = "Arial:italic"   # R23 (RV-51): \mathsf = italic Arial with italic digits (\mathit sets digits upright)
# FS is the width of the whole three-panel row; each panel gets a cell, and the
# two gutters between them are not part of any panel.
PS = ((FS[0] - 2 * (3.0 / 25.4)) / 3.0, FS[1]) if A_.figsize else cell(1, 1)
figs = [plt.subplots(figsize=PS, constrained_layout=True) for _ in range(3)]
axes = [f[1] for f in figs]
# ---- A ----
GENES = [("Htr2c", "Htr2c"), ("Tshz2", "NP"), ("Cpne7", "NP"), ("Etv1", "NP"), ("Rorb", "IT"), ("Satb2", "IT"), ("Fezf2", "ET/PT"), ("Bcl11b", "ET/PT"), ("Crym", "ET/PT"), ("Syt6", "CT"), ("Foxp2", "CT")]
SUB = sorted(ex.subcluster.unique()); M = np.array([[(ex.loc[ex.subcluster == s, g] > 0).mean() for g, _ in GENES] for s in SUB])
MA = np.vstack([M] + ([np.array([[REF.loc[r, g] for g, _ in GENES] for r in REFROWS])] if REFROWS else []))   # reference cluster(s) below the sub-clusters
ROWLAB = [f"sc{s}\n(n={int((ex.subcluster == s).sum()):,})" for s in SUB] + [f"{r}\n(n={int(REF.loc[r, 'n_cells']):,})" for r in REFROWS]   # the legend says the row is the reference; the long label squeezed the columns (2026-09-25)
ax = axes[0]; im = ax.pcolormesh(np.arange(len(GENES)+1)-0.5, np.arange(len(ROWLAB)+1)-0.5, MA, cmap="viridis", vmin=0, vmax=1, edgecolors="none"); ax.invert_yaxis()
if REFROWS: ax.axhline(len(SUB) - 0.5, color="white", lw=1.5)
ax.set_xticks(range(len(GENES))); ax.set_xticklabels([(rf"$\mathsf{{{g}}}$" if g == c else rf"$\mathsf{{{g}}}$ ({c})") for g, c in GENES], rotation=90, fontsize=6)   # R23 (RV-51): gene symbols in italics; the Htr2c column carries no class
ax.set_yticks(range(len(ROWLAB))); ax.set_yticklabels(ROWLAB, fontsize=6); ax.tick_params(axis="y", length=0, pad=3)   # R24 (R-L2-39): no y tick mark against the first column
for i in range(len(ROWLAB)):
    for j in range(len(GENES)):
        ax.text(j, i, f"{100*MA[i, j]:.0f}", ha="center", va="center", fontsize=5, color="white" if MA[i, j] < 0.55 else "black")   # R24 (R-L2-39): 6 to 5 pt (5.2 pt placed); two-digit values cleared the cell edges only at 5 pt
cb = figs[0][0].colorbar(im, ax=ax, fraction=0.05, pad=0.02, shrink=0.8); cb.set_label("% positive", fontsize=6); cb.ax.tick_params(labelsize=6)
cb.set_ticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); cb.set_ticklabels(["0", "20", "40", "60", "80", "100"])   # R23 (RV-55): the bar in percent, as the tiles; same colour mapping (vmin 0, vmax 1)
ax.set_title("Markers by sub-cluster", fontsize=7, loc="left")   # the longer title ran past the panel edge
# ---- B ----
ax = axes[1]; COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}; w = 0.26; x = np.arange(len(SUB))
mean = pm.groupby(["subcluster", "Condition"])[PBD].mean().unstack(); norm = mean.div(mean["WT"], axis=0)
for i, c in enumerate(["WT", "mdx23", "mdx52"]):
    ax.bar(x + (i - 1) * w, norm.loc[SUB, c], width=w, color=COL[c], edgecolor="black", linewidth=0.35, label=c)
# one point per contributing animal: the animal mean over its nuclei in the sub-cluster, in the same pooled-WT units
pa = pm.groupby(["subcluster", "Condition", "Sample"])[PBD].mean().reset_index()
pa["norm"] = pa[PBD] / pa.subcluster.map(mean["WT"])
for i, c in enumerate(["WT", "mdx23", "mdx52"]):
    q = pa[pa.Condition == c]; xs = q.subcluster.map({s: k for k, s in enumerate(SUB)}).values + (i - 1) * w
    ax.scatter(xs + np.random.default_rng(3).uniform(-0.07, 0.07, len(xs)), q.norm, s=6, color="black", edgecolor="none", zorder=3)
ax.set_xticks(x); ax.set_xticklabels([f"sc{s}" for s in SUB], fontsize=6.5); ax.set_ylabel("PB Down-31 module (WT = 1)", fontsize=6.5); ax.tick_params(labelsize=6.5)
ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, handlelength=1, columnspacing=0.8)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("PB Down-31 module by genotype", fontsize=7, loc="left")
# ---- C ----
ax = axes[2]; w2 = 0.36
v427 = (norm["WT"] - norm["mdx23"]).loc[SUB].values; v140 = (norm["mdx23"] - norm["mdx52"]).loc[SUB].values
# the same steps with animals weighted equally before normalization to WT (Supplementary Note 3)
eqraw = pa.groupby(["subcluster", "Condition"])[PBD].mean().unstack(); eqn = eqraw.div(eqraw["WT"], axis=0)
e427 = (eqn["WT"] - eqn["mdx23"]).loc[SUB].values; e140 = (eqn["mdx23"] - eqn["mdx52"]).loc[SUB].values
ax.bar(x - w2 / 2, v427, width=w2, color="white", edgecolor="#7f8c8d", hatch="////", linewidth=0.35, label="WT − mdx23 (Dp427-only step)")   # r4 PD-r4-395: terms.md name
ax.bar(x + w2 / 2, v140, width=w2, color="#c0392b", edgecolor="black", linewidth=0.35, label="mdx23 − mdx52 (Dp140-loss step)")
ax.scatter(x - w2 / 2, e427, marker="D", s=11, color="white", edgecolor="black", lw=0.6, zorder=4)
ax.scatter(x + w2 / 2, e140, marker="D", s=11, color="white", edgecolor="black", lw=0.6, zorder=4, label="animals weighted equally")
# r4 PD-r4-394: animal-level spread on the equal-weight diamonds, the range over the leave-one-animal-out
# recomputations (an animal is not dropped when it is the only one of its genotype in the sub-cluster)
def _loo(s):
    q0 = pa[pa.subcluster == s]; r_ = []
    for a_ in q0.Sample.unique():
        e_ = q0[q0.Sample != a_].groupby("Condition")[PBD].mean()
        if len(e_) < 3: continue
        r_.append(((e_["WT"] - e_["mdx23"]) / e_["WT"], (e_["mdx23"] - e_["mdx52"]) / e_["WT"]))
    r_ = np.array(r_); return r_.min(0), r_.max(0)
LO, HI = map(np.array, zip(*[_loo(s) for s in SUB]))
for k_, (xo, ev) in enumerate([(x - w2 / 2, e427), (x + w2 / 2, e140)]):
    ax.errorbar(xo, ev, yerr=[np.clip(ev - LO[:, k_], 0, None), np.clip(HI[:, k_] - ev, 0, None)], fmt="none",
                ecolor="black", elinewidth=0.6, capsize=1.5, capthick=0.6, zorder=3)
ax.axhline(0, color="black", lw=0.6)
# r4 PD-r4-393: the range covers every bar, diamond and whisker (the sc2 Dp427-only diamond, -0.09, was below it)
_ymin = min(0, v427.min(), v140.min(), e427.min(), e140.min(), LO.min()); _ymax = max(v427.max(), v140.max(), e427.max(), e140.max(), HI.max())
ax.set_ylim(_ymin - 0.06 * (_ymax - _ymin), _ymax + 0.08 * (_ymax - _ymin))
ax.set_xticks(x); ax.set_xticklabels([f"sc{s}" for s in SUB], fontsize=6.5); ax.set_ylabel("change in module (WT = 1 units)", fontsize=6.5); ax.tick_params(labelsize=6.5)
ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, handlelength=1)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("Genotype steps per sub-cluster", fontsize=7, loc="left")
for (f_, _), suf in zip(figs, ["a", "b", "c"]):
    if A_.only and suf != A_.only: continue
    figprov.save_figure(f_, (A_.out or OUT) if A_.only else (A_.out or OUT) + suf, savefig_kwargs={"bbox_inches": None, "dpi": 600}, inputs=[f"{K}/PN_L6_Htr2c_extra_genes.csv", f"{K}/PN_L6_Htr2c_subclusters_markers_modules.csv", REFCSV], script=__file__,
                    note=f"R17 {DR.VARIANT} mirror. {'Figure 3B (round 5, 2026-10-05): sub-cluster markers without the reference row' if A_.no_ref_rows else f'Figure 4{suf.upper()}: sub-cluster identity by reference markers with PN_L6_CT as reference row'}, PB Down-31 module by genotype with per-animal points, genotype steps with equal-weight diamonds; figsize={PS}")
print("marker fractions:\n", pd.DataFrame(M, index=[f"sc{s}" for s in SUB], columns=[g for g, _ in GENES]).round(2).to_string())
print("steps DP427:", dict(zip([f"sc{s}" for s in SUB], v427.round(3))), "\nsteps DP140:", dict(zip([f"sc{s}" for s in SUB], v140.round(3))))
print("norm:\n", norm.loc[SUB].round(3).to_string())
print("equal-weight steps DP427:", dict(zip([f"sc{s}" for s in SUB], e427.round(3))), "\nequal-weight steps DP140:", dict(zip([f"sc{s}" for s in SUB], e140.round(3))))
print("equal-weight Dp140-loss steps (PB Down):", [round(float(v), 2) for v in e140])   # R17: the old assert [0.38, 0.27, 0.45, 0.28] is of the old data
