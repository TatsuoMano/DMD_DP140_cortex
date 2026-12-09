"""HTR2C / Htr2c detection by cortical neuron subclass in three Allen atlases (figure + summary table).

2026-09-07: inhibitory subclasses added. The figure previously showed excitatory subclasses only, while
the same aggregated tables carry VIP interneurons at 35.2% (human MTG) and 52.6% (mouse isocortex), which
is higher than every excitatory subclass except the near-projecting one. Showing only the excitatory half
supported a stronger claim of HTR2C specificity than the data behind the panel do, so both halves are now
drawn, with inhibitory subclasses in grey.

Inputs: aggregated/*.csv produced on home-linux by server_scripts/aggregate_htr2c.py from
SEA-AD MTG (whole taxonomy h5ad, 89 donors), Allen Whole Human Brain (Siletti 2023, 10Xv3,
neocortical dissections, 4 donors) and Allen Whole Mouse Brain (Yao 2023, 10Xv2+v3 isocortex).
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); A = f"{HERE}/aggregated"
figprov.apply_arial()

sea = pd.read_csv(f"{A}/SEAAD_by_subclass_donor.csv"); sea = sea[sea.n_cells >= 20]
ORDER_H = ["L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6 IT Car3", "L5 ET", "L5/6 NP", "L6 CT", "L6b"]
INH_H = ["Vip", "Sncg", "Pax6", "Sst", "Pvalb", "Lamp5"]
g = sea[sea.Subclass.isin(ORDER_H)].groupby("Subclass").HTR2C_pct_pos.agg(["mean", "std", "size"]).reindex(ORDER_H)
whb = pd.read_csv(f"{A}/WHB_neocortex_by_supercluster.csv").set_index("supercluster")
ORDER_W = ["Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b"]
LAB_W = ["Upper IT", "Deep IT", "Deep NP", "CT / 6b"]
INH_W = ["CGE interneuron", "MGE interneuron"]; LABI_W = ["CGE IN", "MGE IN"]
wmb = pd.read_csv(f"{A}/WMB_isocortex_by_subclass.csv").set_index("subclass")
ORDER_M = ["007 L2/3 IT CTX Glut", "006 L4/5 IT CTX Glut", "005 L5 IT CTX Glut", "004 L6 IT CTX Glut", "001 CLA-EPd-CTX Car3 Glut", "022 L5 ET CTX Glut", "032 L5 NP CTX Glut", "030 L6 CT CTX Glut", "029 L6b CTX Glut"]
LAB_M = ["L2/3 IT", "L4/5 IT", "L5 IT", "L6 IT", "Car3", "L5 ET", "L5 NP", "L6 CT", "L6b"]
INH_M = ["046 Vip Gaba", "047 Sncg Gaba", "049 Lamp5 Gaba", "052 Pvalb Gaba", "053 Sst Gaba"]
LABI_M = ["Vip", "Sncg", "Lamp5", "Pvalb", "Sst"]

ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out", default=f"{HERE}/figures/htr2c_by_subclass_allen"); A_ = ap.parse_args()
FS = tuple(A_.figsize)
INH_COL = "#bdc3c7"
EXC_COL = "#5b8ec4"   # one excitatory colour in the three atlases, a tint of the Figure 1A excitatory blue light enough for the donor points (r4 PD-r4-409)
fig, axes = plt.subplots(1, 3, figsize=FS, gridspec_kw=dict(width_ratios=[15, 6, 14]), constrained_layout=True)   # Figure S12, 3x1 cell
def bars(ax, labels, vals, err, color, title, n, n_exc=None):
    # excitatory subclasses in the atlas colour, inhibitory in grey, separated by a gap
    cols = [color] * len(labels) if n_exc is None else [color] * n_exc + [INH_COL] * (len(labels) - n_exc)
    x = np.arange(len(labels), dtype=float)
    if n_exc is not None: x[n_exc:] += 0.8
    ax.bar(x, vals, yerr=err, color=cols, edgecolor="none", capsize=2, error_kw=dict(lw=.8))
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6)
    if n_exc is not None: ax.axvline(n_exc - 0.1, color="#cccccc", lw=0.6)
    ax.set_ylim(0, 112); ax.set_ylabel("% cells HTR2C+", fontsize=6.5); ax.set_title(title, fontsize=7); ax.tick_params(labelsize=6)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for xi, v in zip(x, vals): ax.text(xi, v + 3, f"{v:.0f}", ha="center", fontsize=6)
gi = sea[sea.Subclass.isin(INH_H)].groupby("Subclass").HTR2C_pct_pos.agg(["mean", "std", "size"]).reindex(INH_H)
bars(axes[0], ORDER_H + INH_H, np.r_[g["mean"].values, gi["mean"].values], np.r_[g["std"].values, gi["std"].values],
     EXC_COL, "Human MTG (SEA-AD), mean ± SD across donors", None, n_exc=len(ORDER_H))
_xh = np.arange(len(ORDER_H + INH_H), dtype=float); _xh[len(ORDER_H):] += 0.8   # one point per donor behind each SEA-AD bar
for _i, _sc in enumerate(ORDER_H + INH_H):
    _v = sea.loc[sea.Subclass == _sc, "HTR2C_pct_pos"].values
    axes[0].scatter(_xh[_i] + np.random.default_rng(11).uniform(-0.28, 0.28, len(_v)), _v, s=1.5, color="black", alpha=0.35, edgecolor="none", zorder=3)
for _t, _mm, _ss in zip(axes[0].texts, np.r_[g["mean"].values, gi["mean"].values], np.r_[g["std"].values, gi["std"].values]):
    _t.set_y(_mm + _ss + 2)   # value labels above the SD whisker: at mean + 3 the whisker ran through them (r4 N39, 2026-09-27)
bars(axes[1], LAB_W + LABI_W, np.r_[whb.loc[ORDER_W, "HTR2C_pct_pos"].values, whb.loc[INH_W, "HTR2C_pct_pos"].values],
     None, EXC_COL, "Human neocortex (Allen WHB), 4 donors", None, n_exc=len(ORDER_W))
bars(axes[2], LAB_M + LABI_M, np.r_[wmb.loc[ORDER_M, "Htr2c_pct_pos"].values, wmb.loc[INH_M, "Htr2c_pct_pos"].values],
     None, EXC_COL, "Mouse isocortex (Allen WMB), Htr2c", None, n_exc=len(ORDER_M))
# r4 PD-r4-410: one point per donor on the whole-human-brain bars (per-donor table from the same aggregation);
# the whole-mouse-brain table is aggregated over animals and has no per-animal values
whbd = pd.read_csv(f"{A}/WHB_neocortex_by_supercluster_donor.csv"); whbd = whbd[whbd.n_cells >= 20]
_xw = np.arange(len(ORDER_W + INH_W), dtype=float); _xw[len(ORDER_W):] += 0.8
for _i, _sc in enumerate(ORDER_W + INH_W):
    _v = whbd.loc[whbd.supercluster == _sc, "HTR2C_pct_pos"].values
    axes[1].scatter(_xw[_i] + np.linspace(-0.2, 0.2, len(_v)), _v, s=3, color="black", edgecolor="none", zorder=3)
for _t in axes[1].texts:   # value labels above the highest donor point, not on it
    _tx, _ty = _t.get_position(); _k = int(np.argmin(np.abs(_xw - _tx)))
    _v = whbd.loc[whbd.supercluster == (ORDER_W + INH_W)[_k], "HTR2C_pct_pos"].values
    if len(_v): _t.set_y(max(_ty, _v.max() + 3))
# R22 (R-L2-45): the unit of the two human atlases is nuclei (single-nucleus data), of the mouse atlas cells; gene symbols in
# italics (mathtext mapped to Arial through _pfmt.arial_mathtext, so no second font)
import sys as _sy; _sy.path.insert(0, (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final")); from _pfmt import arial_mathtext; arial_mathtext(); plt.rcParams["mathtext.sf"] = "Arial:italic"   # \mathsf = italic Arial with italic digits (\mathit sets digits upright)
for _ax, _lab in zip(axes, (r"% nuclei $\mathsf{HTR2C}$+", r"% nuclei $\mathsf{HTR2C}$+", r"% cells $\mathsf{Htr2c}$+")): _ax.set_ylabel(_lab, fontsize=6.5); _ax.yaxis.label.set_math_fontfamily("custom")   # the label object predates arial_mathtext()
import matplotlib.patches as mp
axes[2].legend(handles=[mp.Patch(color=EXC_COL, label="excitatory"), mp.Patch(color=INH_COL, label="inhibitory")],
               loc="upper right", frameon=False, fontsize=6, handlelength=1.0)
figprov.save_figure(fig, A_.out, savefig_kwargs={"bbox_inches": None}, inputs=[f"{A}/SEAAD_by_subclass_donor.csv", f"{A}/WHB_neocortex_by_supercluster.csv", f"{A}/WHB_neocortex_by_supercluster_donor.csv", f"{A}/WMB_isocortex_by_subclass.csv"],
                    script=__file__, note="HTR2C detection by cortical excitatory subclass, SEA-AD / WHB / WMB")
summary = pd.concat([
    pd.DataFrame(dict(dataset="SEA-AD MTG (per-donor mean)", subclass=ORDER_H + INH_H,
                      pct_HTR2C_pos=np.r_[g["mean"].values, gi["mean"].values],
                      sd_across_donors=np.r_[g["std"].values, gi["std"].values],
                      n_donors=np.r_[g["size"].values, gi["size"].values])),
    pd.DataFrame(dict(dataset="Allen WHB neocortex", subclass=ORDER_W + INH_W, pct_HTR2C_pos=whb.loc[ORDER_W + INH_W, "HTR2C_pct_pos"].values, n_cells=whb.loc[ORDER_W + INH_W, "n_cells"].values)),
    pd.DataFrame(dict(dataset="Allen WMB isocortex", subclass=ORDER_M + INH_M, pct_HTR2C_pos=wmb.loc[ORDER_M + INH_M, "Htr2c_pct_pos"].values, n_cells=wmb.loc[ORDER_M + INH_M, "n_cells"].values))])
summary.to_csv(f"{HERE}/htr2c_by_subclass_summary.csv", index=False)
print(summary.round(1).to_string(index=False))
