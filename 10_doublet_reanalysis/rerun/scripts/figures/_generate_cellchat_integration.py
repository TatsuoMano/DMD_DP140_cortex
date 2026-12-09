#!/usr/bin/env python3
"""Fig 5 expansion: CellChat × 136-gene DEG mechanism integration.

Shows that the top DP140-specific LR signals (CADM, Nrxn1-Clstn2, Nrxn3-Lrrtm3)
all converge on receptors that are themselves in the 136-gene DP140-loss DEG set.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_generate_cellchat_integration.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, pathlib
import matplotlib.pyplot as plt
import sys as _fp_s, os as _fp_o; _fp_s.path.insert(0, _fp_o.path.expanduser("~/bin")); import figprov
import argparse
_ap = argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args(); _A.out = drfig.panel(_A.out)
FS = tuple(_A.figsize) if _A.figsize else cell(2, 2)
import matplotlib.patches as mpatches
import numpy as np

plt.rcParams.update({
    "font.family":"Arial","font.size":9,"axes.titlesize":10,
    "axes.labelsize":9,"xtick.labelsize":8,"ytick.labelsize":8,
    "legend.fontsize":8,"axes.spines.top":False,"axes.spines.right":False,
    "savefig.dpi":300,"savefig.bbox":None,"pdf.fonttype":42,
})
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                     "mathtext.sf": "Arial:italic", "mathtext.default": "regular"})   # R24 (R-L2-29): \mathsf = Arial italic (digits italic too), set before any draw

SRC = None
OUT = None   # R17: --out required
COL_MDX23 = "white"; COL_MDX52 = "#34495e"   # genotype contrasts: Dp427 loss hatched grey, Dp427+Dp140 loss slate (r4 PD-r4-391)

DEG_136 = set()
for r in csv.DictReader(open(DR.mirror(DS.F3))):
    if r.get("dp140_effect","") in ("DP140_loss_Down", "DP140_loss_Up"):
        DEG_136.add(r["gene"])

rows = list(csv.DictReader(open(DR.mirror("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"))))

# R22 (R-L2-13, 2026-12-09): CellChat names a multi-subunit ligand or receptor as one upper-case complex
# (GRIN1_GRIN2B, Glu-SLC1A2_GLS), which never equalled a gene symbol of the set, so GRIN1_GRIN2B carried no
# asterisk although Grin2b is among the 125 genes. A ligand or receptor is now in the set when any of its
# subunits is (complex split on "_" and "-", compared case-insensitively).
_DEG_LC = {g.lower() for g in DEG_136}
def in_set(name):
    return any(part.lower() in _DEG_LC for part in name.replace("-", "_").split("_") if part)

def stats_for_pair(ligand, receptor):
    full = []
    for r in rows:
        if r["ligand"]==ligand and r["receptor"]==receptor:
            try:
                d52 = float(r["delta52"]); d23 = float(r["delta23"])
                full.append((d52, d23))
            except (ValueError, TypeError): pass
    if not full: return None
    d52s = [a for a,b in full]; d23s = [b for a,b in full]
    return {
        "n": len(full),
        "d52_mean": np.mean(d52s),
        "d23_mean": np.mean(d23s),
        "d52_sd": np.std(d52s),
        "d23_sd": np.std(d23s),
    }

# All LR pair stats by receptor membership in 136-gene set
all_pairs = {}
for r in rows:
    key = f"{r['ligand']}→{r['receptor']}"
    if key not in all_pairs: all_pairs[key] = {"ligand":r['ligand'],"receptor":r['receptor'],"pathway":r['pathway_name'],"data":[]}
    try:
        d52 = float(r["delta52"]); d23 = float(r["delta23"])
        all_pairs[key]["data"].append((d52, d23))
    except (ValueError, TypeError): pass

# Compute per-pair stats
stats = []
for k, v in all_pairs.items():
    if not v["data"]: continue
    d52s = [a for a,b in v["data"]]; d23s = [b for a,b in v["data"]]
    stats.append({
        "pair": k,
        "ligand": v["ligand"], "receptor": v["receptor"], "pathway": v["pathway"],
        "n": len(v["data"]),
        "d52_mean": np.mean(d52s), "d23_mean": np.mean(d23s),
        "dp140_specific": abs(np.mean(d52s)) - abs(np.mean(d23s)),
        "receptor_in_87": in_set(v["receptor"]),
        "ligand_in_87":   in_set(v["ligand"]),
    })

# ----------------------------------------------------------------------
# Fig 5F — Top 20 DP140-specific LR pairs (by |d52|-|d23|), color by receptor in 136-gene set
# ----------------------------------------------------------------------
# Filter: at least n>=3 supporting cell-pair observations, mean d52 < 0
top = [s for s in stats if s["n"]>=3 and s["d52_mean"]<0]
top.sort(key=lambda s: -s["dp140_specific"])
top = top[:18]

fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
y = np.arange(len(top))
recv_in_set = np.array([s["receptor_in_87"] for s in top])
lig_in_set  = np.array([s["ligand_in_87"]   for s in top])

# bar by mean d52
x52 = [s["d52_mean"] for s in top]
x23 = [s["d23_mean"] for s in top]
ax.barh(y-0.2, x23, height=0.36, color=COL_MDX23, hatch="//////", label="mdx23 vs WT (Dp427 loss)", edgecolor="#7f8c8d", lw=0.3)
ax.barh(y+0.2, x52, height=0.36, color=COL_MDX52, label="mdx52 vs WT (Dp427+Dp140)", edgecolor="black", lw=0.3)
ax.axvline(0, color="black", lw=0.5)

# y labels with receptor in 136-gene highlighted
labels = []
def _it(g):   # R24 (R-L2-29): a gene symbol in italics; a CellChatDB complex identifier ("_" in it, or no lower-case letter) in roman
    return g if ("_" in g or not any(ch.islower() for ch in g)) else r"$\mathsf{" + g + "}$"
for s in top:
    rec_mark = "*" if in_set(s["receptor"]) else ""
    lig_mark = "*" if in_set(s["ligand"]) else ""
    # the specificity is folded into the tick label; as a separate ax.text at x=-0.20 it
    # overprinted the tick labels themselves
    labels.append(rf"{lig_mark}{_it(s['ligand'])}→{_it(s['receptor'])}{rec_mark} ({s['pathway']}, $\mathsf{{n}}$={s['n']})")   # R24 (R-L2-29): pathway roman, n italic
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6); ax.tick_params(axis="x", labelsize=6.5)
ax.invert_yaxis()

ax.set_xlabel("mean Δ communication probability vs WT", fontsize=6.5)
ax.set_title(f"Ligand–receptor pairs ranked by Dp140-specificity\n(* in the {len(DEG_136)}-gene cell-wise signature)", fontsize=7)   # r4 N52, 2026-09-27
ax.legend(loc="lower left", fontsize=6, frameon=False)
ax.set_xlim(-0.22, 0.05)
out = pathlib.Path(_A.out + ".png") if _A.out else OUT/"Fig05/fig5f_dp140_specific_lr_pairs.png"
figprov.save_figure(fig, str(out.with_suffix("")), inputs=[DR.mirror(DS.F3), DR.mirror("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")],
                    script=__file__, savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Figure 6b top Dp140-specific ligand-receptor pairs to PN_L6_Htr2c (CellChat receiver deltas)")
plt.close(fig)
print(f"  ✓ {out.name}  ({len(top)} top DP140-specific pairs)")
for i, s_ in enumerate(top, 1):
    print(f"    {i:>2} {s_['ligand']}→{s_['receptor']}  ligand_in_set={int(s_['ligand_in_87'])} receptor_in_set={int(s_['receptor_in_87'])}")

# The second output of this script (fig5g_dp140_loss_receptors_convergence, receptors in the 136-gene set that are
# CellChat targets) was retired on 2026-09-25: it is in no composite and its labels predate the pseudo-bulk restructure.
# The 2026-06-12 file is kept in figures_for_final/_archive_legacy_2026-09-25/.
