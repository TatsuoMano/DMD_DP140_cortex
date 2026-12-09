#!/usr/bin/env python3
"""A3: Tenm-Adgrl / Lphn3 adhesion-GPCR focused panel (manuscript Section 2.5).

Source: CellChat receiver-delta tables (PN_L6_Htr2c as receiver/target).
Builds the ADGRL adhesion-GPCR signalling delta heatmap for mdx23 (DP427 loss)
vs mdx52 (DP427+DP140 loss), across pre-synaptic source cell types.

Outputs:
  Analysis/2026-06-19_additional_9_analyses/A3_Tenm_Adgrl_pathway.csv
  Manuscript/Figures/figures_for_final/Fig05/fig5h_Tenm_Adgrl_focused.png (+.pdf)
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_A3_tenm_adgrl.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import argparse
import csv
import os
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "savefig.bbox": None,
    "pdf.fonttype": 42,
})

ROOT = pathlib.Path((os.environ["DMD_ROOT"]))
SRC = DR.mirror("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")
OUT_CSV = pathlib.Path(DR.out("2026-09-07_cellchat_rerun/data")) / "A3_Tenm_Adgrl_pathway_R17.csv"   # R17: in the mirror, never the old folder
OUT_FIG = None   # R17: --out required

_ap = argparse.ArgumentParser()
_ap.add_argument("--figsize", nargs=2, type=float, default=cell(1, 2))
_ap.add_argument("--out")
_A = _ap.parse_args()
FS = tuple(_A.figsize)
if _A.out:
    OUT_FIG = pathlib.Path(drfig.panel(_A.out))

TARGET = "PN_L6_Htr2c"
# ADGRL adhesion-GPCR pathway: Tenm1-4 / Flrt2 / Nrxn1-3 ligands -> Adgrl1/2/3 (Lphn1/2/3)
ADGRL_RECEPTORS = {"Adgrl1", "Adgrl2", "Adgrl3"}


def fnum(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return np.nan


def main():
    rows = list(csv.DictReader(open(SRC)))
    # Receiver = PN_L6_Htr2c, receptor is an ADGRL (latrophilin)
    sub = [r for r in rows
           if r["target"] == TARGET and r["receptor"] in ADGRL_RECEPTORS]

    # CSV: one row per (ligand, receptor, source) with both deltas + baselines
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand", "receptor", "LR_pair", "source", "target",
                    "x23_WT", "x23_mdx23", "delta23",
                    "x52_WT", "x52_mdx52", "delta52"])
        for r in sub:
            w.writerow([r["ligand"], r["receptor"],
                        f'{r["ligand"]}-{r["receptor"]}', r["source"], r["target"],
                        r["x23_WT"], r["x23_mdx23"], r["delta23"],
                        r["x52_WT"], r["x52_mdx52"], r["delta52"]])
    print(f"wrote {OUT_CSV} ({len(sub)} rows)")

    # ---- Heatmap: LR pair (rows) x source cell type (cols), delta23 | delta52 ----
    # Rows are the teneurin ligands only. The Flrt2 and Nrxn ligands of the ADGRL
    # pathway are dropped from the drawing: at the 1x2 cell all 18 pairs give a
    # 4.3 pt row pitch, which 6 pt labels cannot clear, and the summary statistics
    # the text quotes are computed over the teneurin interactions in any case.
    pairs = sorted({f'{r["ligand"]}-{r["receptor"]}' for r in sub if r["ligand"].startswith("Tenm")})
    sources = sorted({r["source"] for r in sub})
    # order sources: interneurons, then PN, then non-neuronal
    def src_key(s):
        if s.startswith("IN_"):
            return (0, s)
        if s.startswith("PN_"):
            return (1, s)
        return (2, s)
    sources = sorted(sources, key=src_key)

    def grid(delta_key):
        m = np.full((len(pairs), len(sources)), np.nan)
        for r in sub:
            key = f'{r["ligand"]}-{r["receptor"]}'
            if key not in pairs:
                continue
            i = pairs.index(key)
            j = sources.index(r["source"])
            m[i, j] = fnum(r[delta_key])
        return m

    g23 = grid("delta23")
    g52 = grid("delta52")
    # DP140-specific difference: (mdx52-WT) - (mdx23-WT) = mdx52 - mdx23, isolates DP140
    # loss on the shared DP427-null background (the mdx23-vs-mdx52 contrast directly).
    g_dp140 = g52 - g23
    # R17: the new CellChat run scores 19 source types; source columns without any scored Tenm-Adgrl interaction in
    # either genotype are left out, so the 6 pt tick labels do not overlap (the old panel drew 15 columns, 4 of them empty)
    _keep = [j for j in range(len(sources)) if np.isfinite(g23[:, j]).any() or np.isfinite(g52[:, j]).any()]
    print("source columns kept:", [sources[j] for j in _keep], "dropped (no scored pair):", [s for j, s in enumerate(sources) if j not in _keep])
    sources = [sources[j] for j in _keep]; g23, g52, g_dp140 = g23[:, _keep], g52[:, _keep], g_dp140[:, _keep]
    vmax = np.nanmax(np.abs(np.concatenate([g23, g52, g_dp140])))
    vmax = float(np.ceil(vmax * 1000) / 1000) if np.isfinite(vmax) else 0.01

    # 1x2 cell (2.26 x 4.82 in): the three heatmaps stacked vertically
    fig, axes = plt.subplots(3, 1, figsize=FS, sharex=True, constrained_layout=True)
    for ax, g, title in zip(axes, [g23, g52, g_dp140],
                            ["mdx23 vs WT\n(Dp427 loss)",
                             "mdx52 vs WT\n(Dp427 + Dp140 loss)",
                             "mdx52 − mdx23\n(Dp140-loss step)"]):
        im = ax.imshow(g, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(sources)))
        ax.set_xticklabels(sources, rotation=90, fontsize=5)   # R24 (R-L2-38): adjacent rotated labels nearly touched; 5 pt and a narrower colour bar (wider columns)
        ax.set_title(title.replace("\n", " "), fontsize=6.5, pad=2)
        ax.set_yticks(range(len(pairs))); ax.set_yticklabels([p.replace("-", "→") for p in pairs], fontsize=6, style="italic")   # R24 (R-L2-29): gene symbols italic, pair separator as in 6b
        # mark missing with light hatch
        for i in range(len(pairs)):
            for j in range(len(sources)):
                if np.isnan(g[i, j]):
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                 facecolor="#eeeeee", edgecolor="none", zorder=1))
    axes[-1].set_xlabel("Presynaptic source", fontsize=6.5)   # R23 (RV-58)
    cbar = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.015, shrink=0.5)
    cbar.set_label("Δ communication probability", fontsize=6); cbar.ax.tick_params(labelsize=6)

    figprov.save_figure(
        fig, str(OUT_FIG), inputs=[str(SRC)], script=__file__,
        note=(f"R17 {DR.VARIANT} mirror. Figure 6c: ADGRL delta heatmaps for the three genotype contrasts, rows "
              "restricted to the 12 teneurin-Adgrl pairs (the interactions the quoted "
              f"summary statistics are computed over); figsize={FS}"),
        savefig_kwargs={"bbox_inches": None, "dpi": 600})
    print(f"wrote {OUT_FIG}.png/.pdf ({len(pairs)} rows)")

    # ---- quick numeric summary to stdout for interpretation ----
    tenm = [r for r in sub if r["ligand"].startswith("Tenm")]
    def mean_delta(rs, k):
        vals = [fnum(r[k]) for r in rs if np.isfinite(fnum(r[k]))]
        return np.mean(vals) if vals else np.nan
    # The legend quotes the means over the interactions scored in BOTH genotypes.
    # Averaging each column over its own finite rows gives a different denominator
    # (103 vs 50) and different values; keep the joint subset as the reported one.
    both = [r for r in tenm if np.isfinite(fnum(r["delta23"])) and np.isfinite(fnum(r["delta52"]))]
    print("\n=== Tenm-Adgrl summary (receiver PN_L6_Htr2c) ===")
    print(f"  Tenm-Adgrl rows: {len(tenm)}; jointly scored in both genotypes: {len(both)}")
    print(f"  REPORTED (joint, n={len(both)}): mean delta23 {mean_delta(both,'delta23'):.4f}, "
          f"delta52 {mean_delta(both,'delta52'):.4f}, "
          f"difference {mean_delta(both,'delta52') - mean_delta(both,'delta23'):.4f}")
    print(f"  per-column over all {len(tenm)} rows (not the reported figure): "
          f"{mean_delta(tenm,'delta23'):.5f} / {mean_delta(tenm,'delta52'):.5f}")
    flrt = [r for r in sub if r["ligand"] == "Flrt2"]
    print(f"  Flrt2-Adgrl mean delta52: {mean_delta(flrt,'delta52'):.5f}")
    nrxn = [r for r in sub if r["ligand"].startswith("Nrxn")]
    print(f"  Nrxn-Adgrl mean delta52: {mean_delta(nrxn,'delta52'):.5f}")


if __name__ == "__main__":
    main()
