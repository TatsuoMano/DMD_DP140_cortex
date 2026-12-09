#!/usr/bin/env python3
"""Supplementary figure of the polygenic analyses for three GWAS (build key S15; author decision F2 and A-a, 2026-10-06).

Panels, one file each (labels are set in the composite, Figures/composite_nc_trial_v4/FigureS15.yaml):
  scdrs_ASD, scdrs_SCZ, scdrs_BD  per-cell-type scDRS Monte Carlo z for ASD (Grove 2019), schizophrenia (PGC3, European
                                  ancestry) and bipolar disorder (PGC3), the extended MHC region excluded. Same cell, same axes
                                  rectangle and same x range in all three, so the panels compare directly.
  magma                           MAGMA competitive gene-set test of the 136 genes and of the Down-113 and Up-23 arms for the
                                  three GWAS (BETA +/- SE), MHC-region genes excluded from the background.
  random                          -log10 MAGMA p of 1,000 detection-matched random sets of 136 expressed genes per GWAS, with
                                  the observed 136-gene set and its empirical p.
Inputs are listed in Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json. --scz-dry-run draws schizophrenia from the
multi-ancestry primary file instead (only for checking the layout before the European run has finished).

    python3 _S15_scdrs_three_gwas.py [--panel scdrs_ASD|scdrs_SCZ|scdrs_BD|magma|random|all] [--scz-dry-run]
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S15_scdrs_three_gwas.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext   # p labels in the manuscript style, exponent form via Arial-mapped mathtext
import argparse, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
AN = DR.mirror("2026-10-05_scdrs_scz_bd")
NC = drfig.counts()
OUTDIR = drfig.PANELS
COL_HTR2C, COL_PN, COL_OTHER = "#c0392b", "#e8a39a", "#bdc3c7"   # as the earlier scDRS panel and Figures 3 and 4
FS6, FS55 = 6, 6          # 6 pt floor of the journal target (5.5 pt fell to 5.7 pt after placement)
XLIM = (-2.6, 4.4)            # common x range of the three scDRS panels (min z -2.28, max z 3.65 in the MHC-excluded runs)
AX_RECT = (0.33, 0.13, 0.63, 0.78)

ap = argparse.ArgumentParser()
ap.add_argument("--panel", default="all")
ap.add_argument("--scz-dry-run", action="store_true")
ap.add_argument("--outdir", default=OUTDIR)
A = ap.parse_args()
SRC = json.load(open(DR.orig("2026-10-05_scdrs_scz_bd/f2_sources.json")))
T = {k: dict(v) for k, v in SRC["traits"].items()}
if A.scz_dry_run:
    T["SCZ"].update({k: v for k, v in SRC["dry_run_SCZ_primary"].items() if k != "note"})
    T["SCZ"]["gwas"] = "Trubetskoy 2022, primary (DRY RUN)"
_FETCHED = {("SCZ", "random_136"): "magma/SCZEUR_random_all.gsa.out", ("SCZ", "random_113"): "magma/SCZEUR_random_down.gsa.out"}
def P(t, k):
    p = os.path.join(AN, T[t][k])
    if not os.path.exists(p) and (t, k) in _FETCHED and not A.scz_dry_run:
        return drfig.fetched("T03", _FETCHED[(t, k)], "SCZ European random controls; no fetch-map row")
    return DR.mirror(os.path.relpath(p, DR.MIRROR))
MK = (lambda k: k) if DS.replay() else (lambda k: k.rsplit("_", 1)[0])   # new data: DP140_loss, DP140_Down, DP140_Up
figprov.apply_arial()
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.unicode_minus": True})   # R22 (R-L2-62): U+2212 in tick labels
arial_mathtext()
from _psup import ptext   # R22 (R-L2-76)
sci = lambda p: f"{p:#.2g}" if p >= 0.001 else pfmt(p, prefix="")   # 0.050, not 0.05, as in the text


def read_gsa(path):
    rows = [ln.split() for ln in open(path) if not ln.startswith("#")]
    d = pd.DataFrame(rows[1:], columns=rows[0])
    d = d[d.VARIABLE != "EXPRESSED"].drop(columns=[c for c in ("MODEL",) if c in d.columns])
    for c in ("NGENES", "BETA", "BETA_STD", "SE", "P"):
        d[c] = pd.to_numeric(d[c])
    return d.set_index("VARIABLE")


def save(fig, name, inputs, note):
    figprov.save_figure(fig, drfig.panel(name), inputs=inputs, script=__file__,
                        savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. " + note + (" DRY RUN (SCZ primary file)" if A.scz_dry_run else ""))
    plt.close(fig)


def panel_scdrs(t):
    g = pd.read_csv(P(t, "group"), sep="\t", index_col=0)
    g["q"] = multipletests(g.assoc_mcp, method="fdr_bh")[1]
    g = g.sort_values("assoc_mcz")                       # ascending: highest on top of barh
    names, z, p = list(g.index), g.assoc_mcz.values, g.assoc_mcp.values
    colors = [COL_HTR2C if n == "PN_L6_Htr2c" else COL_PN if n.startswith("PN_") else COL_OTHER for n in names]
    pn, ot = g.loc[g.index.str.startswith("PN_"), "assoc_mcz"], g.loc[~g.index.str.startswith("PN_"), "assoc_mcz"]
    pcls = mannwhitneyu(pn, ot, alternative="greater").pvalue
    _FS = (cell(1, 1)[0], cell(1, 1)[1] * 1.25)   # R22 (R-L2-50): 25% taller so the 20 row labels do not touch; same margins in inches
    fig = plt.figure(figsize=_FS)
    ax = fig.add_axes((0.33, 0.104, 0.63, 0.824))
    y = np.arange(len(names))
    ax.barh(y, z, color=colors, edgecolor="black", lw=0.3, height=0.72)
    ax.axvline(0, color="#333", lw=0.6)
    for yi, (zi, pi) in enumerate(zip(z, p)):
        if pi < 0.05:
            ax.text(zi + (0.08 if zi >= 0 else -0.08), yi, "*", va="center", ha="left" if zi >= 0 else "right", fontsize=7)
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=FS55); ax.tick_params(labelsize=FS55, length=2)
    ax.set_xlim(*XLIM); ax.set_ylim(-0.6, len(names) - 0.4)
    ax.set_xlabel("scDRS Monte Carlo z", fontsize=FS6)
    ax.set_title(f"{T[t]['long']} ({T[t]['gwas'].split(',')[0]})", fontsize=FS6, pad=3)
    ptxt = "p>0.99" if pcls > 0.99 else f"p={sci(pcls)}"   # as in the text; two significant digits would print 1.0
    ax.text(0.98, 0.03, f"PN class vs others\n{ptxt}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=FS55)
    save(fig, f"v4_s15_scdrs_{t}", [P(t, "group")],
         f"S15 scDRS per cell type, {t} ({T[t]['gwas']}), extended MHC region excluded; class p={pcls:.3g}; figsize={_FS}")
    print(f"  scdrs {t}: class p={pcls:.3g}, top {g.index[-1]} z={g.assoc_mcz.iloc[-1]:.2f}, min q={g.q.min():.3g}")


def panel_magma():
    rows = []
    for t in ("ASD", "SCZ", "BD"):
        m = pd.concat([read_gsa(P(t, "magma_set")), read_gsa(P(t, "magma_dirs"))])
        for k, lab in (("DP140_loss_136", f"{NC['cw_called']} genes"), ("DP140_Down_113", f"Down-{NC['cw_down']}"), ("DP140_Up_23", f"Up-{NC['cw_up']}")):
            k = MK(k)
            rows.append((t, lab, m.loc[k, "NGENES"], m.loc[k, "BETA"], m.loc[k, "SE"], m.loc[k, "P"]))
    fig = plt.figure(figsize=cell(1, 1))
    ax = fig.add_axes((0.30, 0.13, 0.66, 0.78))
    y = np.arange(len(rows))[::-1].astype(float)
    y -= np.repeat([0, 0.6, 1.2], 3)                      # a gap between the three GWAS
    for yi, (t, lab, n, b, se, p) in zip(y, rows):
        ax.errorbar(b, yi, xerr=se, fmt="o", color="#34495e", ecolor="#7f8c8d", capsize=1.5, ms=2.6, lw=0.7)
        if p < 0.001: ptext(ax, b + se + 0.03, yi, p, va="center", fontsize=FS55)   # R22 (R-L2-76): exponent attached
        else: ax.text(b + se + 0.03, yi, f"p={sci(p)}", va="center", fontsize=FS55)
    ax.axvline(0, color="#c0392b", ls="--", lw=0.7)
    ax.set_yticks(y); ax.set_yticklabels([f"{t} {lab}" for t, lab, *_ in rows], fontsize=FS55)
    ax.tick_params(labelsize=FS55, length=2)
    ax.set_xlim(-0.5, 1.05); ax.set_xlabel("MAGMA gene-set β ± SE", fontsize=FS6)
    ax.set_title(f"MAGMA, {NC['cw_called']} genes, Down-{NC['cw_down']} and Up-{NC['cw_up']}", fontsize=FS6, pad=3)   # R22 (R-L2-76): "arms" was not defined
    ins = [P(t, k) for t in ("ASD", "SCZ", "BD") for k in ("magma_set", "magma_dirs")]
    save(fig, "v4_s15_magma_three_gwas", ins, f"S15 MAGMA {NC['cw_called']}/Down-{NC['cw_down']}/Up-{NC['cw_up']} for ASD, SCZ, BD, MHC genes excluded; figsize={cell(1, 1)}")
    for r in rows:
        print("  magma", r[0], r[1], f"n={r[2]} beta={r[3]:+.3f} p={r[5]:.3g}")


def panel_random():
    fig = plt.figure(figsize=cell(1, 1))
    ax = fig.add_axes((0.17, 0.13, 0.80, 0.78))
    rng = np.random.default_rng(0)
    for x, t in enumerate(("ASD", "SCZ", "BD")):
        rnd = read_gsa(P(t, "random_136"))
        obs = read_gsa(P(t, "magma_set")).loc[MK("DP140_loss_136")]
        k = int((rnd.P <= obs.P).sum()); pe = (k + 1) / (len(rnd) + 1)
        yy = -np.log10(rnd.P.values)
        ax.scatter(x + rng.uniform(-0.28, 0.28, len(yy)), yy, s=1.2, color="#95a5a6", alpha=0.6, lw=0)   # vector: 3,000 points, no low-resolution raster
        ax.plot([x - 0.32, x + 0.32], [np.median(yy)] * 2, color="#555", lw=0.8)
        ax.scatter([x], [-np.log10(obs.P)], marker="D", s=14, color="#c0392b", edgecolor="black", lw=0.4, zorder=3)
        ax.text(x, max(yy.max(), -np.log10(obs.P)) + 0.25, f"empirical\np={sci(pe)}", ha="center", va="bottom", fontsize=FS55)
        print(f"  random {t}: observed p={obs.P:.3g}, {k}/{len(rnd)} random sets at or below, empirical p={pe:.3g}, median random p={rnd.P.median():.3g}")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["ASD", "SCZ", "BD"], fontsize=FS6)
    ax.tick_params(labelsize=FS55, length=2)
    ax.set_xlim(-0.6, 2.6); ax.set_ylim(0, ax.get_ylim()[1] + 0.9)
    ax.set_ylabel("−log10 MAGMA p", fontsize=FS6)
    ax.set_title(f"{NC['cw_called']} genes vs {len(rnd):,} matched random sets", fontsize=FS6, pad=3)
    ins = [P(t, k) for t in ("ASD", "SCZ", "BD") for k in ("random_136", "magma_set")]
    save(fig, "v4_s15_magma_random_sets", ins, f"S15 observed {NC['cw_called']}-gene MAGMA p against 1,000 detection-matched random sets per GWAS; figsize={cell(1, 1)}")


todo = ["scdrs_ASD", "scdrs_SCZ", "scdrs_BD", "magma", "random"] if A.panel == "all" else [A.panel]
for pnl in todo:
    if pnl.startswith("scdrs_"):
        panel_scdrs(pnl.split("_")[1])
    elif pnl == "magma":
        panel_magma()
    elif pnl == "random":
        panel_random()
