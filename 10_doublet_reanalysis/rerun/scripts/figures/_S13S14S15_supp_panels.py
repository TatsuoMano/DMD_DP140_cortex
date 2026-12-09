#!/usr/bin/env python3
"""New supplementary panels for the human isoform-localisation section.

S13C  Detection by cortical layer for each diagnostic call: the DMD locus as a whole, the DP427 5'
      region proxy, the DP140 first exon and the Dp71 first exon. The locus is flat across layers and
      DP427 runs the other way, so the DP140 gradient is not a coverage or sensitivity artefact.
S14D  HTR2C within a layer. Restricted to Ex_Neuron_L56, HTR2C+ against HTR2C- nuclei in each of the
      four datasets, with the upper layers as the internal control. HTR2C labels the population; it
      does not predict DP140 inside it.
S15   Correspondence between the human deep-layer sub-clusters and the mouse PN_L6_Htr2c sub-clusters,
      and the DP140 rate in the two sub-clusters the mouse cluster corresponds to.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S13S14S15_supp_panels.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os

def _panel_axes(n, sel, figsize, **kw):
    """Only the selected panel lands on the saved figure; the rest draw onto sinks."""
    import matplotlib.pyplot as _plt
    if sel is None:
        return _plt.subplots(1, n, figsize=figsize, **kw)
    f, a = _plt.subplots(figsize=figsize, constrained_layout=True)
    return f, [a if i == sel else _plt.figure().add_subplot() for i in range(n)]
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext
import matplotlib as _mpl; _mpl.rcParams["mathtext.sf"] = "Arial:italic"   # R24 (R-L2-42): \mathsf = italic Arial with italic digits (\mathit sets the 2 of HTR2C upright), as R23 did for Fig. 3c
import os, sys, csv, argparse, collections
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"]); N = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont"
BCD = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="all"); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out")
A_ = ap.parse_args(); figprov.apply_arial(); A_.out = drfig.panel(A_.out)
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
if A_.panel != "S15A": raise SystemExit("R17 copy: --panel S15A only (the mouse rows of Figure 3d); the other panels are human")
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]; LAB = ["L2/3", "L4", "L5/6"]
def ann(sample):
    if sample == "FCtx1":
        m = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
        return ({r[""].split("-")[0]: r["celltype"] for r in m}, {r[""].split("-")[0] for r in m if r["HTR2C_pos"] == "TRUE"})
    wl = {}
    for l in open(f"{N}/audit_input/FCtx2_barcode_celltype_assignments.txt"):
        f = l.rstrip("\n").split("\t")
        if f and f[0] and f[0] != "barcode": wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
    htr = {x["cell"].split("-")[0]: float(x["HTR2C"]) for x in
           csv.DictReader(open(f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"))
           if x["cell"].endswith("FCtx2")}
    return wl, {c for c, v in htr.items() if v > 0}
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
DP = {k: {x["cb"] for x in csv.DictReader(open(f"{N}/{v}"), delimiter="\t")
          if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0} for k, v in SRC.items()}
def save(fig, stem, note, inputs, fs):
    figprov.save_figure(fig, A_.out or stem, inputs=inputs, script=__file__,
                        savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=f"{note}; figsize={fs}")

# ---------------- S13C : every diagnostic call, by layer ----------------
if A_.panel in ("S13C", "all"):
    FS = tuple(A_.figsize) if A_.figsize else cell(1, 1)
    wl, _ = ann("FCtx1")
    sets = [("DMD locus", "DMD", "#34495e"), ("DP427 5' proxy", "Dp427", "#2e86c1"),
            ("DP140 first exon", "Dp140", "#c0392b"), ("DP71 first exon", "Dp70", "#CC79A7")]   # isoform colours fixed across S1D, S2B, S3C, S3D (r4 PD-r4-406)
    _MK = {"DMD locus": "o", "DP427 5' proxy": "s", "DP140 first exon": "D", "DP71 first exon": "^"}   # shape and line style as well as colour (r4 PD-r4-404)
    _LS = {"DMD locus": "-", "DP427 5' proxy": "--", "DP140 first exon": "-", "DP71 first exon": ":"}
    _SH = {"DMD locus": "DMD", "DP427 5' proxy": "DP427", "DP140 first exon": "DP140", "DP71 first exon": "DP71"}
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    for name, fn, col in sets:
        s = {l.strip() for l in open(f"{BCD}/barcodes_{fn}_FCtx1.txt") if l.strip()}
        v = []
        for ct in LAY:
            cs = [c for c, t in wl.items() if t == ct]
            v.append(100 * sum(1 for c in cs if c in s) / len(cs))
        ax.plot([0, 1, 2], v, color=col, marker=_MK[name], ls=_LS[name], lw=1.2, ms=4, label=name.replace("DMD", r"$\mathit{DMD}$"))   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
        ax.text(2.14, v[2], f"{_SH[name]} {v[2]:.0f}%", color=col, fontsize=6, va="center")   # clear of the end marker
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(LAB, fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_xlim(-0.2, 3.0); ax.set_ylabel("nuclei positive (%)", fontsize=6.5)
    ax.set_title("Detection by layer for each diagnostic call\n(FCtx1, published PacBio calls)", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="center left", handlelength=1.2, labelspacing=0.25)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig13/sfig13c_isoform_by_layer",
         "S13C every diagnostic call by layer", [f"{BCD}/barcodes_DMD_FCtx1.txt"], FS)
    plt.close(fig)

# ---------------- S14D : HTR2C within a layer ----------------
if A_.panel in ("S14D", "all"):
    FS = tuple(A_.figsize) if A_.figsize else cell(3, 1)
    fig, axes = plt.subplots(1, 2, figsize=FS, sharey=True, constrained_layout=True)
    for ax, (title, cts) in zip(axes, [("within L5/6", ["Ex_Neuron_L56"]), ("within L2/3 and L4 (control)", ["Ex_Neuron_L23", "Ex_Neuron_L4"])]):
        x = np.arange(4); w = 0.36; ds = [(s, t) for s in ["FCtx1", "FCtx2"] for t in ["PacBio", "ONT"]]
        for j, (lab, sel) in enumerate([(r"$\mathsf{HTR2C}$+", True), (r"$\mathsf{HTR2C}$−", False)]):
            v = []
            for sample, tech in ds:
                wl, hp = ann(sample); dp = DP[(sample, tech)]
                cs = [c for c, t in wl.items() if t in cts and ((c in hp) == sel)]
                v.append(100 * sum(1 for c in cs if c in dp) / max(len(cs), 1))
            ax.bar(x + (j - 0.5) * w, v, w, color=["#c0392b", "#bdc3c7"][j], edgecolor="black", lw=0.3, label=lab)
        ax.set_xticks(x); ax.set_xticklabels([f"{s}\n{'Nanopore' if t=='ONT' else 'PacBio'}" for s, t in ds], fontsize=6)
        ax.set_title(title, fontsize=7, loc="left"); ax.tick_params(labelsize=6); ax.set_ylim(0, 36)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("DP140+ nuclei (%)", fontsize=6.5)
    axes[1].legend(fontsize=6, frameon=False, loc="upper right", ncol=2, handlelength=0.9, columnspacing=0.8)
    axes[0].text(0.02, 0.99, "OR 1.95, 1.85 and 1.92 where estimable, all p>0.12\n(FCtx2 PacBio: one DP140+ deep-layer nucleus in total)\nNanopore, both donors: Cochran–Mantel–Haenszel OR 1.86, p=0.072",
                 transform=axes[0].transAxes, ha="left", va="top", fontsize=6)
    axes[1].text(0.02, 0.99, "Upper layers: OR 0.92 and 0.93, " + pfmt(1.0),
                 transform=axes[1].transAxes, ha="left", va="top", fontsize=6)
    save(fig, f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig14/sfig14d_htr2c_within_layer",
         "S4D DP140+ rate in HTR2C+ against HTR2C- nuclei, within a layer", [f"{N}/RESULTS_htr2c_within_layer.md"], FS)
    plt.close(fig)

# ---------------- S15 : human and mouse sub-cluster correspondence ----------------
if A_.panel in ("S15", "S15A", "S15B", "S15C", "all"):
    FS = tuple(A_.figsize) if A_.figsize else cell(3, 1)
    sub = list(csv.DictReader(open(f"{N}/data/subcluster/FCtx_L56_subclusters.csv")))
    for r in sub: r["bc"] = r["cell"].split("-")[0]
    CL = sorted(set(r["seurat_clusters"] for r in sub), key=int)
    NAME = {"0": "NP-like", "1": "CT-like", "2": "IT-like", "3": "other", "4": "ET-like"}
    _SEL = None if A_.panel in ("S15", "all") else "ABC".index(A_.panel[-1])
    fig, axes = _panel_axes(3, _SEL, FS, gridspec_kw=dict(width_ratios=[1.25, 1.0, 1.0]), constrained_layout=True)
    # A: marker matrix, human sub-clusters vs mouse sub-clusters
    ax = axes[0]
    HG = ["TSHZ2", "HTR2C", "RORB", "SYT6", "FEZF2"]
    hum = np.array([[100 * np.mean([float(r[f"g_{g}"] or 0) > 0 for r in sub if r["seurat_clusters"] == c]) for g in HG] for c in CL])
    import pandas as _pd   # R17: mouse rows from the mirror (Figure 3c table), sc3 to sc0
    # R22 (R-L2-10, 2026-12-09): the mouse HTR2C cells were left blank (dash). They are now filled from the
    # Htr2c column of the same table that Figure 3c draws (fraction of nuclei with at least one count).
    _EX = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_extra_genes.csv"); _ex = _pd.read_csv(_EX)
    mou = np.array([[round(100 * float((_ex.loc[_ex.subcluster.astype(str) == str(i), g[0] + g[1:].lower()] > 0).mean())) for g in HG] for i in [0, 1, 2, 3]])   # R24 (R-L2-27): mouse rows sc0 to sc3, in the order of the human rows
    print("mouse rows sc0..sc3 (TSHZ2, HTR2C, RORB, SYT6, FEZF2):", mou.tolist())
    M = np.vstack([hum, mou])
    _MNAME = {0: "IT-like", 1: "NP-like", 2: "NP-like", 3: "NP-like"}   # R24 (R-L2-27): the class names of Figure 3b
    rows = [f"human {c} {NAME[c]}" for c in CL] + [f"mouse sc{i} {_MNAME[i]}" for i in [0, 1, 2, 3]]
    im = ax.imshow(M, cmap="Reds", vmin=0, vmax=100, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=6,
                        color="white" if M[i, j] > 60 else "black")
            else:
                ax.text(j, i, "-", ha="center", va="center", fontsize=6, color="#888")
    ax.set_xticks(range(len(HG))); ax.set_xticklabels([f"{g}/{g[0] + g[1:].lower()}" for g in HG], rotation=90, fontsize=6, style="italic")   # R24 (R-L2-26): human symbol / mouse symbol, the column holds both species
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=6)
    ax.axhline(len(CL) - 0.5, color="black", lw=0.8)
    ax.set_title("Marker-positive nuclei (%)", fontsize=7, loc="left")
    _cb = ax.figure.colorbar(im, ax=ax, fraction=0.06, pad=0.03, shrink=0.6, aspect=12, ticks=[0, 50, 100])   # r4 PD-r4-412
    _cb.set_label("% positive", fontsize=6); _cb.ax.tick_params(labelsize=6, length=2)
    # B: DP140 in NP+IT against CT/ET
    ax = axes[1]; ds = [(s, t) for s in ["FCtx1", "FCtx2"] for t in ["PacBio", "ONT"]]
    x = np.arange(4); w = 0.36
    for j, (lab, cls) in enumerate([("NP/IT-like", ["0", "2"]), ("remainder", ["1", "3", "4"])]):
        v = []
        for sample, tech in ds:
            cs = [r for r in sub if r["seurat_clusters"] in cls and r["sample"] == sample]
            v.append(100 * sum(1 for r in cs if r["bc"] in DP[(sample, tech)]) / max(len(cs), 1))
        ax.bar(x + (j - 0.5) * w, v, w, color=["#c0392b", "#bdc3c7"][j], edgecolor="black", lw=0.3, label=lab)
    ax.set_xticks(x); ax.set_xticklabels([f"{s}\n{'Nanopore' if t=='ONT' else 'PacBio'}" for s, t in ds], fontsize=6)
    ax.set_ylabel("DP140+ nuclei (%)", fontsize=6.5); ax.tick_params(labelsize=6); ax.set_ylim(0, 36)
    ax.set_title("DP140 in the NP-like and IT-like\n    sub-clusters", fontsize=7, loc="left")
    ax.legend(fontsize=6, frameon=False, loc="upper right", handlelength=0.9,
              bbox_to_anchor=(1.0, 0.88))
    ax.text(0.03, 0.99, f"OR 4.06, {pfmt(8.2e-4)}\n(donor-adjusted, Nanopore)", transform=ax.transAxes, fontsize=6, va="top")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    # C: sub-cluster composition by donor
    ax = axes[2]
    n1 = [sum(1 for r in sub if r["seurat_clusters"] == c and r["sample"] == "FCtx1") for c in CL]
    n2 = [sum(1 for r in sub if r["seurat_clusters"] == c and r["sample"] == "FCtx2") for c in CL]
    y = np.arange(len(CL))
    ax.barh(y, n1, color="#c0392b", edgecolor="black", lw=0.3, label="FCtx1")
    ax.barh(y, n2, left=n1, color="#3b6db5", edgecolor="black", lw=0.3, label="FCtx2")
    ax.set_yticks(y); ax.set_yticklabels([f"{c} {NAME[c]}" for c in CL], fontsize=6); ax.invert_yaxis()
    ax.set_xlabel("nuclei", fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_title("Sub-cluster size by donor", fontsize=7, loc="left")
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig15/sfig15_human_mouse_subclusters",
         f"R17 {DR.VARIANT} mirror. Figure 3d human and mouse deep-layer sub-cluster correspondence; mouse rows {mou.tolist()}", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv", _EX], FS)
    plt.close(fig)
print("supplementary panels written")
