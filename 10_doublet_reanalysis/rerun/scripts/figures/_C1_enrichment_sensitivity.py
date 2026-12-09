#!/usr/bin/env python3
"""C1 enrichment sensitivity: 87-cellwise discovery set vs conservative
pseudobulk-DESeq2 core, against SFARI / SynGO / GENCC.

Purpose (audit pre-submission review, red flag): show that the SFARI / SynGO /
GENCC enrichment of the DP140-loss gene set is NOT an artifact of the
anti-conservative, cell-wise 87-gene "discovery" set. We recompute the same
hypergeometric enrichment for the conservative pseudobulk-DESeq2 core
(genes significant at padj < 0.05 in the PB mdx23-vs-mdx52 contrast).

Reference gene sets reused EXACTLY as the manuscript already cites them:
  - SFARI Score 1+2  -> n = 952   (sfari_gene_20260428.csv, gene-score in {1,2})
  - SynGO (all)      -> n = 1789  (SynGO 1.3 genes.xlsx, hgnc_symbol)
  - GENCC NDD        -> NDD-filtered GENCC submissions (transparently defined)

Method: scipy.stats.hypergeom.sf, universe N = 20000, identical to the original
F4 enrichment. Mouse query symbols are upper-cased to match the human reference
symbols, exactly as the original F4_v3 enrichment did.

NO enrichment numbers are fabricated; every overlap traces to a real list.

Modes (2026-09-24). The default, --mode strict_keepU, is the main analysis (author decision 2026-09-24): MGI strict
one-to-one orthology with the expressed genes that lack a strict ortholog kept in the universe as non-members. Both
panels are then read from Analysis/2026-09-24_mgi_strict_orthology/results (analysis_03): panel A from
enrichment_hypergeom.tsv (queries cellwise136 and PB50; universe 7,687), panel B from s17b_matched_null.tsv at
--null-thr 1 (random sets drawn from the 11,077 genes with baseMean >= 1, as the Methods state). The computation
below still runs but writes nothing. --mode uppercase draws the earlier panels from the uppercase-symbol computation
of this script and expression_matched_null.csv, and rewrites C1_enrichment_sensitivity_87_vs_25core.csv as before.
The default is the main analysis so that the figure-composite regeneration contract (--figsize/--out only) redraws
the linked panel and not the earlier run.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_C1_enrichment_sensitivity.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv
import json

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os, sys, argparse
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="all")
ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out")
ap.add_argument("--mode", choices=["strict_keepU", "uppercase"], default="strict_keepU")
ap.add_argument("--null-thr", type=int, choices=[1, 5], default=1); A_ = ap.parse_args()
MGI = DR.mirror("2026-09-24_mgi_strict_orthology/results")
if A_.mode != "strict_keepU": raise SystemExit("R17 copy: --mode strict_keepU only (the uppercase mode writes to the original folder)")

# ------------------------------------------------------------------ paths
RI = (os.environ["DMD_ROOT"] + "/Analysis/2026-04-27_results_inventory")
CW_CSV = DR.mirror(DS.F3)
PB_CSV = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")

SFARI_CSV = f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv"
SYNGO_XLSX = f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx"
GENCC_CSV = f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv"

OUT_DIR = ((os.environ["DMD_ROOT"] + "/Analysis/") +
           "2026-06-19_additional_9_analyses")
OUT_CSV = f"{OUT_DIR}/C1_enrichment_sensitivity_87_vs_25core.csv"
FIG_PNG = ((os.environ["DMD_ROOT"] + "/Manuscript/Figures/") +
           "figures_for_final/Fig04/fig4_supp_enrichment_sensitivity.png")
FIG_PDF = ((os.environ["DMD_ROOT"] + "/Manuscript/Figures/") +
           "figures_for_final/Fig04/fig4_supp_enrichment_sensitivity.pdf")

EXPRESSED = DS.universe5()
UNIVERSE = len(EXPRESSED)  # 7,687 genes expressed in PN_L6_Htr2c (re-audit 2026-09-03); was 20,000
MATCHED = None   # R17: uppercase mode only (refused in this copy)

# ------------------------------------------------------------------ references
sfari = pd.read_csv(SFARI_CSV)
SFARI = set(sfari.loc[sfari["gene-score"].isin([1, 2]), "gene-symbol"]
            .dropna().str.upper())

syngo = pd.read_excel(SYNGO_XLSX)
SYNGO = set(syngo["hgnc_symbol"].dropna().str.upper())

gencc = pd.read_csv(GENCC_CSV)
ndd_mask = gencc["disease_title"].str.contains(
    "neurodevelopmental|intellectual|autism|developmental delay|epilep",
    case=False, na=False)
GENCC_NDD = set(gencc.loc[ndd_mask, "gene_symbol"].dropna().str.upper())

REFS = {
    "SFARI_Score1+2": SFARI,
    "SynGO_all": SYNGO,
    "GENCC_NDD": GENCC_NDD,
}
print("Reference sizes:")
for k, v in REFS.items():
    print(f"  {k}: n = {len(v)}")
assert len(SFARI) == 952, f"SFARI Score1+2 != 952 (got {len(SFARI)})"
assert len(SYNGO) == 1789, f"SynGO != 1789 (got {len(SYNGO)})"

# ------------------------------------------------------------------ query sets
cw = pd.read_csv(CW_CSV)
cw = cw[cw["dp140_effect"].isin(["DP140_loss_Down", "DP140_loss_Up"])].copy()  # 136 only (drop 185 NS rows in v5 CSV)
cw["dir"] = np.where(cw["dp140_effect"] == "DP140_loss_Down", "Down", "Up")
cw_all = set(cw["gene"].str.upper())
cw_down = set(cw.loc[cw["dir"] == "Down", "gene"].str.upper())
cw_up = set(cw.loc[cw["dir"] == "Up", "gene"].str.upper())

pb = pd.read_csv(PB_CSV)
pb_sig = pb[pb["padj"] < 0.05].copy()
n_pb_sig = len(pb_sig)
print(f"\nPB-core (padj<0.05 in 01_DESeq2_PB_mdx23_vs_mdx52.csv, "
      f"column 'padj'): {n_pb_sig} genes")
pb_all = set(pb_sig["gene"].str.upper())
# The contrast is mdx23 versus mdx52, so a gene down-regulated on DP140 loss sits higher in mdx23
# and has a positive log2FoldChange. Reading the sign directly reverses the arms: all 31 genes with
# log2FC > 0 that are in the 136-gene set carry the DP140_loss_Down label, and the negative ones
# carry DP140_loss_Up.
pb_down = set(pb_sig.loc[pb_sig["log2FoldChange"] > 0, "gene"].str.upper())
pb_up = set(pb_sig.loc[pb_sig["log2FoldChange"] < 0, "gene"].str.upper())

QUERIES = [
    ("136_cellwise_all", cw_all),
    ("136_cellwise_Down", cw_down),
    ("136_cellwise_Up", cw_up),
    (f"PBcore_padj05_all", pb_all),
    (f"PBcore_padj05_Down", pb_down),
    (f"PBcore_padj05_Up", pb_up),
]
print("\nQuery-set sizes:")
for name, gs in QUERIES:
    print(f"  {name}: n = {len(gs)}")


def enrich(query, ref):
    """Hypergeometric SF enrichment, universe = the expressed genes; sets intersected with it."""
    query = query & EXPRESSED; ref = ref & EXPRESSED
    q = len(query)
    r = len(ref)
    k = len(query & ref)
    expected = q * r / UNIVERSE
    fold = (k / expected) if expected > 0 else 0.0
    # P(X >= k) = sf(k-1)
    p = hypergeom.sf(k - 1, UNIVERSE, r, q) if k > 0 else 1.0
    return k, expected, fold, p


# ------------------------------------------------------------------ table
rows = []
for qname, qset in QUERIES:
    for rname, rset in REFS.items():
        k, exp, fold, p = enrich(qset, rset)
        rows.append({
            "query_set": qname,
            "n_query": len(qset),
            "reference": rname,
            "n_reference": len(rset),
            "n_overlap": k,
            "expected": round(exp, 3),
            "fold": round(fold, 3),
            "p": p,
        })

res = pd.DataFrame(rows)
if A_.mode == "uppercase": res.to_csv(OUT_CSV, index=False, columns=["query_set", "n_query", "reference", "n_reference", "n_overlap", "expected", "fold", "p"])
print(f"\nSaved table -> {OUT_CSV}" if A_.mode == "uppercase" else f"\n(mode {A_.mode}: uppercase table not written; the panels read {MGI})")
print(res[["query_set", "n_query", "reference", "n_overlap", "fold", "p"]]
      .to_string(index=False))

# ------------------------------------------------------------------ figure
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
A_.out = drfig.panel(A_.out)
FS = tuple(A_.figsize)
INPUTS = [OUT_CSV, MATCHED]
if A_.mode != "uppercase":
    # main analysis: both panels from analysis_03 of the 2026-09-24 run, renamed to this script's labels
    HG, NL = f"{MGI}/enrichment_hypergeom.tsv", f"{MGI}/s17b_matched_null.tsv"; INPUTS = [HG, NL]
    qn = {DS.label("cellwise136"): "136_cellwise_all", DS.label("PB50"): "PBcore_padj05_all"}; rn = {"SFARI": "SFARI_Score1+2", "SynGO": "SynGO_all", "GENCC": "GENCC_NDD"}
    h = pd.read_csv(HG, sep="\t"); h = h[(h["mode"] == A_.mode) & h["query"].isin(qn) & h["reference"].isin(rn)]
    assert len(h) == 6, f"expected 2 queries x 3 references for {A_.mode}, got {len(h)}"
    res = pd.DataFrame(dict(query_set=h["query"].map(qn), n_query=h["n"], reference=h["reference"].map(rn), n_reference=h["K"],
                            n_overlap=h["hits"], expected=h["expected"], fold=h["fold"], p=h["p"]))
    UNIVERSE = int(h["N"].iloc[0]); n_pb_sig = int(h.loc[h["query"] == DS.label("PB50"), "n"].iloc[0]); NCW = int(h.loc[h["query"] == DS.label("cellwise136"), "n"].iloc[0])
    nl = pd.read_csv(NL, sep="\t"); nl = nl[(nl["mode"] == A_.mode) & (nl["universe_thr"] == A_.null_thr)]
    bn = {"SFARI": "SFARI_S1S2", "SynGO": "SynGO_all", "SynGO_post_only": "SynGO_postsyn_only", "GENCC": "GENCC_NDD"}
    nl = nl[nl["reference"].isin(bn)].assign(reference=lambda t: t["reference"].map(bn), fold_vs_matched=lambda t: t["fold"])
    assert len(nl) == 4 and (nl["n_query"] == NCW).all(), nl
    print(f"mode {A_.mode}: panel A universe {UNIVERSE:,}; panel B null universe {int(nl['universe_n'].iloc[0]):,} (baseMean >= {A_.null_thr})")
figprov.apply_arial()

LAB_CW = f"{NCW}-gene cell-wise (all)"; LAB_PB = f"{n_pb_sig}-gene pseudo-bulk set (padj<0.05)"   # R17: sizes of the mirror
# grouped bars: -log10(p) for 87_all vs PBcore_all across the 3 references
ref_order = ["SFARI_Score1+2", "SynGO_all", "GENCC_NDD"]
grp = {
    LAB_CW: "136_cellwise_all",
    LAB_PB: "PBcore_padj05_all",
}
col = {LAB_CW: "#7f8c8d", LAB_PB: "#c0392b"}

x = np.arange(len(ref_order))
w = 0.38

def _panel_axes(n, sel, figsize, **kw):
    """Return (fig, axes) where only the selected panel lands on the saved figure.

    Non-selected panels are drawn onto throwaway figures, so every panel's drawing
    code runs unchanged and only the one asked for is emitted. sel is None for the
    combined figure.
    """
    import matplotlib.pyplot as _plt
    if sel is None:
        return _plt.subplots(1, n, figsize=figsize, **kw)
    f, a = _plt.subplots(figsize=figsize, constrained_layout=True)
    return f, [a if i == sel else _plt.figure().add_subplot() for i in range(n)]

_SEL = None if A_.panel in ("all", "") else "ABCDEFGH".index(A_.panel.upper())
fig, (ax, ax2) = _panel_axes(2, _SEL, FS, gridspec_kw={"width_ratios": [1.0, 1.2]}, constrained_layout=True)   # Figure S5, 3x1 cell
_FOLDT = []
for i, (label, qname) in enumerate(grp.items()):
    vals, folds = [], []
    for rname in ref_order:
        row = res[(res.query_set == qname) & (res.reference == rname)].iloc[0]
        p = row["p"]
        vals.append(-np.log10(p) if p > 0 else 320.0)
        folds.append(row["fold"])
    bars = ax.bar(x + (i - 0.5) * w, vals, w, label=label, color=col[label],
                  edgecolor="black", linewidth=0.5)
    for b, fo in zip(bars, folds):
        _FOLDT.append(ax.text(b.get_x() + b.get_width() / 2, b.get_height(),
                f"{fo:.2f}×", ha="center", va="bottom", fontsize=6))

ax.axhline(-np.log10(0.05), ls="--", lw=0.8, color="black", alpha=0.6)
ax.text(len(ref_order) - 0.5, -np.log10(0.05), " p=0.05",
        va="bottom", ha="left", fontsize=6, color="black", alpha=0.7)   # R22 (R-L2-78): in the margin right of the bars, clear of the GenCC fold label
ax.set_xlim(-0.55, len(ref_order) - 0.5 + 0.42)
ax.set_xticks(x)
ax.set_xticklabels(["SFARI\n(Score 1+2)", "SynGO\n(all)", "GenCC NDD"], fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_ylabel(f"−log10 p (hypergeometric, N={UNIVERSE:,} expressed)", fontsize=6.5)
ax.set_title(f"{NCW}-gene cell-wise vs {n_pb_sig}-gene pseudo-bulk set (fold labeled)", fontsize=7, loc="left")   # was clipped at the panel edge
ax.set_ylim(0, ax.get_ylim()[1] * 1.28); ax.legend(fontsize=6, frameon=False, loc="upper left")
fig.canvas.draw(); _thr = -np.log10(0.05); _inv = ax.transData.inverted()
for _t in _FOLDT:   # stage 3: a fold label crossed by the dashed p=0.05 line goes just above the line
    _e = _inv.transform(_t.get_window_extent())
    if _e[0][1] <= _thr <= _e[1][1]:
        _t.set_y(_thr + 0.015 * (ax.get_ylim()[1] - ax.get_ylim()[0])); print("fold label moved above the p=0.05 line:", _t.get_text())   # head-room for the key (2026-09-25: at the upper right it sat on the SynGO bars)
ax.spines[["top", "right"]].set_visible(False)

# ---- B: the same overlaps against an expression-matched null (Analysis/2026-09-03_full_reaudit/B_expressed_universe) ----
mn = (pd.read_csv(MATCHED) if A_.mode == "uppercase" else nl).set_index("reference")
order2 = [("SFARI_S1S2", "SFARI\n(Score 1+2)"), ("SynGO_all", "SynGO\n(all)"), ("SynGO_postsyn_only", "SynGO\npostsynaptic-only"), ("GENCC_NDD", "GenCC NDD")]
x2 = np.arange(len(order2))
obs = [mn.loc[k, "observed"] for k, _ in order2]; nul = [mn.loc[k, "null_mean"] for k, _ in order2]
ax2.bar(x2 - w / 2, nul, w, color="#bdc3c7", edgecolor="black", linewidth=0.5, label="expression-matched random sets (mean of 10,000)")
ax2.bar(x2 + w / 2, obs, w, color="#7f8c8d", edgecolor="black", linewidth=0.5, label=f"{NCW}-gene set (observed)")
for xi, (k, _) in zip(x2, order2):
    ax2.text(xi + w / 2, obs[order2.index((k, _))] + 1.0, f"{mn.loc[k, 'fold_vs_matched']:.2f}×\np={mn.loc[k, 'empirical_p']:#.2g}", ha="center", va="bottom", fontsize=6)   # R22 (R-L1-43, R-L2-78): two significant digits as in the legend (p=0.092), raised off the bar
ax2.set_xticks(x2); ax2.set_xticklabels([l for _, l in order2], fontsize=6.5); ax2.tick_params(labelsize=6)
ax2.set_ylabel(f"genes of the {NCW} annotated to the resource", fontsize=6.5)
ax2.set_ylim(0, max(obs + nul) * 1.65)
ax2.set_title(f"{NCW} vs expression-matched random sets (20 bins; fold, empirical p)", fontsize=7, loc="left")
ax2.legend(fontsize=6, frameon=False, loc="upper right")
ax2.spines[["top", "right"]].set_visible(False)
figprov.save_figure(fig, A_.out, inputs=INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S14{A_.panel}: cell-wise sensitivity of gene-set overlaps; mode {A_.mode}" + ("" if A_.mode == "uppercase" else f", null baseMean >= {A_.null_thr}") + f"; figsize={FS}",
                    extra={"mode": A_.mode, "null_universe_thr": A_.null_thr if A_.mode != "uppercase" else None, "panel": A_.panel})
print(f"Saved figure -> {FIG_PNG}")
print(f"Saved figure -> {FIG_PDF}")
