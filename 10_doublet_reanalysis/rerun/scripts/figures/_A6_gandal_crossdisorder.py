#!/usr/bin/env python3
"""
A6: PsychENCODE/Gandal cross-disorder concordance.

Tests whether the 136-gene mouse DP140-loss set shifts in the SAME direction in
human ASD cortex bulk transcriptome, and whether that concordance is ASD-specific
vs SCZ/BD.

DATA SOURCE (real, published):
  Gandal MJ et al. 2018 Science 359:693-697,
  "Shared molecular neuropathology across major psychiatric disorders parallels
   polygenic overlap."
  GitHub: mgandal/Shared-molecular-neuropathology-across-major-psychiatric-disorders-parallels-polygenic-overlap
  File: results/tables/Manuscript/TableS1 - Microarray Meta-Analyses.csv
  Columns: hgnc_symbol, {ASD,SCZ,BD,MDD,AAD,IBD}.beta_log2FC / .P.value / .FDR
  Downloaded raw to gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv

NO expression values are fabricated. Every log2FC/FDR is read from that file.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_A6_gandal_crossdisorder.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys, argparse
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out"); A_ = ap.parse_args()
FS = tuple(A_.figsize)

ANALYSIS_DIR = (os.environ["DMD_ROOT"] + "/Analysis/2026-06-19_additional_9_analyses")
GANDAL = os.path.join(ANALYSIS_DIR, "gandal_2022",
                      "Gandal2018_TableS1_Microarray_MetaAnalyses.csv")
F3 = DR.mirror(DS.F3)
NCW = drfig.counts()["cw_called"]
OUT_CSV = None   # R17: the table is not written (an original analysis folder)
FIG_DIR = None   # R17: --out required

# The SFARI subset is computed from the current gene set rather than hardcoded. The list that
# used to sit here held 19 symbols from the 87-gene era: it contained HOMER1, CADPS2, CAMK4,
# CNTN4 and MYO16, none of which are members of the 136-gene set, and omitted 16 that are.
import pandas as _pd
_SFARI_CSV = ((os.environ["DMD_ROOT"] + "/Analysis/2026-04-27_results_inventory/") +
              "public_gene_lists/SFARI/sfari_gene_20260428.csv")
_sf = _pd.read_csv(_SFARI_CSV)
SFARI_SCORE12 = {str(g).upper() for g in
                 _sf.loc[_sf["gene-score"].isin([1, 2]), "gene-symbol"].dropna()}

# ---------------------------------------------------------------------------
# 1-3. Load the 136-gene set and join it to the Gandal table through MGI strict one-to-one orthologs
# ---------------------------------------------------------------------------
# r4c 2026-09-28 (PD-r4-282 follow-up): the join is the one the Supplementary Methods describe. Each mouse gene
# takes its MGI strict one-to-one human ortholog (2026-09-24_mgi_strict_orthology, load_map), which is located in
# the Gandal table by Ensembl gene ID, else by Entrez ID, else by approved or previous HGNC symbol. The earlier
# join (uppercased mouse symbol with four legacy aliases on hgnc_symbol) is kept in _backup_r4c_2026-09-28/.
# Every located gene reaches exactly one row (checked below), so no duplicate rows need combining.
# SFARI membership is taken on the ortholog's HGNC ID (analysis_01_reference_sets.hgnc_sets), as in the Methods join.
MGI_DIR = (os.environ["DMD_ROOT"] + "/Analysis/2026-09-24_mgi_strict_orthology")
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))   # R17: the retargeted copies (orthology map of the mirror)
from analysis_00_orthology_map import load_map, OUT_MAP
from analysis_01_reference_sets import hgnc_sets
HGNC_TXT = os.path.join(MGI_DIR, "data", "hgnc_complete_set.txt")
MAP = load_map().set_index("gene")
HG = pd.read_csv(HGNC_TXT, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")
SFARI_HGNC = set(hgnc_sets()["SFARI"])

f3 = pd.read_csv(F3)
f3 = f3[f3["dp140_effect"] != "NS"].copy()  # v5 CSV adds 185 NS rows; keep only the 136 DP140-effect genes
f3 = f3[["gene", "dp140_effect", "avg_log2FC"]].reset_index(drop=True)
f3["dp140_loss_sign"] = f3["dp140_effect"].map({"DP140_loss_Down": -1, "DP140_loss_Up": 1})
assert f3["dp140_loss_sign"].notna().all(), "unexpected dp140_effect value"
print(f"F3 gene set: {len(f3)} genes "
      f"({(f3.dp140_loss_sign<0).sum()} Down, {(f3.dp140_loss_sign>0).sum()} Up)")

g = pd.read_csv(GANDAL).reset_index(drop=True)
g = g.rename(columns={g.columns[0]: "rowidx"})
disorders = ["ASD", "SCZ", "BD"]
for d in disorders:
    assert f"{d}.beta_log2FC" in g.columns, f"missing {d}.beta_log2FC"
    assert f"{d}.FDR" in g.columns, f"missing {d}.FDR"
g["_ent"] = g["entrezgene"].map(lambda v: str(int(v)) if pd.notna(v) else "")
g["_sym"] = g["hgnc_symbol"].fillna("").astype(str).str.upper()
print(f"Gandal table: {len(g)} rows")

rows, routes, hsym, is_sf = [], [], [], []
for gene in f3["gene"]:
    h = MAP["strict_human_hgnc"].get(gene, ""); h = "" if pd.isna(h) else h
    r, route = [], "no strict ortholog" if not h else "unmatched"
    if h:
        ens = HG["ensembl_gene_id"].get(h, ""); ent = HG["entrez_id"].get(h, "")
        syms = [HG["symbol"].get(h, "").upper()] + [x.upper() for x in HG["prev_symbol"].get(h, "").split("|") if x]
        r = g.index[g["ensembl_gene_id"] == ens].tolist() if ens else []
        if r: route = "ensembl"
        else:
            r = g.index[g["_ent"] == ent].tolist() if ent else []
            if r: route = "entrez"
            else:
                r = g.index[g["_sym"].isin([x for x in syms if x])].tolist()
                if r: route = "symbol"
    assert len(r) <= 1, f"{gene} reaches {len(r)} Gandal rows"
    rows.append(r[0] if r else None); routes.append(route)
    hsym.append(HG["symbol"].get(h, "") if h else ""); is_sf.append(bool(h) and h in SFARI_HGNC)
f3["human_symbol"] = hsym; f3["join_route"] = routes; f3["is_sfari"] = is_sf
m = f3.copy()
for c in ["hgnc_symbol"] + [f"{d}.{k}" for d in disorders for k in ("beta_log2FC", "FDR")]:
    m[c] = [g.at[i, c] if i is not None else np.nan for i in rows]
mapped = pd.Series([i is not None for i in rows])
unmapped_genes = m.loc[~mapped.values, "gene"].tolist()
print(f"\nMapped to Gandal: {int(mapped.sum())} / {len(m)}; routes {m['join_route'].value_counts().to_dict()}")
print(f"Unmapped: {unmapped_genes}")

# build output frame
out = pd.DataFrame({
    "gene": m["gene"],
    "human_symbol": m["human_symbol"],
    "dp140_effect": m["dp140_effect"],
    "dp140_loss_sign": m["dp140_loss_sign"],
    "mouse_avg_log2FC": m["avg_log2FC"],
    "ASD_log2FC": m["ASD.beta_log2FC"],
    "ASD_FDR": m["ASD.FDR"],
    "SCZ_log2FC": m["SCZ.beta_log2FC"],
    "SCZ_FDR": m["SCZ.FDR"],
    "BD_log2FC": m["BD.beta_log2FC"],
    "BD_FDR": m["BD.FDR"],
})
for d in disorders:
    conc = (np.sign(out["dp140_loss_sign"]) == np.sign(out[f"{d}_log2FC"]))
    conc = conc.astype("float")  # allow NaN
    # if disorder log2FC missing or exactly 0, concordance undefined -> NaN
    bad = out[f"{d}_log2FC"].isna() | (out[f"{d}_log2FC"] == 0)
    conc[bad.values] = np.nan
    out[f"{d}_concordant"] = conc

# write CSV (spec column order)
csv_cols = ["gene", "dp140_effect", "dp140_loss_sign",
            "ASD_log2FC", "ASD_FDR", "SCZ_log2FC", "BD_log2FC",
            "ASD_concordant", "SCZ_concordant", "BD_concordant"]
out_csv = out[["gene", "dp140_effect", "dp140_loss_sign", "ASD_log2FC",
               "ASD_FDR", "SCZ_log2FC", "BD_log2FC", "ASD_concordant",
               "SCZ_concordant", "BD_concordant"]].copy()
pass   # R17: no table written

# ---------------------------------------------------------------------------
# 4. Concordance stats
# ---------------------------------------------------------------------------
def concordance_stats(df, disorder):
    col = f"{disorder}_concordant"
    valid = df[col].dropna()
    n = len(valid)
    k = int(valid.sum())
    pct = 100.0 * k / n if n else np.nan
    # two-sided binomial test, H0 p=0.5
    if n:
        p = stats.binomtest(k, n, 0.5, alternative="two-sided").pvalue
    else:
        p = np.nan
    return n, k, pct, p

def spearman_dir(df, disorder):
    """Spearman between (mouse DP140-loss-direction-signed |mouse log2FC|) and
    human disorder log2FC. We use the mouse log2FC re-signed to the DP140-loss
    direction so that a positive value = 'goes up when DP140 lost'."""
    sub = df.dropna(subset=[f"{disorder}_log2FC"]).copy()
    # mouse direction in DP140-loss frame: dp140_loss_sign * |mouse avg_log2FC|
    mouse_dir = sub["dp140_loss_sign"] * sub["mouse_avg_log2FC"].abs()
    human = sub[f"{disorder}_log2FC"]
    if len(sub) >= 3:
        rho, p = stats.spearmanr(mouse_dir, human)
    else:
        rho, p = np.nan, np.nan
    return rho, p, len(sub)

print("\n=== FULL 136-gene set ===")
full_stats = {}
for d in disorders:
    n, k, pct, p = concordance_stats(out, d)
    full_stats[d] = (n, k, pct, p)
    print(f"{d}: {k}/{n} concordant = {pct:.1f}%  binom p={p:.3g}")

rho_asd, p_asd, n_asd = spearman_dir(out, "ASD")
print(f"\nSpearman (mouse DP140-loss dir vs human ASD log2FC), full set: "
      f"rho={rho_asd:.3f}, p={p_asd:.3g}, n={n_asd}")
rho_scz, p_scz, _ = spearman_dir(out, "SCZ")
rho_bd, p_bd, _ = spearman_dir(out, "BD")
print(f"Spearman SCZ: rho={rho_scz:.3f}, p={p_scz:.3g}")
print(f"Spearman BD : rho={rho_bd:.3f}, p={p_bd:.3g}")

# ---------------------------------------------------------------------------
# 5. SFARI Score 1+2 subset of the current gene set
# ---------------------------------------------------------------------------
out["is_sfari"] = m["is_sfari"].values
sfari = out[out["is_sfari"]].copy()
print(f"\n=== SFARI Score 1+2 subset (n in the 136-gene set with a Gandal match: {len(sfari)}) ===")
sfari_stats = {}
for d in disorders:
    n, k, pct, p = concordance_stats(sfari, d)
    sfari_stats[d] = (n, k, pct, p)
    print(f"{d}: {k}/{n} concordant = {pct:.1f}%  binom p={p:.3g}")
rho_asd_s, p_asd_s, n_asd_s = spearman_dir(sfari, "ASD")
print(f"Spearman ASD (SFARI subset): rho={rho_asd_s:.3f}, p={p_asd_s:.3g}, n={n_asd_s}")

# ---------------------------------------------------------------------------
# 6. Figure: grouped bar of % concordance
# ---------------------------------------------------------------------------
ASD_ORANGE = "#e67e22"
GREY = "#95a5a6"
DGREY = "#7f8c8d"

figprov.apply_arial()
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # r4 N39, 2026-09-27
fig, axes = plt.subplots(1, 2, figsize=FS, sharey=True, constrained_layout=True)   # Figure S8, 3x1 cell
n_sf_set = len(sfari)
panels = [(f"{NCW}-gene cell-wise signature (n={NCW})", full_stats),
          (f"SFARI Score 1+2 members of the signature (n={len(sfari)})", sfari_stats)]

for ax, (title, st) in zip(axes, panels):
    xs = np.arange(len(disorders))
    pcts = [st[d][2] for d in disorders]
    colors = [ASD_ORANGE if d == "ASD" else GREY for d in disorders]
    bars = ax.bar(xs, pcts, color=colors, edgecolor="black", linewidth=0.8, width=0.62)
    ax.axhline(50, color="black", ls="--", lw=0.9, alpha=0.7)
    ax.set_xticks(xs)
    ax.set_xticklabels(disorders, fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_ylim(0, 100)
    ax.set_title(title, fontsize=7)
    ax.set_ylabel("% concordant with Dp140-loss direction", fontsize=6.5)
    for i, d in enumerate(disorders):
        n, k, pct, p = st[d]
        # significance annotation
        ptxt = pfmt(p)   # two significant digits, exponent form below 0.001, as in the legend (r4 N39, 2026-09-27)
        ax.text(i, pcts[i] + 2.5, f"{pct:.1f}%\n{k}/{n}\n{ptxt}",
                ha="center", va="bottom", fontsize=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[1].set_ylabel("")
# r4 PD-r4-418: the concordance expected from the two sign margins alone (independence), full set, ASD
_v = out.dropna(subset=["ASD_concordant"]); _a = float((_v.dp140_loss_sign < 0).mean()); _q = float((_v.ASD_log2FC < 0).mean())
EXP_ASD = 100 * (_a * _q + (1 - _a) * (1 - _q))   # R17: old assert 64.1 is of the old set
axes[0].hlines(EXP_ASD, -0.31, 0.31, color="black", lw=0.9, ls=":", zorder=4)
axes[0].text(0, EXP_ASD - 1.5, f"{EXP_ASD:.1f}%\nexpected", ha="center", va="top", fontsize=6)
print(f"ASD expected concordance under independence: {EXP_ASD:.2f}% (mouse down {_a:.3f}, ASD down {_q:.3f})")
pdf = drfig.panel(A_.out)
figprov.save_figure(fig, pdf, inputs=[GANDAL, F3, _SFARI_CSV, OUT_MAP, HGNC_TXT], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S16 Gandal 2018 cross-disorder directional concordance, MGI strict 1:1 join (Ensembl, else Entrez, else HGNC symbol); figsize={FS}")

# ---------------------------------------------------------------------------
# Summary block
# ---------------------------------------------------------------------------
print("\n================ SUMMARY ================")
print(f"Genes mapped to Gandal table: {mapped.sum()}/{len(m)}; unmapped: {unmapped_genes}")
print("FULL 87:")
for d in disorders:
    n, k, pct, p = full_stats[d]
    print(f"  {d}: {pct:.1f}% ({k}/{n}), binom p={p:.3g}")
print(f"  Spearman ASD rho={rho_asd:.3f} p={p_asd:.3g} (n={n_asd})")
print("SFARI-19:")
for d in disorders:
    n, k, pct, p = sfari_stats[d]
    print(f"  {d}: {pct:.1f}% ({k}/{n}), binom p={p:.3g}")
print(f"  Spearman ASD rho={rho_asd_s:.3f} p={p_asd_s:.3g} (n={n_asd_s})")
