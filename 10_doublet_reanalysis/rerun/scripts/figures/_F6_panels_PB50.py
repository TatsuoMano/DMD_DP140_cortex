#!/usr/bin/env python
"""Fig6 - SCENIC candidate TF regulons of the 136-gene DP140-loss program (3 panels).

Rebuilds Fig6 as individual Arial panels (composite assembled in Illustrator), and
recomputes panel A regulon->136-gene overlap from the pyscenic regulon target lists
(mouse_regulons.csv). Verified: Zfp148 = 13/357 targets in the 136 set, 5 SFARI,
matching the manuscript text. The old fig6_main_revised composite was DejaVu and its
panel A used the 87-gene overlap.

 A: fig6a_master_regulators   - DP140-specific regulons x (n 136-overlap, SFARI subset)
 B: fig6b_hivep2_per_mouse    - Hivep2 regulon AUCell per mouse by genotype
 C: fig6c_regulon_heatmap     - DP140-specific regulons x 12 mice AUCell z-heatmap

Selection is now the DP140-specific mdx23-vs-mdx52 contrast (eBayes-moderated t),
replacing the earlier mdx52-vs-WT selection which conflated DP427 and DP140 loss.
"""
import os  # code release: paths read from the environment (EDITS.md)
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F6_panels_PB50.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import ast, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys as _fp_s, os as _fp_o; _fp_s.path.insert(0, _fp_o.path.expanduser("~/bin")); import figprov

matplotlib.rcParams.update({
    "font.family": "Arial", "font.size": 8, "savefig.dpi": 300,
    "savefig.bbox": None, "pdf.fonttype": 42,
})

RI = (os.environ["DMD_ROOT"] + "/Analysis/2026-04-27_results_inventory")
F6 = DR.mirror("2026-04-27_results_inventory/F6_SCENIC")
REGF = drfig.regulons_file()
OUTD = None   # R17: panel folder only
COL = {"WT": "#7f7f7f", "mdx23": "#3b6db5", "mdx52": "#c0392b"}

# ---- 136 set + SFARI ----
# 2026-09-03 restructure: targets are scored against the 50 per-mouse pseudobulk DESeq2 genes (padj<0.05)
_tiers = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"))
_pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")
_s2g = {g.upper(): g for g in _pb.gene}
S136 = {_s2g[g] for g in _tiers.gene}   # name kept for minimal diff; this is the PB set
assert S136 == DS.pb_sets(_pb)[0]; NPB = len(S136)
sfari = pd.read_csv(f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv")
SFARI = {g.upper() for g in sfari.loc[sfari["gene-score"].isin([1, 2]), "gene-symbol"].dropna()}

# ---- regulon target lists (pyscenic reg.csv) ----
raw = pd.read_csv(REGF, skiprows=3, header=None)
raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]
def parse_targets(s):
    try:
        return set(g for g, _ in ast.literal_eval(s))
    except Exception:
        return set(re.findall(r"'([A-Za-z0-9]+)'", str(s)))
tf_targets = {}
for _, r in raw.iterrows():
    tf_targets.setdefault(r["TF"], set()).update(parse_targets(r["TargetGenes"]))

# ---- DP140-specific regulon selection ---------------------------------------
# WT / mdx23 / mdx52 = control / DP427-loss / DP427+DP140-loss. The DP140-specific
# effect is isolated by the mdx23-vs-mdx52 contrast (shared DP427-null background),
# NOT by the WT>mdx23>mdx52 gradient (which also carries the DP427-loss step).
# Per-mouse pseudo-bulk AUCell (n=4/group), empirical-Bayes variance-moderated t
# (limma; Smyth 2004) across all 192 regulons, raw p<0.05. Confirmed as the final
# analysis with R/limma 3.58.1 (identical prior d0=2.75; Zfp148 p=0.045, Hivep2
# p=0.009): see ../2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140.R and
# F6_limma_dp140_regulon_stats.csv. Reported as candidate regulons (nominal p).
from scipy import special, stats as _st
auc = pd.read_csv(f"{F6}/F6C_per_mouse_AUC.csv")
_INPUTS = [REGF, f"{F6}/F6C_per_mouse_AUC.csv", DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"),
           DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"), f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv"]
reg_cols = [c for c in auc.columns if c not in ("Sample", "Condition")]
M23 = auc.loc[auc.Condition == "mdx23", reg_cols].to_numpy(float)
M52 = auc.loc[auc.Condition == "mdx52", reg_cols].to_numpy(float)
n1 = n2 = 4; dfree = n1 + n2 - 2
diff = M23.mean(0) - M52.mean(0)
s2 = ((M23.var(0, ddof=1) * (n1 - 1)) + (M52.var(0, ddof=1) * (n2 - 1))) / dfree
z = np.log(s2)
e = z - (special.digamma(dfree / 2) - np.log(dfree / 2))
target = e.var(ddof=1) - special.polygamma(1, dfree / 2)
x = 0.5
for _ in range(60):
    x = max(1e-4, x + (special.polygamma(1, x) - target) / (-special.polygamma(2, x)))
d0 = 2 * x
s0_2 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
s2_mod = (d0 * s0_2 + dfree * s2) / (d0 + dfree)
p_mod = 2 * _st.t.sf(np.abs(diff / np.sqrt(s2_mod * (1 / n1 + 1 / n2))), dfree + d0)

def cohend(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / s if s > 0 else 0.0

rows = []
for i, rc in enumerate(reg_cols):
    if p_mod[i] >= 0.05:
        continue
    tf = rc.replace("(+)", "")
    t = tf_targets.get(tf, set())
    ov = [g for g in t if g in S136]
    sf = [g for g in ov if g.upper() in SFARI]
    rows.append(dict(TF=tf, regulon=rc, n_targets=len(t), n_ov=len(ov), n_sfari=len(sf),
                     d=cohend(M23[:, i], M52[:, i]), p=p_mod[i]))
A = pd.DataFrame(rows).sort_values(["n_ov", "n_sfari"], ascending=True).reset_index(drop=True)
# R17: Zfp148 is highlighted when it is a candidate (old data); otherwise Hivep2 (D1), as in Figure 7c
HL = "Zfp148" if "Zfp148" in set(A.TF) else "Hivep2"; print("highlighted:", HL)
sig = A  # alias for downstream panels
print(f"DP140-specific regulons (mdx23-vs-mdx52, eBayes p<0.05): {len(A)}  (eBayes prior d0={d0:.2f})")
print(A[["TF", "n_targets", "n_ov", "n_sfari", "d", "p"]].to_string(index=False))

# ================= Panel A : regulon-to-target NETWORK =================
# TF -> its regulon targets that fall in the 136-gene set (circles; SFARI = triangles).
# Only TFs with >=1 overlapping target are drawn (legend describes connected nodes).
import networkx as nx
G = nx.Graph()
tf_with = A[A["n_ov"] > 0]["TF"].tolist()
tgt_sfari = {}
for tf in tf_with:
    for g in sorted(t for t in tf_targets.get(tf, set()) if t in S136):
        G.add_edge(tf, g)
        tgt_sfari[g] = (g.upper() in {s.upper() for s in SFARI})
# bipartite layout: TFs on the upper row, targets on the lower row, ordered to reduce crossings
_tfs = sorted(tf_with, key=lambda tf: -len([g for g in G.neighbors(tf)]))
_tg = [n for n in G.nodes() if n not in tf_with]
_tg = sorted(_tg, key=lambda g: np.mean([_tfs.index(tf) for tf in G.neighbors(g)]))
pos = {tf: (i / max(1, len(_tfs) - 1), 1.0) for i, tf in enumerate(_tfs)}
pos.update({g: (i / max(1, len(_tg) - 1), 0.0) for i, g in enumerate(_tg)})
fig, ax = plt.subplots(figsize=cell(2, 1), constrained_layout=True)  # 2x1 cell, Cell Reports 3-col grid
# edges
for u, v in G.edges():
    ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color="#cccccc", lw=0.5, zorder=1)
# target nodes: circle (in 136 set), triangle if SFARI
for g in G.nodes():
    if g in tf_with:
        continue
    x, y = pos[g]
    if tgt_sfari.get(g):
        ax.scatter(x, y, marker="^", s=80, color="#ffb300", edgecolor="black", lw=0.5, zorder=3)
    else:
        ax.scatter(x, y, marker="o", s=55, color="#8aa5c8", edgecolor="black", lw=0.4, zorder=3)
    ax.text(x, y - 0.12, g, fontsize=6, ha="center", va="top", fontstyle="italic", zorder=5, rotation=45)
# TF nodes: squares, Zfp148/Hivep2 highlighted red
for tf in tf_with:
    x, y = pos[tf]
    hi = tf == HL
    ax.scatter(x, y, marker="s", s=210 if hi else 150,
               color="#c0392b" if hi else "#4a4a4a", edgecolor="black", lw=0.7, zorder=4)
    ax.text(x, y + 0.14, tf, fontsize=6.5 if hi else 6, ha="center", va="bottom",
            color="black", fontweight="bold", fontstyle="normal", zorder=6)   # R22 (R-L2-81): regulon names in roman, as in the legend and Fig. 7 (italics are for the gene)
from matplotlib.lines import Line2D
leg = [Line2D([0], [0], marker="s", color="w", markerfacecolor="#c0392b", markeredgecolor="black", markersize=6, label=f"TF regulon ({HL})"),
       Line2D([0], [0], marker="s", color="w", markerfacecolor="#4a4a4a", markeredgecolor="black", markersize=5.5, label="TF regulon (other)"),
       Line2D([0], [0], marker="o", color="w", markerfacecolor="#8aa5c8", markeredgecolor="black", markersize=6, label=f"target in the {NPB}-gene pseudo-bulk set"),
       Line2D([0], [0], marker="^", color="w", markerfacecolor="#ffb300", markeredgecolor="black", markersize=7, label="target that is a SFARI 1+2 gene")]
if HL not in tf_with:   # R17: the highlighted regulon has no target in the PB set, so it is not drawn and not in the key
    leg = leg[1:]; leg[0].set_label("TF regulon"); print(f"{HL} has no PB target: no highlighted node")
ax.set_ylim(-0.75, 1.5); ax.set_xlim(-0.08, 1.08)
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=6, frameon=False, handletextpad=0.4, columnspacing=0.8, labelspacing=0.9)   # smaller markers, wider rows (2026-09-25)
ax.set_title(f"Candidate regulons and their targets among the {NPB} pseudo-bulk genes", fontsize=7)
ax.set_xticks([]); ax.set_yticks([])   # R17: hidden ticks sat under the legend in the layout check (as in Figure 7c)
ax.axis("off")
figprov.save_figure(fig, drfig.panel("v4_s21_master_regulators"), inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S21: candidate regulons and their targets among the {NPB} pseudo-bulk genes; highlighted {HL}; figsize {fig.get_size_inches().tolist()}")
plt.close(fig)
print("wrote fig6a_master_regulators (network)")

# ================= Panel B : Hivep2 regulon AUCell per mouse =================
hcol = [c for c in reg_cols if c.lower().startswith("hivep2")][0]
_hi = reg_cols.index(hcol)
hd = cohend(M23[:, _hi], M52[:, _hi]); hp = p_mod[_hi]
auc["geno"] = auc["Condition"]
fig, ax = plt.subplots(figsize=cell(1, 1), constrained_layout=True)  # 1x1 cell
order = ["WT", "mdx23", "mdx52"]
for i, g in enumerate(order):
    v = auc.loc[auc["geno"] == g, hcol].values
    ax.scatter(np.full(len(v), i) + np.linspace(-0.08, 0.08, len(v)), v,
               color=COL[g], s=30, edgecolor="black", lw=0.4, zorder=3)
    ax.plot([i - 0.2, i + 0.2], [v.mean(), v.mean()], color="black", lw=1.4, zorder=4)
ax.set_xticks(range(3)); ax.set_xticklabels(order)
ax.set_ylabel("Hivep2 regulon AUCell activity", fontsize=6.5); ax.tick_params(labelsize=6.5)
ax.set_title(f"Hivep2 regulon\nmdx23 vs mdx52: d={hd:+.2f}, p={hp:.3f}", fontsize=7)
for sp in ["top", "right"]:
    ax.spines[sp].set_visible(False)
pass   # R17: not saved; Figure 7d is drawn by _F6_v4_fig7d_hivep2.py (M12 hook)
plt.close(fig)
print("Hivep2 per-mouse panel not saved (Figure 7d has its own script)")

# ================= Panel C : 18-regulon x 12-mouse z-heatmap =================
sig_cols = [c for c in auc.columns if c.replace("(+)", "") in set(A["TF"]) or c in set(sig["regulon"])]
# order regulons by DP140-specific (mdx23-vs-mdx52) effect, mice by genotype
reg_order = sig.sort_values("d")["regulon"].tolist()
reg_order = [c for c in reg_order if c in auc.columns]
mouse_order = auc.sort_values("Condition").reset_index(drop=True)
M = mouse_order[reg_order].to_numpy(float).T          # regulons x mice
Mz = (M - M.mean(axis=1, keepdims=True)) / (M.std(axis=1, keepdims=True) + 1e-9)
# v4 options (2026-09-29): --heatmap-figsize W H and --heatmap-out PATH redraw this panel on another page
# (Figure 7B of trial v4, 2x1 cell). Without them the output is the third-version panel.
import argparse as _argparse
_hp = _argparse.ArgumentParser(); _hp.add_argument("--heatmap-figsize", nargs=2, type=float); _hp.add_argument("--heatmap-out")
_HA, _ = _hp.parse_known_args()
_HFS = tuple(_HA.heatmap_figsize) if _HA.heatmap_figsize else cell(3, 1)
fig, ax = plt.subplots(figsize=_HFS, constrained_layout=True)  # 3x1 cell unless --heatmap-figsize
im = ax.imshow(Mz, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_yticks(range(len(reg_order)))
ax.set_yticklabels([r.replace("(+)", "") for r in reg_order], fontsize=6, fontstyle="normal")   # R24 (R-L2-29): regulon names roman
ax.set_xticks(range(len(mouse_order)))
ax.set_xticklabels(mouse_order["Sample"], rotation=90, fontsize=6)
for i, g in enumerate(mouse_order["Condition"]):
    ax.add_patch(plt.Rectangle((i - 0.5, -1.2), 1, 0.6, color=COL[g], clip_on=False))
ax.set_title(f"Per-animal mean AUCell activity of the {len(reg_order)} candidate regulons (row z score)", fontsize=7, pad=12)   # R24 (R-L2-33): 2 pt more between title and genotype bar; R-L7-03 wording (per-animal mean of nucleus AUCell, z score)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label("row z score", fontsize=6.5); cb.ax.tick_params(labelsize=6)
figprov.save_figure(fig, drfig.panel(_HA.heatmap_out or "v4_fig7b_regulon_heatmap"), inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=("Figure 7A per-mouse AUCell activity of the candidate regulons (row z-score)" if not _HA.heatmap_out else f"Figure 7b (R17, {DR.VARIANT} mirror) per-mouse AUCell activity of the candidate regulons (row z-score); figsize={_HFS}; rows {[r.replace('(+)', '') for r in reg_order]}; vmin -2 vmax 2"))
plt.close(fig)
print("wrote fig6c_regulon_heatmap")
