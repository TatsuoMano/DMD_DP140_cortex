#!/usr/bin/env python3
"""Figure 5C (trial v4): STRING v12 (mouse, combined score >= 0.4) interactions among the 136
cell-wise genes, queried without added genes (LB2). The 75 genes with at least one edge are drawn;
the 61 genes without an edge are not. Node fill = direction on Dp140 loss (113 Down / 23 Up),
black outline = also significant per animal (pseudo-bulk DESeq2 padj < 0.05), node size = degree.

Drawing procedure from Manuscript/Figures/figures_for_final/_F4C_string_PB50.py (colors, edge
style, node-size-by-degree, the ring label placement that keeps each label touching its own node).
Page: the full width of Figure 5A (fig4a_ranked_shift_three_contrasts, 6.85 in), 3.5 in tall
(<= 100 mm). Layout is deterministic (Kamada-Kawai, then a seeded overlap-removal pass).
The expression-matched null of LB2 is not drawn (reported in results/FC_REPORT.md).
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig5c_string_136.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
HERE = None
EDGES = DR.mirror("2026-09-29_cellwise_primary/results/LB2/S136_edges.tsv")
COMPS = DR.mirror("2026-09-29_cellwise_primary/results/LB2/S136_components.tsv")
MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")      # direction and pseudo-bulk padj of each of the 136
OUT = drfig.panel("v4_fig5c_string_136")
N = drfig.counts()["cw_called"]
FIGSIZE = (6.85, 3.50)
AX_RECT = [0.005, 0.02, 0.79, 0.90]   # network axes; legend in the column at the right
SEED = 20260929
COL_D, COL_U = "#E69F00", "#009E73"   # direction pair shared with Figure 3B
FS_LAB = 6.0

figprov.apply_arial()
plt.rcParams.update({"pdf.fonttype": 42, "savefig.dpi": 300})

e = pd.read_csv(EDGES, sep="\t")
e = e[e.combined_score >= 0.4]
comps = pd.read_csv(COMPS, sep="\t")
mem = pd.read_csv(MEM, sep="\t").set_index("gene")
G = nx.Graph()
for _, r in e.iterrows():
    G.add_edge(r.gene_A, r.gene_B, w=float(r.combined_score))
n_edge_genes = G.number_of_nodes()
print("genes with an edge, edges:", n_edge_genes, G.number_of_edges())
assert int((comps["size"] == 1).sum()) == N - n_edge_genes and len(mem) == N
cc = sorted(nx.connected_components(G), key=len, reverse=True)
assert [len(c) for c in cc] == [int(s) for s in comps.loc[comps["size"] > 1, "size"]]
deg = dict(G.degree())
direc = {n: mem.loc[n, "direction"] for n in G}
pbsig = {n: bool(pd.notna(mem.loc[n, "PB_padj"]) and mem.loc[n, "PB_padj"] < 0.05) for n in G}
size = {n: 10 + 7 * deg[n] for n in G}           # points^2

fig = plt.figure(figsize=FIGSIZE)
ax = fig.add_axes(AX_RECT)
W, H = FIGSIZE[0] * AX_RECT[2], FIGSIZE[1] * AX_RECT[3]   # axes size in inches; layout is done in inches

# ---- initial layout: main component by Kamada-Kawai in the left part, small components in a column
rng = np.random.default_rng(SEED)
main = G.subgraph(cc[0])
p0 = nx.kamada_kawai_layout(main, pos=nx.spring_layout(main, seed=SEED))
P = np.array([p0[n] for n in main])
P = (P - P.min(0)) / (P.max(0) - P.min(0))
MAIN_W = W * 0.86
pos = {n: np.array([0.35 + P[i, 0] * (MAIN_W - 0.7), 0.25 + P[i, 1] * (H - 0.5)]) for i, n in enumerate(main)}
small = cc[1:]
xs = MAIN_W + 0.25
ys = np.linspace(H - 0.45, 0.45, len(small))
for c, y in zip(small, ys):
    sub = G.subgraph(c)
    order = list(nx.dfs_preorder_nodes(sub, source=sorted(c, key=lambda n: (-deg[n], n))[0]))
    for j, n in enumerate(order):
        pos[n] = np.array([xs + 0.08 * (j % 2), y + 0.22 - 0.22 * j])

# ---- label sizes (inches) for the overlap-removal pass
fig.canvas.draw(); rr = fig.canvas.get_renderer()
lab_wh = {}
for n in G:
    t = fig.text(0, 0, n, fontsize=FS_LAB, fontstyle="italic"); bb = t.get_window_extent(rr); t.remove()
    lab_wh[n] = (bb.width / fig.dpi, bb.height / fig.dpi)
rad = {n: np.sqrt(size[n]) / 2 / 72 for n in G}

def box(n):   # half-width/half-height reserved around a node: node plus its label on either side
    w, h = lab_wh[n]
    return (max(rad[n] + 0.02, w * 0.55) + 0.02, rad[n] + h * 0.55 + 0.02)

anchor = {n: pos[n].copy() for n in main}
names = list(G.nodes())
for it in range(400):
    moved = 0.0
    for i in range(len(names)):
        a = names[i]; ba = box(a)
        for j in range(i + 1, len(names)):
            b = names[j]; bb_ = box(b)
            d = pos[b] - pos[a]
            ox = ba[0] + bb_[0] - abs(d[0]); oy = ba[1] + bb_[1] - abs(d[1])
            if ox > 0 and oy > 0:
                if ox / (ba[0] + bb_[0]) < oy / (ba[1] + bb_[1]):
                    s = np.sign(d[0]) or rng.choice([-1, 1]); step = np.array([ox * 0.5 * s, 0])
                else:
                    s = np.sign(d[1]) or rng.choice([-1, 1]); step = np.array([0, oy * 0.5 * s])
                pos[a] -= step * 0.5; pos[b] += step * 0.5; moved += abs(step).sum()
    for n in main:          # weak pull back towards the Kamada-Kawai position keeps the shape
        pos[n] += 0.02 * (anchor[n] - pos[n])
    for n in G:             # stay inside the axes
        bx, by = box(n)
        pos[n][0] = np.clip(pos[n][0], bx, W - bx); pos[n][1] = np.clip(pos[n][1], by, H - by)
    if moved < 1e-3:
        break
print(f"overlap removal: {it + 1} iterations, residual move {moved:.4f} in")

ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
for u, v in G.edges():
    ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color="black", alpha=0.25, lw=0.5, zorder=1)
nl = list(G.nodes())
ax.scatter([pos[n][0] for n in nl], [pos[n][1] for n in nl], s=[size[n] for n in nl],
           c=[COL_D if direc[n] == "Down" else COL_U for n in nl],
           edgecolors=["black" if pbsig[n] else "white" for n in nl],
           linewidths=[0.9 if pbsig[n] else 0.4 for n in nl], zorder=3)

# ---- labels: ring placement from _F4C_string_PB50.py (each label touches its own node)
fig.canvas.draw(); rr = fig.canvas.get_renderer(); px = fig.dpi / 72.0
PD = {n: np.array(ax.transData.transform(pos[n])) for n in G}
RAD = {n: np.sqrt(size[n]) / 2 * px for n in G}
segs = [(PD[u], PD[v]) for u, v in G.edges()]
axbb = ax.get_window_extent(rr); placed = []
def _near(bb, c):
    dx = max(bb.x0 - c[0], 0, c[0] - bb.x1); dy = max(bb.y0 - c[1], 0, c[1] - bb.y1); return np.hypot(dx, dy)
worst = 0
_FIX = {"Adcy9": 90}   # R24 (R-L2-55): ring angle (degrees) fixed for these labels
for n in sorted(G.nodes(), key=lambda n: -deg[n]):
    nb = [PD[m] for m in G.neighbors(n)]; away = PD[n] - np.mean(nb, axis=0)
    away = away / (np.linalg.norm(away) or 1)
    best = None
    for a in np.deg2rad([_FIX[n]] if n in _FIX else np.arange(0, 360, 15)):   # R24 (R-L2-55): Adcy9 fixed above its node; at the best-scoring ring place (lower left) it sat between its node and Dlgap2
        u = np.array([np.cos(a), np.sin(a)]); anc = PD[n] + u * (RAD[n] + 1.0 * px)
        ha = "left" if u[0] > 0.38 else ("right" if u[0] < -0.38 else "center")
        va = "bottom" if u[1] > 0.38 else ("top" if u[1] < -0.38 else "center")
        t = ax.text(*ax.transData.inverted().transform(anc), n, ha=ha, va=va, fontsize=FS_LAB, fontstyle="italic")
        bb = t.get_window_extent(rr); t.remove(); pen = 0.0
        for m in G.nodes():
            if m == n: continue
            d = _near(bb, PD[m])
            if d < RAD[m] + 0.5 * px: pen += 1000
            elif d < RAD[m] + 4 * px: pen += 200
        for p0_, p1_ in segs:
            for tt in np.linspace(0.08, 0.92, 24):
                q = p0_ + tt * (p1_ - p0_)
                if bb.x0 <= q[0] <= bb.x1 and bb.y0 <= q[1] <= bb.y1: pen += 6
        for ob in placed:
            g_ = 1.5 * px   # small gap so neighbouring labels do not touch
            ox = min(bb.x1, ob.x1) + g_ - max(bb.x0, ob.x0); oy = min(bb.y1, ob.y1) + g_ - max(bb.y0, ob.y0)
            pen += 2000 if (ox > 0 and oy > 0) else 0
        if bb.x0 < axbb.x0 or bb.x1 > axbb.x1 or bb.y0 < axbb.y0 or bb.y1 > axbb.y1: pen += 500
        pen -= 3 * float(u @ away)
        if best is None or pen < best[0]: best = (pen, anc, ha, va, bb)
    ax.text(*ax.transData.inverted().transform(best[1]), n, ha=best[2], va=best[3], fontsize=FS_LAB,
            fontstyle="italic", color="#333", zorder=4)
    placed.append(best[4]); worst = max(worst, best[0])
print(f"label placement: worst penalty {worst:.0f} (>=1000 would mean a label on a node or a label)")

n_down = sum(1 for n in G if direc[n] == "Down"); n_up = n_edge_genes - n_down; n_pb = sum(pbsig.values())
fig.text(AX_RECT[0] + 0.005, 0.975, f"STRING interactions among the {N} genes (score ≥ 0.4)", fontsize=7, va="top", ha="left")
h = [Line2D([0], [0], marker="o", ls="", ms=6, mfc=COL_D, mec="white", mew=0.4, label=f"lower in mdx52 ({n_down})"),
     Line2D([0], [0], marker="o", ls="", ms=6, mfc=COL_U, mec="white", mew=0.4, label=f"higher in mdx52 ({n_up})"),
     Line2D([0], [0], marker="o", ls="", ms=6, mfc="#dddddd", mec="black", mew=0.9, label=f"pseudo-bulk padj < 0.05 ({n_pb})")]
for d_ in (1, 5, max(deg.values())):   # R24 (R-L2-55): the key ends at the largest degree drawn (14), not 15
    h.append(Line2D([0], [0], marker="o", ls="", ms=np.sqrt(10 + 7 * d_), mfc="#bbbbbb", mec="white", mew=0.4, label=f"degree {d_}"))
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(AX_RECT[0] + AX_RECT[2] + 0.005, AX_RECT[1] + AX_RECT[3]),
           frameon=False, fontsize=6, handletextpad=0.5, labelspacing=1.0, borderaxespad=0)

figprov.save_figure(
    fig, OUT, inputs=[EDGES, COMPS, MEM], script=__file__, savefig_kwargs={"bbox_inches": None},
    extra={"layout_seed": SEED, "layout": "kamada_kawai + overlap removal", "node_size": "10 + 7*degree pt^2"},
    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S14C: STRING v12 network of the {N} cell-wise genes ({n_edge_genes} with an edge drawn, "
         f"{N - n_edge_genes} isolates not drawn); fill = direction, black outline = pseudo-bulk padj<0.05, size = degree.")
print(f"drawn {n_edge_genes} genes (Down {n_down}, Up {n_up}), PB padj<0.05 outlined {n_pb}; components {[len(c) for c in cc]}")
print("max degree", sorted(deg.items(), key=lambda x: -x[1])[:6])
