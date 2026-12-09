#!/usr/bin/env python3
"""A2 STRING PPI on the 136-gene DP140-loss set (fresh live query, mouse 10090).
Overwrites Fig04/fig4_STRING_PPI_network. Run with `python`."""
import os  # code release: paths read from the environment (EDITS.md)
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F4C_string_PB50.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext
import csv, json, collections, pathlib
import requests, argparse
_ap = argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args(); _A.out = drfig.panel(_A.out)
import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

plt.rcParams.update({"font.family":["Arial"],"mathtext.fontset":"custom","mathtext.rm":"Arial","mathtext.it":"Arial:italic","mathtext.bf":"Arial:bold",  # superscripts via mathtext mapped to Arial, so no second font is embedded
    "font.size":9,"axes.titlesize":10,
    "savefig.dpi":300,"savefig.bbox":None,"pdf.fonttype":42,
    "axes.spines.top":False,"axes.spines.right":False})
arial_mathtext()   # after the rcParams block, so mathtext.default stays regular
ROOT=pathlib.Path((os.environ["DMD_ROOT"]))
TIERS=pathlib.Path(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"))
OUT=None   # R17: --out required
JOUT=pathlib.Path(DR.mirror("2026-09-29_cellwise_primary/results/LB2/PB50_edges.tsv")); APIJ=DR.mirror("2026-09-29_cellwise_primary/results/LB2/api_reference.json")

# 2026-09-03 restructure: the 50 per-mouse pseudobulk DESeq2 genes (padj<0.05); no query additions
import pandas as _pd
_pb=_pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")
_s2g={g.upper():g for g in _pb.gene}
e=list(csv.DictReader(open(TIERS)))
eff={_s2g[x["gene"]]:("DP140_loss_Down" if float(x["PB_log2FC_mdx23_vs_mdx52"])>0 else "DP140_loss_Up") for x in e}
genes=list(eff)
ids="%0d".join(genes)
base="https://string-db.org/api"
# R17: edges and PPI enrichment of the LB2 STRING v12 query of the mirror (no live query, nothing written)
_api=json.load(open(APIJ)); assert _api["PB"]["n_query"]==len(genes), (_api["PB"]["n_query"], len(genes))
ppi=_api["PB"]["ppi_enrichment"]
net=[{"preferredName_A":r["gene_A"],"preferredName_B":r["gene_B"],"score":r["combined_score"]} for r in csv.DictReader(open(JOUT), delimiter="\t")]
G=nx.Graph()
for x in net:
    if float(x["score"])>=0.4: G.add_edge(x["preferredName_A"],x["preferredName_B"],w=float(x["score"]))
comps=sorted(nx.connected_components(G),key=len,reverse=True)
main=comps[0] if comps else set()
ppi_p=ppi["p_value"]
def _sci(v):  # 1.5e-04 -> mathtext 1.5×10^-4, rendered in Arial through the custom fontset (no second font)
    m, e = f"{v:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"
ppi_p_str=pfmt(ppi_p, prefix="")   # 1.5×10⁻⁴ in Arial-mapped mathtext, as in the legend
print(f"{len(genes)} genes | PPI {ppi['number_of_edges']} vs {ppi['expected_number_of_edges']} expected, p={ppi_p_str} | "
      f"{G.number_of_nodes()} nodes, {len(comps)} components, largest CC={len(main)}")

def color(n):
    if n in("Cadm1","Nectin3"): return "#16a085"
    return "#E69F00" if eff.get(n)=="DP140_loss_Down" else "#009E73"   # direction pair shared with Figure 3B (r4 PD-r4-389)
pos=nx.spring_layout(G,seed=7,k=1.1)
# R22 (R-L2-30): a node lying on an edge it is not part of (Dcx on Pde10a-Pde8b) is moved off that edge, perpendicular to it
_span=max(np.ptp([v[0] for v in pos.values()]), np.ptp([v[1] for v in pos.values()])); _thr=0.09*_span
for _it in range(50):
    _mv=False
    for _u,_v in G.edges():
        _a,_b=np.asarray(pos[_u],float),np.asarray(pos[_v],float); _d=_b-_a; _L=np.hypot(*_d)
        for _w in G.nodes():
            if _w in (_u,_v): continue
            _c=np.asarray(pos[_w],float); _t=float((_c-_a)@_d)/_L**2
            if not 0.05<_t<0.95: continue
            _q=_a+_t*_d; _r=_c-_q; _dist=np.hypot(*_r)
            if _dist<_thr:
                _n=_r/_dist if _dist>1e-9 else np.array([-_d[1],_d[0]])/_L
                pos[_w]=_q+_n*_thr*1.05; _mv=True; print(f"  R22: moved {_w} off the edge {_u}-{_v} ({_dist/_span:.3f} -> {_thr*1.05/_span:.3f} of the span)")
    if not _mv: break
fig,ax=plt.subplots(figsize=tuple(_A.figsize) if _A.figsize else cell(1, 1))
nx.draw_networkx_edges(G,pos,ax=ax,alpha=0.25,width=0.6)
deg=dict(G.degree())
nx.draw_networkx_nodes(G,pos,ax=ax,node_color=[color(n) for n in G.nodes()],
    node_size=[30+18*deg[n] for n in G.nodes()],edgecolors="white",linewidths=0.4)
hubs=[n for n in G.nodes() if deg[n]>=1]
import sys,os; sys.path.insert(0,os.path.expanduser("~/bin")); import figprov
ax.set_xlim(min(v[0] for v in pos.values())-0.35, max(v[0] for v in pos.values())+0.35); ax.set_ylim(min(v[1] for v in pos.values())-0.3, max(v[1] for v in pos.values())+0.3)
fig.subplots_adjust(left=0.02,right=0.98,top=0.79,bottom=0.12)   # two title lines plus the exponent (2026-09-25)
# r4 PD-r4-396: each label touches its own node. The offset ladder of label_points put the Egr3 label (up) beside
# the Ptk2 node (down). Candidates sit on a ring just outside the node; a candidate is penalised for covering or
# sitting next to another node, for covering an edge or a placed label, and for leaving the axes.
def _touch_labels():
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); px = fig.dpi / 72.0
    P = {n: np.array(ax.transData.transform(pos[n])) for n in G.nodes()}
    RAD = {n: np.sqrt(30 + 18 * deg[n]) / 2 * px for n in G.nodes()}
    segs = [(P[u], P[v]) for u, v in G.edges()]; axbb = ax.get_window_extent(rr); placed = []
    def _near(bb, c):   # distance from point c to the box
        dx = max(bb.x0 - c[0], 0, c[0] - bb.x1); dy = max(bb.y0 - c[1], 0, c[1] - bb.y1); return np.hypot(dx, dy)
    for n in sorted(G.nodes(), key=lambda n: -deg[n]):
        nb = [P[m] for m in G.neighbors(n)]; away = P[n] - (np.mean(nb, axis=0) if nb else P[n])
        away = away / (np.linalg.norm(away) or 1)
        best = None
        for a in np.deg2rad(np.arange(0, 360, 22.5)):
            u = np.array([np.cos(a), np.sin(a)]); anc = P[n] + u * (RAD[n] + 1.2 * px)
            ha = "left" if u[0] > 0.38 else ("right" if u[0] < -0.38 else "center")
            va = "bottom" if u[1] > 0.38 else ("top" if u[1] < -0.38 else "center")
            t = ax.text(*ax.transData.inverted().transform(anc), n, ha=ha, va=va, fontsize=6, fontstyle="italic", color="#333")
            bb = t.get_window_extent(rr); t.remove(); pen = 0.0
            for m in G.nodes():
                if m == n: continue
                d = _near(bb, P[m])
                if d < RAD[m] + 0.5 * px: pen += 1000
                elif d < RAD[m] + 5 * px: pen += 200   # next to another node reads as that node's label
            for p0, p1 in segs:
                for tt in np.linspace(0.08, 0.92, 24):
                    q = p0 + tt * (p1 - p0)
                    if bb.x0 <= q[0] <= bb.x1 and bb.y0 <= q[1] <= bb.y1: pen += 6
            for ob in placed:
                ox = max(0, min(bb.x1, ob.x1) - max(bb.x0, ob.x0)); oy = max(0, min(bb.y1, ob.y1) - max(bb.y0, ob.y0))
                pen += 2000 if ox * oy > 0 else 0
            if bb.x0 < axbb.x0 or bb.x1 > axbb.x1 or bb.y0 < axbb.y0 or bb.y1 > axbb.y1: pen += 500
            pen -= 3 * float(u @ away)
            if best is None or pen < best[0]: best = (pen, anc, ha, va, bb)
        ax.text(*ax.transData.inverted().transform(best[1]), n, ha=best[2], va=best[3], fontsize=6, fontstyle="italic", color="#333", zorder=4)
        placed.append(best[4]); print(f"  label {n}: penalty {best[0]:.0f}")
_touch_labels()

ax.set_title(f"STRING, {len(genes)} pseudo-bulk genes (score ≥ 0.4)",fontsize=7,pad=12)   # R22 (R-L2-76): second line drawn below it with the exponent attached
from _psup import ptext
from decimal import Decimal as _D, ROUND_HALF_UP as _HU
def _hu2(v):   # R24 (R-L1-28, audit W-04): two significant digits rounded half up from the decimal value, as the legend (4.65e-08 -> 4.7e-08; float rounding gave 4.6)
    d = _D(repr(float(v))); e = d.adjusted(); return float(d.scaleb(-e).quantize(_D('0.1'), _HU).scaleb(e))
ptext(ax, 0.5, 1.0, _hu2(ppi_p), prefix=f"{ppi['number_of_edges']} edges vs {ppi['expected_number_of_edges']} expected, p=", fontsize=7, transform=ax.transAxes, ha="center", va="bottom")
ax.axis("off")
import matplotlib.patches as mp
ax.legend(handles=[mp.Patch(color="#E69F00",label="lower in mdx52"),
                   mp.Patch(color="#009E73",label="higher in mdx52")],loc="upper center",bbox_to_anchor=(0.5,-0.02),ncol=2,frameon=False,fontsize=6)
_o = _A.out or str(OUT)
figprov.save_figure(fig,_o,inputs=[str(TIERS),str(JOUT),APIJ],script=__file__,savefig_kwargs={"bbox_inches":None},note=f"R17 {DR.VARIANT} mirror. Supplementary build key S20C: STRING (v12, mouse, score >= 0.4) network of the {len(genes)} pseudo-bulk genes, LB2 query")
print(f"wrote {OUT}.png/.pdf; main component: {sorted(main)}")
