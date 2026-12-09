#!/usr/bin/env python
"""Figure 7d (trial v4): Hivep2 regulon AUCell per mouse, with the BH q in the title.

A v4 copy of panel B of
_F6_panels_PB50.py, so the original script and its Illustrator-linked fixed-name
output Fig06/fig6b_hivep2_per_mouse.pdf stay unchanged. Running this script writes
only composite_nc_trial_v4/panels/v4_fig7d_hivep2_per_mouse.{pdf,png}.

Statistics are the same as _F6_panels_PB50.py: per-mouse pseudo-bulk AUCell (n=4 per
group), mdx23 vs mdx52, empirical-Bayes variance-moderated t across all 192 regulons
(Smyth 2004), Cohen's d. Added here: Benjamini-Hochberg q over the same 192 moderated
p values. The p and q are cross-checked against the R/limma result
F6_limma_dp140_regulon_stats.csv (P.Value, adj.P.Val) and the script stops if they
disagree. The values are computed from the inputs, never typed in, so the title
follows the input file after the doublet reanalysis.

Title: three lines, "Hivep2 regulon" / "mdx23 vs mdx52: d=+1.99" / "p=0.009, BH q=0.54",
with the statistic symbols d, p and q in italic as separate text artists (no mathtext).
The axes are placed with fig.add_axes so the three title lines have a fixed space.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F6_v4_fig7d_hivep2.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys, argparse
sys.path.insert(0, os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import special, stats as _st
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

matplotlib.rcParams.update({
    "font.family": "Arial", "font.size": 8, "savefig.dpi": 300,
    "savefig.bbox": None, "pdf.fonttype": 42,
})

ap = argparse.ArgumentParser()
ap.add_argument("--auc", default=DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv"),
                help="per-mouse pseudo-bulk AUCell table (Sample, Condition, one column per regulon)")
ap.add_argument("--limma", default=DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"),
                help="R/limma result for the same contrast, used only as a cross-check ('none' to skip)")
ap.add_argument("--out", default="v4_fig7d_hivep2_per_mouse")
A = ap.parse_args()
OUT = drfig.panel(A.out)
FIXED = os.path.realpath((os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final/Fig06/fig6b_hivep2_per_mouse"))
if os.path.realpath(os.path.splitext(OUT)[0]) == FIXED:
    raise SystemExit("refusing to write the Illustrator-linked fixed-name panel")

COL = {"WT": "#7f7f7f", "mdx23": "#3b6db5", "mdx52": "#c0392b"}

# ---- moderated t across the 192 regulons (identical to _F6_panels_PB50.py) ----
auc = pd.read_csv(A.auc)
reg_cols = [c for c in auc.columns if c not in ("Sample", "Condition")]
M23 = auc.loc[auc.Condition == "mdx23", reg_cols].to_numpy(float)
M52 = auc.loc[auc.Condition == "mdx52", reg_cols].to_numpy(float)
n1, n2 = len(M23), len(M52)
assert n1 == 4 and n2 == 4, (n1, n2)
dfree = n1 + n2 - 2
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


def bh(p):
    """Benjamini-Hochberg adjusted p values (same as R p.adjust(method='BH'))."""
    p = np.asarray(p, float); m = len(p)
    o = np.argsort(p)[::-1]
    q = np.minimum.accumulate(p[o] * m / np.arange(m, 0, -1))
    out = np.empty(m); out[o] = np.minimum(q, 1.0)
    return out


q_bh = bh(p_mod)


def cohend(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / s if s > 0 else 0.0


hcol = [c for c in reg_cols if c.lower().startswith("hivep2")][0]
hi = reg_cols.index(hcol)
hd, hp, hq = cohend(M23[:, hi], M52[:, hi]), p_mod[hi], q_bh[hi]
print(f"regulons tested: {len(reg_cols)}; eBayes prior d0={d0:.2f}")
print(f"Hivep2: d={hd:+.4f}, moderated p={hp:.5f}, BH q={hq:.5f}; minimum BH q over {len(reg_cols)}: {q_bh.min():.5f}; nominal p<0.05: {(p_mod < 0.05).sum()}")

_INPUTS = [A.auc]
if A.limma != "none":
    lm = pd.read_csv(A.limma).set_index("regulon")
    assert len(lm) == len(reg_cols), (len(lm), len(reg_cols))
    lp = lm.loc[reg_cols, "P.Value"].to_numpy(float)
    lq = lm.loc[reg_cols, "adj.P.Val"].to_numpy(float)
    dp = np.max(np.abs(np.log10(lp) - np.log10(p_mod)))
    dq = np.max(np.abs(lq - q_bh))
    print(f"cross-check against R/limma: max |log10 p diff|={dp:.2e}, max |q diff|={dq:.2e}; limma Hivep2 p={lm.loc[hcol, 'P.Value']:.5f}, q={lm.loc[hcol, 'adj.P.Val']:.5f}")
    if dp > 0.01 or dq > 0.005:
        raise SystemExit("moderated p or BH q disagree with R/limma; stop")
    _INPUTS.append(A.limma)

# ---- panel ----
W, H = cell(1, 1)
fig = plt.figure(figsize=(W, H))
L_IN, R_IN, B_IN, T_IN = 0.45, 0.06, 0.24, 0.42      # inches; T_IN holds the three title lines
ax = fig.add_axes([L_IN / W, B_IN / H, 1 - (L_IN + R_IN) / W, 1 - (B_IN + T_IN) / H])
order = ["WT", "mdx23", "mdx52"]
for i, g in enumerate(order):
    v = auc.loc[auc["Condition"] == g, hcol].values
    ax.scatter(np.full(len(v), i) + np.linspace(-0.08, 0.08, len(v)), v,
               color=COL[g], s=30, edgecolor="black", lw=0.4, zorder=3)
    ax.plot([i - 0.2, i + 0.2], [v.mean(), v.mean()], color="black", lw=1.4, zorder=4)
ax.set_xticks(range(3)); ax.set_xticklabels(order)
ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("Hivep2 regulon AUCell activity", fontsize=6.5); ax.tick_params(labelsize=6.5)
for sp in ["top", "right"]:
    ax.spines[sp].set_visible(False)

# three-line title; each line is a row of text artists, upright or italic, centred over the axes
TFS = 7
lines = [
    [("Hivep2 regulon", "normal")],
    [("mdx23 − mdx52: ", "normal"), ("d", "italic"), (f"={hd:+.2f}", "normal")],   # R22 (R-L2-61): direction stated as a difference, as in the x label of panel a (mdx52 − mdx23)
    [("p", "italic"), (f"={hp:#.2g}, BH ", "normal"), ("q", "italic"), (f"={hq:#.2g}", "normal")],   # stage 3: two significant digits as in the legend
]
fig.canvas.draw()
r = fig.canvas.get_renderer()
fw_px = fig.bbox.width
axb = ax.get_position()
xc = axb.x0 + axb.width / 2
line_h = TFS * 1.22 / 72 / H                       # line pitch in figure fraction
y_top_baseline = 1 - (0.05 + TFS / 72) / H        # first baseline 0.05 in below the top edge
for k, segs in enumerate(lines):
    y = y_top_baseline - k * line_h
    arts = [fig.text(0, y, s, fontsize=TFS, fontstyle=st, ha="left", va="baseline") for s, st in segs]
    widths = [a.get_window_extent(r).width / fw_px for a in arts]
    x0 = xc - sum(widths) / 2
    for a, w in zip(arts, widths):
        a.set_x(x0); x0 += w

figprov.save_figure(
    fig, OUT, inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None},
    note=(f"R17 {DR.VARIANT} mirror (stage 3 copy). Figure 7d Hivep2 regulon AUCell per mouse; title p and q to two significant digits; title adds BH q over {len(reg_cols)} regulons "
          f"d={hd:+.4f}, p={hp:.5f}, q={hq:.5f}"),
    extra={"cohen_d": float(hd), "moderated_p": float(hp), "bh_q": float(hq), "n_regulons": len(reg_cols),
           "min_bh_q": float(q_bh.min()), "ebayes_d0": float(d0)})
plt.close(fig)
print(f"wrote {OUT}.pdf/.png")
