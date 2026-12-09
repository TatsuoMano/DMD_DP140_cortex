#!/usr/bin/env python3
"""Supplementary figure, build key S22 (trial v4 R6, 2026-10-13): the per-cell-type steps of Down-113 in the mouse
against DP140 detection per class in the human long-read single-nucleus data (author decision 2026-10-13,
the edit list of 2026-10-13).

Panels (one file each, identical geometry):
  A  Dp140-loss step (mdx23 - mdx52) against FCtx1 PacBio published DP140 calls
  B  Dp427-only step (WT - mdx23) against the same calls
  C  Dp140-loss step against FCtx1 Nanopore junction-rule calls
  D  Dp140-loss step against FCtx2 Nanopore junction-rule calls

Points are the 15 mouse types of the many-to-one mapping (results/paired_points.tsv, version "many-to-one"); the
text in each panel gives the Spearman rho and permutation p over the 12 matched classes (version "collapsed",
the primary test) and over the 15 types (results/correlations.tsv, subset "all", method "spearman"). Nothing is
recomputed here; the numbers come from the two tables written by analysis_dp140_gradient_vs_decline.py.

Geometry: the 3x2 cell of a 6-column journal composite (88.5 x 62.8 mm), one axes rectangle for
all four panels (fig.add_axes), one x range for all four (the largest % DP140 of the three call sets drawn, plus
headroom), one y range for all four, legend to the right of the axes. Point labels are placed with
figprov.label_points after the limits are set; every label is 6 pt (journal floor) and the script checks the
drawn label boxes against each other and against the markers before saving.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-10-13_dp140_gradient_vs_decline/plot_s22_gradient_panels.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
ROOT = (os.environ["DMD_ROOT"])
sys.path.insert(0, f"{ROOT}/Manuscript/Figures/figures_for_final")
from _pfmt import pfmt, arial_mathtext
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
PTS = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results/paired_points.tsv")
COR = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results/correlations.tsv")
PANELS = drfig.PANELS
NDOWN = drfig.counts()["cw_down"]
FS = (3.484, 2.471)                      # 3x2 cell, cols 6, the composite target (180 mm, 3 mm gutter)
RECT = [0.155, 0.23, 0.635, 0.74]   # R22: the "−0.1" tick label is wider; the y-axis title stays on the page (same rectangle in all four panels)
GCOL = {"excitatory": "#c0392b", "interneuron": "#3b6db5", "glia": "#7f8c8d"}
GLAB = {"excitatory": "Excitatory", "interneuron": "Interneuron", "glia": "Glia"}
SETLAB = {"FCtx1_PB_pub": "FCtx1 PacBio, published calls", "FCtx1_ONT_rule": "FCtx1 Nanopore, junction rule",
          "FCtx2_ONT_rule": "FCtx2 Nanopore, junction rule"}
STEPLAB = {"step140": f"Dp140-loss step of Down-{NDOWN}\n(mdx23 − mdx52)", "step427": f"Dp427-only step of Down-{NDOWN}\n(WT − mdx23)"}
SHORT = {"PN_L23_IT": "L23_IT", "PN_L4_IT": "L4_IT", "PN_L5_IT": "L5_IT", "PN_L6_IT": "L6_IT", "PN_L6_CT": "L6_CT",
         "PN_L6_Htr2c": "L6_Htr2c", "IN_Pvalb": "Pvalb", "IN_Sst": "Sst", "IN_Vip": "Vip", "IN_Lamp5": "Lamp5",
         "IN_Cck": "Cck", "Astrocyte": "Astrocyte", "ODC": "ODC", "OPC": "OPC", "Microglia": "Microglia"}

figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
plt.rcParams.update({"pdf.fonttype": 42, "axes.unicode_minus": True})
arial_mathtext()

pts = pd.read_csv(PTS, sep="\t"); cor = pd.read_csv(COR, sep="\t")
XMAX = pts[(pts.version == "many-to-one") & pts.set.isin(list(SETLAB))].x.max() * 1.06
_mm = pts[(pts.version == "many-to-one") & pts.set.isin(list(SETLAB))]
YLIM = (min(-0.07, float(np.floor((min(_mm.step140.min(), _mm.step427.min()) - 0.02) * 100) / 100)), max(0.38, float(np.ceil((max(_mm.step140.max(), _mm.step427.max()) + 0.06) * 100) / 100)))   # R17: as before (-0.07, 0.38) unless the data pass it
print("YLIM", YLIM)


def p2(p):
    """Two significant digits, trailing zero kept (0.90, 0.013, 0.0021)."""
    return "p = " + (f"{p:#.2g}" if p >= 0.001 else pfmt(p, prefix=""))


def r2(r):
    return f"{r:.2f}".replace("-", "\u2212")


def stat(key, version, step):
    r = cor[(cor.set == key) & (cor.version == version) & (cor.subset == "all") & (cor.mouse_step == step) & (cor.method == "spearman")]
    assert len(r) == 1
    return r.iloc[0]


def _tbox(a, rend):
    """Box of the label text alone (Annotation.get_window_extent also spans the leader line)."""
    return matplotlib.text.Text.get_window_extent(a, rend)


def _dist(b, px, py):
    dx = max(b.x0 - px, 0, px - b.x1); dy = max(b.y0 - py, 0, py - b.y1)
    return (dx * dx + dy * dy) ** 0.5


def check_labels(fig, ax, anns, xs, ys, others=(), avoid_y0=False, ambiguity=True, active=None, only=None):
    """Label text boxes against each other, the other texts in the axes, every marker (its own included), the axes
    frame and, when asked, the y = 0 rule (display space). With `ambiguity`, a label is also flagged when another
    marker lies closer to it than its own point. `active` limits the check to those labels (the others are not yet
    placed); `only` reports the clashes of one label. Returns the clashes as (label, what) pairs."""
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    act = list(range(len(anns))) if active is None else list(active)
    pad = 1.5 * fig.dpi / 72.0
    boxes = {i: _tbox(anns[i], rend).expanded(1, 1).padded(pad / 2) for i in act}
    obox = [o.get_window_extent(rend) for o in others]
    pix = ax.transData.transform(np.c_[xs, ys]); rad = 3.2 * fig.dpi / 72.0; gap = 1.5 * fig.dpi / 72.0
    fr = ax.get_window_extent(rend); y0 = ax.transData.transform((0, 0))[1]
    bad = []
    for i in act:
        if only is not None and i != only:
            continue
        b = boxes[i]; nm = anns[i].get_text()
        for j in act:
            if j != i and (only is not None or j > i) and b.overlaps(boxes[j]):
                bad.append((nm, anns[j].get_text()))
        for o in obox:
            if b.overlaps(o):
                bad.append((nm, "panel text"))
        d = [_dist(b, px, py) for px, py in pix]
        for k in range(len(pix)):
            if d[k] < rad:
                bad.append((nm, f"marker {k}"))
            elif ambiguity and k != i and d[k] < d[i] + gap:
                bad.append((nm, f"nearer marker {k}"))
        if b.x0 < fr.x0 + 2 or b.x1 > fig.bbox.x1 - 2 or b.y0 < fr.y0 or b.y1 > fr.y1:   # the strip right of the axes below the legend is usable
            bad.append((nm, "axes frame"))
        if avoid_y0 and b.y0 - 1 < y0 < b.y1 + 1:
            bad.append((nm, "y = 0 rule"))
    return bad


def _cands():
    """Offsets (points) around the point, nearest first; the text is anchored on the side facing the point."""
    out = []
    for r in (4, 6, 9, 12, 15, 19, 24, 30, 36):
        for ang in (0, 30, -30, 180, 150, -150, 60, -60, 120, -120, 90, -90):
            t = np.deg2rad(ang); c, s_ = np.cos(t), np.sin(t)
            ha = "left" if c > 0.3 else ("right" if c < -0.3 else "center")
            va = "bottom" if s_ > 0.3 else ("top" if s_ < -0.3 else "center")
            out.append((r * c, r * s_, ha, va))
    return out


def resolve(fig, ax, anns, xs, ys, others=()):
    """Second pass after figprov.label_points. Labels that label_points placed cleanly (no contact with another
    label, a marker, the frame or the y = 0 rule, and no other point nearer than their own) are kept. The rest are
    re-placed one at a time, most crowded point first, at the nearest free position around their own point, with
    the text extents measured rather than assumed. A label that cannot sit unambiguously next to its point keeps
    the nearest free position and is identified by its leader line (reported)."""
    names = [a_.get_text() for a_ in anns]
    flagged = {names.index(c[0]) for c in check_labels(fig, ax, anns, xs, ys, others, avoid_y0=True)}
    keep = [i for i in range(len(anns)) if i not in flagged]
    pix = ax.transData.transform(np.c_[xs, ys]); r30 = 30 * fig.dpi / 72.0
    crowd = {i: int(np.sum(np.hypot(*(pix - pix[i]).T) < r30)) for i in flagged}
    order = sorted(flagged, key=lambda i: -crowd[i])
    for i in order:
        anns[i].set_visible(False)
    cands = _cands(); active = list(keep)
    for i in order:
        anns[i].set_visible(True); active.append(i); ok = False
        for y0, amb in ((True, True), (False, True), (True, False), (False, False)):
            for dx, dy, ha, va in cands:
                anns[i].set_position((dx, dy)); anns[i].set_ha(ha); anns[i].set_va(va)
                if not check_labels(fig, ax, anns, xs, ys, others, avoid_y0=y0, ambiguity=amb, active=active, only=i):
                    ok = True; break
            if ok:
                if not amb: RELAXED.add(names[i])
                break
        if not ok:
            raise SystemExit(f"no free position for {names[i]}")
    return sorted(names[i] for i in order), check_labels(fig, ax, anns, xs, ys, others, ambiguity=False)


RELAXED = set()


def panel(key, step, stem, order):
    m = pts[(pts.set == key) & (pts.version == "many-to-one")].copy()
    c12, c15 = stat(key, "collapsed", step), stat(key, "many-to-one", step)
    assert len(m) == c15.n; print(key, step, "classes", int(c12.n), "types", int(c15.n))
    fig = plt.figure(figsize=FS); ax = fig.add_axes(RECT)
    for g in ["excitatory", "interneuron", "glia"]:
        s = m[m.group == g]
        ax.scatter(s.x, s[step], s=14, color=GCOL[g], edgecolor="black", lw=0.3, zorder=2.9 if g == "glia" else 3, label=GLAB[g])   # R24 (R-L2-54): glia below, IN_Vip no longer under ODC; labels stay on top
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xscale("function", functions=(lambda v: np.sign(v) * np.sqrt(np.abs(v)), lambda v: np.sign(v) * np.square(v)))
    ax.set_xlim(-0.04, XMAX); ax.set_ylim(*YLIM)
    ax.set_yticks([-0.1, 0, 0.1, 0.2, 0.3]);   # R22 (R-L2-75): a tick below zero, where ODC lies
    ax.set_xticks([0, 1, 2, 5, 10, 15]); ax.set_xticklabels(["0", "1", "2", "5", "10", "15"])
    ax.set_xlabel(f"Human nuclei with Dp140 (%, square-root axis)\n{SETLAB[key]}", fontsize=6.5)
    ax.set_ylabel(STEPLAB[step], fontsize=6.5); ax.tick_params(labelsize=6)
    st = ax.text(0.02, 0.99, f"{int(c12.n)} classes: Spearman ρ = {r2(c12.r)}, {p2(c12.p_perm)}\n"
                        f"{int(c15.n)} types: ρ = {r2(c15.r)}, {p2(c15.p_perm)}",
            transform=ax.transAxes, ha="left", va="top", fontsize=6)
    # crowded points first, so they get the nearest free offsets
    m["ord"] = m.mouse_type.map({t: i for i, t in enumerate(order)})
    m = m.sort_values("ord")
    leg = ax.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, borderaxespad=0.2)
    n0 = len(ax.texts)
    figprov.label_points(ax, m.x.values, m[step].values, list(m.mouse_type)   # R22 (R-L2-75): the cell-type names of the legend and Fig. 4d (PN_ and IN_ prefixes kept)
                         , fontsize=6,
                         pad_w=30.0, pad_h=7.5, point_pad_w=6.0, point_pad_h=5.0,
                         arrowprops=dict(arrowstyle="-", lw=0.3, color="#999999", shrinkA=0.5, shrinkB=3.0))
    anns = ax.texts[n0:]
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    moved, bad = resolve(fig, ax, anns, m.x.values, m[step].values, [st, leg])
    _OVR = {("v4_s22a_step140_vs_dp140_FCtx1_PacBio", "IN_Vip"): (0, 7, "center", "bottom")}   # R22 (R-L2-50): the automatic place sat on the IN_Sst leader line; above its point, with a leader line
    for a_ in anns:
        if (stem, a_.get_text()) in _OVR:
            _dx, _dy, _ha, _va = _OVR[(stem, a_.get_text())]; a_.set_position((_dx, _dy)); a_.set_ha(_ha); a_.set_va(_va); RELAXED.add(a_.get_text())
    _ov = [c for c in check_labels(fig, ax, anns, m.x.values, m[step].values, [st, leg], ambiguity=False) if c[0] in [k[1] for k in _OVR if k[0] == stem]]
    assert not _ov, _ov
    for a_ in anns:   # no leader line for a label that sits next to its point
        dx, dy = a_.get_position()
        if a_.arrow_patch is not None and np.hypot(dx, dy) <= 6.5 and a_.get_text() not in RELAXED:   # R22 (R-L2-50): a label beside another marker keeps its leader line
            a_.arrow_patch.set_visible(False)
    print(stem, "moved in second pass:", moved, "remaining:", bad if bad else "none",
          "| placed with a leader line only (nearest marker not its own):", sorted(RELAXED)); RELAXED.clear()
    figprov.save_figure(fig, f"{PANELS}/{stem}", inputs=[PTS, COR], script=__file__, savefig_kwargs={"bbox_inches": None},
                        note=f"R17 {DR.VARIANT} mirror. Supplementary build key S22: {STEPLAB[step].splitlines()[0]} against % DP140, {SETLAB[key]}; "
                             f"points = {int(c15.n)} mouse types (many-to-one), text = Spearman over {int(c12.n)} classes (collapsed, primary) and {int(c15.n)} types",
                        extra={"set": key, "step": step, "rho_12": float(c12.r), "p_12": float(c12.p_perm),
                               "rho_15": float(c15.r), "p_15": float(c15.p_perm), "xlim": [-0.04, XMAX], "xscale": "square root", "ylim": list(YLIM),
                               "axes_rect": RECT, "figsize": FS, "label_clashes": [list(b) for b in bad], "labels_moved_after_label_points": moved})
    plt.close(fig)
    return bad


ORDER = ["IN_Vip", "IN_Pvalb", "IN_Lamp5", "IN_Cck", "IN_Sst", "OPC", "Astrocyte", "ODC", "Microglia",
         "PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_Htr2c", "PN_L6_CT", "PN_L6_IT"]
allbad = []
allbad += panel("FCtx1_PB_pub", "step140", "v4_s22a_step140_vs_dp140_FCtx1_PacBio", ORDER)
allbad += panel("FCtx1_PB_pub", "step427", "v4_s22b_step427_vs_dp140_FCtx1_PacBio", ORDER)
allbad += panel("FCtx1_ONT_rule", "step140", "v4_s22c_step140_vs_dp140_FCtx1_Nanopore", ORDER)
allbad += panel("FCtx2_ONT_rule", "step140", "v4_s22d_step140_vs_dp140_FCtx2_Nanopore", ORDER)
print("TOTAL clashes:", len(allbad))
