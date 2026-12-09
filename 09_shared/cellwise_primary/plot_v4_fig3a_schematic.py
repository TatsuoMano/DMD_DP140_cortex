#!/usr/bin/env python3
"""Figure 3A (trial v4, 2026-09-30): the inverse-genetics design, drawn from the exon structure. Copy of
Manuscript/Figures/figures_for_final/_F3A_design_schematic.py with one change: the mdx23 note names Dp260 among the preserved
isoforms (author decision E1, 2026-09-30). Output goes to Figures/composite_nc_trial_v4/panels/ via --out; the fixed-name panel is untouched.

Replaces _gen_fig3a_schematic.py, an earlier draft of the schematic, which says of
itself "inaccurate exon/isoform details -- treat as a draft". A schematic in a
submitted paper has to be right, so this draws it from the promoter positions.

Mouse Dmd, 79 exons. The internal promoters sit in introns and each isoform starts
at the exon after its promoter: Dp427 at exon 1, Dp260 in intron 29, Dp140 in
intron 44, Dp71 in intron 62. mdx23 carries a nonsense mutation in exon 23; mdx52
deletes exon 52.

    --variant full     keeps Dp260, which is what mdx52 also loses
    --variant minimal  drops Dp260 and the "not expressed in cortex" caveat with it
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell
import argparse, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow
sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

N_EX = 79
C427, C260, C140, C71 = "#3b6db5", "#95a5a6", "#16a085", "#8e44ad"
LOST, GREY, INK = "#c0392b", "#d5d8dc", "#2c3e50"

ap = argparse.ArgumentParser()
ap.add_argument("--variant", choices=["full", "minimal"], default="full")
ap.add_argument("--figsize", nargs=2, type=float, default=cell(2, 1))
ap.add_argument("--out", default=None)
A_ = ap.parse_args()
FS = tuple(A_.figsize)
KEEP260 = A_.variant == "full"

# isoform, first exon, colour, drawn?
ISO = [("Dp427", 1, C427), ("Dp260", 30, C260), ("Dp140", 45, C140), ("Dp71", 63, C71)]
if not KEEP260:
    ISO = [i for i in ISO if i[0] != "Dp260"]

ROWS = [
    ("Wild-type", None, [], "all four isoforms intact"),
    ("mdx23",  23, ["Dp427"], ("Dp427 lost\nDp260, Dp140, Dp71 preserved" if KEEP260 else "Dp427 lost\nDp140, Dp71 preserved")),   # v4 (2026-09-30, author): Dp260 named as preserved
    ("mdx52",  52, ["Dp427", "Dp260", "Dp140"],
     ("Dp427, Dp260, Dp140 lost\nDp71 preserved" if KEEP260
      else "Dp427, Dp140 lost\nDp71 preserved")),
]

figprov.apply_arial()
sys.path.insert(0, (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final"))
from _pfmt import arial_mathtext; arial_mathtext()   # R23 (RV-51, 2026-12-09): mathtext mapped to Arial, for the italic gene symbol
fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
row_h, iso_h, gap = 1.0, 0.16, 0.055
top = 0.0

for ri, (name, lesion, lost, note) in enumerate(ROWS):
    y = -ri * (row_h + 0.55)
    ax.add_patch(Rectangle((1, y), N_EX - 1, 0.13, color=GREY, lw=0))
    ax.text(-5.0, y + 0.065, name, fontsize=6.5, ha="right", va="center", color=INK)
    ax.text(-0.5, y + 0.065, "5′", fontsize=6, ha="right", va="center", color="#7f8c8d")
    ax.text(N_EX + 1.0, y + 0.065, "3′", fontsize=6, ha="left", va="center", color="#7f8c8d")
    for k, (iso, first, col) in enumerate(ISO):
        yy = y - gap - (k + 1) * (iso_h + gap)
        gone = iso in lost
        ax.add_patch(Rectangle((first, yy), N_EX - first, iso_h, color=col,
                               alpha=0.28 if gone else 1.0, lw=0))
        ax.text((first + N_EX) / 2, yy + iso_h / 2, iso, fontsize=6, ha="center",
                va="center", color=(LOST if gone else "white"),
                fontweight="bold" if gone else "normal")
    if lesion == 23:
        ax.plot(23, y + 0.065, marker="x", ms=6, mew=1.6, color=LOST, zorder=5)
        ax.text(25.5, y + 0.065, "exon 23 nonsense", fontsize=6, ha="left",
                va="center", color=LOST)
    elif lesion == 52:
        ax.add_patch(Rectangle((51.0, y - 0.055), 2.2, 0.24, fill=False, ec=LOST, lw=1.1,
                               zorder=5))
        ax.text(55.5, y + 0.065, "exon 52 deleted", fontsize=6, ha="left",
                va="center", color=LOST)
    ax.text(N_EX + 4.0, y - 0.30, note, fontsize=6, ha="left", va="center",
            color=INK, linespacing=1.3)
    if ri == 0:
        for iso, first, col in ISO:
            ax.plot([first, first], [y + 0.15, y + 0.42], lw=0.7, color=col)
            ax.text(first, y + 0.46, iso, fontsize=6, ha="center", va="bottom", color=col)
        ax.text(N_EX / 2, y + 0.90, r"mouse $\mathit{Dmd}$ gene (79 exons) and its internal promoters, schematic, not to scale",   # r4 PD-r4-388; R23 (RV-51): gene symbol in italics
                fontsize=6, ha="center", va="bottom", color="#7f8c8d")
        top = y + 1.15

bot = -len(ROWS) * (row_h + 0.55) - 0.10   # clear of the last row's isoform bars
# r4 PD-r4-388: the footer sentence ("... tests the Dp140-loss step ...") was a reading of the design, not a
# description of the drawing; it and its rule are removed, and the rows take the freed height.
ax.set_xlim(-22, N_EX + 30); ax.set_ylim(bot + 0.62, top)   # last isoform bar ends at bot + 0.74
ax.axis("off")
out = A_.out or (f"{os.path.dirname(os.path.abspath(__file__))}/Fig03/"
                 f"fig3a_design_{A_.variant}")
figprov.save_figure(fig, out, savefig_kwargs={"bbox_inches": None}, inputs=[], script=__file__,
                    note=(f"Figure 3A schematic, variant={A_.variant}. Drawn from the promoter "
                          f"positions (Dp427 exon 1, Dp260 intron 29, Dp140 intron 44, Dp71 "
                          f"intron 62 of the 79-exon mouse Dmd gene), replacing the "
                          f"image-model draft. figsize={FS}"))
print(f"variant={A_.variant}  isoforms drawn: {[i[0] for i in ISO]}")
