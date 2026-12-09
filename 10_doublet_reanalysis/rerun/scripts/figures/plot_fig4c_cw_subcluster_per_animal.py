"""Figure 4C (v4) and its animal-level pair, Figure S19F: a module per animal by genotype in each PN_L6_Htr2c sub-cluster
(animal mean over its nuclei, WT mean = 1 within sub-cluster). Bars = mean of the animals. Hollow points = animals with fewer
than 5 nuclei in the sub-cluster.

    python3.13 plot_fig4c_cw_subcluster_per_animal.py                      # CW Down-113 -> v4_fig4c_cw_subcluster_per_animal
    python3.13 plot_fig4c_cw_subcluster_per_animal.py --module PB_Down31   # PB Down-31 -> v4_s19f_pb_subcluster_per_animal

The two panels are a same-format pair (2026-09-29): one page size, one axes rectangle and one vertical range, computed over
both modules. The horizontal jitter of the points is the same in both (same seed, same rows)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_fig4c_cw_subcluster_per_animal.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
MOD = sys.argv[sys.argv.index("--module") + 1] if "--module" in sys.argv else "CW_Down113"
NAME = {"CW_Down113": f"Down-{NC['cw_down']}", "PB_Down31": f"Down-{NC['pb_down']}"}[MOD]          # in-panel set names (author 2026-09-29: no CW / PB)
QUAL = {"CW_Down113": "", "PB_Down31": " (animal-level)"}[MOD]      # the animal-level set says so, in the axis label
OUT = {"CW_Down113": "v4_fig4c_cw_subcluster_per_animal", "PB_Down31": "v4_s19f_pb_subcluster_per_animal"}[MOD]
V = f"{DS.mod(MOD)}_eqWT_units"
p = pd.read_csv(f"{LA}/G5_subcluster_per_animal.tsv", sep="\t"); SUB = ["sc0", "sc1", "sc2", "sc3"]
FS = (2.2047, 2.2047); RECT = [0.235, 0.28351, 0.746, 0.62804]   # left edge moved in (was 0.19929) for the two-line axis label, 2026-09-29 author 4
fig, ax = fixed_fig(FS, RECT); x = np.arange(4); w = 0.26; rng = np.random.default_rng(3)
mean = p.groupby(["subcluster", "Condition"])[V].mean().unstack()
for i, c in enumerate(["WT", "mdx23", "mdx52"]):
    ax.bar(x + (i - 1) * w, mean.loc[SUB, c], width=w, color=COL[c], edgecolor="black", linewidth=0.35, label=c)
    q = p[(p.Condition == c) & p[V].notna()]
    xs = q.subcluster.map({s: k for k, s in enumerate(SUB)}).values + (i - 1) * w + rng.uniform(-0.07, 0.07, len(q))
    ax.scatter(xs, q[V], s=6, marker="o", facecolor=np.where(q.lt5_nuclei, "white", "black").tolist(), edgecolor="black", lw=0.4, zorder=3)
top = max(p[f"{DS.mod('CW_Down113')}_eqWT_units"].max(), p[f"{DS.mod('PB_Down31')}_eqWT_units"].max())          # over both modules of the pair
ax.set_xlim(-0.546, 3.546); ax.set_ylim(-0.035 * top * 1.05, top * 1.05); ax.spines["bottom"].set_position(("data", 0)); ax.spines["left"].set_bounds(0, top * 1.05)   # stage 3: room below 0 for the points at 0; both spines start at 0
ax.set_xticks(x); ax.set_xticklabels(SUB, fontsize=6.5); ax.set_ylabel(f"{NAME}{QUAL}\nmodule (WT = 1)", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6.5); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Fig. 4f and Supplementary Fig. 11f)
ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=((0.5 - RECT[0]) / RECT[2], -0.14), ncol=3, handlelength=1, columnspacing=0.8)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"{NAME} per animal by sub-cluster", fontsize=7, loc="left")
save(fig, OUT, [f"{LA}/G5_subcluster_per_animal.tsv"], __file__, f"{NAME} per animal per sub-cluster; figsize={FS}; axes rect {RECT}; vertical range over the CW and PB Down modules of the {DR.VARIANT} mirror ({-0.035 * top * 1.05:.3f} to {top * 1.05:.3f}, bottom spine at 0)")
print(MOD, "ylim", ax.get_ylim())
print(mean.loc[SUB].round(3).to_string()); print(p.groupby(["subcluster", "Condition"])[V].count().unstack().to_string()); print("hollow (<5 nuclei, drawn):", int((p.lt5_nuclei & p[V].notna()).sum()))
