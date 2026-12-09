"""Figure 4B (v4) and its animal-level pair, Figure S19E: genotype steps of a module per PN_L6_Htr2c sub-cluster.
Bars = pooled-nuclei steps, diamonds = animals weighted equally, whiskers = leave-one-animal-out range of the equal-weight step.

    python3.13 plot_fig4b_cw_subcluster_steps.py                      # CW Down-113 -> v4_fig4b_cw_subcluster_steps
    python3.13 plot_fig4b_cw_subcluster_steps.py --module PB_Down31   # PB Down-31 -> v4_s19e_pb_subcluster_steps

The two panels are a same-format pair (2026-09-29): one page size, one axes rectangle (fig.add_axes) and one vertical range,
computed over both modules, so that the two can be read side by side."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_fig4b_cw_subcluster_steps.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
MOD = sys.argv[sys.argv.index("--module") + 1] if "--module" in sys.argv else "CW_Down113"
NAME = {"CW_Down113": f"Down-{NC['cw_down']}", "PB_Down31": f"Down-{NC['pb_down']}"}[MOD]          # in-panel set names (author 2026-09-29: no CW / PB)
QUAL = ""   # R24 (R-L2-51): "(animal-level)" read as the unit of the pooled-nucleus bars; the module is named "Down-23 module" as in the legend
OUT = {"CW_Down113": "v4_fig4b_cw_subcluster_steps", "PB_Down31": "v4_s19e_pb_subcluster_steps"}[MOD]
a = pd.read_csv(f"{LA}/G5_subcluster_steps.tsv", sep="\t")
pair = a[a.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]
s = a[a.set == DS.mod(MOD)].reset_index(drop=True); assert len(s) == 4 and len(pair) == 8
FS = (2.2047, 2.2047); RECT = [0.235, 0.19769, 0.746, 0.71386]   # left edge moved in (was 0.18569) for the two-line axis label, 2026-09-29 author 4
fig, ax = fixed_fig(FS, RECT); x = np.arange(4); w2 = 0.36
ax.bar(x - w2 / 2, s.pooled_step427, width=w2, color="white", edgecolor="#7f8c8d", hatch="////", linewidth=0.35, label="Dp427-only")
ax.bar(x + w2 / 2, s.pooled_step140, width=w2, color="#c0392b", edgecolor="black", linewidth=0.35, label="Dp140-loss")
ax.scatter(x - w2 / 2, s.eqwt_step427, marker="D", s=11, color="white", edgecolor="black", lw=0.6, zorder=4)
ax.scatter(x + w2 / 2, s.eqwt_step140, marker="D", s=11, color="white", edgecolor="black", lw=0.6, zorder=4, label="equal-weight")
for xo, ev, lo, hi in [(x - w2 / 2, s.eqwt_step427, s.eqwt_step427_LOO_min, s.eqwt_step427_LOO_max), (x + w2 / 2, s.eqwt_step140, s.eqwt_step140_LOO_min, s.eqwt_step140_LOO_max)]:
    ax.errorbar(xo, ev, yerr=[np.clip(ev - lo, 0, None), np.clip(hi - ev, 0, None)], fmt="none", ecolor="black", elinewidth=0.6, capsize=1.5, capthick=0.6, zorder=3)
ax.axhline(0, color="black", lw=0.6)
cols = ["pooled_step427", "pooled_step140", "eqwt_step427", "eqwt_step140", "eqwt_step427_LOO_min", "eqwt_step140_LOO_min", "eqwt_step427_LOO_max", "eqwt_step140_LOO_max"]
lo_ = min(0, pair[cols].min().min()); hi_ = pair[cols].max().max()          # over both modules of the pair
ax.set_ylim(lo_ - 0.06 * (hi_ - lo_), hi_ + 0.08 * (hi_ - lo_)); ax.set_xlim(-0.546, 3.546)
ax.set_xticks(x); ax.set_xticklabels(s.subcluster, fontsize=6.5); ax.set_ylabel(f"step in {NAME} module\n(WT = 1)", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6.5); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Fig. 4e and Supplementary Fig. 11e)
ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=((0.5 - RECT[0]) / RECT[2], -0.14), ncol=3, handlelength=1, columnspacing=0.6, handletextpad=0.4)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"{NAME} steps per sub-cluster", fontsize=7, loc="left")
save(fig, OUT, [f"{LA}/G5_subcluster_steps.tsv"], __file__, f"{NAME} steps per sub-cluster; figsize={FS}; axes rect {RECT}; vertical range over the CW and PB Down modules of the {DR.VARIANT} mirror ({ax.get_ylim()[0]:.3f} to {ax.get_ylim()[1]:.3f})")
print(MOD, "ylim", ax.get_ylim())
print(s[["subcluster", "pooled_step427", "pooled_step140", "eqwt_step427", "eqwt_step140", "eqwt_step427_LOO_min", "eqwt_step427_LOO_max", "eqwt_step140_LOO_min", "eqwt_step140_LOO_max", "n_animals_WT", "n_animals_mdx23", "n_animals_mdx52"]].round(3).to_string(index=False))
