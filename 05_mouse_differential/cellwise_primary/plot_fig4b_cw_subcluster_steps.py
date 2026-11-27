"""Figure 4B (v4) and its animal-level pair, Figure S19E: genotype steps of a module per PN_L6_Htr2c sub-cluster.
Bars = pooled-nuclei steps, diamonds = animals weighted equally, whiskers = leave-one-animal-out range of the equal-weight step.

    python3.13 plot_fig4b_cw_subcluster_steps.py                      # CW Down-113 -> v4_fig4b_cw_subcluster_steps
    python3.13 plot_fig4b_cw_subcluster_steps.py --module PB_Down31   # PB Down-31 -> v4_s19e_pb_subcluster_steps

The two panels are a same-format pair (2026-09-29): one page size, one axes rectangle (fig.add_axes) and one vertical range,
computed over both modules, so that the two can be read side by side."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
MOD = sys.argv[sys.argv.index("--module") + 1] if "--module" in sys.argv else "CW_Down113"
NAME = {"CW_Down113": "Down-113", "PB_Down31": "Down-31"}[MOD]          # in-panel set names (author 2026-09-29: no CW / PB)
QUAL = {"CW_Down113": "", "PB_Down31": " (animal-level)"}[MOD]      # the animal-level set says so, in the axis label
OUT = {"CW_Down113": "v4_fig4b_cw_subcluster_steps", "PB_Down31": "v4_s19e_pb_subcluster_steps"}[MOD]
a = pd.read_csv(f"{LA}/G5_subcluster_steps.tsv", sep="\t")
pair = a[a.set.isin(["CW_Down113", "PB_Down31"])]
s = a[a.set == MOD].reset_index(drop=True); assert len(s) == 4 and len(pair) == 8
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
ax.set_xticks(x); ax.set_xticklabels(s.subcluster, fontsize=6.5); ax.set_ylabel(f"change in {NAME}{QUAL}\n(WT = 1 units)", fontsize=6.5); ax.tick_params(labelsize=6.5)
ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=((0.5 - RECT[0]) / RECT[2], -0.14), ncol=3, handlelength=1, columnspacing=0.6, handletextpad=0.4)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"{NAME} steps per sub-cluster", fontsize=7, loc="left")
save(fig, OUT, [f"{LA}/G5_subcluster_steps.tsv"], __file__, f"{NAME} steps per sub-cluster; figsize={FS}; axes rect {RECT}; vertical range over CW Down-113 and PB Down-31 ({ax.get_ylim()[0]:.3f} to {ax.get_ylim()[1]:.3f})")
print(MOD, "ylim", ax.get_ylim())
print(s[["subcluster", "pooled_step427", "pooled_step140", "eqwt_step427", "eqwt_step140", "eqwt_step427_LOO_min", "eqwt_step427_LOO_max", "eqwt_step140_LOO_min", "eqwt_step140_LOO_max", "n_animals_WT", "n_animals_mdx23", "n_animals_mdx52"]].round(3).to_string(index=False))
