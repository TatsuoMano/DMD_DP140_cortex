"""Figure 3E (v4): CW Down-113 Dp140-loss and Dp427-only steps by cell type, whiskers = leave-one-animal-out range.
Replaces fig3e_dp140step_by_celltype (same page, axes rectangle, type sizes, colours)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
g = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\t"); g = g[g.set == "CW_Down113"].sort_values("step140").reset_index(drop=True)
assert len(g) == 16
FS = (2.283, 2.846); RECT = [0.2804, 0.15757, 0.70135, 0.70083]
fig, ax = fixed_fig(FS, RECT)
cols = ["#c0392b" if c == "PN_L6_Htr2c" else ("#e8a39a" if c.startswith("PN") else ("#bdc3c7" if c.startswith("IN") else "#7f8c8d")) for c in g.celltype]
yy = np.arange(len(g)); hb = 0.38
ax.barh(yy + hb / 2, g.step140, height=hb, color=cols, edgecolor="black", lw=0.4)
ax.barh(yy - hb / 2, g.step427, height=hb, color="white", edgecolor="#7f8c8d", lw=0.4, hatch="////")
for col, lo, hi, off in [("step140", "step140_LOO_min", "step140_LOO_max", hb / 2), ("step427", "step427_LOO_min", "step427_LOO_max", -hb / 2)]:
    v = g[col].values
    ax.errorbar(v, yy + off, xerr=[np.clip(v - g[lo].values, 0, None), np.clip(g[hi].values - v, 0, None)], fmt="none", ecolor="black", elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=4)
ax.set_yticks(yy); ax.set_yticklabels(g.celltype, fontsize=6)
ax.axvline(0, color="black", lw=0.6); ax.tick_params(labelsize=6)
# x range by the counterpart's rule: autoscale over bars (from 0) and whiskers, 5% margin
lo_ = min(0, g.step140_LOO_min.min(), g.step427_LOO_min.min(), g.step140.min(), g.step427.min()); hi_ = max(0, g.step140_LOO_max.max(), g.step427_LOO_max.max())
ax.set_xlim(lo_ - 0.05 * (hi_ - lo_), hi_ + 0.05 * (hi_ - lo_)); ax.set_ylim(-1.168, 16.168)
ax.set_xlabel("step in Down-113\n(per-animal means, WT = 1)", fontsize=6.5)
ax.set_title("Genotype steps by cell type\nfilled: Dp140-loss, mdx23 − mdx52\nhatched: Dp427-only, WT − mdx23", fontsize=7)
for s in ("top", "right"): ax.spines[s].set_visible(False)
save(fig, "v4_fig3e_cw_step_by_celltype", [f"{LA}/G4_celltype_steps.tsv"], __file__, f"Fig 3E CW Down-113 steps by cell type; figsize={FS}; axes rect {RECT} from fig3e_dp140step_by_celltype")
print(g[["celltype", "step140", "step140_LOO_min", "step140_LOO_max", "step427", "step427_LOO_min", "step427_LOO_max"]].round(3).to_string(index=False))
