"""Figure 3E (v4): CW Down-113 Dp140-loss and Dp427-only steps by cell type, whiskers = leave-one-animal-out range.
Replaces fig3e_dp140step_by_celltype (same page, axes rectangle, type sizes, colours)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_fig3e_cw_step_by_celltype.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
g = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\t"); g = g[g.set == DS.mod("CW_Down113")].sort_values("step140").reset_index(drop=True)
assert len(g) == g.celltype.nunique() and len(g) >= 2; print("cell types:", len(g))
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
_g4 = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\t"); _pair = _g4[_g4.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]; assert _pair.set.nunique() == 2
lo_ = min(0, _pair.step140_LOO_min.min(), _pair.step427_LOO_min.min(), _pair.step140.min(), _pair.step427.min())
hi_ = max(0, _pair.step140_LOO_max.max(), _pair.step427_LOO_max.max(), _pair.step140.max(), _pair.step427.max())   # over both modules of the pair
ax.set_xlim(lo_ - 0.05 * (hi_ - lo_), hi_ + 0.05 * (hi_ - lo_)); ax.set_ylim(-1.168, len(g) + 0.168)   # R17: as before for 16 types, top edge at the number of types
ax.set_xlabel(f"step in Down-{NC['cw_down']} module\n(WT = 1)", fontsize=6.5)   # R24 (R-L2-32): the same axis name as panel e
ax.set_title("Genotype steps by cell type\nfilled: Dp140-loss, mdx23 − mdx52\nhatched: Dp427-only, WT − mdx23", fontsize=7)
for s in ("top", "right"): ax.spines[s].set_visible(False)
save(fig, "v4_fig3e_cw_step_by_celltype", [f"{LA}/G4_celltype_steps.tsv"], __file__, f"Fig 4d (R17, {DR.VARIANT} mirror) CW Down-{NC['cw_down']} steps by cell type ({len(g)} types); figsize={FS}; axes rect {RECT}; xlim {tuple(round(v, 4) for v in ax.get_xlim())} over the CW and PB Down modules of the {DR.VARIANT} mirror from fig3e_dp140step_by_celltype")
print(g[["celltype", "step140", "step140_LOO_min", "step140_LOO_max", "step427", "step427_LOO_min", "step427_LOO_max"]].round(3).to_string(index=False))
