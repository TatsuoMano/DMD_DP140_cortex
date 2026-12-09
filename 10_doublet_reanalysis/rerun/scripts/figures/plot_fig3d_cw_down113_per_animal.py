"""Figure 3D (v4): CW Down-113 module per animal in PN_L6_Htr2c. Replaces fig3d_pb_down31_per_animal (same page, axes rectangle, type sizes)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_fig3d_cw_down113_per_animal.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
val = pd.read_csv(f"{LA}/G3a_pn_per_animal_values.tsv", sep="\t"); val = val[val.set == DS.mod("CW_Down113")]; SETN = f"Down-{NC['cw_down']}"
sm = pd.read_csv(f"{LA}/G3a_pn_per_animal_summary.tsv", sep="\t").set_index("set").loc[DS.mod("CW_Down113")]
FS = (1.683, 2.846); RECT = [0.30062, 0.06988, 0.67462, 0.78851]
fig, ax = fixed_fig(FS, RECT)
for i, c in enumerate(["WT", "mdx23", "mdx52"]):
    v = val.loc[val.Condition == c, "WT_normalised"].values
    assert len(v) == 4
    ax.scatter(np.full(len(v), i) + np.random.default_rng(1).uniform(-0.12, 0.12, len(v)), v, color=COL[c], s=26, edgecolor="black", lw=0.4, zorder=3)
    ax.hlines(v.mean(), i - 0.25, i + 0.25, color="black", lw=1.2)
    assert abs(v.mean() - sm[f"{c}_mean"]) < 1e-9
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["WT", "mdx23", "mdx52"], fontsize=6.5)
ax.set_xlim(-0.375, 2.375); ax.set_ylim(0.5, 1.15)
ax.set_ylabel(f"{SETN} module per animal\n(WT mean = 1)", fontsize=6.5); ax.tick_params(labelsize=6)
ax.text(0.03, 0.02, f"mdx23 vs mdx52\nWelch p={sm.welch_p_23_vs_52:.2g}\nexact p={sm.exact_perm_p_23_vs_52:.2g}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5)   # R24 (R-L2-31): the comparison named, placed as in Supplementary Fig. 11c
ax.set_title(f"{SETN} per animal", fontsize=7)
for s in ("top", "right"): ax.spines[s].set_visible(False)
save(fig, "v4_fig3d_cw_down113_per_animal", [f"{LA}/G3a_pn_per_animal_values.tsv", f"{LA}/G3a_pn_per_animal_summary.tsv"], __file__,
     f"Fig 4c (R17, {DR.VARIANT} mirror) CW {SETN} per animal; figsize={FS}; axes rect {RECT} from fig3d_pb_down31_per_animal")
print("means", {c: round(val.loc[val.Condition == c, 'WT_normalised'].mean(), 3) for c in ["WT", "mdx23", "mdx52"]}, "welch", sm.welch_p_23_vs_52, "exact", sm.exact_perm_p_23_vs_52)
