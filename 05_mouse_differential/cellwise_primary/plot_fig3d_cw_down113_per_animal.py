"""Figure 3D (v4): CW Down-113 module per animal in PN_L6_Htr2c. Replaces fig3d_pb_down31_per_animal (same page, axes rectangle, type sizes)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
val = pd.read_csv(f"{LA}/G3a_pn_per_animal_values.tsv", sep="\t"); val = val[val.set == "CW_Down113"]
sm = pd.read_csv(f"{LA}/G3a_pn_per_animal_summary.tsv", sep="\t").set_index("set").loc["CW_Down113"]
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
ax.set_ylabel("Down-113 module per animal\n(WT mean = 1)", fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_title(f"Down-113 per animal\nWelch p={sm.welch_p_23_vs_52:.2g}\nexact p={sm.exact_perm_p_23_vs_52:.2g}", fontsize=7)
for s in ("top", "right"): ax.spines[s].set_visible(False)
save(fig, "v4_fig3d_cw_down113_per_animal", [f"{LA}/G3a_pn_per_animal_values.tsv", f"{LA}/G3a_pn_per_animal_summary.tsv"], __file__,
     f"Fig 3D CW Down-113 per animal; figsize={FS}; axes rect {RECT} from fig3d_pb_down31_per_animal")
print("means", {c: round(val.loc[val.Condition == c, 'WT_normalised'].mean(), 3) for c in ["WT", "mdx23", "mdx52"]}, "welch", sm.welch_p_23_vs_52, "exact", sm.exact_perm_p_23_vs_52)
