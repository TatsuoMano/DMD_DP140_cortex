"""Supplementary Data v4, part H: one addition (2026-09-29, director).

  key 6 : sheet "Baseline in visual cortex" (mouse visual-cortex atlas, Tasic et al. 2018: near-projecting against the
          other glutamatergic subclasses, per donor animal, for the modules Down-113, Up-23 and Down-31 (animal-level))

The Results quote the median difference and the Wilcoxon p of Down-113 (numbers.md D12); until this sheet the values
had no table. Every written value is read from LB1/g15_tasic_*.tsv and the test is recomputed from the per-donor rows.
Hooked into sd4_c.build6 (one line). No existing sheet value is changed.
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_h.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
from scipy import stats

LB1 = f"{CP}/LB1"
MODS = ["CW_Down113", "CW_Up23", "PB_Down31"]
LAB = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Down-31 (animal-level)"}
EXTRA = {}


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)


def sheet_baseline_atlas(ck):
    d = pd.read_csv(f"{LB1}/g15_tasic_paired_donors.tsv", sep="\t")
    s = pd.read_csv(f"{LB1}/g15_tasic_summary.tsv", sep="\t").set_index("set")
    rows = []
    for m in MODS:
        v = d[d.set == m].reset_index(drop=True)
        ck.eq(f"{m}: 23 paired donors", len(v), 23, src="LB1/g15_tasic_paired_donors.tsv")
        ck.series(f"{m}: difference = near-projecting minus other glutamatergic", v.NP_minus_other_glut.values, (v.NP - v.other_glut).values, tol=1e-12, src="LB1/g15_tasic_paired_donors.tsv")
        for x in v.itertuples(index=False):
            rows.append({"Module": LAB[m], "Record type": "Donor", "Donor": str(x.donor), "Near-projecting (mean gene z)": float(x.NP),
                         "Other glutamatergic (mean gene z)": float(x.other_glut), "Near-projecting minus other glutamatergic": float(x.NP_minus_other_glut)})
        r = s.loc[m]
        med = float(np.median(v.NP_minus_other_glut.values)); low = int((v.NP_minus_other_glut.values < 0).sum())
        w = stats.wilcoxon(v.NP.values, v.other_glut.values, alternative="two-sided")
        ck.eq(f"{m}: median difference", med, float(r.median_NP_minus_other_glut_gene_z), tol=1e-12, src="LB1/g15_tasic_summary.tsv")
        ck.eq(f"{m}: donors with near-projecting lower", low, int(r.n_donors_NP_lower), src="LB1/g15_tasic_summary.tsv")
        ck.eq(f"{m}: Wilcoxon statistic", float(w.statistic), float(r.wilcoxon_statistic), tol=1e-9, src="recomputed from LB1/g15_tasic_paired_donors.tsv")
        ck.eq(f"{m}: Wilcoxon p", float(w.pvalue), float(r.wilcoxon_two_sided_p), tol=1e-12, src="recomputed from LB1/g15_tasic_paired_donors.tsv")
        ck.eq(f"{m}: genes of the module in the atlas matrix", (int(r.n_genes), int(r.n_genes_in_matrix)), {"CW_Down113": (113, 113), "CW_Up23": (23, 23), "PB_Down31": (31, 31)}[m], src="LB1/g15_tasic_summary.tsv")
        rows.append({"Module": LAB[m], "Record type": "Summary", "Genes of the module in the atlas (n)": int(r.n_genes_in_matrix), "Paired donors (n)": int(r.n_paired_donors),
                     "Median difference": float(r.median_NP_minus_other_glut_gene_z), "Donors with near-projecting lower (n)": int(r.n_donors_NP_lower),
                     "Wilcoxon signed-rank statistic": float(r.wilcoxon_statistic), "p": float(r.wilcoxon_two_sided_p)})
    # values quoted in the text (numbers.md D12)
    ck.eq("Down-113: median difference rounds to -0.50", round(float(s.loc["CW_Down113"].median_NP_minus_other_glut_gene_z), 2), -0.50, src="swap/numbers.md D12")
    ck.eq("Down-113: near-projecting lower in 23 of 23 donors", int(s.loc["CW_Down113"].n_donors_NP_lower), 23, src="swap/numbers.md D12")
    ck.eq("Down-113: Wilcoxon p = 2.4e-7", f"{float(s.loc['CW_Down113'].wilcoxon_two_sided_p):.1e}", "2.4e-07", src="swap/numbers.md D12")
    cols = [("Module", "Module: Down-113 and Up-23 are the 113 genes lower and the 23 genes higher in mdx52 than in mdx23 in the cell-wise test of PN_L6_Htr2c; Down-31 (animal-level) is the 31 genes lower in mdx52 in the per-mouse pseudo-bulk analysis"),
            ("Record type", "Donor (one row per donor animal of the atlas) or Summary (one row per module)"),
            ("Donor", "Donor identifier of the atlas (Donor rows)"),
            ("Near-projecting (mean gene z)", "Mean over the genes of the module of the gene-wise z score, averaged over the near-projecting cells of the donor (Donor rows)"),
            ("Other glutamatergic (mean gene z)", "The same mean over the cells of the other glutamatergic subclasses of the donor (Donor rows)"),
            ("Near-projecting minus other glutamatergic", "Difference of the two means (Donor rows); negative when the module is lower in near-projecting cells"),
            ("Genes of the module in the atlas (n)", "Genes of the module present in the atlas matrix (Summary rows)"),
            ("Paired donors (n)", "Donors with at least three cells in both groups (Summary rows)"),
            ("Median difference", "Median over the donors of the difference (Summary rows)"),
            ("Donors with near-projecting lower (n)", "Donors with a negative difference (Summary rows)"),
            ("Wilcoxon signed-rank statistic", "Statistic of the two-sided Wilcoxon signed-rank test of the donor means, near-projecting against other glutamatergic (Summary rows)"),
            ("p", "Two-sided p of that test (Summary rows)")]
    df = pd.DataFrame(rows)[[c for c, _ in cols]]
    ck.eq("rows 3 x (23 donors + 1 summary)", len(df), 72, src="LB1/g15_tasic_paired_donors.tsv")
    EXTRA.setdefault(6, []).append(dict(sheet="Baseline in visual cortex", rows=len(df), modules=[LAB[m] for m in MODS]))
    nf = {"Near-projecting (mean gene z)": "0.0000", "Other glutamatergic (mean gene z)": "0.0000", "Near-projecting minus other glutamatergic": "0.0000",
          "Median difference": "0.0000", "Wilcoxon signed-rank statistic": "0.0", "p": "0.00E+00"}
    return dict(name="Baseline in visual cortex", df=_obj(df), columns=cols, numfmt=nf, widths={"Module": 14, "Record type": 12, "Donor": 12},
                sources=[f"{LB1}/g15_tasic_paired_donors.tsv", f"{LB1}/g15_tasic_summary.tsv", f"{LB1}/analysis_g15_tasic_pb31.py", f"{V4}/sd4_h.py"],
                description="Baseline expression of the modules in the mouse visual-cortex atlas of Tasic et al. 2018 (wild-type animals): per donor, the mean gene z of the module in near-projecting cells and in the cells of the other glutamatergic subclasses, their difference, and per module the median difference with the Wilcoxon signed-rank test (23 donors; 72 rows).",
                unit="Donor animal of the atlas (one pair of means per donor)",
                tests=["Wilcoxon signed-rank test, two-sided, on the donor means (near-projecting against other glutamatergic)"],
                notes=["The atlas is an external dataset of wild-type animals and does not control for the strain background of the mdx lines.",
                       "The gene z score is computed per gene across the cells of the atlas before averaging over the genes of a module."])


def annotate(MAN):
    for e in MAN["files"]:
        if e["key"] in EXTRA:
            e.setdefault("v4_extra_additions", [])
            e["v4_extra_additions"] += EXTRA[e["key"]]
