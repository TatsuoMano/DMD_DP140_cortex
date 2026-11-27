"""Supplementary Data build key 4 (final Supplementary Data 5): per-animal cell-type proportions, from the main mirror
(stage 3, B1; 2026-10-22). Port of the Supplementary Data 4 block of v3/build_supp_data_A.py (which the v4 build copied from
the v3 workbook): the same three sheets, values recomputed from the mirror's per-animal counts (M01 on the analysis object of
the doublet rerun) and asserted against the mirror's table celltype_proportions_by_genotype.csv. The counts per animal are
those of the nuclei with a cell type (analysis_eligible); the nuclei without a cell type and the nuclei awaiting a decision
are given in their own columns (RERUN_PLAN.md 2-1). The cell types are the allowed types of dr_manifest.json."""
from sd4_common import *
from scipy import stats
from statsmodels.stats.multitest import multipletests

P = f"{A}/2026-09-25_celltype_proportions"
GENOS = ["WT", "mdx23", "mdx52"]


def build4():
    ck = Check("SD4")
    M = DR.manifest(); NC = drsupp.counts()
    ca = pd.read_csv(f"{P}/nuclei_counts_per_animal.csv").set_index("Sample")
    geno = ca.pop("Condition")
    den = pd.read_csv(f"{P}/denominators_by_animal.csv").set_index("Sample")
    saved = pd.read_csv(f"{P}/celltype_proportions_by_genotype.csv")
    types = DS.allowed_types()
    ck.eq("cell-type columns = allowed types of dr_manifest", sorted(ca.columns), sorted(types), src="dr_manifest.json")
    ck.eq("12 animals, 4 per genotype", geno.value_counts().reindex(GENOS).tolist(), [4, 4, 4], src="nuclei_counts_per_animal.csv")
    ck.eq("nuclei per type = dr_manifest cell_types_analysis", {c: int(ca[c].sum()) for c in ca.columns}, {k: int(v) for k, v in M["cell_types_analysis"].items()}, src="dr_manifest.json")
    ck.eq("nuclei per animal = dr_manifest per_animal_analysis", {a: int(v) for a, v in ca.sum(axis=1).items()}, {k: int(v) for k, v in M["nuclei"]["per_animal_analysis"].items()}, src="dr_manifest.json")
    ck.eq("denominators: with a cell type = row sums", den.loc[ca.index, "n_analysis_eligible"].tolist(), ca.sum(axis=1).tolist(), src="denominators_by_animal.csv")
    ck.eq("denominators: retained = with + without + pending", den.n_all.tolist(), (den.n_analysis_eligible + den.n_unassigned + den.n_pending).tolist(), src="denominators_by_animal.csv")
    ck.eq("denominators: retained per animal = dr_manifest per_animal_all", {a: int(v) for a, v in den.n_all.items()}, {k: int(v) for k, v in M["nuclei"]["per_animal_all"].items()}, src="dr_manifest.json")
    ck.eq("PN_L6_Htr2c per animal = dr_manifest", {a: int(v) for a, v in ca.PN_L6_Htr2c.items()}, {k: int(v) for k, v in M["PN_L6_Htr2c"]["per_animal"].items()}, src="dr_manifest.json")
    pn_types = [c for c in ca.columns if c.startswith("PN_")]
    prow = []
    for dn, denom in (("all nuclei", ca.sum(axis=1)), ("excitatory PN", ca[pn_types].sum(axis=1))):
        prop = ca.div(denom, axis=0) * 100
        for ct in ca.columns:
            if dn == "excitatory PN" and not ct.startswith("PN_"):
                continue
            v = {g: prop.loc[geno[geno == g].index, ct].values for g in GENOS}
            prow.append({"Denominator": dn, "Cell type": ct, "Mean % per animal, WT": v["WT"].mean(), "Mean % per animal, mdx23": v["mdx23"].mean(),
                         "Mean % per animal, mdx52": v["mdx52"].mean(), "SD, WT": v["WT"].std(ddof=1), "SD, mdx23": v["mdx23"].std(ddof=1),
                         "SD, mdx52": v["mdx52"].std(ddof=1), "Kruskal–Wallis p (three genotypes)": stats.kruskal(*v.values()).pvalue,
                         "Mann–Whitney p (mdx52 vs WT)": stats.mannwhitneyu(v["mdx52"], v["WT"], alternative="two-sided").pvalue})
    P4 = pd.DataFrame(prow)
    for dn in P4.Denominator.unique():
        m = P4.Denominator == dn
        P4.loc[m, "Kruskal–Wallis q (BH within denominator)"] = multipletests(P4.loc[m, "Kruskal–Wallis p (three genotypes)"], method="fdr_bh")[1]
        P4.loc[m, "Mann–Whitney q (BH within denominator)"] = multipletests(P4.loc[m, "Mann–Whitney p (mdx52 vs WT)"], method="fdr_bh")[1]
    ck.eq("rows: all types plus the excitatory types", len(P4), len(types) + len(pn_types), src="this table")
    sv = saved.rename(columns={"denominator": "Denominator", "celltype": "Cell type"}).set_index(["Denominator", "Cell type"]).loc[list(zip(P4.Denominator, P4["Cell type"]))]
    for a_, b_ in [("Mean % per animal, WT", "WT"), ("Mean % per animal, mdx23", "mdx23"), ("Mean % per animal, mdx52", "mdx52"), ("SD, WT", "WT_sd"), ("SD, mdx52", "mdx52_sd"),
                   ("Kruskal–Wallis p (three genotypes)", "KW_p"), ("Mann–Whitney p (mdx52 vs WT)", "MW_mdx52_vs_WT_p"), ("Kruskal–Wallis q (BH within denominator)", "KW_q"),
                   ("Mann–Whitney q (BH within denominator)", "MW_q")]:
        ck.series(f"{a_} recomputed = mirror table", P4[a_].values, sv[b_].values, tol=1e-9, src="celltype_proportions_by_genotype.csv")
    P4["Denominator"] = P4.Denominator.map({"all nuclei": "All nuclei with a cell type", "excitatory PN": "Excitatory projection neurons"})
    # PN_L6_Htr2c nuclei per genotype
    h4 = []
    kw_counts = stats.kruskal(*[ca.loc[geno[geno == g].index, "PN_L6_Htr2c"].values for g in GENOS]).pvalue
    for g in GENOS:
        v = ca.loc[geno[geno == g].index, "PN_L6_Htr2c"]
        h4.append({"Genotype": g, "Animals (n)": len(v), "PN_L6_Htr2c nuclei (n)": int(v.sum()), "Mean nuclei per animal": float(v.mean()),
                   "Minimum nuclei per animal": int(v.min()), "Maximum nuclei per animal": int(v.max()),
                   "Kruskal–Wallis p of per-animal counts (three genotypes)": float(kw_counts)})
    H4 = pd.DataFrame(h4)
    ck.eq("PN_L6_Htr2c nuclei per genotype = dr_manifest", dict(zip(H4.Genotype, H4["PN_L6_Htr2c nuclei (n)"])), {k: int(v) for k, v in M["PN_L6_Htr2c"]["per_genotype"].items()}, src="dr_manifest.json")
    A4 = ca.copy()
    A4.insert(0, "Genotype", geno)
    A4.insert(1, "Retained nuclei (n)", den.loc[ca.index, "n_all"].astype(int))
    A4.insert(2, "Nuclei with a cell type (n)", ca.sum(axis=1).astype(int))
    A4.insert(3, "Nuclei without a cell type (n)", den.loc[ca.index, "n_unassigned"].astype(int))
    A4.insert(4, "Nuclei awaiting a decision (n)", den.loc[ca.index, "n_pending"].astype(int))
    A4 = A4.reset_index().rename(columns={"Sample": "Animal"})
    c4a = [("Denominator", "All nuclei of the animal with a cell type, or its excitatory projection neurons (cell types starting with PN_)"), ("Cell type", "Cell type"),
           ("Mean % per animal, WT", "Mean over the four wild-type animals of the per-animal percentage"), ("Mean % per animal, mdx23", "Mean over the four mdx23 animals"),
           ("Mean % per animal, mdx52", "Mean over the four mdx52 animals"), ("SD, WT", "Standard deviation (n−1) of the per-animal percentage, wild type"),
           ("SD, mdx23", "Standard deviation (n−1), mdx23"), ("SD, mdx52", "Standard deviation (n−1), mdx52"),
           ("Kruskal–Wallis p (three genotypes)", "Kruskal–Wallis test of the per-animal percentages across the three genotypes"),
           ("Mann–Whitney p (mdx52 vs WT)", "Two-sided Mann–Whitney test, mdx52 against wild type"),
           ("Kruskal–Wallis q (BH within denominator)", "Benjamini–Hochberg q of the Kruskal–Wallis p over the cell types of the denominator"),
           ("Mann–Whitney q (BH within denominator)", "Benjamini–Hochberg q of the Mann–Whitney p over the cell types of the denominator")]
    c4b = [("Genotype", "WT, mdx23, or mdx52"), ("Animals (n)", "Animals of the genotype"), ("PN_L6_Htr2c nuclei (n)", "PN_L6_Htr2c nuclei of the genotype"),
           ("Mean nuclei per animal", "Mean PN_L6_Htr2c nuclei per animal"), ("Minimum nuclei per animal", "Smallest per-animal number"), ("Maximum nuclei per animal", "Largest per-animal number"),
           ("Kruskal–Wallis p of per-animal counts (three genotypes)", "Kruskal–Wallis test of the per-animal numbers of PN_L6_Htr2c nuclei across the three genotypes (same value on the three rows)")]
    c4c = [("Animal", "Animal identifier"), ("Genotype", "WT, mdx23, or mdx52"), ("Retained nuclei (n)", "Nuclei of the animal after doublet removal (including the nuclei labeled by transfer)"),
           ("Nuclei with a cell type (n)", "Retained nuclei with a cell type: the denominator of the percentages"),
           ("Nuclei without a cell type (n)", "Retained nuclei that received no cell type in the relabeling of six types (not in any percentage)"),
           ("Nuclei awaiting a decision (n)", "Nuclei of a type whose status awaited a decision")] + [(c, f"Nuclei of the animal assigned to {c}") for c in ca.columns]
    x = P4.set_index(["Denominator", "Cell type"])
    pe = x.loc[("Excitatory projection neurons", "PN_L6_Htr2c")]; pa = x.loc[("All nuclei with a cell type", "PN_L6_Htr2c")]
    nq = int((P4[["Kruskal–Wallis q (BH within denominator)", "Mann–Whitney q (BH within denominator)"]] < 0.05).any(axis=None))
    src = [f"{P}/nuclei_counts_per_animal.csv", f"{P}/denominators_by_animal.csv", f"{P}/celltype_proportions_by_genotype.csv", f"{P}/RESULTS.md",
           f"{DR.SCRIPTS}/04_mouse_processing/celltype_proportions/analysis_celltype_proportions.py", os.path.join(DR.MIRROR, "dr_manifest.json")]
    nf_p = {**{c: "0.00" for c, _ in c4a if c.startswith(("Mean", "SD"))}, **{c: "General" for c, _ in c4a if " p " in c + " " or " q " in c + " "}}
    sheets = [dict(name="Proportions", df=P4[[c for c, _ in c4a]], columns=c4a, numfmt=nf_p, sources=src,
                   description=f"Per-animal percentage of each cell type, with all nuclei with a cell type ({len(types)} types) and with excitatory projection neurons ({len(pn_types)} types) as the denominator, by genotype.",
                   unit="Animal (n=4 per genotype)", tests=["Kruskal–Wallis test across the three genotypes and two-sided Mann–Whitney test of mdx52 against wild type on the per-animal percentages; Benjamini–Hochberg within each denominator"],
                   notes=[("No type reaches q<0.05." if not nq else "Some types reach q<0.05 (see the q columns)."),
                          f"PN_L6_Htr2c is {pe['Mean % per animal, WT']:.1f}%, {pe['Mean % per animal, mdx23']:.1f}%, and {pe['Mean % per animal, mdx52']:.1f}% of the excitatory projection neurons in wild type, mdx23, and mdx52 (Kruskal–Wallis p={pe['Kruskal–Wallis p (three genotypes)']:.2g}) and {pa['Mean % per animal, WT']:.1f}%, {pa['Mean % per animal, mdx23']:.1f}%, and {pa['Mean % per animal, mdx52']:.1f}% of all nuclei with a cell type (p={pa['Kruskal–Wallis p (three genotypes)']:.2g})."]),
              dict(name="PN_L6_Htr2c nuclei", df=H4[[c for c, _ in c4b]], columns=c4b, numfmt={"Mean nuclei per animal": "0.0", "Kruskal–Wallis p of per-animal counts (three genotypes)": "General"}, sources=src[:1] + src[-1:],
                   description="PN_L6_Htr2c nuclei by genotype, with the per-animal mean and range.", unit="Animal (n=4 per genotype)",
                   tests=["Kruskal–Wallis test of the per-animal numbers across the three genotypes"], notes=[]),
              dict(name="Nuclei per animal", df=A4[[c for c, _ in c4c]], columns=c4c, numfmt={}, sources=src[:2] + src[-1:],
                   description=f"Nuclei of each cell type in each of the 12 animals, with the retained nuclei and the nuclei without a cell type, from which the percentages are computed.", unit="Animal", tests=["None"], notes=[])]
    title = "Per-animal cell-type proportions by genotype"
    unit = {"Proportions": "Animal (n=4 per genotype)", "PN_L6_Htr2c nuclei": "Animal (n=4 per genotype)", "Nuclei per animal": "Animal"}
    tests = [("Kruskal–Wallis", "Per-animal percentages (and per-animal PN_L6_Htr2c counts) across the three genotypes"), ("Mann–Whitney (two-sided)", "mdx52 against wild type"),
             ("Benjamini–Hochberg", "Over the cell types within each denominator")]
    abbrev = "BH, Benjamini–Hochberg; CT, corticothalamic; IN, interneuron; IT, intratelencephalic; ODC, oligodendrocytes; OPC, oligodendrocyte precursor cells; PN, projection neuron; SD, standard deviation; WT, wild type."
    notes = [f"Percentages use the {f_(M['nuclei']['analysis_total'])} nuclei with a cell type; the {f_(int(den.n_unassigned.sum()))} retained nuclei without a cell type are counted in the sheet Nuclei per animal only.",
             f"{len(types)} cell types (the allowed types of dr_manifest.json)."]
    pts = [f"Three sheets: Proportions ({len(P4)} rows), PN_L6_Htr2c nuclei (3 rows), Nuclei per animal (12 rows).", "Unit: the animal (four per genotype)."]
    finish(4, title, sheets, unit, tests, abbrev, notes, ck, pts, extra=dict(dr_variant=DR.VARIANT), with_rows=True)


f_ = drsupp.f
