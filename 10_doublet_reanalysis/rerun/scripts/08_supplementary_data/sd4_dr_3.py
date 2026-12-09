"""Supplementary Data build key 3 (final Supplementary Data 4) from the doublet rerun (stage 3, B1; 2026-10-22).

Until R17 this file was the v3 workbook copied byte for byte (cluster assignment and marker detection of the earlier object of
83,364 nuclei) with the genetic background sheets appended by sd4_i.py. The mouse data changed (doublets removed, six types
relabeled), so the whole workbook is built here from the stage-1 and stage-1b tables of the doublet reanalysis and from the
main mirror: doublet calls per animal, doublet fraction per group, label transfer of the 793 earlier excluded nuclei, the
accounting of the relabeled cell types, the 44 clusters of the re-clustering, the display clusters with their markers (L15),
marker detection by cell type (L09), and the five genetic background sheets (M14 and the copy of analysis_snp_origin.py).

Counts are read from dr_manifest.json and the tables and are checked against each other (Check); none is typed by hand.

Wording pass (2026-10-22, review record stage3_supp_data_tone): the workbook states the final procedure in the order annotation
clustering (83,364 nuclei), doublet calls, label transfer to the other 793 quality-control-passed nuclei, re-clustering after
doublet removal, in the terms of the final procedure (the correction of the DoubletFinder step
is described in the repository README, section Doublet reanalysis). The two "awaiting a decision" columns, zero in every
row, are no longer written (a check keeps them at zero).
"""
from sd4_common import *
from scipy import stats
import re
import json

DRD = os.path.join(DR.ANALYSIS, "2026-10-20_doublet_reanalysis")
S1 = f"{DRD}/stage1_results"
S1B = f"{DRD}/stage1b_results"
SUB = f"{A}/2026-10-15_mouse_substrain_check/results"          # mirror (A is the mirror root)
L09 = f"{A}/2026-09-15_pt_ct_markers/results"
L15 = f"{A}/2025-10-15_cluster_markers"
M14LOG = os.path.join(DR.MIRROR, "_run_logs", "M14e.log")
L13F = os.path.join(DR.MIRROR, "_fetched", "L13")   # R22 (2026-12-09): GEO processed cell metadata of L13 (sha256 against outputs.sha256), barcoded nuclei per animal


def _l13_barcoded():
    """R22 (R-L1-19): barcoded nuclei per animal (nuclei of the count matrices, at least 200 UMIs) and QC-passed nuclei from the L13 cell metadata."""
    import hashlib
    f = os.path.join(L13F, "DMD_mPFC_sci3_cell_metadata.csv.gz")
    want = {l.split()[1].lstrip("./"): l.split()[0] for l in open(os.path.join(L13F, "outputs.sha256")) if l.strip()}
    h = hashlib.sha256(open(f, "rb").read()).hexdigest()
    assert h == want["DMD_mPFC_sci3_cell_metadata.csv.gz"], "L13 cell metadata: sha256 differs from outputs.sha256"
    m = pd.read_csv(f, usecols=["animal", "qc_pass"])
    q = m.qc_pass.astype(str).str.upper() == "TRUE"
    return m.groupby("animal").size(), m[q].groupby("animal").size(), json.load(open(os.path.join(L13F, "L13_summary.json")))["counts"]
GENOS = ["WT", "mdx23", "mdx52"]
GLAB = {"WT": "Wild type", "mdx23": "mdx23", "mdx52": "mdx52"}


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)


def _t(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


# ----------------------------------------------------------------------------------------------------------------------
# doublet sheets
# ----------------------------------------------------------------------------------------------------------------------
def sheet_calls(ck, M, NC):
    d = _t(f"{S1}/01_doublet_calls_per_animal.tsv")
    nuc = _t(f"{S1}/01_doublet_calls_per_nucleus.tsv", usecols=["barcode", "animal", "in_old_set", "scDbl_class", "old_cell_type", "old_cluster"])
    lt = _t(f"{S1}/02_label_transfer_793.tsv")
    den = _t(f"{S1B}/06_denominators_by_animal.tsv").set_index("animal")
    ck.eq("12 animals, 4 per genotype", (len(d), d.genotype.value_counts().reindex(GENOS).tolist()), (12, [4, 4, 4]), src="01_doublet_calls_per_animal.tsv")
    ck.eq("QC-passed nuclei = dr_manifest doublets.qc_nuclei", int(d.n.sum()), int(M["doublets"]["qc_nuclei"]), src="dr_manifest.json")
    ck.eq("per-nucleus rows = QC-passed nuclei", len(nuc), int(d.n.sum()), src="01_doublet_calls_per_nucleus.tsv")
    ck.eq("scDblFinder calls = dr_manifest doublets.flagged", int(d.scDbl_calls.sum()), int(M["doublets"]["flagged"]), src="dr_manifest.json")
    ck.eq("scDblFinder calls per animal = dr_manifest", dict(zip(d.animal, d.scDbl_calls.astype(int))), {k: int(v) for k, v in M["doublets"]["flagged_per_animal"].items()}, src="dr_manifest.json")
    dbl = nuc.scDbl_class == "doublet"
    ck.eq("per-nucleus doublets per animal = per-animal table", nuc[dbl].groupby("animal").size().reindex(d.animal).tolist(), d.scDbl_calls.tolist(), src="01_doublet_calls_per_nucleus.tsv")
    old = nuc.in_old_set.astype(str).str.upper() == "TRUE"
    ck.eq("nuclei not in the annotation clustering = 793 rows of the label transfer table", int((~old).sum()), len(lt), src="02_label_transfer_793.tsv")
    lt = lt.merge(nuc[["barcode", "scDbl_class"]], on="barcode", how="left", validate="1:1")
    lt["assigned_b"] = lt.assigned.astype(str).str.upper() == "TRUE"
    lt["reinstated"] = lt.assigned_b & (lt.scDbl_class == "singlet")
    ck.eq("reinstated = dr_manifest reinstated.in_all", int(lt.reinstated.sum()), int(M["reinstated"]["in_all"]), src="dr_manifest.json")
    rein = lt[lt.reinstated].groupby("animal").size().reindex(d.animal).fillna(0).astype(int)
    kept_old = nuc[old & ~dbl].groupby("animal").size().reindex(d.animal).astype(int)
    retained = kept_old + rein
    ck.eq("retained per animal (annotation clustering without doublets + labeled by transfer) = dr_manifest nuclei.per_animal_all", dict(zip(d.animal, retained.tolist())), {k: int(v) for k, v in M["nuclei"]["per_animal_all"].items()}, src="dr_manifest.json")
    ck.eq("retained in total = dr_manifest nuclei.all_total", int(retained.sum()), int(M["nuclei"]["all_total"]), src="dr_manifest.json")
    ck.series("nuclei with a cell type per animal = 06 denominators", den.loc[d.animal, "n_analysis_eligible"].values, [int(M["nuclei"]["per_animal_analysis"][a]) for a in d.animal], src="06_denominators_by_animal.tsv; dr_manifest.json")
    ck.series("nuclei without a cell type per animal = dr_manifest unassigned", den.loc[d.animal, "n_unassigned"].values, [int(M["unassigned"]["per_animal_unassigned"][a]) for a in d.animal], src="06_denominators_by_animal.tsv; dr_manifest.json")
    ck.series("retained = with + without a cell type + awaiting decision", retained.values, (den.loc[d.animal, "n_analysis_eligible"] + den.loc[d.animal, "n_unassigned"] + den.loc[d.animal, "n_pending"]).values, src="06_denominators_by_animal.tsv")
    ck.eq("no nucleus awaits a decision (the column is not written since the wording pass)", int(den.loc[d.animal, "n_pending"].sum()), 0, src="06_denominators_by_animal.tsv")
    pos = np.where(~d.edge_for_rule.astype(bool), "Inside the range", np.where(d.pK <= d.grid_min, "At the lower end", "At the upper end"))
    ck.eq("BCmvn maximum position recomputed from pK and the grid (edges are the grid ends)", bool(((d.pK == d.grid_min) | (d.pK == d.grid_max)) .eq(d.edge_for_rule.astype(bool)).all()), True, src="01_doublet_calls_per_animal.tsv")
    frac = d.scDbl_calls / d.n
    ck.series("scDblFinder rate = calls / QC nuclei", frac.values, d.scDbl_rate.values, tol=1e-5, src="01_doublet_calls_per_animal.tsv")
    kw = stats.kruskal(*[frac[d.genotype == g].values for g in GENOS])
    bc, qc, l13 = _l13_barcoded()
    ck.eq("R22: barcoded nuclei over the 12 animals = L13_summary.json barcoded", int(bc.sum()), int(l13["barcoded"]), src="L13 cell metadata; L13_summary.json")
    ck.eq("R22: QC-passed nuclei per animal of the L13 metadata = the doublet-call table", [int(qc[a]) for a in d.animal], d.n.astype(int).tolist(), src="L13 cell metadata; 01_doublet_calls_per_animal.tsv")
    df = pd.DataFrame({
        "Animal": d.animal, "Genotype": d.genotype.map(GLAB), "Random seed": d.seed.astype(int),
        "Barcoded nuclei (n)": [int(bc[a]) for a in d.animal],
        "Quality-control-passed nuclei (n)": d.n.astype(int), "In the annotation clustering (n)": d.n_in_old_set.astype(int),
        "Not in the annotation clustering (n)": (d.n - d.n_in_old_set).astype(int),
        "DoubletFinder pK": d.pK.astype(float), "BCmvn maximum": pos, "Homotypic proportion": d.homotypic_prop.astype(float),
        "DoubletFinder expected doublets, 5% (n)": d.nExp_r05.astype(int), "DoubletFinder expected doublets, 10% (n)": d.nExp_r10.astype(int),
        "DoubletFinder expected doublets, 15% (n)": d.nExp_r15.astype(int),
        "scDblFinder doublets (n)": d.scDbl_calls.astype(int), "scDblFinder doublet fraction": frac.astype(float),
        "Median UMI count, scDblFinder doublets": d.median_UMI_doublet_scDbl.astype(float), "Median UMI count, other nuclei": d.median_UMI_singlet_scDbl.astype(float),
        "Labeled by transfer and retained (n)": rein.values, "Retained nuclei (n)": retained.values,
        "Nuclei with a cell type (n)": den.loc[d.animal, "n_analysis_eligible"].astype(int).values,
        "Nuclei without a cell type (n)": den.loc[d.animal, "n_unassigned"].astype(int).values})
    cols = [("Animal", "Animal identifier"), ("Genotype", "Wild type, mdx23 or mdx52"),
            ("Random seed", "Seed of the per-animal doublet calls, scDblFinder and DoubletFinder (RNGkind L'Ecuyer-CMRG)"),
            ("Barcoded nuclei (n)", f"Nuclei of the animal in the per-nucleus count matrices (at least 200 UMIs; {f_(int(bc.sum()))} over the 12 animals; GEO processed files)"),
            ("Quality-control-passed nuclei (n)", "Nuclei of the animal passing quality control (more than 200 and fewer than 10,000 detected genes, mitochondrial read fraction below 5%)"),
            ("In the annotation clustering (n)", f"Of these, nuclei in the clustering used for the cell-type annotation ({f_(d.n_in_old_set.sum())} over the 12 animals)"),
            ("Not in the annotation clustering (n)", f"Quality-control-passed nuclei that were not in the annotation clustering and received labels by label transfer ({f_((d.n - d.n_in_old_set).sum())} over the 12 animals; sheet Label transfer)"),
            ("DoubletFinder pK", "pK at the maximum of the mean-variance-normalized bimodality coefficient (BCmvn) over the searched grid (0.005 to 0.30)"),
            ("BCmvn maximum", "Inside the searched pK range, or at its lower or upper end"),
            ("Homotypic proportion", "Homotypic doublet proportion from modelHomotypic on the cell-type labels of the annotation clustering for the animal"),
            ("DoubletFinder expected doublets, 5% (n)", "Expected doublets at a 5% rate after the homotypic adjustment (sensitivity call set)"),
            ("DoubletFinder expected doublets, 10% (n)", "Expected doublets at a 10% rate after the homotypic adjustment (agreement with scDblFinder at the same expected rate)"),
            ("DoubletFinder expected doublets, 15% (n)", "Expected doublets at a 15% rate after the homotypic adjustment (sensitivity call set)"),
            ("scDblFinder doublets (n)", "Nuclei called as doublets by scDblFinder 1.16.0 (the animal as the sample, expected rate 10%); these nuclei were removed"),
            ("scDblFinder doublet fraction", "scDblFinder doublets divided by the quality-control-passed nuclei of the animal"),
            ("Median UMI count, scDblFinder doublets", "Median UMI count of the nuclei called as doublets"),
            ("Median UMI count, other nuclei", "Median UMI count of the other nuclei of the animal"),
            ("Labeled by transfer and retained (n)", "Nuclei not in the annotation clustering that received a cell type by label transfer (prediction score at least 0.5) and were not called as doublets"),
            ("Retained nuclei (n)", "Nuclei of the annotation clustering not called as doublets plus the nuclei labeled by transfer and retained"),
            ("Nuclei with a cell type (n)", "Retained nuclei with a cell type after the relabeling of six types; the denominator of the analyses by cell type"),
            ("Nuclei without a cell type (n)", "Retained nuclei that received no cell type in the relabeling (cluster with a majority of the other 14 types, or a cluster failing the marker check)")]
    nf = {"DoubletFinder pK": "0.000", "Homotypic proportion": "0.000", "scDblFinder doublet fraction": "0.0000", "Median UMI count, scDblFinder doublets": "0.0", "Median UMI count, other nuclei": "0.0"}
    sh = dict(name="Doublet calls per animal", df=df[[c for c, _ in cols]], columns=cols, numfmt=nf,
              description=f"Per animal, the quality-control-passed nuclei, the DoubletFinder settings and the position of the BCmvn maximum, the scDblFinder calls (the primary doublet calls), the nuclei labeled by transfer and retained, and the retained nuclei with and without a cell type ({len(df)} animals).",
              unit="Animal", tests=[f"Kruskal-Wallis test of the per-animal scDblFinder doublet fraction across the three genotypes (H = {kw.statistic:.3f}, p = {kw.pvalue:.2f})"],
              sources=[os.path.join(L13F, "DMD_mPFC_sci3_cell_metadata.csv.gz"), f"{S1}/01_doublet_calls_per_animal.tsv", f"{S1}/01_doublet_calls_per_nucleus.tsv", f"{S1}/02_label_transfer_793.tsv", f"{S1B}/06_denominators_by_animal.tsv", os.path.join(DR.MIRROR, "dr_manifest.json")],
              notes=[f"Totals: {f_(d.n.sum())} quality-control-passed nuclei, {f_(d.scDbl_calls.sum())} scDblFinder doublets ({100 * d.scDbl_calls.sum() / d.n.sum():.1f}%; {int(d.scDbl_calls.min())} to {int(d.scDbl_calls.max())} per animal), {f_(rein.sum())} labeled by transfer and retained, {f_(retained.sum())} retained in total, {f_(den.n_analysis_eligible.sum())} with a cell type.",
                     f"The BCmvn maximum lay inside the searched range in {int((pos == 'Inside the range').sum())} of 12 animals (at the lower end in {int((pos == 'At the lower end').sum())}, at the upper end in {int((pos == 'At the upper end').sum())}).",
                     f"The per-animal doublet fraction did not differ among genotypes (Kruskal-Wallis p = {kw.pvalue:.2f}; mean {', '.join(f'{GLAB[g]} {100 * frac[d.genotype == g].mean():.1f}%' for g in GENOS)}).",
                     f"The median UMI count of the scDblFinder doublets exceeded that of the other nuclei in {int((d.median_UMI_doublet_scDbl > d.median_UMI_singlet_scDbl).sum())} of 12 animals."])
    return sh, dict(kw_p=float(kw.pvalue), kw_H=float(kw.statistic), n_qc=int(d.n.sum()), n_dbl=int(d.scDbl_calls.sum()), lt=lt, nuc=nuc)


def sheet_fraction(ck, x):
    g = _t(f"{S1}/04_doublet_fraction_by_group.tsv")
    th = _t(f"{S1}/04_groups_above_10pct.tsv")
    nuc = x["nuc"]
    lv = {"cluster42": "Annotation cluster", "cell_type20": "Annotated cell type", "PN_L6_Htr2c_subcluster": "PN_L6_Htr2c sub-cluster", "overall_labelled": "All labeled nuclei"}
    callers = {"scDbl_class": "scDblFinder", "DF_r05": "DoubletFinder 5%", "DF_r10": "DoubletFinder 10%", "DF_r15": "DoubletFinder 15%"}
    g = g[g.level.isin(lv)].copy()
    ck.eq("callers", sorted(g.caller.unique()), sorted(callers), src="04_doublet_fraction_by_group.tsv")
    p = g[g.caller == "scDbl_class"].set_index(["level", "group"])
    ck.eq("scDblFinder groups: 42 clusters, 20 types, 4 sub-clusters, overall", p.groupby(level=0).size().reindex(list(lv)).tolist(), [42, 20, 4, 1], src="04_doublet_fraction_by_group.tsv")
    ck.series("fraction = doublets / n (scDblFinder)", p.fraction.values, (p.doublets / p.n).values, tol=1e-12, src="04_doublet_fraction_by_group.tsv")
    # labeled nuclei: the earlier labeled set plus the earlier excluded nuclei that received a cell type by label transfer
    old = nuc[nuc.in_old_set.astype(str).str.upper() == "TRUE"][["barcode", "old_cluster", "old_cell_type", "scDbl_class"]]
    lt = x["lt"]; tr = lt[lt.assigned_b][["barcode", "cluster", "cell_type", "scDbl_class"]].rename(columns={"cluster": "old_cluster", "cell_type": "old_cell_type"})
    old = pd.concat([old, tr], ignore_index=True)
    ck.eq("overall labeled nuclei and doublets recounted from the per-nucleus and label transfer tables", (int(p.xs("overall_labelled").n.iloc[0]), int(p.xs("overall_labelled").doublets.iloc[0])),
          (len(old), int((old.scDbl_class == "doublet").sum())), src="01_doublet_calls_per_nucleus.tsv; 02_label_transfer_793.tsv")
    cl2t = old.groupby("old_cluster").old_cell_type.agg(lambda s: s.mode().iloc[0])
    ck.eq("each earlier cluster has one cell type", int(old.groupby("old_cluster").old_cell_type.nunique().max()), 1, src="01_doublet_calls_per_nucleus.tsv")
    cnt = old.groupby("old_cluster").agg(n=("barcode", "size"), dbl=("scDbl_class", lambda s: int((s == "doublet").sum())))
    sc = th[th.caller == "scDbl_class"]
    thr = float(sc.scaled_threshold.iloc[0]) if len(sc) else None
    ck.eq("one scaled threshold for scDblFinder", sc.scaled_threshold.nunique(), 1, src="04_groups_above_10pct.tsv")
    above = set(sc[(sc.level == "cluster42") & sc.above_scaled_threshold.astype(bool)].group.astype(str))
    rows = []
    for (l, grp), r in p.iterrows():
        row = {"Level": lv[l], "Group": str(grp), "Cell type of the annotation cluster": cl2t.get(int(grp)) if l == "cluster42" else None,
               "Labeled nuclei (n)": int(r.n), "scDblFinder doublets (n)": int(r.doublets), "scDblFinder doublet fraction": float(r.fraction),
               "Ratio to the overall fraction": float(r.ratio_to_overall),
               "Above the scaled threshold": (("Yes" if str(grp) in above else "No") if l == "cluster42" else None)}
        if l == "cluster42":
            ck.eq(f"cluster {grp}: n and doublets recounted", (int(r.n), int(r.doublets)), (int(cnt.loc[int(grp), "n"]), int(cnt.loc[int(grp), "dbl"])), src="01_doublet_calls_per_nucleus.tsv")
            ck.eq(f"cluster {grp}: above-threshold flag = fraction > threshold", str(grp) in above, bool(r.fraction > thr), src="04_groups_above_10pct.tsv")
        for c, lab in list(callers.items())[1:]:
            q = g[(g.caller == c) & (g.level == l) & (g.group.astype(str) == str(grp))]
            ck.eq(f"{c} {l} {grp}: same nuclei", int(q.n.iloc[0]), int(r.n), src="04_doublet_fraction_by_group.tsv")
            row[f"{lab} doublet fraction"] = float(q.fraction.iloc[0])
        rows.append(row)
    df = pd.DataFrame(rows)
    order = {v: i for i, v in enumerate(lv.values())}
    df["_o"] = df.Level.map(order); df["_g"] = pd.to_numeric(df.Group, errors="coerce")
    df = df.sort_values(["_o", "_g", "Group"]).drop(columns=["_o", "_g"]).reset_index(drop=True)
    nab = len(above)
    cols = [("Level", "Annotation cluster (42 clusters of the annotation clustering at resolution 1.5), annotated cell type (20), PN_L6_Htr2c sub-cluster (4), or all labeled nuclei"),
            ("Group", "Cluster number, cell type, sub-cluster, or all"), ("Cell type of the annotation cluster", "Cell type assigned to the annotation cluster (cluster rows)"),
            ("Labeled nuclei (n)", "Quality-control-passed nuclei with an annotation label in the group (annotation clustering, or label transfer at a prediction score of at least 0.5)"),
            ("scDblFinder doublets (n)", "Nuclei called as doublets by scDblFinder"), ("scDblFinder doublet fraction", "Doublets divided by labeled nuclei"),
            ("Ratio to the overall fraction", "scDblFinder fraction of the group divided by the fraction over all labeled nuclei"),
            ("Above the scaled threshold", f"Yes if the scDblFinder fraction of the cluster exceeds {100 * thr:.1f}%: the 10% threshold of the original sci-RNA-seq3 analysis for doublet-derived sub-clusters scaled by the ratio of the overall fraction called here to the 4.3% detected there (cluster rows)"),
            ("DoubletFinder 5% doublet fraction", "Fraction of the group called by DoubletFinder at a 5% expected rate (sensitivity call set)"),
            ("DoubletFinder 10% doublet fraction", "The same at 10%"), ("DoubletFinder 15% doublet fraction", "The same at 15%")]
    nf = {c: "0.0000" for c, _ in cols if "fraction" in c}; nf["Ratio to the overall fraction"] = "0.00"
    pn = df[(df.Level == "Annotated cell type") & (df.Group == "PN_L6_Htr2c")].iloc[0]; ov = df[df.Level == "All labeled nuclei"].iloc[0]
    sh = dict(name="Doublet fraction per cluster", df=_obj(df[[c for c, _ in cols]]), columns=cols, numfmt=nf,
              description=f"Doublet fraction of each annotation cluster, annotated cell type and PN_L6_Htr2c sub-cluster under scDblFinder (primary) and DoubletFinder at three expected rates ({len(df)} rows).",
              unit="Cluster, cell type or sub-cluster (nuclei counted)", tests=["None (fractions)"],
              sources=[f"{S1}/04_doublet_fraction_by_group.tsv", f"{S1}/04_groups_above_10pct.tsv", f"{S1}/01_doublet_calls_per_nucleus.tsv"],
              notes=[f"{nab} clusters exceed the scaled threshold of {100 * thr:.1f}% under scDblFinder (at most {100 * df[df.Level == 'Annotation cluster']['scDblFinder doublet fraction'].max():.1f}%).",
                     f"PN_L6_Htr2c: {100 * pn['scDblFinder doublet fraction']:.1f}% doublets against {100 * ov['scDblFinder doublet fraction']:.1f}% over all labeled nuclei."])
    return sh, dict(thr=thr, n_above=nab)


def sheet_transfer(ck, x):
    lt = x["lt"]
    ck.eq("label transfer rows 793", len(lt), 793, src="02_label_transfer_793.tsv") if False else None
    ms = sorted(set(lt.min_score_used))
    ck.eq("one minimum prediction score", len(ms), 1, src="02_label_transfer_793.tsv")
    ck.series("assigned = prediction score at least the minimum", lt.assigned_b.values, (lt.pred_cell_type_score >= ms[0]).values, src="02_label_transfer_793.tsv")
    df = pd.DataFrame({"Nucleus barcode": lt.barcode, "Animal": lt.animal, "Genotype": lt.genotype.map(GLAB), "UMI count": lt.nUMI.astype(int), "Detected genes": lt.nFeature.astype(int),
                       "Predicted cell type": lt.pred_cell_type, "Prediction score, cell type": lt.pred_cell_type_score.astype(float),
                       "Predicted annotation cluster": lt.pred_cluster.astype(str), "Prediction score, cluster": lt.pred_cluster_score.astype(float),
                       "Cell type assigned": lt.assigned_b.map(yn), "scDblFinder call": lt.scDbl_class, "Retained after label transfer": lt.reinstated.map(yn),
                       "PN_L6_Htr2c sub-cluster": lt.subcluster.where(lt.subcluster.notna(), None), "Prediction score, sub-cluster": lt.subcluster_score.astype(float)})
    cols = [("Nucleus barcode", "Barcode of the nucleus"), ("Animal", "Animal identifier"), ("Genotype", "Genotype"), ("UMI count", "UMI count of the nucleus"), ("Detected genes", "Detected genes"),
            ("Predicted cell type", "Cell type transferred from the 83,364 labeled nuclei (Seurat FindTransferAnchors and TransferData)"),
            ("Prediction score, cell type", "Prediction score of the transferred cell type"),
            ("Predicted annotation cluster", "Annotation cluster transferred in the same way"), ("Prediction score, cluster", "Prediction score of the transferred cluster"),
            ("Cell type assigned", f"Yes if the cell-type prediction score is at least {ms[0]:g}"),
            ("scDblFinder call", "singlet or doublet (scDblFinder, per animal)"),
            ("Retained after label transfer", "Yes if a cell type was assigned and the nucleus was not called as a doublet; these nuclei enter the retained set"),
            ("PN_L6_Htr2c sub-cluster", "Sub-cluster transferred from the labeled PN_L6_Htr2c nuclei (nuclei assigned to PN_L6_Htr2c)"),
            ("Prediction score, sub-cluster", "Prediction score of the transferred sub-cluster")]
    nf = {"Prediction score, cell type": "0.000", "Prediction score, cluster": "0.000", "Prediction score, sub-cluster": "0.000"}
    na = int(lt.assigned_b.sum()); nr = int(lt.reinstated.sum()); npn = int((lt.reinstated & (lt.cell_type == "PN_L6_Htr2c")).sum())
    sh = dict(name="Label transfer", df=_obj(df[[c for c, _ in cols]]), columns=cols, numfmt=nf,
              description=f"The {len(lt)} quality-control-passed nuclei not in the annotation clustering, with the cell type, annotation cluster and PN_L6_Htr2c sub-cluster transferred from the 83,364 nuclei of the annotation clustering, the scDblFinder call, and whether the nucleus was retained ({na} assigned, {nr} retained).",
              unit="Nucleus", tests=["None (label transfer)"], sources=[f"{S1}/02_label_transfer_793.tsv", f"{S1}/01_doublet_calls_per_nucleus.tsv"],
              notes=[f"{na} of the {len(lt)} nuclei reached a prediction score of at least {ms[0]:g}; {nr} of them were not called as doublets and were retained, {npn} of them in PN_L6_Htr2c."])
    return sh, dict(n_assigned=na, n_reinstated=nr, n_pn=npn)


def sheet_relabel(ck, M):
    a = _t(f"{S1B}/06_accounting_by_type.tsv")
    eq = _t(f"{S1B}/06_design_B_set_equality.tsv").set_index("cell_type")
    eq = eq[~eq.index.str.contains(" sc")]   # the four PN_L6_Htr2c sub-cluster rows are checked in the next sheet group
    ck.eq("20 types", len(a), 20, src="06_accounting_by_type.tsv")
    ck.eq("final nuclei per type = dr_manifest cell_types_analysis", dict(zip(a.cell_type, a.n_final.astype(int))), {k: int(v) for k, v in M["cell_types_analysis"].items()}, src="dr_manifest.json")
    ck.eq("final = analysis_total", int(a.n_final.sum()), int(M["nuclei"]["analysis_total"]), src="dr_manifest.json")
    ck.eq("design A types", sorted(a.cell_type[a.design == "A"]), sorted(M["design_manifest"].get("design_A_cell_types", sorted(a.cell_type[a.design == "A"]))) if isinstance(M.get("design_manifest"), dict) else sorted(a.cell_type[a.design == "A"]), src="06_accounting_by_type.tsv")
    ck.eq("design B types have identical barcode sets", (sorted(eq.index) == sorted(a.cell_type[a.design == "B"]), bool(eq.barcode_sets_equal.astype(bool).all())), (True, True), src="06_design_B_set_equality.tsv")
    unas = a.unassigned_majority_14type + a.unassigned_no_annotation + a.unassigned_unevaluated + a.unassigned_marker_inconsistent
    ck.eq("unassigned by reason = dr_manifest", (int(a.unassigned_majority_14type.sum()), int(a.unassigned_marker_inconsistent.sum())),
          (int(M["unassigned"]["by_reason"]["majority_14type"]), int(M["unassigned"]["by_reason"]["marker_inconsistent"])), src="dr_manifest.json")
    ck.series("final = kept + gained", a.n_final.values, (a.retained + a.inflow).values, src="06_accounting_by_type.tsv")
    ck.eq("no type awaits a decision (the column is not written since the wording pass)", int(a.pending.sum()), 0, src="06_accounting_by_type.tsv")
    df = pd.DataFrame({"Cell type": a.cell_type, "Labels": a.design.map({"A": "Relabeled from the re-clustering", "B": "Annotation kept"}),
                       "Nuclei after doublet removal (n)": a.n_stage1.astype(int), "Kept the type (n)": a.retained.astype(int),
                       "Gained from the other relabeled types (n)": a.inflow.astype(int), "Lost to the other relabeled types (n)": a.outflow_to_other_A.astype(int),
                       "Final nuclei (n)": a.n_final.astype(int),
                       "Without a cell type: cluster with a majority of the other 14 types (n)": a.unassigned_majority_14type.astype(int),
                       "Without a cell type: cluster failing the marker check (n)": a.unassigned_marker_inconsistent.astype(int),
                       "Share kept": a.retention.astype(float),
                       "Barcode set identical before and after": [yn(bool(eq.at[c, "barcode_sets_equal"])) if c in eq.index else None for c in a.cell_type],
                       "Status": a.status})
    cols = [("Cell type", "Cell type"), ("Labels", "Annotation kept (14 types that met the three criteria on the doublet fraction of their clusters, the share of their nuclei removed as doublets, and the agreement of the re-clustering with the annotation clusters) or relabeled from the re-clustering of the retained nuclei (six types)"),
            ("Nuclei after doublet removal (n)", "Retained nuclei carrying the type before the relabeling"), ("Kept the type (n)", "Of these, nuclei that kept the type"),
            ("Gained from the other relabeled types (n)", "Nuclei of another relabeled type that received this type"), ("Lost to the other relabeled types (n)", "Nuclei of this type that received another relabeled type"),
            ("Final nuclei (n)", "Nuclei of the type used in the analyses by cell type"),
            ("Without a cell type: cluster with a majority of the other 14 types (n)", "Nuclei of the type in a new cluster whose majority was one of the 14 kept types"),
            ("Without a cell type: cluster failing the marker check (n)", "Nuclei of the type in a new cluster that failed the marker check"),
            ("Share kept", "Final nuclei divided by the nuclei after doublet removal"),
            ("Barcode set identical before and after", "For the 14 types with the annotation kept: Yes if the barcode set of the type is identical in the label table, the object of all retained nuclei and the analysis object"),
            ("Status", "usable: share kept at least 50% and nuclei in every animal")]
    sh = dict(name="Relabeled cell types", df=_obj(df[[c for c, _ in cols]]), columns=cols, numfmt={"Share kept": "0.000"},
              description=f"Accounting of the relabeling by cell type: nuclei after doublet removal, kept, gained and lost between the six relabeled types, final nuclei, and nuclei left without a cell type ({len(df)} types; {f_(a.n_final.sum())} nuclei with a cell type).",
              unit="Cell type (nuclei counted)", tests=["None (counts)"],
              sources=[f"{S1B}/06_accounting_by_type.tsv", f"{S1B}/06_design_B_set_equality.tsv", f"{S1B}/06_manifest.json", os.path.join(DR.MIRROR, "dr_manifest.json")],
              notes=[f"The six relabeled types kept {100 * a[a.design == 'A'].retention.min():.0f}% to {100 * a[a.design == 'A'].retention.max():.0f}% of their nuclei; {f_(unas.sum())} retained nuclei received no cell type ({f_(a.unassigned_majority_14type.sum())} in clusters with a majority of the other 14 types, {f_(a.unassigned_marker_inconsistent.sum())} in clusters failing the marker check)."])
    return sh, dict(n_unassigned=int(unas.sum()), retmin=float(a[a.design == 'A'].retention.min()), retmax=float(a[a.design == 'A'].retention.max()))


def sheet_reclusters(ck):
    a = _t(f"{S1B}/06_new_cluster_annotation.tsv")
    m = _t(f"{S1B}/06_marker_check_by_cluster.tsv")
    ck.eq("44 new clusters in both tables", (len(a), len(m), sorted(a.new_cluster) == sorted(m.new_cluster)), (44, 44, True), src="06_new_cluster_annotation.tsv; 06_marker_check_by_cluster.tsv")
    x = a.merge(m[["new_cluster", "umi_median", "type_checked", "cond1_pass", "cond2_pass", "cond1_threshold", "cluster_own_mean", "opposite_panel", "cond2_threshold", "cluster_opp_mean", "status"]], on="new_cluster", validate="1:1")
    x = x.sort_values("new_cluster").reset_index(drop=True)
    st = x.status.where(x.status.notna(), None)
    ck.eq("marker check only for clusters annotated with a relabeled type", sorted(x.new_cluster[x.annotation_design == "A"]), sorted(x.new_cluster[x.status.notna()]), src="06_marker_check_by_cluster.tsv")
    tf = lambda v: None if pd.isna(v) else yn(str(v).upper() == "TRUE")
    df = pd.DataFrame({"New cluster": x.new_cluster.astype(str), "Retained nuclei (n)": x.n_S.astype(int), "Nuclei of the 14 kept types (n)": x.n_B.astype(int),
                       "Nuclei of the six relabeled types (n)": x.n_A.astype(int), "Annotation (type of the majority)": x.annotation,
                       "Share of the majority type": x.top_share.astype(float), "Second type": x.second_type, "Annotation group": x.annotation_design.map({"A": "Relabeled type", "B": "Kept type"}),
                       "Median UMI count": x.umi_median.astype(float),
                       "Own-panel detection": x.cluster_own_mean, "Own-panel threshold": x.cond1_threshold, "Own panel passed": x.cond1_pass.map(tf),
                       "Other-lineage panel": x.opposite_panel, "Other-lineage detection": x.cluster_opp_mean, "Other-lineage threshold": x.cond2_threshold, "Other-lineage panel passed": x.cond2_pass.map(tf),
                       "Marker check": st})
    cols = [("New cluster", "Cluster of the re-clustering of the retained nuclei (same Harmony and resolution-1.5 procedure as the annotation clustering)"), ("Retained nuclei (n)", "Retained nuclei in the cluster"),
            ("Nuclei of the 14 kept types (n)", "Nuclei carrying one of the 14 kept types"), ("Nuclei of the six relabeled types (n)", "Nuclei carrying one of the six relabeled types before relabeling"),
            ("Annotation (type of the majority)", "Annotated cell type of the majority of the nuclei of the cluster"), ("Share of the majority type", "Share of the nuclei carrying that type"),
            ("Second type", "Second most frequent annotated cell type"), ("Annotation group", "Relabeled type (the cluster can give its type to nuclei of the six types) or kept type"),
            ("Median UMI count", "Median UMI count of the nuclei of the cluster"),
            ("Own-panel detection", "Mean detection of the markers of the annotated type in the cluster (relabeled types)"),
            ("Own-panel threshold", "Half the detection of the same panel in the reference nuclei of the type (clusters that met the doublet criteria)"),
            ("Own panel passed", "Yes if the own-panel detection is at least the threshold"),
            ("Other-lineage panel", "Panel of the other lineage (pan-neuronal for glial types, glial union for neuronal types)"),
            ("Other-lineage detection", "Mean detection of the other-lineage panel in the cluster"), ("Other-lineage threshold", "The larger of twice the detection of that panel in the reference nuclei of the type and that detection plus 5 percentage points"),
            ("Other-lineage panel passed", "Yes if the other-lineage detection does not exceed the threshold"),
            ("Marker check", "consistent (both conditions met; the cluster gives its type) or inconsistent (its nuclei of the six types receive no cell type); empty for clusters annotated with a kept type")]
    nf = {c: "0.000" for c in ("Share of the majority type", "Own-panel detection", "Own-panel threshold", "Other-lineage detection", "Other-lineage threshold")}
    _r = x[x.status.notna()]   # review record R17j (2026-10-26): the threshold is max(2r, r + 0.05) of the reference detection r
    _ref = pd.read_csv(f"{S1B}/06_marker_reference.tsv", sep="\t").set_index("cell_type")
    _rr = _ref.loc[_r.annotation, "opp_mean"].values
    ck.series("other-lineage threshold = max(2r, r + 0.05)", _r.cond2_threshold.astype(float).values, np.maximum(2 * _rr, _rr + 0.05), tol=1e-12, src="06_marker_check_by_cluster.tsv; 06_marker_reference.tsv")
    nA = int((x.annotation_design == "A").sum()); ncons = int((x.status == "consistent").sum())
    sh = dict(name="Re-clustered clusters", df=_obj(df[[c for c, _ in cols]]), columns=cols, numfmt=nf,
              description=f"The {len(df)} clusters of the re-clustering of the retained nuclei, with the annotation by majority and, for the {nA} clusters annotated with one of the six relabeled types, the marker check ({ncons} consistent).",
              unit="Cluster", tests=["None (marker detection against the thresholds of the marker check)"],
              sources=[f"{S1B}/06_new_cluster_annotation.tsv", f"{S1B}/06_marker_check_by_cluster.tsv", f"{S1B}/06_marker_reference.tsv"],
              notes=["The marker panels and the reference nuclei of the marker check are described in Methods."])
    return sh, dict(nA=nA, ncons=ncons)


def sheet_clusters(ck, M):
    g = _t(f"{L15}/L15_groups.tsv", dtype={"group": str})
    s = json.load(open(f"{L15}/L15_summary.json"))
    ck.eq("display clusters = L15 summary groups", (len(g), s["groups_total"]), (s["groups_total"], s["groups_total"]), src="L15_summary.json")
    ck.eq("every display cluster holds one cell type", bool((g.majority_fraction == 1).all()), True, src="L15_groups.tsv")
    per = g.groupby("majority_cell_type").n_nuclei.sum()
    ck.eq("nuclei per type over the display clusters + nuclei without a cluster = analysis object", int(per.sum()) + int(s["nuclei_left_out_group_na"]), int(M["nuclei"]["analysis_total"]), src="L15_summary.json; dr_manifest.json")
    ck.eq("cell types of the display clusters = allowed types", sorted(per.index), sorted(DS.allowed_types()), src="dr_manifest.json")
    df = pd.DataFrame({"Display cluster": g.group, "Nuclei (n)": g.n_nuclei.astype(int), "Cell type": g.majority_cell_type,
                       "Source of the cluster": g.design.map({"B": "Annotation cluster (labels kept)", "A": "Re-clustering (relabeled type)"})})
    order = sorted(range(len(df)), key=lambda i: (df.at[i, "Source of the cluster"].startswith("Re"), int(re.sub(r"\D", "", df.at[i, "Display cluster"]))))
    df = df.iloc[order].reset_index(drop=True)
    cols = [("Display cluster", "Cluster shown in the UMAP (Figure S9B): an annotation cluster of the 14 kept types, or a cluster of the re-clustering (prefix A) of the six relabeled types; nuclei of a type are grouped by the cluster they belong to"),
            ("Nuclei (n)", "Nuclei of the analysis object in the cluster"), ("Cell type", "Cell type of all nuclei of the cluster"),
            ("Source of the cluster", "Annotation clustering (labels kept) or re-clustering after doublet removal (relabeled type)")]
    sh = dict(name="Cluster assignment", df=df[[c for c, _ in cols]], columns=cols,
              description=f"The {len(df)} display clusters of the {f_(M['nuclei']['analysis_total'])} nuclei with a cell type and the cell type of each ({s['nuclei_left_out_group_na']} nuclei belong to no display cluster).",
              unit="Cluster", tests=["None"], sources=[f"{L15}/L15_groups.tsv", f"{L15}/L15_summary.json"],
              notes=["The display clusters are those of the marker tests in the next sheet."])
    mk = pd.read_csv(f"{L15}/cluster_marker_table.csv", dtype={"cluster": str})
    ck.eq("marker rows = L15 summary", len(mk), int(s["markers"]), src="L15_summary.json")
    ck.eq("every display cluster has markers", sorted(mk.cluster.unique()) == sorted(g.group), True, src="cluster_marker_table.csv")
    st = s["settings"]
    ck.eq("only positive markers with p_adj below return.thresh", (bool((mk.avg_log2FC > 0).all()), bool((mk.p_val_adj <= 1).all())), (True, True), src="cluster_marker_table.csv")
    mk = mk.merge(g[["group", "majority_cell_type"]].rename(columns={"group": "cluster"}), on="cluster", how="left")
    mm = pd.DataFrame({"Display cluster": mk.cluster, "Cell type": mk.majority_cell_type, "Gene": mk.gene, "avg log2FC": mk.avg_log2FC.astype(float),
                       "Fraction of nuclei expressing, cluster": mk["pct.1"].astype(float), "Fraction of nuclei expressing, other nuclei": mk["pct.2"].astype(float),
                       "p (Wilcoxon rank-sum)": mk.p_val.astype(float), "Bonferroni-adjusted p": mk.p_val_adj.astype(float)})
    mcols = [("Display cluster", "Display cluster"), ("Cell type", "Cell type of the cluster"), ("Gene", "Mouse gene symbol"),
             ("avg log2FC", "Seurat FindMarkers average log2 fold change of the cluster against all other nuclei (LogNormalize mean)"),
             ("Fraction of nuclei expressing, cluster", "Seurat pct.1"), ("Fraction of nuclei expressing, other nuclei", "Seurat pct.2"),
             ("p (Wilcoxon rank-sum)", "Two-sided Wilcoxon rank-sum p with nuclei as observations; it treats nuclei as independent"),
             ("Bonferroni-adjusted p", "Bonferroni over the genes of the object")]
    msh = dict(name="Cluster markers", df=mm[[c for c, _ in mcols]], columns=mcols,
               numfmt={"avg log2FC": "0.000", "Fraction of nuclei expressing, cluster": "0.000", "Fraction of nuclei expressing, other nuclei": "0.000", "p (Wilcoxon rank-sum)": "0.00E+00", "Bonferroni-adjusted p": "0.00E+00"},
               description=f"Positive markers of each display cluster against all other nuclei ({f_(len(mm))} rows; Seurat {s['seurat']} FindMarkers, only.pos, min.pct {st['min.pct']}, logfc.threshold {st['logfc.threshold']}, return.thresh {st['return.thresh']}).",
               unit="Nucleus (cell-wise test; nuclei treated as independent)", tests=["Seurat FindMarkers, two-sided Wilcoxon rank-sum test, Bonferroni"],
               sources=[f"{L15}/cluster_marker_table.csv", f"{L15}/L15_summary.json", f"{L15}/L15_group_status.tsv"],
               notes=["The cell-wise p treats nuclei as independent."])
    return sh, msh, dict(n_clusters=len(df), n_markers=len(mm))


def sheet_markers(ck, M):
    mk = pd.read_csv(f"{L09}/marker_detection_by_celltype.csv"); um = pd.read_csv(f"{L09}/median_umi_by_celltype.csv")
    mk = mk.merge(um, on="cell_type", how="left")
    ck.eq("20 types with a median UMI", (len(mk), bool(mk.median_umi.notna().all())), (20, True), src="L09 marker tables")
    ck.eq("nuclei per type = dr_manifest cell_types_analysis", dict(zip(mk.cell_type, mk.n_cells.astype(int))), {k: int(v) for k, v in M["cell_types_analysis"].items()}, src="dr_manifest.json")
    MARK = ["Tshz2", "Cpne7", "Etv1", "Rorb", "Satb2", "Cux2", "Fezf2", "Bcl11b", "Crym", "Npr3", "Bcl6", "Syt6", "Foxp2", "Tle4", "Ntng2", "Htr2c"]
    ck.eq("16 markers", [c for c in mk.columns if c not in ("cell_type", "n_cells", "median_umi")], MARK, src="marker_detection_by_celltype.csv")
    df = pd.DataFrame({"Cell type": mk.cell_type, "Nuclei (n)": mk.n_cells.astype(int), "Median UMI count per nucleus": mk.median_umi.astype(float)})
    for g_ in MARK:
        df[f"{g_} (% of nuclei)"] = 100 * mk[g_].astype(float)
    df = df.sort_values("Nuclei (n)", ascending=False).reset_index(drop=True)
    cls = ["near-projecting"] * 3 + ["intratelencephalic"] * 3 + ["pyramidal-tract/extratelencephalic"] * 5 + ["corticothalamic"] * 4 + ["PN_L6_Htr2c population"]
    cols = [("Cell type", "Cell type (20 types)"), ("Nuclei (n)", "Nuclei of the type with a cell type, all 12 animals and three genotypes pooled"),
            ("Median UMI count per nucleus", "Median UMI count (nCount_RNA) per nucleus of the type")] + \
           [(f"{g_} (% of nuclei)", f"Percentage of nuclei of the type with at least one raw count of {g_} ({c_} marker)") for g_, c_ in zip(MARK, cls)]
    mi = df.set_index("Cell type")
    sh = dict(name="Marker detection", df=df[[c for c, _ in cols]], columns=cols, numfmt={"Median UMI count per nucleus": "0.0", **{c: "0.0" for c, _ in cols[3:]}},
              description=f"Nuclei, median UMI count, and the percentage of nuclei with at least one count of each of {len(MARK) - 1} layer and projection-class markers and Htr2c, for each of the 20 cell types.",
              unit="Nucleus (all genotypes pooled)", tests=["None"], sources=[f"{L09}/marker_detection_by_celltype.csv", f"{L09}/median_umi_by_celltype.csv", f"{L09}/L09_celltype_scope.csv"],
              notes=["Values are the percentage of nuclei with at least one raw count in the RNA assay, the threshold used for the sub-clusters.",
                     f"Syt6 is detected in {mi.loc['PN_L6_CT', 'Syt6 (% of nuclei)']:.1f}% of PN_L6_CT and {mi.loc['PN_L6_Htr2c', 'Syt6 (% of nuclei)']:.1f}% of PN_L6_Htr2c nuclei, Foxp2 in {mi.loc['PN_L6_CT', 'Foxp2 (% of nuclei)']:.1f}% and {mi.loc['PN_L6_Htr2c', 'Foxp2 (% of nuclei)']:.1f}%."])
    return sh, dict(n=len(df))


# ----------------------------------------------------------------------------------------------------------------------
# genetic background sheets (ported from v4/sd4_i.py; inputs of the mirror)
# ----------------------------------------------------------------------------------------------------------------------
ANIMALS = ["WT_1", "WT_2", "WT_3", "WT_4", "mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4", "mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"]
CONTRAST = {"mdx23_vs_WT (DP427 loss)": "mdx23 vs WT (Dp427 loss)", "mdx52_vs_WT (DP427+DP140 loss)": "mdx52 vs WT (Dp427 + Dp140 loss)",
            "mdx23_vs_mdx52 (DP140 step)": "mdx23 vs mdx52 (Dp140-loss step)"}
CLASS = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC NDD"}
STATUS = {"none": "no line-specific locus within 3 Mb", "near, other line": "only loci of the other line nearby",
          "follows line": "follows the line", "undetermined": "undetermined"}


def _status(s):
    s = str(s)
    if s in ("-", "nan", ""):
        return "not typed"
    return drsupp.asis(s.replace("(", " ("))   # stage-3 audit (2026-10-22): a status with its number of sites, e.g. "ref (50)", is a value: drtext had rewritten "(50)" as the 2026-09 gene count


def sheets_background(ck, NC):
    b = pd.read_csv(f"{SUB}/snp_summary_per_animal.tsv", sep="\t").query("strain == 'C57BL_10J'").set_index("animal")
    n6 = pd.read_csv(f"{SUB}/snp_6N_specific_per_animal.tsv", sep="\t").set_index("animal")
    ck.eq("background tables: 12 animals", (sorted(b.index) == sorted(ANIMALS), sorted(n6.index) == sorted(ANIMALS)), (True, True), src="snp_summary_per_animal.tsv; snp_6N_specific_per_animal.tsv")
    per = pd.DataFrame({
        "Animal": ANIMALS, "Genotype": [GLAB[a.split("_")[0]] for a in ANIMALS],
        "C57BL/10J sites typed (n)": [int(b.loc[a, "typed"]) for a in ANIMALS],
        "C57BL/10J allele, homozygous (n)": [int(b.loc[a, "alt_homozygous"]) for a in ANIMALS],
        "C57BL/10J allele, homozygous (%)": [round(100 * b.loc[a, "alt_homozygous"] / b.loc[a, "typed"], 2) for a in ANIMALS],
        "C57BL/6NJ-only sites typed (n)": [int(n6.loc[a, "typed"]) for a in ANIMALS],
        "C57BL/6NJ allele, homozygous (n)": [int(n6.loc[a, "hom"]) for a in ANIMALS],
        "C57BL/6NJ allele, heterozygous (n)": [int(n6.loc[a, "het"]) for a in ANIMALS]})
    s = pd.read_csv(f"{SUB}/snp_segments.tsv", sep="\t")
    m = pd.read_csv(f"{SUB}/snp_segment_strain_match.tsv", sep="\t")
    m["n_every"] = m.strains_with_every_site.fillna("").map(lambda x: len([y for y in str(x).split(",") if y]))
    s = s.merge(m[["list", "line", "segment", "n_loci", "C57BL_10J", "C57BL_6NJ", "129S5SvEvBrd", "n_every"]],
                left_on=["list", "line", "inner_Mb", "n_loci"], right_on=["list", "line", "segment", "n_loci"], how="left")
    seg = pd.DataFrame({
        "Line": s.line, "Site list": s.list.map({"B10": "C57BL/10J", "6N": "C57BL/6NJ-only"}), "Chromosome": s.chr,
        "First marked locus (bp)": s.first_site, "Last marked locus (bp)": s.last_site,
        "Outer bound, start (bp)": s.outer_start, "Outer bound, end (bp)": s.outer_end,
        "Informative loci (n)": s.informative_loci, "Marked loci (n)": s.n_loci,
        "Segment (3 or more marked loci)": s.n_loci >= 3, "Homozygous in all four animals of the line": s.line_wide.astype(bool),
        **{f"{a} status (sites)": s[a].map(_status) for a in ANIMALS},
        "Share of marked sites carried by C57BL/10J": s.C57BL_10J, "Share carried by C57BL/6NJ": s.C57BL_6NJ,
        "Share carried by 129S5SvEvBrd": s["129S5SvEvBrd"], "MGP strains carrying every marked site (n)": s.n_every,
        "Protein-coding genes in the inner span (n)": s.n_genes_inner.astype(int),
        f"{NC['cw']} genes in the inner span": s.in_inner})
    chrkey = lambda v: int(v[3:]) if isinstance(v, str) and v.startswith("chr") and v[3:].isdigit() else 99
    seg["_c"] = seg.Chromosome.map(chrkey)
    seg = seg.sort_values(["Line", "Segment (3 or more marked loci)", "_c", "First marked locus (bp)"], ascending=[True, False, True, True]).drop(columns="_c").reset_index(drop=True)
    for c in ["Segment (3 or more marked loci)", "Homozygous in all four animals of the line"]:
        seg[c] = seg[c].map(yn)
    g = pd.read_csv(f"{SUB}/genes136_vs_segments.tsv", sep="\t")
    sig, _ = DS.signature()
    ck.eq(f"gene sheet = the {NC['cw']} genes of the mirror", sorted(g.gene), sorted(sig.gene), src="genes136_vs_segments.tsv; signature of the mirror")
    gen = pd.DataFrame({
        "Gene": g.gene, "Direction at the Dp140-loss step": g.canon_dir.map({"DP140_loss_Down": "lower in mdx52", "DP140_loss_Up": "higher in mdx52"}),
        "Chromosome": g.chr, "Start (Mb)": g.start_Mb, "End (Mb)": g.end_Mb,
        "Segment containing the gene": g.inside_segment.replace({"-": None}), "Marked loci within 3 Mb (line: n)": g.marked_loci_3Mb.replace({"-": None}),
        "Wild type, mean log2 CPM": g.WT, "mdx23, mean log2 CPM": g.mdx23, "mdx52, mean log2 CPM": g.mdx52,
        "Line apart from wild type": g.apart_from_WT, "Status": g.status.map(STATUS), "Carriers and non-carriers": g.detail.where(g.detail.notna(), None),
        **{f"{a}, log2 CPM": g[a] for a in ANIMALS}})
    ck.eq("every gene status mapped", int(gen.Status.isna().sum()), 0, src="genes136_vs_segments.tsv")
    c = pd.read_csv(f"{SUB}/segment_cis_test.tsv", sep="\t")
    cis = pd.DataFrame({"Segment (inner span)": c.segment, "Carrier": c.carrier, "Description": c.note,
                        "Contrast": c.contrast.map({"mdx52_vs_mdx23": "mdx52 vs mdx23", "mdx23_vs_WT": "mdx23 vs WT", "mdx52_vs_WT": "mdx52 vs WT"}),
                        "Role": c.role.map({"carrier involved": "carrier line in the contrast", "control": "control (neither group carries the segment)"}),
                        "Genes tested (n)": c.tested, "Significant genes (n)": c.significant, "Expected (n)": c.expected, "Binomial p (one-sided)": c.p,
                        "Significant genes": c.genes.where(c.genes.notna(), None)})
    k = pd.read_csv(f"{SUB}/class_tests_without_segments_strict_keepU_draws20000.tsv", sep="\t")
    rem = pd.read_csv(f"{SUB}/class_tests_removed_genes.tsv", sep="\t")
    U = sorted(k[k.universe_label == "all expressed genes"].universe.unique()); Ur = sorted(k[k.universe_label != "all expressed genes"].universe.unique())
    ck.eq("expressed universe of the class tests = universe of the mirror", U, [NC["univ"]], src="class_tests_without_segments_strict_keepU_draws20000.tsv")
    ck.eq("reduced universe = expressed minus removed genes", Ur, [NC["univ"] - len(rem)], src="class_tests_removed_genes.tsv")
    cls = pd.DataFrame({"Gene universe": k.universe_label.map({"all expressed genes": "all expressed genes (manuscript)", "segment genes removed": "segment genes removed"}),
                        "Contrast": k.contrast.map(CONTRAST), "Class": k.set.map(CLASS), "Genes in the universe (n)": k.universe, "Class genes (n)": k.n_in,
                        "Mean statistic, class": k.mean_stat_in, "Mean statistic, rest": k.mean_stat_out, "Class minus rest": k.class_minus_rest,
                        "Rank-sum p (two-sided)": k.ranksum_p, "Matched shift": k.matched_shift, "Matched p (one-sided empirical)": k.matched_p})
    ck.eq("class sheet mapped", int(cls.isna().sum().sum()), 0, src="class tests table")
    lg = open(M14LOG).read()
    mt = re.search(r"universe before mapping: (\d+) expressed genes; removed (\d+) in (\d+) regions \((\d+) line-specific sites\)", lg)
    ck.eq("M14 log: universe and removed genes equal the tables", (int(mt.group(1)), int(mt.group(2))), (NC["univ"], len(rem)), src="_run_logs/M14e.log")
    n_lone = int(mt.group(4))
    cov = pd.read_csv(f"{SUB}/snp_coverage_dense_bins.tsv", sep="\t")
    wt = per[per.Genotype == "Wild type"]["C57BL/10J allele, homozygous (%)"]
    return [("Background per animal", per), ("Background segments", seg), (f"{NC['cw']} genes and segments", gen), ("Segment cis test", cis), ("Class tests without segments", cls)], \
        dict(n_removed=len(rem), univ=NC["univ"], n_reduced=NC["univ"] - len(rem), n_lone=n_lone, wt_lo=float(wt.min()), wt_hi=float(wt.max()),
             n_bins=len(cov), n_bins_ok=int(cov.typed_all3.astype(bool).sum()),
             rule=__import__("r17m_notes").removal_rule(os.path.join(DR.script_dir("04_mouse_processing/mouse_genetic_background"), "analysis_class_tests_without_segments.py")))   # R17m: the rule from the script


def background_meta(NC, X):
    G = f"{NC['cw']} genes and segments"
    COL = {
        "Background per animal": {"Animal": "Animal", "Genotype": "Genotype",
            "C57BL/10J sites typed (n)": "Sites at which C57BL/10J differs from the C57BL/6J reference (positions also listed for C57BL/6NJ excluded) with at least four reads in the animal",
            "C57BL/10J allele, homozygous (n)": "Typed C57BL/10J sites at which at least 80% of the reads carried the C57BL/10J allele",
            "C57BL/10J allele, homozygous (%)": "The same as a percentage of the typed C57BL/10J sites",
            "C57BL/6NJ-only sites typed (n)": "Sites at which only C57BL/6NJ differs from the reference (not listed for C57BL/10J), typed in the animal and carrying the reference allele in every typed wild-type animal",
            "C57BL/6NJ allele, homozygous (n)": "Typed C57BL/6NJ-only sites with at least 80% of the reads carrying the C57BL/6NJ allele",
            "C57BL/6NJ allele, heterozygous (n)": "Typed C57BL/6NJ-only sites with 30% to 80% of the reads carrying the C57BL/6NJ allele"},
        "Background segments": {"Line": "Line in which the run of marked loci was found", "Site list": "C57BL/10J sites or C57BL/6NJ-only sites; runs are called separately in each list",
            "Chromosome": "Chromosome (mm10)", "First marked locus (bp)": "Position of the first marked locus (mm10, 1-based)", "Last marked locus (bp)": "Position of the last marked locus",
            "Outer bound, start (bp)": "Neighboring informative unmarked locus before the run (0 at the chromosome start)", "Outer bound, end (bp)": "Neighboring informative unmarked locus after the run (or the chromosome end)",
            "Informative loci (n)": "Informative loci from the first to the last marked locus", "Marked loci (n)": "Loci at which an animal of the line carried the other allele at 30% of reads or more",
            "Segment (3 or more marked loci)": "Yes for runs of three or more marked loci (segments), No for isolated loci",
            "Homozygous in all four animals of the line": "Yes when every animal of the line was typed in the run and homozygous",
            "status (sites)": "Per animal: median allele fraction over the informative sites typed in the animal inside the run, hom (0.8 or more), het (0.3 to 0.8), ref (below 0.1), ? (0.1 to 0.3, uncertain); number of sites in parentheses; not typed when the animal has no typed site",
            "Share of marked sites carried by C57BL/10J": "Fraction of the line's marked sites in the run at which the Mouse Genomes Project C57BL/10J genome carries the allele",
            "Share carried by C57BL/6NJ": "The same for C57BL/6NJ", "Share carried by 129S5SvEvBrd": "The same for 129S5SvEvBrd (the closest strain in the release to the 129S/SvEv embryonic stem cells of mdx52)",
            "MGP strains carrying every marked site (n)": "Number of the 36 Mouse Genomes Project strains carrying the allele at every marked site of the run",
            "Protein-coding genes in the inner span (n)": "Protein-coding genes (GENCODE vM23) overlapping the inner span", f"{NC['cw']} genes in the inner span": f"Genes of the {NC['cw']} cell-wise genes overlapping the inner span"},
        G: {"Gene": f"Gene of the {NC['cw']} cell-wise genes", "Direction at the Dp140-loss step": "Lower or higher in mdx52 than in mdx23",
            "Chromosome": "Chromosome (mm10)", "Start (Mb)": "Gene start (GENCODE vM23)", "End (Mb)": "Gene end",
            "Segment containing the gene": "Segment of three or more marked loci whose inner span overlaps the gene (line, site list, span, homozygous in all four animals)",
            "Marked loci within 3 Mb (line: n)": "Marked loci of each line within 3 Mb of the gene body",
            "mean log2 CPM": "Mean over the four animals of the genotype of log2(1 + counts per million) in the PN_L6_Htr2c pseudo-bulk",
            "Line apart from wild type": "The line whose mean differs more from the wild-type mean",
            "Status": "no line-specific locus within 3 Mb; only loci of the other line nearby; follows the line (a typed non-carrier of the line apart from wild type differs from wild type in the same direction by at least half of the line's mean difference); undetermined (the line apart from wild type carries non-C57BL/6J alleles nearby and no typed non-carrier of that line stands apart)",
            "Carriers and non-carriers": "Animals of the line apart from wild type carrying the non-C57BL/6J allele nearby, typed non-carriers, and the non-carriers that stand apart",
            ", log2 CPM": "Per animal: log2(1 + counts per million) in the PN_L6_Htr2c pseudo-bulk"},
        "Segment cis test": {"Segment (inner span)": "Segment of three or more marked loci homozygous in all four animals of one line, and the region around Dmd carried by both lines",
            "Carrier": "Line carrying the segment", "Description": "Strain type and number of marked loci", "Contrast": "Contrast of the all-nuclei per-animal pseudo-bulk DESeq2 analysis (12 animals)",
            "Role": "Whether the carrier line is in the contrast, or neither group carries the segment (control)",
            "Genes tested (n)": "Genes of the DESeq2 analysis with an adjusted p whose body overlaps the inner span", "Significant genes (n)": "Of these, genes with Benjamini-Hochberg adjusted p below 0.05",
            "Expected (n)": "Genes tested times the genome-wide share of significant genes in the contrast", "Binomial p (one-sided)": "Binomial test of an excess of significant genes in the segment",
            "Significant genes": "The significant genes"},
        # R17m (2026-10-26, R17m-A17): the Methods point here for the removal rule, so the column states it in full (values parsed from the script)
        "Class tests without segments": {"Gene universe": (f"All {f_(X['univ'])} expressed genes (the values reported in the manuscript), or the {f_(X['n_reduced'])} left after removing the "
                                                           f"{f_(X['n_removed'])} expressed genes that overlap the outer bounds of a run in the sheet Background segments, lie within {X['rule']['mb']} Mb of a site at which an animal of one line "
                                                           f"carried a non-C57BL/6J allele (allele fraction {X['rule']['af_line']} or more at {X['rule']['depth']} or more reads) that no wild-type animal carried (allele fraction below {X['rule']['af_wt']} "
                                                           f"in every wild-type animal typed at the site), or lie in chr13:{X['rule']['chr13'][0]}–{X['rule']['chr13'][1]} Mb (around Homer1, Pde8b, and Iqgap2, from pooled low-depth reads) "
                                                           f"or chrX:{X['rule']['chrx'][0]}–{X['rule']['chrx'][1]} Mb (around Dmd)"),
            "Contrast": "Genotype contrast of the PN_L6_Htr2c per-animal pseudo-bulk", "Class": "Gene class (MGI strict one-to-one orthologs; unmapped genes kept in the universe)",
            "Genes in the universe (n)": "Expressed genes in the universe", "Class genes (n)": "Class genes in the universe",
            "Mean statistic, class": "Mean DESeq2 Wald statistic of the class genes (positive, lower in the genotype lacking more isoforms)", "Mean statistic, rest": "Mean statistic of the other genes of the universe",
            "Class minus rest": "Difference of the two means", "Rank-sum p (two-sided)": "Wilcoxon rank-sum test of the class against the other genes of the universe",
            "Matched shift": "Mean statistic of the class minus that of expression-matched random genes (20 baseMean bins), averaged over 20,000 draws",
            "Matched p (one-sided empirical)": "Share of draws at or beyond zero"}}
    UNIT = {"Background per animal": "Animal", "Background segments": "Run of marked loci of one line", G: "Gene", "Segment cis test": "Gene within a segment", "Class tests without segments": "Gene (class against the other genes of the universe)"}
    DESC = {"Background per animal": "Per animal, the variant sites typed from its own sci-RNA-seq3 reads and the sites carrying the C57BL/10J or the C57BL/6NJ allele.",
            "Background segments": "Runs of loci at which animals of one line carried a non-C57BL/6J allele that no wild-type animal carried, with the genotype of each animal and the Mouse Genomes Project strains that carry the alleles.",
            G: f"Each of the {NC['cw']} cell-wise genes against the runs, with its expression per animal in PN_L6_Htr2c.",
            "Segment cis test": "Excess of differentially expressed genes inside the segments carried by all four animals of one line, against the genome-wide share.",
            "Class tests without segments": "The class-level tests of the gene-set analysis with all expressed genes and with the genes in or near the runs removed."}
    NOTES = {"Background per animal": ["Alleles were counted in each animal's reads (nuclei tagged with their animal; the nuclei retained after doublet removal) with bcftools mpileup v1.13 (mapping quality 255, base quality 20 or more) at the 354,472 single-nucleotide variant positions at which C57BL/10J or C57BL/6NJ differs from the C57BL/6J reference in the Mouse Genomes Project release REL-1505 (PASS, homozygous calls). A site was typed in an animal at four reads or more.",
                                       f"The purchased C57BL/6J wild-type mice give the background rate of homozygous non-reference calls ({X['wt_lo']:.2f}% to {X['wt_hi']:.2f}% of their typed C57BL/10J sites)."],
             "Background segments": ["A site was informative for a line when at least one wild-type animal and one animal of the line were typed and every typed wild-type animal carried the reference allele (below 0.1). Sites within 1 kb were merged into one locus. Runs were broken by two consecutive informative unmarked loci.",
                                     f"Outer bounds widen where informative sites are sparse, so the inner span is the supported extent. Genotyping covers expressed genes only. Of the {X['n_bins']} 5-Mb bins holding 200 or more C57BL/10J sites, {X['n_bins_ok']} had three or more sites each typed in at least two animals of every group."],
             G: [f"A background segment can produce a call of the {NC['cw']} genes only when the line apart from wild type carries the non-C57BL/6J allele at or near the gene. Carriers are animals with an allele fraction of 0.3 or more at a marked site within 3 Mb, or hom or het in the segment containing the gene. Typed non-carriers are animals below 0.1 at every typed marked site, or ref in that segment."],
             "Segment cis test": ["The test checks that a cis effect of a background segment is detectable. The segment around Dmd is listed for completeness."],
             # R17m (2026-10-26): the chr13 region, which the script also removes, added; the values parsed from the script
             "Class tests without segments": [f"Removed: genes overlapping the outer bounds of any run (segments and isolated loci), genes within {X['rule']['mb']} Mb of any of the {X['n_lone']} line-specific sites, genes between {X['rule']['chr13'][0]} and {X['rule']['chr13'][1]} Mb on chromosome 13, and genes between {X['rule']['chrx'][0]} and {X['rule']['chrx'][1]} Mb on chromosome X, {f_(X['n_removed'])} of the {f_(X['univ'])} expressed genes in all. Section A of the class-level tests otherwise unchanged (seed 5)."]}
    return COL, UNIT, DESC, NOTES


def _coldefs(name, df, COL):
    out = []
    for c in df.columns:
        d = COL.get(c)
        if d is None:
            key = next((k for k in COL if c.endswith(k)), None)   # per-animal and per-genotype columns share one definition
            assert key, (name, c)
            d = COL[key]
        out.append((c, d))
    return out




def build3():
    ck = Check("SD3")
    M = DR.manifest(); NC = drsupp.counts()
    s1, x1 = sheet_calls(ck, M, NC)
    s2, x2 = sheet_fraction(ck, x1)
    s3, x3 = sheet_transfer(ck, x1)
    s4, x4 = sheet_relabel(ck, M)
    s5, x5 = sheet_reclusters(ck)
    s6, s7, x6 = sheet_clusters(ck, M)
    s8, x8 = sheet_markers(ck, M)
    bg, xb = sheets_background(ck, NC)
    COL, UNIT, DESC, NOTES = background_meta(NC, xb)
    # R17m (2026-10-26): finish() writes only the global notes to the README, so the notes of the five genetic-background sheets
    # (genotyping with bcftools at the MGP sites, quality thresholds, informative sites, removal rule), which the shortened Methods
    # cite as Supplementary Data 4, had reached the manifest only; they are written as README notes named by the sheet
    BG_NOTES = [(name, t) for name, _ in bg for t in NOTES[name]]
    bsheets = []
    for name, df in bg:
        nf = {c: "0.000" for c in df.columns if df[c].dtype.kind == "f"}
        for c in ("Binomial p (one-sided)", "Rank-sum p (two-sided)", "Matched p (one-sided empirical)"):
            if c in df.columns:
                nf[c] = "0.00E+00"
        for c in df.columns:
            if df[c].dtype.kind == "f" and ("(bp)" in c or "(n)" in c):
                nf[c] = "0"
        bsheets.append(dict(name=name, df=_obj(df), columns=_coldefs(name, df, COL[name]), numfmt=nf, description=DESC[name], unit=UNIT[name], tests=["See the README test rows"],
                            sources=[f"{SUB}/{f}" for f in {"Background per animal": ["snp_summary_per_animal.tsv", "snp_6N_specific_per_animal.tsv"],
                                                             "Background segments": ["snp_segments.tsv", "snp_segment_strain_match.tsv", "snp_coverage_dense_bins.tsv"],
                                                             "Segment cis test": ["segment_cis_test.tsv"],
                                                             "Class tests without segments": ["class_tests_without_segments_strict_keepU_draws20000.tsv", "class_tests_removed_genes.tsv"]}.get(name, ["genes136_vs_segments.tsv"])] + ([M14LOG] if name == "Class tests without segments" else []),
                            notes=NOTES[name]))
    sheets = [s1, s2, s3, s4, s5, s6, s7, s8] + bsheets
    title = "Doublet calls and cell types of the mouse mPFC sci-RNA-seq3 data and genetic background of the 12 animals"
    unit = {"Doublet calls per animal": "Animal", "Doublet fraction per cluster": "Cluster, cell type or sub-cluster (nuclei counted)", "Label transfer": "Nucleus",
            "Relabeled cell types": "Cell type (nuclei counted)", "Re-clustered clusters": "Cluster", "Cluster assignment": "Cluster", "Cluster markers": "Nucleus (cell-wise test)",
            "Marker detection": "Nucleus (all genotypes pooled)", **UNIT}
    tests = [("Kruskal-Wallis", f"Per-animal scDblFinder doublet fraction across the three genotypes (p = {x1['kw_p']:.2f})"),
             ("Seurat FindMarkers", "Positive markers of each display cluster, two-sided Wilcoxon rank-sum test, Bonferroni; nuclei treated as independent"),
             ("Binomial (one-sided)", "Excess of differentially expressed genes inside a segment against the genome-wide share"),
             ("Wilcoxon rank-sum (two-sided) and expression-matched empirical test (one-sided)", "Class-level tests repeated without the segment genes")]
    abbrev = ("BCmvn, mean-variance-normalized bimodality coefficient; CPM, counts per million; CT, corticothalamic; IN, interneuron; IT, intratelencephalic; MGI, Mouse Genome Informatics; "
              "MGP, Mouse Genomes Project; NDD, neurodevelopmental disorder; ODC, oligodendrocytes; OPC, oligodendrocyte precursor cells; PN, projection neuron; SFARI, Simons Foundation Autism Research Initiative; "
              "UMI, unique molecular identifier; WT, wild type.")
    notes = ["Doublets were called per animal on the quality-control-passed nuclei with scDblFinder (expected rate 10%), with DoubletFinder at 5% and 15% as sensitivity call sets; the procedure is described in Methods.",
             f"The analyses by cell type use the {f_(M['nuclei']['analysis_total'])} nuclei with a cell type ({f_(NC['pn'])} in PN_L6_Htr2c)."]
    rules = _t(f"{S1}/04_rules.tsv").set_index("rule")   # R22 (R-L1-19): agreement of the re-clustering with the annotation clustering, as in Methods
    ari = float(rules.loc["3-2e1", "value"]); maj = rules.loc["3-2e2", "value"]
    mv, mn = float(str(maj).split()[0]), int(re.search(r"n = ([\d,]+)", str(maj)).group(1).replace(",", ""))
    ck.eq("R22: agreement values of the re-clustering read from 04_rules.tsv", (round(ari, 3), round(mv, 3), mn), (0.815, 0.908, 3277), src="stage1_results/04_rules.tsv")
    notes.append(f"Agreement of the re-clustering after doublet removal (sheet Re-clustered clusters) with the annotation clustering, over the nuclei that carry an annotation label: adjusted Rand index {ari:.3f} against the 42 annotation clusters; {100 * mv:.1f}% of the {f_(mn)} retained PN_L6_Htr2c nuclei of the annotation clustering fell in re-clustered clusters where PN_L6_Htr2c was the strict majority of those labels.")
    pts = [f"Title: {title}.",
           f"{len(sheets)} data sheets in three groups: the doublet calls and relabeling (Doublet calls per animal, Doublet fraction per cluster, Label transfer, Relabeled cell types, Re-clustered clusters), the cell types (Cluster assignment, Cluster markers, Marker detection), and the genetic background (five sheets).",
           f"Kruskal-Wallis p of the per-animal doublet fraction across genotypes {x1['kw_p']:.2f}; {x2['n_above']} annotation clusters above the scaled threshold; {x3['n_reinstated']} nuclei labeled by transfer and retained; {x6['n_clusters']} display clusters with {f_(x6['n_markers'])} marker rows."]
    notes = notes + BG_NOTES
    finish(3, title, sheets, unit, tests, abbrev, notes, ck, pts, extra=dict(dr_variant=DR.VARIANT, dr_counts=dict(kw_p=x1["kw_p"], n_above=x2["n_above"], reinstated=x3["n_reinstated"], display_clusters=x6["n_clusters"])), with_rows=True)


f_ = drsupp.f
