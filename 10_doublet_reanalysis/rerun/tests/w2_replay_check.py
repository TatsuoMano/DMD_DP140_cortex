#!/usr/bin/env python3
"""w2_replay_check.py: replay comparisons of the wave-2 steps L10/M11 (CellChat) and L11/M12 (AUCell, limma) (2026-10-21).

Reads only (original folders, the two wave-2 mirrors under rerun_replay_w2/, the server copies fetched there); writes
rerun_replay_w2/cellchat_aucell/_compare/<part>.json and .tsv. Parts:
  m11_old      M11 on the 2026-09-07 CellChat tables (old_inputs) vs the 2025-10 PN_receiver_delta_tables.csv and the L15 table
  l10          server replay L10 (frozen old object) vs the 2026-09-07 tables, matrices and the 2026-06 S11 dot-plot data
  m11_replay   M11 on the server replay L10 tables vs the 2025-10 delta table and the L15 table
  l11          server replay L11 (seed 20261020) vs the 2026-04 per-animal AUCell and limma; selfcheck export of the frozen looms
  m12          M12 on old_inputs (byte comparison with the 2026-09-29 G11a) and on the server replay (Zfp148, Hivep2 signs)
  seeds        AUCell seed sweep of the replay loom (ten seeds): Zfp148 and Hivep2 limma and cell-wise signs per seed
Usage: python3 rerun/tests/w2_replay_check.py <part> [<part> ...]
"""
import os, sys, json, hashlib, math, csv, glob
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); RERUN = os.path.dirname(HERE); DR_DIR = os.path.dirname(RERUN)
AN = os.path.dirname(DR_DIR); ROOT = os.path.dirname(AN)
W2 = os.path.join(DR_DIR, "rerun_replay_w2", "cellchat_aucell"); OLDM = os.path.join(W2, "old_inputs"); SRV = os.path.join(W2, "server_replay")
CMP = os.path.join(W2, "_compare"); os.makedirs(CMP, exist_ok=True)
DELTA_REL = "2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"
OLD_DELTA = os.path.join(AN, DELTA_REL)
L15 = os.path.join(ROOT, "Manuscript/Reviews/nc_rebuild_2026-09-28/lookup/L15_cellchat_pathway_table.tsv")
K = ["ligand", "receptor", "source", "target"]
REG2 = ["Zfp148(+)", "Hivep2(+)"]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def save(part, res, tab=None):
    json.dump(res, open(os.path.join(CMP, f"{part}.json"), "w"), indent=1, default=str)
    if tab is not None:
        tab.to_csv(os.path.join(CMP, f"{part}.tsv"), sep="\t", index=False)
    print(json.dumps(res, indent=1, default=str))


def cmp_delta(new_f):
    old = pd.read_csv(OLD_DELTA); new = pd.read_csv(new_f)
    r = dict(old=OLD_DELTA, old_md5=md5(OLD_DELTA), new=new_f, new_md5=md5(new_f), rows_old=len(old), rows_new=len(new),
             columns_equal=list(old.columns) == list(new.columns))
    r["keys_and_order_equal"] = len(old) == len(new) and (old[K + ["pathway_name"]].values == new[K + ["pathway_name"]].values).all()
    vals = {}
    for c in ["x52_WT", "x52_mdx52", "x23_WT", "x23_mdx23", "delta52", "delta23"]:
        if r["keys_and_order_equal"]:
            a, b = old[c].values, new[c].values
            vals[c] = dict(blank_pattern_equal=bool((np.isnan(a) == np.isnan(b)).all()),
                           max_abs_diff=float(np.nanmax(np.abs(a - b))) if np.isfinite(a).any() else 0.0)
    r["values"] = vals
    r["max_abs_diff_all"] = max([v["max_abs_diff"] for v in vals.values()], default=None)
    return r


def cmp_pathway(new_tsv):
    old = pd.read_csv(L15, sep="\t"); new = pd.read_csv(new_tsv, sep="\t")
    m = old.merge(new, on="pathway", suffixes=("_old", "_new"), how="outer", indicator=True)
    r = dict(l15=L15, l15_md5=md5(L15), pathways_old=len(old), pathways_new=len(new), only_one_side=int((m._merge != "both").sum()))
    b = m[m._merge == "both"]
    r["ranks_equal"] = bool((b.rank_abs_old == b.rank_abs_new).all() and (b.rank_signed_old == b.rank_signed_new).all())
    r["n_joint_equal"] = bool((b.n_joint_old == b.n_joint_new).all())
    r["counts_equal"] = bool(all((b[f"{c}_old"] == b[f"{c}_new"]).all() for c in ("n_scored_mdx23", "n_scored_mdx52", "n_rows")))
    r["values_equal_at_6g"] = bool(all((b[f"{c}_old"].map(lambda x: f"{x:.6g}") == b[f"{c}_new"].map(lambda x: f"{x:.6g}")).all()
                                       for c in ("mean_d23", "mean_d52", "abs_contrast", "signed_diff")))
    r["max_abs_diff_vs_6g_table"] = float(max(np.abs(b[f"{c}_old"] - b[f"{c}_new"]).max() for c in ("mean_d23", "mean_d52", "abs_contrast", "signed_diff")))
    r["top3_new"] = new.sort_values("rank_abs").pathway.head(3).tolist()
    r["top4_new_abs_contrast"] = new.sort_values("rank_abs")[["pathway", "abs_contrast"]].head(4).values.tolist()
    return r


def part_m11_old():
    f = os.path.join(OLDM, DELTA_REL)
    res = dict(delta=cmp_delta(f), pathway=cmp_pathway(os.path.join(OLDM, "2026-09-07_cellchat_rerun/data/M11_pathway_table_PN_L6_Htr2c.tsv")))
    save("m11_old", res)


def part_m11_replay():
    f = os.path.join(SRV, DELTA_REL)
    res = dict(delta=cmp_delta(f), pathway=cmp_pathway(os.path.join(SRV, "2026-09-07_cellchat_rerun/data/M11_pathway_table_PN_L6_Htr2c.tsv")),
               summary=json.load(open(os.path.join(SRV, "2026-09-07_cellchat_rerun/data/M11_receiver_delta_summary.json"))))
    save("m11_replay", res)


def part_l10():
    rows = []
    old_t = os.path.join(AN, "2026-09-07_cellchat_rerun/data/tables"); new_t = os.path.join(SRV, "2026-09-07_cellchat_rerun/data/tables")
    key = ["dataset", "source", "target", "interaction_name"]
    for g in ("WT", "mdx23", "mdx52"):
        a = pd.read_csv(f"{old_t}/communication_{g}.csv"); b = pd.read_csv(f"{new_t}/communication_{g}.csv")
        m = a.merge(b, on=key, how="outer", suffixes=("_old", "_new"), indicator=True)
        both = m[m._merge == "both"]
        rows.append(dict(item=f"tables/communication_{g}.csv", bytes_identical=md5(f"{old_t}/communication_{g}.csv") == md5(f"{new_t}/communication_{g}.csv"),
                         rows_old=len(a), rows_new=len(b), only_old=int((m._merge == "left_only").sum()), only_new=int((m._merge == "right_only").sum()),
                         row_order_equal=bool(len(a) == len(b) and (a[key].values == b[key].values).all()),
                         max_abs_dprob=float((both.prob_old - both.prob_new).abs().max()), max_abs_dpval=float((both.pval_old - both.pval_new).abs().max())))
    old_m = os.path.join(AN, "2026-09-07_cellchat_rerun/data/matrices"); srv_old_m = os.path.join(W2, "_ref_old_server/cellchat_rerun_2026-09-07/matrices")
    new_m = os.path.join(SRV, "2026-09-07_cellchat_rerun/data/matrices")
    for f in sorted(os.listdir(new_m)):
        ref = os.path.join(old_m, f) if os.path.exists(os.path.join(old_m, f)) else os.path.join(srv_old_m, f)
        if not os.path.exists(ref):
            rows.append(dict(item=f"matrices/{f}", note="no old counterpart")); continue
        a = pd.read_csv(ref, index_col=0); b = pd.read_csv(os.path.join(new_m, f), index_col=0)
        same_dims = list(a.index) == list(b.index) and list(a.columns) == list(b.columns)
        rows.append(dict(item=f"matrices/{f}", reference=os.path.relpath(ref, AN), bytes_identical=md5(ref) == md5(os.path.join(new_m, f)),
                         same_dims=same_dims, max_abs_diff=float(np.abs(a.values - b.values).max()) if same_dims else None))
    for f in ("S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv", "S11_ligand_dotdata_by_celltype.csv"):
        ref = os.path.join(AN, "2026-06-19_additional_9_analyses/results/results_S11", f); new = os.path.join(SRV, "2026-06-19_additional_9_analyses/results/results_S11", f)
        a = pd.read_csv(ref); b = pd.read_csv(new)
        same = list(a.columns) == list(b.columns) and len(a) == len(b) and (a[["group", "gene"]].values == b[["group", "gene"]].values).all()
        rows.append(dict(item=f"results_S11/{f}", bytes_identical=md5(ref) == md5(new), rows_old=len(a), rows_new=len(b), same_keys=bool(same),
                         max_abs_diff=float(max(np.abs(a[c] - b[c]).max() for c in ("pct", "avg", "avg_scaled"))) if same else None))
    run = json.load(open(os.path.join(SRV, "2026-09-07_cellchat_rerun/data/L10_run.json")))
    types = pd.read_csv(os.path.join(SRV, "2026-09-07_cellchat_rerun/data/L10_types.tsv"), sep="\t")
    save("l10", dict(rows=rows, l10_run={k: run[k] for k in run if k != "md5"}, types=types.to_dict(orient="records")), pd.DataFrame(rows))


def part_l11():
    oF = os.path.join(AN, "2026-04-27_results_inventory/F6_SCENIC"); nF = os.path.join(SRV, "2026-04-27_results_inventory/F6_SCENIC")
    oa = pd.read_csv(f"{oF}/F6C_per_mouse_AUC.csv").set_index("Sample"); na = pd.read_csv(f"{nF}/F6C_per_mouse_AUC.csv").set_index("Sample")
    regs = [c for c in oa.columns if c.endswith("(+)")]
    assert list(oa.index) == list(na.index) and sorted(regs) == sorted(c for c in na.columns if c.endswith("(+)"))
    d_an = (na[regs] - oa[regs]).abs()
    ol = pd.read_csv(f"{oF}/F6_limma_dp140_regulon_stats.csv").set_index("regulon").loc[regs]
    nl = pd.read_csv(f"{nF}/F6_limma_dp140_regulon_stats.csv").set_index("regulon").loc[regs]
    tab = pd.DataFrame({"regulon": regs, "logFC_old": ol.logFC.values, "logFC_new": nl.logFC.values, "t_old": ol.t.values, "t_new": nl.t.values,
                        "P_old": ol["P.Value"].values, "P_new": nl["P.Value"].values, "q_old": ol["adj.P.Val"].values, "q_new": nl["adj.P.Val"].values,
                        "max_abs_diff_animal_mean": d_an.max(0).values, "mean_abs_animal_mean_old": oa[regs].abs().mean(0).values})
    tab["sign_same"] = np.sign(tab.logFC_old) == np.sign(tab.logFC_new)
    nom_old = set(tab.regulon[tab.P_old < 0.05]); nom_new = set(tab.regulon[tab.P_new < 0.05])
    res = dict(per_animal=dict(max_abs_diff=float(d_an.values.max()), median_abs_diff=float(np.median(d_an.values)),
                               max_rel_diff_vs_mean=float((d_an.max(0) / oa[regs].abs().mean(0)).max()),
                               pearson_r_all_values=float(np.corrcoef(oa[regs].values.ravel(), na[regs].values.ravel())[0, 1])),
               limma=dict(pearson_r_logFC=float(np.corrcoef(tab.logFC_old, tab.logFC_new)[0, 1]),
                          max_abs_diff_logFC=float((tab.logFC_old - tab.logFC_new).abs().max()),
                          sign_agreement=f"{int(tab.sign_same.sum())}/192", nominal_old=sorted(nom_old), nominal_new=sorted(nom_new),
                          nominal_jaccard=len(nom_old & nom_new) / len(nom_old | nom_new),
                          zfp148_hivep2={g: tab.set_index("regulon").loc[g, ["logFC_old", "logFC_new", "P_old", "P_new", "q_old", "q_new"]].to_dict() for g in REG2}),
               run=json.load(open(f"{nF}/L11_aucell_run.json")))
    sc = os.path.join(W2, "_ref_old_server/L11_selfcheck_old")
    if os.path.isdir(sc):
        oc = pd.read_csv(os.path.join(AN, "2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
        nc = pd.read_csv(os.path.join(sc, "mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
        f6 = pd.read_csv(os.path.join(sc, "F6C_per_mouse_AUC.csv")).set_index("Sample")
        res["selfcheck_export_of_frozen_looms"] = dict(
            per_nucleus_columns_equal=list(oc.columns) == list(nc.columns), per_nucleus_index_equal=list(oc.index) == list(nc.index),
            per_nucleus_values_equal=bool(oc.equals(nc)), per_nucleus_max_abs_diff=float(np.abs(oc[regs].values - nc[regs].values).max()),
            per_animal_max_abs_diff_vs_2026_04=float(np.abs(f6[regs].values - oa[regs].values).max()),
            per_animal_columns_equal=list(f6.columns) == list(oa.columns))
    save("l11", res, tab)


def part_m12():
    o = os.path.join(AN, "2026-09-29_cellwise_primary/results/LC")
    res = {}
    for f in ("G11a_log.txt", "G11a_regulon_cellwise_all.tsv", "G11a_regulon_cellwise_candidates13.tsv"):
        res[f"old_inputs/{f}"] = dict(bytes_identical=md5(os.path.join(o, f)) == md5(os.path.join(OLDM, "2026-09-29_cellwise_primary/results/LC", f)))
    a = pd.read_csv(os.path.join(o, "G11a_regulon_cellwise_candidates13.tsv"), sep="\t")
    b = pd.read_csv(os.path.join(SRV, "2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_candidates13.tsv"), sep="\t")
    rows = []
    for g in REG2:
        x = a[(a.regulon == g) & (a.contrast == "mdx23_vs_mdx52")].iloc[0]; y = b[(b.regulon == g) & (b.contrast == "mdx23_vs_mdx52")].iloc[0]
        rows.append(dict(regulon=g, mean_diff_old=x.mean_diff, mean_diff_replay=y.mean_diff, wilcox_p_old=x.wilcox_p, wilcox_p_replay=y.wilcox_p,
                         lmm_p_wald_old=x.lmm_p_wald, lmm_p_wald_replay=y.lmm_p_wald, sign_same=bool(np.sign(x.mean_diff) == np.sign(y.mean_diff))))
    res["server_replay_candidates"] = sorted(set(b.regulon[b.candidate13]))
    res["old_candidates"] = sorted(set(a.regulon[a.candidate13]))
    save("m12", res, pd.DataFrame(rows))


def part_seeds():
    d = os.path.join(W2, "_ref_old_server/L11_seedsweep")
    long = pd.read_csv(os.path.join(d, "seed_sweep_limma_long.tsv"), sep="\t")
    old = pd.read_csv(os.path.join(AN, "2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")).set_index("regulon")
    rows = []
    for (s, g), x in long[long.regulon.isin(REG2)].groupby(["seed", "regulon"]):
        rows.append(dict(seed=s, regulon=g, logFC=float(x.logFC.iloc[0]), P=float(x["P.Value"].iloc[0]), q=float(x["adj.P.Val"].iloc[0]),
                         sign_same_as_2026_04=bool(np.sign(x.logFC.iloc[0]) == np.sign(old.loc[g, "logFC"]))))
    t = pd.DataFrame(rows)
    nom = long[long["P.Value"] < 0.05].groupby("seed").regulon.apply(set)
    old13 = set(old.index[old["P.Value"] < 0.05])
    piv = long.pivot(index="regulon", columns="seed", values="logFC")
    sign_stable = int((np.sign(piv).nunique(axis=1) == 1).sum())
    res = dict(seeds=sorted(long.seed.unique().tolist()),
               zfp148_hivep2=t.groupby("regulon").agg(logFC_min=("logFC", "min"), logFC_max=("logFC", "max"), P_min=("P", "min"), P_max=("P", "max"),
                                                    sign_same_all=("sign_same_as_2026_04", "all")).reset_index().to_dict(orient="records"),
               old_2026_04={g: dict(logFC=float(old.loc[g, "logFC"]), P=float(old.loc[g, "P.Value"])) for g in REG2},
               nominal_per_seed={str(k): len(v) for k, v in nom.items()},
               nominal_jaccard_with_2026_04={str(k): round(len(v & old13) / len(v | old13), 3) for k, v in nom.items()},
               regulons_with_the_same_logFC_sign_in_all_seeds=f"{sign_stable}/{len(piv)}")
    o = old.loc[piv.index, "logFC"]
    res["old_logFC_within_seed_range"] = f"{int(((o >= piv.min(1)) & (o <= piv.max(1))).sum())}/{len(piv)}"
    # per-nucleus agreement between seeds (the same input loom): is the 2026-04 run just another draw?
    cells = {}
    for sd in sorted(glob.glob(os.path.join(d, "seed*"))):
        f = os.path.join(sd, "mouse_auc_matrix_with_loom_counts.csv.gz")
        if os.path.exists(f):
            cells[os.path.basename(sd)] = pd.read_csv(f, index_col=0)
    oldc = pd.read_csv(os.path.join(AN, "2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
    regs = [c for c in oldc.columns if c.endswith("(+)")]
    def med_r(a, b):
        return float(np.nanmedian([np.corrcoef(a[c], b[c])[0, 1] for c in regs if a[c].std() > 0 and b[c].std() > 0]))
    if "seed20261020" in cells:
        ref = cells["seed20261020"]
        assert list(ref.index) == list(oldc.index)
        res["per_nucleus_median_r_over_regulons"] = dict(
            seed20261020_vs_2026_04=med_r(ref, oldc),
            **{f"seed20261020_vs_{k}": med_r(ref, v) for k, v in cells.items() if k != "seed20261020"},
            **{f"2026_04_vs_{k}": med_r(oldc, v) for k, v in cells.items() if k != "seed20261020"})
        an = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]
        am = {k: v.groupby("Sample")[regs].mean().loc[an] for k, v in cells.items()}
        amo = oldc.groupby("Sample")[regs].mean().loc[an]
        res["per_animal_max_abs_diff"] = dict(
            seed20261020_vs_2026_04=float(np.abs(am["seed20261020"].values - amo.values).max()),
            seed_vs_seed_max=float(max(np.abs(am["seed20261020"].values - v.values).max() for k, v in am.items() if k != "seed20261020")))
    save("seeds", res, t)


PARTS = dict(m11_old=part_m11_old, m11_replay=part_m11_replay, l10=part_l10, l11=part_l11, m12=part_m12, seeds=part_seeds)
if __name__ == "__main__":
    for p in sys.argv[1:]:
        PARTS[p]()
