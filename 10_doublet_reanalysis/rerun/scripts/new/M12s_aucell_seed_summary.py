#!/usr/bin/env python3
"""M12s: AUCell seed dependence on the new PN_L6_Htr2c set (stage 3, 2026-10-22; review record stage3_aucell_seeds).

Reads the ten-seed sweep of server step L11s (fetched by M00 into the main mirror, F6_SCENIC/L11s/) and summarizes, per seed:
  (a) the number of regulons with a nominal Fig. 7 limma p < 0.05 (mdx23 vs mdx52, per-animal mean AUC, the server R limma)
  (b) limma logFC, p and BH q of Zfp148, Hivep2, Satb2, Tcf4 and Pou3f2
  (c) the nucleus-level Wilcoxon rank-sum p and BH q over the 192 regulons, by the rule of M12a (G11a,
      07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py: scipy mannwhitneyu two-sided, mean
      difference mdx23 minus comparator, BH within contrast over 192 regulons; the Wilcoxon part only, no mixed model),
      for mdx23 vs mdx52 and mdx23 vs WT
and the same quantities for the stage-2 sweep of the old set (3,482 nuclei; rerun_replay_w2/cellchat_aucell/_ref_old_server/
L11_seedsweep/, read only) for comparison.
Reproduction checks (the step stops on failure): seed 20261020 of the sweep against the main L11 tables in the mirror
(per-nucleus AUC, per-animal means, limma table: identical), and its Wilcoxon p and q against the main G11a table of M12a
(2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_all.tsv, written with %.6g: max |diff| of p and q <= 5e-6).
Not a retargeted step (it reads the old sweep outside the mirror), run by hand after M00:
  python3.13 rerun/scripts/new/M12s_aucell_seed_summary.py
Writes (main mirror, never overwritten unless --force):
  rerun/2026-04-27_results_inventory/F6_SCENIC/L11s/seeds_new_nuclei.json
  rerun/2026-04-27_results_inventory/F6_SCENIC/L11s/seeds_new_nuclei.tsv   (long: nuclei_set, seed, regulon, limma and Wilcoxon)
"""
import os, sys, json, hashlib, argparse, time
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
RERUN = os.path.normpath(os.path.join(HERE, "..", ".."))
DR_DIR = os.path.dirname(RERUN)
ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
F6 = os.path.join(RERUN, "2026-04-27_results_inventory", "F6_SCENIC")
SW = os.path.join(F6, "L11s")
OLD = os.path.join(DR_DIR, "rerun_replay_w2", "cellchat_aucell", "_ref_old_server", "L11_seedsweep")
OLD_SUMMARY = os.path.join(DR_DIR, "rerun_replay_w2", "cellchat_aucell", "_compare", "seeds.json")
G11A = os.path.join(RERUN, "2026-09-29_cellwise_primary", "results", "LC", "G11a_regulon_cellwise_all.tsv")
SEEDS = list(range(20261020, 20261030)); PREREG = 20261020
FOCUS = ["Zfp148(+)", "Hivep2(+)", "Satb2(+)", "Tcf4(+)", "Pou3f2(+)"]
ANIMALS = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]
OUT_J, OUT_T = os.path.join(SW, "seeds_new_nuclei.json"), os.path.join(SW, "seeds_new_nuclei.tsv")
for f in (OUT_J, OUT_T):
    if os.path.exists(f) and not a.force:
        sys.exit(f"M12s: {f} exists (--force to rewrite)")
SRC = {}


def md5(p):
    h = hashlib.md5(open(p, "rb").read()).hexdigest()
    SRC[os.path.relpath(p, DR_DIR)] = h
    return h


bh = lambda p: multipletests(np.asarray(p, float), method="fdr_bh")[1]


def wilcox(cells, regs):
    """M12a rule, Wilcoxon part: per contrast, mdx23 vs comparator, two-sided, BH over the 192 regulons."""
    g = cells["Sample"].str.split("_").str[0]
    out = {}
    for comp in ("mdx52", "WT"):
        x_, y_ = cells[g == "mdx23"], cells[g == comp]
        p = np.array([mannwhitneyu(x_[r].values, y_[r].values, alternative="two-sided").pvalue for r in regs])
        md = np.array([x_[r].mean() - y_[r].mean() for r in regs])
        out[comp] = pd.DataFrame({"regulon": regs, "mean_diff": md, "wilcox_p": p, "wilcox_q": bh(p)})
    return out


def load_set(root, label):
    rows, per = [], {}
    for s in SEEDS:
        d = os.path.join(root, f"seed{s}")
        cf, af, lf = (os.path.join(d, f) for f in ("mouse_auc_matrix_with_loom_counts.csv.gz", "F6C_per_mouse_AUC.csv", "F6_limma_dp140_regulon_stats.csv"))
        for f in (cf, af, lf):
            md5(f)
        cells = pd.read_csv(cf, index_col=0); regs = [c for c in cells.columns if c.endswith("(+)")]
        assert len(regs) == 192 and set(cells["Sample"]) == set(ANIMALS)
        lim = pd.read_csv(lf).set_index("regulon").loc[regs]
        w = wilcox(cells, regs)
        t = pd.DataFrame({"nuclei_set": label, "seed": s, "regulon": regs, "limma_logFC": lim.logFC.values, "limma_t": lim.t.values,
                          "limma_p": lim["P.Value"].values, "limma_q": lim["adj.P.Val"].values,
                          "cw_mean_diff_mdx52": w["mdx52"].mean_diff.values, "wilcox_p_mdx52": w["mdx52"].wilcox_p.values,
                          "wilcox_q_mdx52": w["mdx52"].wilcox_q.values, "cw_mean_diff_WT": w["WT"].mean_diff.values,
                          "wilcox_p_WT": w["WT"].wilcox_p.values, "wilcox_q_WT": w["WT"].wilcox_q.values})
        rows.append(t)
        per[s] = dict(cells=cells, regs=regs, animal=pd.read_csv(af).set_index("Sample").loc[ANIMALS, regs])
        print(f"  {label} seed {s}: {len(cells)} nuclei, nominal limma {int((t.limma_p < 0.05).sum())}")
    return pd.concat(rows, ignore_index=True), per


print("new set (main, L11s)"); NEW, new_per = load_set(SW, "new_3298")
print("old set (stage-2 sweep)"); OLDT, old_per = load_set(OLD, "old_3482")
n_new = len(new_per[PREREG]["cells"]); n_old = len(old_per[PREREG]["cells"])

# ---- reproduction checks
chk = {}
l11_cells = pd.read_csv(os.path.join(RERUN, "2026-09-28_r4_unverifiable", "data", "mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
c0 = new_per[PREREG]["cells"]
chk["per_nucleus_vs_L11"] = float(np.abs(c0[new_per[PREREG]["regs"]].values - l11_cells[new_per[PREREG]["regs"]].values).max()) \
    if list(c0.index) == list(l11_cells.index) and list(c0.columns) == list(l11_cells.columns) else "index or columns differ"
chk["per_animal_md5_equal_L11"] = md5(os.path.join(SW, f"seed{PREREG}", "F6C_per_mouse_AUC.csv")) == md5(os.path.join(F6, "F6C_per_mouse_AUC.csv"))
chk["limma_md5_equal_L11"] = md5(os.path.join(SW, f"seed{PREREG}", "F6_limma_dp140_regulon_stats.csv")) == md5(os.path.join(F6, "F6_limma_dp140_regulon_stats.csv"))
g = pd.read_csv(G11A, sep="\t"); md5(G11A)
for comp in ("mdx52", "WT"):
    gg = g[g.contrast == f"mdx23_vs_{comp}"].set_index("regulon")
    nn = NEW[NEW.seed == PREREG].set_index("regulon").loc[gg.index]
    chk[f"wilcox_vs_G11a_{comp}"] = dict(max_abs_dp=float(np.abs(nn[f"wilcox_p_{comp}"] - gg.wilcox_p).max()),
                                         max_abs_dq=float(np.abs(nn[f"wilcox_q_{comp}"] - gg.wilcox_q).max()),
                                         max_abs_dmean=float(np.abs(nn[f"cw_mean_diff_{comp}"] - gg.mean_diff).max()))
# G11a stores %.6g; compare on that precision
rel_ok = all(v["max_abs_dq"] <= 5e-6 and v["max_abs_dp"] <= 5e-6 for k, v in chk.items() if k.startswith("wilcox_vs"))
chk["ok"] = bool(chk["per_nucleus_vs_L11"] == 0 and chk["per_animal_md5_equal_L11"] and chk["limma_md5_equal_L11"] and rel_ok)
print("reproduction:", json.dumps(chk))
if not chk["ok"]:
    sys.exit("M12s: seed 20261020 does not reproduce the main L11 / G11a tables (see above)")
# G11a writes %.6g: report the relative agreement as well
for comp in ("mdx52", "WT"):
    gg = g[g.contrast == f"mdx23_vs_{comp}"].set_index("regulon"); nn = NEW[NEW.seed == PREREG].set_index("regulon").loc[gg.index]
    chk[f"wilcox_vs_G11a_{comp}"]["max_rel_dq"] = float((np.abs(nn[f"wilcox_q_{comp}"] - gg.wilcox_q) / gg.wilcox_q.clip(lower=1e-300)).max())


# ---- summaries
def summarize(T, per, n_nuc):
    out = {"n_nuclei": n_nuc, "per_seed": {}, "focus": {}, "nominal_in_all_seeds": None}
    nom = {}
    for s in SEEDS:
        t = T[T.seed == s]
        nom[s] = sorted(t.regulon[t.limma_p < 0.05])
        out["per_seed"][str(s)] = dict(nominal_n=len(nom[s]), nominal=[r.replace("(+)", "") for r in nom[s]],
                                       wilcox_q05_mdx52=int((t.wilcox_q_mdx52 < 0.05).sum()),
                                       jaccard_nominal_with_20261020=round(len(set(nom[s]) & set(nom[PREREG])) / len(set(nom[s]) | set(nom[PREREG])), 3)
                                       if (nom[s] or nom[PREREG]) else None)
    cnt = pd.Series([r for s in SEEDS for r in nom[s]]).value_counts()
    out["nominal_in_all_seeds"] = sorted(r.replace("(+)", "") for r in cnt.index[cnt == len(SEEDS)])
    out["nominal_in_at_least_one_seed"] = int(len(cnt))
    out["nominal_n_range"] = [min(len(v) for v in nom.values()), max(len(v) for v in nom.values())]
    for r in FOCUS:
        t = T[T.regulon == r].sort_values("seed")
        out["focus"][r] = dict(
            per_seed={str(int(x.seed)): dict(limma_logFC=x.limma_logFC, limma_p=x.limma_p, limma_q=x.limma_q,
                                              wilcox_p_mdx52=x.wilcox_p_mdx52, wilcox_q_mdx52=x.wilcox_q_mdx52,
                                              cw_mean_diff_mdx52=x.cw_mean_diff_mdx52) for x in t.itertuples()},
            limma_logFC_range=[float(t.limma_logFC.min()), float(t.limma_logFC.max())],
            limma_p_range=[float(t.limma_p.min()), float(t.limma_p.max())],
            limma_q_range=[float(t.limma_q.min()), float(t.limma_q.max())],
            limma_p_below_005_seeds=int((t.limma_p < 0.05).sum()),
            limma_logFC_same_sign_all=bool((np.sign(t.limma_logFC) == np.sign(t.limma_logFC.iloc[0])).all()),
            wilcox_q_mdx52_range=[float(t.wilcox_q_mdx52.min()), float(t.wilcox_q_mdx52.max())],
            wilcox_q_mdx52_below_005_seeds=int((t.wilcox_q_mdx52 < 0.05).sum()),
            cw_mean_diff_mdx52_same_sign_all=bool((np.sign(t.cw_mean_diff_mdx52) == np.sign(t.cw_mean_diff_mdx52.iloc[0])).all()))
    sgn = T.pivot(index="regulon", columns="seed", values="limma_logFC")
    out["regulons_same_limma_sign_all_seeds"] = int((np.sign(sgn).nunique(axis=1) == 1).sum())
    # per-nucleus agreement (median over regulons of Pearson r across nuclei) and per-animal max |diff|, seed 20261020 vs each
    regs = per[PREREG]["regs"]; c0 = per[PREREG]["cells"][regs]; a0 = per[PREREG]["animal"]
    rr, ad = {}, {}
    for s in SEEDS[1:]:
        c1 = per[s]["cells"][regs]
        rr[str(s)] = float(np.nanmedian([np.corrcoef(c0[r].values, c1[r].values)[0, 1] for r in regs]))
        ad[str(s)] = float(np.abs(per[s]["animal"].values - a0.values).max())
    out["per_nucleus_median_r_vs_20261020"] = rr
    out["per_nucleus_median_r_range"] = [min(rr.values()), max(rr.values())]
    out["per_animal_max_abs_diff_vs_20261020"] = ad
    return out


rec = dict(step="M12s", written=time.strftime("%Y-%m-%d %H:%M:%S %z"), seeds=SEEDS, preregistered_seed=PREREG,
           rule=dict(limma="server R limma (wave2/L11_seed_sweep_limma.R = F6_limma_dp140.R model), per-animal mean AUC, mdx23 vs mdx52, 4 vs 4; nominal = P.Value < 0.05",
                     wilcoxon="M12a/G11a rule: scipy mannwhitneyu two-sided per regulon, nuclei of mdx23 vs comparator, BH over 192 within contrast; mean_diff = mdx23 minus comparator"),
           new_3298=summarize(NEW, new_per, n_new), old_3482=summarize(OLDT, old_per, n_old),
           old_summary_stage2=os.path.relpath(OLD_SUMMARY, DR_DIR), reproduction=chk,
           python=sys.version.split()[0], sources=SRC,
           tsv=os.path.relpath(OUT_T, DR_DIR),
           tsv_columns=list(NEW.columns))
if os.path.exists(OLD_SUMMARY):   # consistency with the stage-2 summary (Zfp148 and Hivep2 ranges, nominal counts)
    o = json.load(open(OLD_SUMMARY)); md5(OLD_SUMMARY)
    rec["old_matches_stage2_summary"] = dict(
        nominal_per_seed=all(o["nominal_per_seed"][str(s)] == rec["old_3482"]["per_seed"][str(s)]["nominal_n"] for s in SEEDS),
        zfp148_p_range=[o["zfp148_hivep2"][1]["P_min"], o["zfp148_hivep2"][1]["P_max"]] == rec["old_3482"]["focus"]["Zfp148(+)"]["limma_p_range"])
pd.concat([NEW, OLDT], ignore_index=True).to_csv(OUT_T, sep="\t", index=False, float_format="%.10g")
json.dump(rec, open(OUT_J, "w"), indent=1, default=float)
for k in ("new_3298", "old_3482"):
    s = rec[k]
    print(k, "nominal range", s["nominal_n_range"], "in all seeds", s["nominal_in_all_seeds"])
    for r in FOCUS:
        f = s["focus"][r]
        print(f"  {r:10s} logFC {f['limma_logFC_range'][0]:+.4f}..{f['limma_logFC_range'][1]:+.4f} p {f['limma_p_range'][0]:.4f}..{f['limma_p_range'][1]:.4f} "
              f"(p<0.05 in {f['limma_p_below_005_seeds']}/10) Wilcoxon q {f['wilcox_q_mdx52_range'][0]:.3g}..{f['wilcox_q_mdx52_range'][1]:.3g} (q<0.05 in {f['wilcox_q_mdx52_below_005_seeds']}/10)")
print("wrote", OUT_J, OUT_T)
