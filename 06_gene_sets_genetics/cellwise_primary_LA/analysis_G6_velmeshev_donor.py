#!/usr/bin/env python3
"""G6: CW Down-113 and CW Up-23 module scores in HTR2C-positive L5/6 nuclei of the Velmeshev 2019 ASD data, donor
means compared between ASD and control (Mann-Whitney U, two-sided, scipy default). Procedure of
Analysis/2026-09-24_mgi_strict_orthology/audit/scripts/run_analysis.py (S13B check): nuclei with HTR2C > 0, mean per
(individual, diagnosis), Mann-Whitney. PB Down-31 is run first and must reproduce 0.808 vs 0.825, p = 0.31.
Scores were computed on ncnp-trx40 by Analysis/2026-09-03_full_reaudit/L_panel_data/server_scripts/extract_panel_data.R:
mean log-normalised expression over toupper(mouse symbol) found in rownames of the Velmeshev L5/6 object (NOT the MGI
strict 1:1 map). Gene mapping audit written here: for each of the 113/23 genes, the uppercase symbol, the MGI strict 1:1
human symbol (orthology_map.tsv), whether they agree, and whether the uppercase symbol is in the Velmeshev object.
The Velmeshev rowname check was run read-only on ncnp-trx40 on 2026-09-29 (65,217 rownames):
  Rscript -e 'v <- readRDS(".../output001_subset_L56_obj_clustered.obj"); g <- toupper(readLines("genesets/CW_Down113.txt")); g[!g %in% rownames(v)]'
  -> CW_Down113 110/113 present, missing LARGE1 ADGRB1 MRTFB; CW_Up23 23/23; PB_Down31 30/31, missing LARGE1.
  A second read-only check the same day: LARGE, BAI1, MKL2 and PAK7 are in the object; LARGE1, ADGRB1, MRTFB and PAK5 are
  not (the object carries pre-rename HGNC symbols).
  These counts equal the "genes present" lines of the server log reaudit_2026-09-03/extract_panel_data.log (110, 23, 30).
Input: L_panel_data/data/velmeshev_L56_modules.csv. Outputs: G6_velmeshev_donor_tests.tsv, G6_velmeshev_donor_means.tsv,
G6_gene_mapping.tsv."""
import numpy as np, pandas as pd
from scipy import stats
from _la_common import *
d136 = check_genesets()
MISSING_IN_VELMESHEV = {"LARGE1", "ADGRB1", "MRTFB"}   # server check above
OLD_SYMBOL_IN_VELMESHEV = {"LARGE1": "LARGE", "ADGRB1": "BAI1", "MRTFB": "MKL2", "PAK5": "PAK7"}   # current HGNC -> old symbol present in the object
STRICT_ABSENT_IN_VELMESHEV = {"LARGE1", "ADGRB1", "MRTFB", "PAK5"}
v = pd.read_csv(f"{L}/velmeshev_L56_modules.csv")
h = v[v.HTR2C > 0]
rows, dm = [], []
for s in ["PB_Down31", "CW_Down113", "CW_Up23"]:
    don = h.groupby(["individual", "diagnosis"]).agg(score=(s, "mean"), n_nuclei=(s, "size")).reset_index()
    a = don.loc[don.diagnosis == "ASD", "score"]; c = don.loc[don.diagnosis == "Control", "score"]
    t = stats.mannwhitneyu(a, c, alternative="two-sided")
    rows.append(dict(set=s, n_donors_ASD=len(a), n_donors_Control=len(c), n_nuclei_ASD=int(don.loc[don.diagnosis == "ASD", "n_nuclei"].sum()),
                     n_nuclei_Control=int(don.loc[don.diagnosis == "Control", "n_nuclei"].sum()),
                     mean_ASD=a.mean(), sd_ASD=a.std(ddof=1), mean_Control=c.mean(), sd_Control=c.std(ddof=1), median_ASD=a.median(), median_Control=c.median(),
                     ASD_over_Control=a.mean() / c.mean(), U=t.statistic, p=t.pvalue, test="Mann-Whitney U, two-sided, donor means of HTR2C>0 L5/6 nuclei"))
    don.insert(0, "set", s); dm.append(don)
res = pd.DataFrame(rows)
r0 = res.set_index("set").loc["PB_Down31"]
assert round(r0.mean_ASD, 3) == 0.808 and round(r0.mean_Control, 3) == 0.825 and round(r0.p, 2) == 0.31 and r0.n_donors_ASD == 15 and r0.n_donors_Control == 16
res.to_csv(f"{OUT}/G6_velmeshev_donor_tests.tsv", sep="\t", index=False); pd.concat(dm).to_csv(f"{OUT}/G6_velmeshev_donor_means.tsv", sep="\t", index=False)
# gene mapping audit
om = pd.read_csv(ORTHO, sep="\t").drop_duplicates("gene").set_index("gene")
mp = []
for k, lab in [("DP140_loss_Down", "CW_Down113"), ("DP140_loss_Up", "CW_Up23")]:
    for g in sorted(d136.gene[d136.dp140_effect == k]):
        up = g.upper(); st = om.strict_human_symbol.get(g, np.nan) if g in om.index else np.nan
        st = st if isinstance(st, str) else ""
        mp.append(dict(set=lab, mouse_gene=g, uppercase=up, in_orthology_map=g in om.index, mgi_resolution=om.resolution.get(g, "") if g in om.index else "",
                       strict_1to1_human_symbol=st, strict_equals_uppercase=(st.upper() == up) if st else False,
                       uppercase_in_velmeshev=up not in MISSING_IN_VELMESHEV, scored_in_velmeshev=up not in MISSING_IN_VELMESHEV,
                       strict_symbol_in_velmeshev=(st not in STRICT_ABSENT_IN_VELMESHEV) if st else False,
                       old_symbol_in_velmeshev=OLD_SYMBOL_IN_VELMESHEV.get(st, "")))
mp = pd.DataFrame(mp); mp.to_csv(f"{OUT}/G6_gene_mapping.tsv", sep="\t", index=False)
summ = mp.groupby("set").agg(n=("mouse_gene", "size"), scored=("scored_in_velmeshev", "sum"), strict_1to1=("strict_1to1_human_symbol", lambda x: (x != "").sum()),
                             strict_eq_upper=("strict_equals_uppercase", "sum"), strict_symbol_in_velm=("strict_symbol_in_velmeshev", "sum"),
                             scored_and_strict_eq=("mouse_gene", lambda x: int((mp.loc[x.index, "scored_in_velmeshev"] & mp.loc[x.index, "strict_equals_uppercase"]).sum())))
pd.set_option("display.width", 250)
print(res.to_string(index=False)); print(summ.to_string())
print(mp[~mp.strict_equals_uppercase | ~mp.scored_in_velmeshev].to_string(index=False))
