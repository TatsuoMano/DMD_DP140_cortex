#!/usr/bin/env python3
"""Control sets for the MAGMA gene-set test of the 136-gene DP140 signature (decision F2-B, 2026-10-05).

Universe: the class-test universe of the manuscript (pseudo-bulk mdx23 vs mdx52 baseMean >= 5 and present in the cell-wise
table; 7,687 mouse genes; analysis_G2_cellwise_class_tests.py), mapped to human Entrez IDs by the MGI strict 1:1 map
(orthology_map.tsv, strict_human_entrez). Detection = (pct.1 + pct.2) / 2 of the Dp140-loss contrast, 20 quantile bins.
Outputs (ctrl/):
  expressed_entrez.txt        one Entrez per line (for --settings gene-include=)
  sets_observed.set           EXPRESSED, DP140_loss_136, DP140_Down_113, DP140_Up_23 (MAGMA set-annot, Entrez)
  sets_random_136.set         1,000 detection-matched random sets of the mapped size of the 136 set (R136_0001 ...)
  sets_random_113.set         1,000 detection-matched random sets of the mapped size of the Down-113 set
  control_build_summary.json  counts
Random sets are drawn from universe genes with a strict ortholog, excluding the observed set, with the same bin composition.

2026-10-06 (author decision A-a, the extended MHC region excluded for all three GWAS): --exclude-entrez FILE drops those human
Entrez IDs (results_noMHC/mhc_entrez_266.txt, chr6:25-34 Mb in NCBI37.3) from the universe before binning and drawing, and
--out writes elsewhere (ctrl_noMHC/). Without the options the script reproduces ctrl/ of 2026-10-05."""
import argparse, json, os, sys, numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
ap = argparse.ArgumentParser(); ap.add_argument("--out", default=f"{ROOT}/Analysis/2026-10-05_scdrs_scz_bd/ctrl")
ap.add_argument("--exclude-entrez"); A = ap.parse_args()
OUT = A.out
PB = pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
CW = pd.read_csv(f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv").drop_duplicates("gene")
MAP = pd.read_csv(f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv", sep="\t")
F3 = pd.read_csv(f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv").drop_duplicates("gene")
F3 = F3[F3.dp140_effect != "NS"]   # the table carries 185 non-significant rows as well
expr5 = set(PB.query("baseMean >= 5").gene)
U = CW[CW.gene.isin(expr5)].copy(); U["det"] = (U["pct.1"] + U["pct.2"]) / 2
assert len(U) == 7687, len(U)
ent = MAP.dropna(subset=["strict_human_entrez"]).set_index("gene")["strict_human_entrez"]
ent = ent[~ent.index.duplicated()].astype(int).astype(str)
U["entrez"] = U.gene.map(ent)
EXCL = set(open(A.exclude_entrez).read().split()) if A.exclude_entrez else set()
n_excl = int(U.entrez.isin(EXCL).sum()); U = U[~U.entrez.isin(EXCL)].copy()
U["bin"] = pd.qcut(U.det.rank(method="first"), 20, labels=False)
sets = {"DP140_loss_136": set(F3.gene), "DP140_Down_113": set(F3[F3.dp140_effect == "DP140_loss_Down"].gene), "DP140_Up_23": set(F3[F3.dp140_effect == "DP140_loss_Up"].gene)}
assert (len(sets["DP140_loss_136"]), len(sets["DP140_Down_113"]), len(sets["DP140_Up_23"])) == (136, 113, 23)
os.makedirs(OUT, exist_ok=True)
Um = U.dropna(subset=["entrez"])
open(f"{OUT}/expressed_entrez.txt", "w").write("\n".join(Um.entrez) + "\n")
with open(f"{OUT}/sets_observed.set", "w") as o:
    o.write("EXPRESSED " + " ".join(Um.entrez) + "\n")
    for k, g in sets.items():
        e = ent.reindex(sorted(g)).dropna(); o.write(k + " " + " ".join(e) + "\n")
summary = {"universe": len(U), "universe_with_strict_entrez": len(Um), "excluded_by_entrez_list": n_excl,
           "exclude_list": A.exclude_entrez}
rng = np.random.default_rng(20261005)
for name, g in (("136", sets["DP140_loss_136"]), ("113", sets["DP140_Down_113"])):
    obs = Um[Um.gene.isin(g)]; comp = obs.bin.value_counts().sort_index()
    pool = Um[~Um.gene.isin(sets["DP140_loss_136"])]
    missing = [x for x in g if x not in set(U.gene)]
    summary[f"set{name}_in_universe_with_entrez"] = len(obs); summary[f"set{name}_not_in_universe"] = missing
    with open(f"{OUT}/sets_random_{name}.set", "w") as o:
        for i in range(1, 1001):
            draw = []
            for b, n in comp.items():
                cand = pool[pool.bin == b].entrez.values
                draw.extend(rng.choice(cand, size=n, replace=False))
            o.write(f"R{name}_{i:04d} " + " ".join(draw) + "\n")
    summary[f"random_{name}_size"] = int(comp.sum()); summary[f"random_{name}_bins"] = {int(b): int(n) for b, n in comp.items()}
json.dump(summary, open(f"{OUT}/control_build_summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if "bins" not in k}, indent=1))
