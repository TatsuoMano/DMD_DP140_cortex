#!/usr/bin/env python3
"""Composition of the 50-gene set, Figure S17A/B, and the Velmeshev overlap, per mapping mode.

Ports (only the gene key and the universe change per mode):
  50-gene composition and its hypergeometric enrichments (L106, Figure 4B, S17A right bars)
      J_pseudobulk_primary/analysis_pseudobulk_primary.py section 2; _F4B_membership_PB50.py
  S17A cell-wise 136-gene enrichments    _C1_enrichment_sensitivity.py
  S17B expression-matched null           B_expressed_universe/analysis_expressed_universe.py
      (universe baseMean >= 1, 20 bins, 10,000 draws, seed 20260903, sets drawn in the original
       order so the random stream is the same)
  Velmeshev overlap (L106, S13A)         _S7_velmeshev_null.py; A5_enrichment_BH_family_rebuilt.csv
  S13B check: the PB Down-31 genes whose human ortholog was scored on the Velmeshev object

Hypergeometric tests are in mouse-gene space: N = genes of the universe, K = universe genes whose
human ortholog is in the resource, n = query genes in the universe. Under strict 1:1 this equals the
human-gene count; under class 1:1 paralogues sharing one human gene are counted separately.
Outputs: results/composition_50.tsv, results/enrichment_hypergeom.tsv, results/s17b_matched_null.tsv,
results/s13b_down31_orthologs.tsv, results/stats_composition_overlaps.tsv (Velmeshev rows are in enrichment_hypergeom.tsv).
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys
import numpy as np, pandas as pd
from scipy.stats import hypergeom
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from analysis_01_reference_sets import MODES, SENS_MODES, gene_key, mode_refs, mouse_query_sets
from analysis_00_orthology_map import load_map

import drsets as DS   # retargeted (wave 2)
ROOT = (os.environ["DMD_ROOT"])
DIRECT = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
RES = DR.out("2026-09-24_mgi_strict_orthology/results")   # retargeted: outputs in the mirror
EXPR5 = set(DIRECT.loc[DIRECT.baseMean >= 5, "gene"])
Q = mouse_query_sets()
if not DS.replay():   # retargeted: the new-data query sets (L06; names without counts) under the keys this script uses
    Q = {"PB50": Q["PB"], "PB50_Down": Q["PB_Down"], "PB50_Up": Q["PB_Up"], "cellwise136": Q["CW"], "cellwise_Down": Q["CW_Down"], "cellwise_Up": Q["CW_Up"]}
MAP = load_map().set_index("gene")


def universe(mode, thr=5):
    key, keepU = gene_key(mode)
    g = set(DIRECT.loc[DIRECT.baseMean >= thr, "gene"])
    if not keepU:
        g = {x for x in g if key.get(x, "")}
    return g, key


def members(genes, key, ref):
    return {g for g in genes if key.get(g, "") in ref}


def hyper(query, ref_genes, U):
    q = query & U; r = ref_genes & U; k = len(q & r); N = len(U)
    exp = len(q) * len(r) / N
    return dict(N=N, K=len(r), n=len(q), hits=k, expected=exp, fold=k / exp if exp else np.nan,
                p=hypergeom.sf(k - 1, N, len(r), len(q)) if k else 1.0)


def fmt_p(p):
    return f"{p:.1e}" if p < 1e-3 else f"{p:.4f}"


rows_comp, rows_hyp, rows_null, rows_vel, L = [], [], [], [], []
add = lambda an, st, mode, v: L.append(dict(analysis=an, statistic=st, mode=mode, value=v))

for mode in MODES + SENS_MODES:
    U, key = universe(mode)
    refs = mode_refs(mode)
    RG = {n: members(U, key, s) for n, s in refs.items()}   # universe genes that are members

    # ---------------- 50-gene composition
    pb50 = Q["PB50"] & U; down = Q["PB50_Down"] & U; up_ = Q["PB50_Up"] & U
    four = ["SFARI", "SynGO", "GENCC", "G2P_all"]
    mem = {n: members(pb50, key, refs[n]) for n in four + ["SynGO_post_only"]}
    anyr = set().union(*[mem[n] for n in four]); allr = set.intersection(*[mem[n] for n in four])
    unm = sorted(Q["PB50"] - U)
    rows_comp.append(dict(mode=mode, n_in_universe=len(pb50), not_in_universe=";".join(unm),
                          **{f"{n}_n": len(mem[n]) for n in four + ["SynGO_post_only"]},
                          any_of_4=len(anyr), all_4=";".join(sorted(allr)),
                          SynGO_down=";".join(sorted(mem["SynGO"] & down)), SynGO_up=";".join(sorted(mem["SynGO"] & up_)),
                          SFARI_down=";".join(sorted(mem["SFARI"] & down)), SFARI_up=";".join(sorted(mem["SFARI"] & up_))))
    add("50-gene composition", "genes of the 50 in the universe", mode, str(len(pb50)))
    add("50-gene composition", "genes of the 50 without ortholog/unmapped", mode, ", ".join(unm) or "none")
    for n, lab in [("SynGO", "SynGO"), ("G2P_all", "G2P (all panels)"), ("SFARI", "SFARI"), ("GENCC", "GENCC")]:
        add("50-gene composition", f"{lab} members", mode, str(len(mem[n])))
    add("50-gene composition", "in at least one of the four", mode, str(len(anyr)))
    add("50-gene composition", "in all four", mode, ", ".join(sorted(allr)))
    add("50-gene composition", "SynGO down / up", mode, f"{len(mem['SynGO'] & down)} / {len(mem['SynGO'] & up_)}")
    add("50-gene composition", "SFARI member genes", mode, ", ".join(sorted(mem["SFARI"])))

    # ---------------- hypergeometric: 50-gene set and 136-gene set (S17A), Velmeshev
    for qn in ["PB50", "PB50_Down", "cellwise136", "cellwise_Down", "cellwise_Up"]:
        for rn in ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD", "G2P_all", "Velmeshev"]:
            h = hyper(Q[qn], RG[rn], U)
            rows_hyp.append(dict(mode=mode, query=DS.label(qn), reference=rn, **h,
                                 hit_genes=";".join(sorted(Q[qn] & U & RG[rn])) if rn == "Velmeshev" else ""))
    H = pd.DataFrame([r for r in rows_hyp if r["mode"] == mode]).set_index(["query", "reference"])
    H.index = pd.MultiIndex.from_tuples([({DS.label(k): k for k in Q}.get(q, q), r) for q, r in H.index], names=H.index.names)
    for rn, lab in [("SynGO", "SynGO"), ("SynGO_post_only", "SynGO post-only"), ("SFARI", "SFARI"), ("GENCC", "GENCC")]:
        r = H.loc[("PB50", rn)]
        add("50-gene hypergeometric", f"{lab} fold", mode, f"{r.fold:.2f}")
        add("50-gene hypergeometric", f"{lab} p", mode, fmt_p(r.p))
    for rn, lab in [("SFARI", "SFARI"), ("SynGO", "SynGO"), ("GENCC", "GENCC")]:
        r = H.loc[("cellwise136", rn)]
        add("S17A 136-gene hypergeometric", f"{lab} fold", mode, f"{r.fold:.2f}")
        add("S17A 136-gene hypergeometric", f"{lab} p", mode, fmt_p(r.p))
    add("S17A 136-gene hypergeometric", "genes of the 136 in the universe", mode, str(len(Q["cellwise136"] & U)))
    add("S17A 136-gene hypergeometric", "genes of the 136 without ortholog/unmapped", mode,
        ", ".join(sorted(Q["cellwise136"] - U)) or "none")
    v50, v136 = H.loc[("PB50", "Velmeshev")], H.loc[("cellwise136", "Velmeshev")]
    add("Velmeshev overlap (S13A)", "Velmeshev DEGs in the universe", mode, str(int(v50.K)))
    add("Velmeshev overlap (S13A)", "overlap with the 50", mode, str(int(v50.hits)))
    add("Velmeshev overlap (S13A)", "expected overlap with the 50", mode, f"{v50.expected:.2f}")
    add("Velmeshev overlap (S13A)", "p for the 50", mode, fmt_p(v50.p))
    add("Velmeshev overlap (S13A)", "overlap with the 136 (genes)", mode, f"{int(v136.hits)} ({v136.hit_genes.replace(';', ', ')})")
    add("Velmeshev overlap (S13A)", "fold for the 136", mode, f"{v136.fold:.2f}")
    add("Velmeshev overlap (S13A)", "p for the 136", mode, fmt_p(v136.p))

    # ---------------- S17B expression-matched null (port of analysis_expressed_universe.py)
    for thr in (1, 5):
        U1, _ = universe(mode, thr)
        rng = np.random.default_rng(20260903)
        T = DIRECT[DIRECT.gene.isin(U1)].copy().drop_duplicates("gene").set_index("gene")
        T["decile"] = pd.qcut(T.baseMean.rank(method="first"), 20, labels=False)
        in_set = T.index.isin(Q["cellwise136"])
        comp = T.loc[in_set, "decile"].value_counts().sort_index()
        pools = {d: T.index[T.decile == d].to_numpy() for d in comp.index}
        for rn in ["SFARI", "SynGO", "SynGO_post_only", "SynGO_pre_only", "GENCC", "G2P_DD"]:
            ref = members(set(T.index), key, refs[rn])
            obs = len(set(T.index[in_set]) & ref)
            null = np.empty(10000)
            for i in range(10000):
                draw = np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])
                null[i] = len(set(draw) & ref)
            rows_null.append(dict(mode=mode, universe_thr=thr, universe_n=len(T), n_query=int(in_set.sum()), reference=rn,
                                  observed=obs, null_mean=null.mean(), fold=obs / null.mean(),
                                  empirical_p=(np.sum(null >= obs) + 1) / 10001))
    N = pd.DataFrame([r for r in rows_null if r["mode"] == mode])
    n1 = N[N.universe_thr == 1].set_index("reference"); n5 = N[N.universe_thr == 5].set_index("reference")
    add("S17B matched null (136 genes)", "universe (baseMean>=1)", mode, str(int(n1.universe_n.iloc[0])))
    for rn, lab in [("SFARI", "SFARI"), ("SynGO", "SynGO"), ("SynGO_post_only", "SynGO post-only"), ("GENCC", "GENCC")]:
        add("S17B matched null (136 genes)", f"{lab} observed", mode, str(int(n1.loc[rn, "observed"])))
        add("S17B matched null (136 genes)", f"{lab} fold", mode, f"{n1.loc[rn, 'fold']:.2f}")
        add("S17B matched null (136 genes)", f"{lab} p", mode, f"{n1.loc[rn, 'empirical_p']:.4f}")
    dfold = (n1.fold - n5.fold).abs().loc[["SFARI", "SynGO", "SynGO_post_only", "GENCC"]].max()
    add("S17B matched null (136 genes)", "max |fold change| drawing from the baseMean>=5 universe", mode, f"{dfold:.3f}")

# ---------------- S13B: the Down-31 genes, human symbol scored on the Velmeshev object
down31 = sorted(Q["PB50_Down"])
s13b = MAP.loc[down31, ["uppercase", "mgi_symbol", "resolution", "strict_human_symbol", "class_human_symbol"]].copy()
s13b["strict_equals_uppercase"] = s13b.strict_human_symbol.str.upper() == s13b.uppercase
s13b["class_equals_uppercase"] = s13b.class_human_symbol.str.upper() == s13b.uppercase
s13b.to_csv(f"{RES}/s13b_down31_orthologs.tsv", sep="\t")
for mode, col in [("uppercase", None), ("strict", "strict_equals_uppercase"), ("class", "class_equals_uppercase"),
                  ("strict_keepU", "strict_equals_uppercase"), ("class_keepU", "class_equals_uppercase")]:
    add("S13B Down-31 module", "genes whose human symbol equals the uppercase symbol", mode,
        f"{len(down31)}/{len(down31)}" if col is None else f"{int(s13b[col].sum())}/{len(down31)}")

# ---------------- manuscript values
MS = {
    ("50-gene composition", "genes of the 50 in the universe"): ("50", "L104, L106"),
    ("50-gene composition", "SynGO members"): ("16", "L106; L150; Figure 4B legend (L406)"),
    ("50-gene composition", "G2P (all panels) members"): ("11", "Figure 4B legend (L406)"),
    ("50-gene composition", "SFARI members"): ("8", "L104; L106; L150; Figure 4B legend (L406)"),
    ("50-gene composition", "SFARI member genes"): ("Cacng2, Camk2a, Gpc6, Herc1, Cttnbp2, Egr3, Hecw2, Homer1", "L106"),
    ("50-gene composition", "GENCC members"): ("7", "Figure 4B legend (L406)"),
    ("50-gene composition", "in at least one of the four"): ("24", "L106; Figure 4B legend"),
    ("50-gene composition", "in all four"): ("Camk2a", "L106; Figure 4B legend"),
    ("50-gene composition", "SynGO down / up"): ("11 / 5", "L106"),
    ("50-gene hypergeometric", "SynGO fold"): ("1.95", "L106; S17A legend (L467)"),
    ("50-gene hypergeometric", "SynGO p"): ("0.005", "L106; S17A legend"),
    ("50-gene hypergeometric", "SynGO post-only fold"): ("2.56", "L106"),
    ("50-gene hypergeometric", "SynGO post-only p"): ("0.011", "L106"),
    ("50-gene hypergeometric", "SFARI fold"): ("1.85", "L106; S17A legend"),
    ("50-gene hypergeometric", "SFARI p"): ("0.063", "L106; S17A legend"),
    ("50-gene hypergeometric", "GENCC fold"): ("1.13", "S17A legend"),
    ("S17A 136-gene hypergeometric", "SFARI fold"): ("2.55", "S17A legend (L467)"),
    ("S17A 136-gene hypergeometric", "SFARI p"): ("1.2e-06", "S17A legend"),
    ("S17A 136-gene hypergeometric", "SynGO fold"): ("2.60", "S17A legend"),
    ("S17A 136-gene hypergeometric", "SynGO p"): ("2.4e-13", "S17A legend"),
    ("S17A 136-gene hypergeometric", "GENCC fold"): ("1.85", "S17A legend"),
    ("S17A 136-gene hypergeometric", "GENCC p"): ("4.4e-04", "S17A legend"),
    ("S17A 136-gene hypergeometric", "genes of the 136 in the universe"): ("136", "L222; S17A legend"),
    ("S17A 136-gene hypergeometric", "genes of the 136 without ortholog/unmapped"): ("none (135/136 MGI-concordant)", "L104; L222"),
    ("Velmeshev overlap (S13A)", "Velmeshev DEGs in the universe"): ("51", "S13 legend (L459)"),
    ("Velmeshev overlap (S13A)", "overlap with the 50"): ("0", "L106; L156; S13 legend"),
    ("Velmeshev overlap (S13A)", "expected overlap with the 50"): ("0.33", "S13 legend"),
    ("Velmeshev overlap (S13A)", "p for the 50"): ("1", "S13 legend"),
    ("Velmeshev overlap (S13A)", "overlap with the 136 (genes)"): ("2 (RSRP1, TENM4)", "S13 legend"),
    ("Velmeshev overlap (S13A)", "fold for the 136"): ("2.22", "S13 legend"),
    ("Velmeshev overlap (S13A)", "p for the 136"): ("0.23", "S13 legend"),
    ("S17B matched null (136 genes)", "universe (baseMean>=1)"): ("11,077", "L222"),
    ("S17B matched null (136 genes)", "SFARI fold"): ("0.92", "S17B legend (L467)"),
    ("S17B matched null (136 genes)", "SFARI p"): ("0.76", "S17B legend"),
    ("S17B matched null (136 genes)", "SynGO fold"): ("1.20", "S17B legend"),
    ("S17B matched null (136 genes)", "SynGO p"): ("0.04", "S17B legend"),
    ("S17B matched null (136 genes)", "SynGO post-only fold"): ("1.08", "S17B legend"),
    ("S17B matched null (136 genes)", "SynGO post-only p"): ("0.39", "S17B legend"),
    ("S17B matched null (136 genes)", "GENCC fold"): ("0.90", "S17B legend"),
    ("S17B matched null (136 genes)", "GENCC p"): ("0.78", "S17B legend"),
    ("S17B matched null (136 genes)", "max |fold change| drawing from the baseMean>=5 universe"): ("<=0.02", "L222"),
    ("S13B Down-31 module", "genes whose human symbol equals the uppercase symbol"): ("human orthologs", "S13 legend (B)"),
}

if __name__ == "__main__":
    pd.DataFrame(rows_comp).to_csv(f"{RES}/composition_50.tsv", sep="\t", index=False)
    pd.DataFrame(rows_hyp).to_csv(f"{RES}/enrichment_hypergeom.tsv", sep="\t", index=False)
    null = pd.DataFrame(rows_null); null.to_csv(f"{RES}/s17b_matched_null.tsv", sep="\t", index=False)
    D = pd.DataFrame(L)
    D["manuscript"] = [MS.get((a, s), ("", ""))[0] if DS.replay() else "" for a, s in zip(D.analysis, D.statistic)]   # retargeted: the old manuscript values only beside the old object
    D["location"] = [MS.get((a, s), ("", ""))[1] if DS.replay() else "" for a, s in zip(D.analysis, D.statistic)]
    D = DS.relabel_frame(D, cols=["analysis", "statistic"])
    D.to_csv(f"{RES}/stats_composition_overlaps.tsv", sep="\t", index=False)
    # reproduction check of S17B against the archived table (retargeted: replay mirrors only)
    _ref = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv", must_exist=False), "S17B uppercase")
    if _ref is not None:
        ref = pd.read_csv(_ref)
        mine = null[(null["mode"] == "uppercase") & (null.universe_thr == 1)].reset_index(drop=True)
        assert np.allclose(mine.empirical_p.values, ref.empirical_p.values, atol=1e-12) and \
            np.allclose(mine.null_mean.values, ref.null_mean.values, atol=1e-12), "S17B uppercase does not reproduce"
        print("uppercase S17B reproduces expression_matched_null.csv exactly")
    piv = D.pivot_table(index=["analysis", "statistic"], columns="mode", values="value", aggfunc="first", sort=False)
    piv.insert(0, "manuscript", D.drop_duplicates(["analysis", "statistic"]).set_index(["analysis", "statistic"])["manuscript"])
    pd.set_option("display.width", 300); pd.set_option("display.max_rows", 300); pd.set_option("display.max_colwidth", 70)
    print(piv[["manuscript"] + MODES + SENS_MODES].to_string())
