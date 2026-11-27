#!/usr/bin/env python3.13
"""Sensitivity analysis: the SysNDD Definitive NDD gene set as a sixth class in the class-level tests.

Decided before seeing any result (2026-11-04). The SysNDD Definitive set (SysNDD panel browse, max_category =
Definitive, database update 2026-09-01; public_gene_lists/SysNDD/) is tested exactly as the manuscript's five
classes, on the manuscript's two rankings, at the PN_L6_Htr2c contrasts. It is a separate analysis outside the
five-class family: own seed, no multiplicity adjustment with the five classes.

Definitions (copied, not imported; the retargeted rerun scripts import the drpaths guard module and are not
imported here). All algorithms are kept unchanged; only the seed and the list of sets differ.
  sets       human HGNC IDs. SysNDD_def = hgnc_id column of the SysNDD export. GENCC, SFARI (and, for the
             overlap table and the exact-seed port check, SynGO, SynGO post-only and G2P DD) are built by
             hgnc_sets() copied from rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/
             analysis_01_reference_sets.py (GENCC = gene_curie of GenCC submissions whose disease title matches
             'neurodevelopmental|intellectual|autism|developmental delay|epilep'; SFARI score 1+2 via Ensembl
             ID then symbol through the HGNC complete set of 2026-09-24; G2P DD = rows whose panel contains "DD").
  mapping    strict_keepU (gene_key('strict_keepU') of analysis_01): mouse gene -> strict_human_hgnc of the
             MGI strict one-to-one orthology map (rerun/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv);
             genes without an ortholog stay in the universe as non-members.
  universe   genes with pseudo-bulk baseMean >= 5 in 01_DESeq2_PB_mdx23_vs_mdx52.csv of the rerun mirror (EXPR5; 7,384
             genes, equal to the universe column of the saved strict_keepU outputs; the source docstrings quote 7,687).
  (a) animal-level ranking: section A of analysis_02_class_tests.py (ranked_table, matched_diffs copied):
             statistic = sign * DESeq2 Wald stat (signs of its CONTRASTS list), universe = EXPR5 rows of each
             contrast table; rank-sum p = scipy mannwhitneyu (two-sided default); matched shift = mean over draws of
             (mean stat of members - mean stat of a random non-member set matched within 20 baseMean quantile
             bins); one-sided p in the direction of the shift, (#draws on the other side of 0 + 1)/(N + 1).
  (b) cell-wise ranking: setting "main" of cellwise_primary_LD/analysis_G2_cellwise_class_tests.py (table,
             qbin, null_means, run_test copied): statistic z = sign * Phi^-1(1 - p/2) of the nucleus-level
             Wilcoxon p (cw_full_*.csv), universe = EXPR5 genes present in the cell-wise table, matching within
             20 quantile bins of the detection rate (pct.1 + pct.2)/2, one-sided empirical p in the direction of
             the shift, rank-sum p two-sided.
  draws      20,000 per set x contrast.
  seed       np.random.default_rng(20261104), one generator per ranking, consumed in the fixed order
             contrasts (as listed) x sets (SysNDD_def, GENCC, SFARI).

Reproduction control: GENCC and SFARI are run through the same code with the same seed stream and compared with
the saved strict_keepU values (animal-level: class_tests_A_matched_draws20000.tsv; cell-wise:
G2_class_tests_main_summary.tsv). n and rank-sum p must match exactly (the script stops otherwise); matched shift
and p are compared within Monte Carlo error (reported side by side with the Monte Carlo SE). In addition the copied
code is run with the original seeds (animal-level: seed 5, sets SFARI, SynGO, SynGO post-only, GENCC in the original
order; cell-wise: rng([20260929, 1, contrast, class index])) and must reproduce the saved values to 1e-12.

Outputs (results/): sysndd_class_tests.tsv, reproduction.tsv, overlap.tsv, overlap_125_genes.tsv, run_log.txt.
"""
import os, sys, time, platform, hashlib, collections, json
import numpy as np, pandas as pd, scipy
from scipy import stats

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RERUN = f"{ROOT}/Analysis/2026-10-20_doublet_reanalysis/rerun"
PB = f"{RERUN}/2026-06-12_server_analysis/results"
CW = f"{RERUN}/2026-09-29_cellwise_primary/results/server"
MAP = f"{RERUN}/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"
REF_A = f"{RERUN}/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv"
REF_CW = f"{RERUN}/2026-09-29_cellwise_primary/results/LD/G2_class_tests_main_summary.tsv"
PGL = f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists"
SYSNDD = f"{PGL}/SysNDD/sysndd_definitive_2026-11-04.tsv"
HGNC = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt"
SD6 = f"{ROOT}/Manuscript/review_nc_trial_v4/tables/Supplementary_Data_6.xlsx"
OUT = f"{HERE}/results"
os.makedirs(OUT, exist_ok=True)
SEED = 20261104
DRAWS = 20000
GENCC_PATTERN = "neurodevelopmental|intellectual|autism|developmental delay|epilep"
SETS = ["SysNDD_def", "GENCC", "SFARI"]
INPUTS = []


def use(p):
    INPUTS.append(p)
    return p


# ------------------------------------------------------------------ gene sets (copied from analysis_01)
def _hgnc_lookup():
    h = pd.read_csv(use(HGNC), sep="\t", dtype=str, keep_default_na=False)
    approved = dict(zip(h.symbol.str.upper(), h.hgnc_id))
    prev, alias = collections.defaultdict(set), collections.defaultdict(set)
    for hid, p, a in zip(h.hgnc_id, h.prev_symbol, h.alias_symbol):
        for x in p.split("|"):
            if x:
                prev[x.upper()].add(hid)
        for x in a.split("|"):
            if x:
                alias[x.upper()].add(hid)
    ens = {e: hid for e, hid in zip(h.ensembl_gene_id, h.hgnc_id) if e}
    return approved, prev, alias, ens


def _sym2hgnc(sym, lk):
    approved, prev, alias, _ = lk
    s = str(sym).strip().upper()
    if s in approved:
        return approved[s], "approved"
    if len(prev.get(s, ())) == 1:
        return next(iter(prev[s])), "previous"
    if len(alias.get(s, ())) == 1:
        return next(iter(alias[s])), "alias"
    return None, "unmapped"


def split_semicolons(values):
    out = set()
    for v in values:
        out.update(p.strip() for p in str(v).split(";") if p.strip())
    return out


def hgnc_sets():
    lk = _hgnc_lookup()
    sets = {}
    sf = pd.read_csv(use(f"{PGL}/SFARI/sfari_gene_20260428.csv"))
    sf = sf[sf["gene-score"].isin([1, 2])]
    ids = set()
    for sym, e in zip(sf["gene-symbol"], sf["ensembl-id"]):
        if isinstance(e, str) and e in lk[3]:
            ids.add(lk[3][e])
        else:
            hid, _ = _sym2hgnc(sym, lk)
            if hid:
                ids.add(hid)
    sets["SFARI"] = ids
    sg = f"{PGL}/SynGO_extracted"
    genes = pd.read_excel(use(f"{sg}/genes.xlsx"))
    sets["SynGO"] = set(genes.hgnc_id.dropna())
    ann = pd.read_excel(use(f"{sg}/annotations.xlsx"))
    ont = pd.read_excel(use(f"{sg}/ontologies.xlsx"))
    kids = collections.defaultdict(list)
    for p, c in zip(ont.parent_id, ont.id):
        kids[p].append(c)

    def desc(t, seen=None):
        seen = set() if seen is None else seen
        if t in seen:
            return seen
        seen.add(t)
        for c in kids.get(t, []):
            desc(c, seen)
        return seen

    term = lambda go: split_semicolons(ann.loc[ann.go_id.isin(desc(go)), "hgnc_id"].dropna())
    post, pre = term("GO:0098794"), term("GO:0098793")
    sets["SynGO_post_only"] = post - pre
    gc = pd.read_csv(use(f"{PGL}/GENCC/gencc_submissions_20260428.csv"), low_memory=False)
    gc = gc[gc.disease_title.str.contains(GENCC_PATTERN, case=False, na=False)]
    sets["GENCC"] = set(gc.gene_curie.dropna())
    g2p = pd.read_csv(use(f"{PGL}/DDG2P/G2P_all_2026-04-28.csv"), low_memory=False)
    sets["G2P_DD"] = {f"HGNC:{int(x)}" for x in g2p.loc[g2p["panel"].astype(str).str.contains("DD", na=False), "hgnc id"].dropna()}
    sn = pd.read_csv(use(SYSNDD), sep="\t", dtype=str)
    assert (sn.category == "Definitive").all() and sn.hgnc_id.str.match(r"^HGNC:\d+$").all()
    sets["SysNDD_def"] = set(sn.hgnc_id)
    assert len(sets["SysNDD_def"]) == 1838
    return sets


def gene_key_strict_keepU():
    m = pd.read_csv(use(MAP), sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(m.gene, m["strict_human_hgnc"]))


# ------------------------------------------------------------------ samplers (copied)
def matched_diffs(statv, bins, inset, draws, rng):
    """analysis_02_class_tests.matched_diffs (section A), unchanged."""
    bl = [(np.where((bins == b) & ~inset)[0], int(((bins == b) & inset).sum())) for b in np.unique(bins[inset])]
    s_in = statv[inset].mean(); diffs = np.empty(draws)
    for i in range(draws):
        ctrl = np.zeros(len(statv), bool)
        for pool, k in bl:
            ctrl[rng.choice(pool, min(k, len(pool)), replace=False)] = True
        diffs[i] = s_in - statv[ctrl].mean()
    return diffs


def qbin(x, n):
    return pd.qcut(pd.Series(x).rank(method="first"), n, labels=False).to_numpy(int)


def null_means(stats_, bins, inset, nperm, rng, batch_size=250):
    """analysis_G2_cellwise_class_tests.null_means, unchanged."""
    counts = pd.Series(bins[inset]).value_counts().sort_index()
    pools = {b: stats_[(bins == b) & ~inset] for b in counts.index}
    capped = sum(int(k) >= len(pools[b]) for b, k in counts.items())
    n_ctrl = sum(min(int(k), len(pools[b])) for b, k in counts.items())
    result = np.empty(nperm); offset = 0
    while offset < nperm:
        size = min(batch_size, nperm - offset); total = np.zeros(size)
        for b, k_raw in counts.items():
            k = int(k_raw); pool = pools[b]
            if k == 0 or len(pool) == 0:
                continue
            if k >= len(pool):
                total += pool.sum(); continue
            chosen = np.argpartition(rng.random((size, len(pool))), kth=k - 1, axis=1)[:, :k]
            total += pool[chosen].sum(axis=1)
        result[offset: offset + size] = total / n_ctrl; offset += size
    return result, capped


def run_test_cw(statv, bins, inset, rng, draws=DRAWS):
    """analysis_G2_cellwise_class_tests.run_test, unchanged; also returns the null for the Monte Carlo SE."""
    null, capped = null_means(statv, bins, inset, draws, rng)
    obs = float(statv[inset].mean()); shift = obs - float(null.mean())
    p = ((np.sum(null >= obs) + 1) if shift > 0 else (np.sum(null <= obs) + 1)) / (draws + 1)
    u = stats.mannwhitneyu(statv[inset], statv[~inset], alternative="two-sided")
    return shift, float(p), float(u.pvalue), capped, float(null.std(ddof=1))


def run_test_pb(statv, bins, inset, rng, draws=DRAWS):
    """Section A of analysis_02 for one set x contrast."""
    u = stats.mannwhitneyu(statv[inset], statv[~inset])
    d = matched_diffs(statv, bins, inset, draws, rng)
    pm = (np.sum(d <= 0) + 1) / (len(d) + 1) if d.mean() > 0 else (np.sum(d >= 0) + 1) / (len(d) + 1)
    return float(d.mean()), float(pm), float(u.pvalue), float(d.std(ddof=1))


# ------------------------------------------------------------------ tables
EXPR5 = set(pd.read_csv(use(f"{PB}/01_DESeq2_PB_mdx23_vs_mdx52.csv")).query("baseMean >= 5").gene)
PB_CONTRASTS = [("mdx23_vs_WT (DP427 loss)", "01_DESeq2_PB_mdx23_vs_WT.csv", -1),
                ("mdx52_vs_WT (DP427+DP140 loss)", "01_DESeq2_PB_mdx52_vs_WT.csv", -1),
                ("mdx23_vs_mdx52 (DP140 step)", "01_DESeq2_PB_mdx23_vs_mdx52.csv", +1)]
CW_CONTRASTS = [("Dp140-loss step (mdx23 vs mdx52)", "cw_full_mdx23_vs_mdx52.csv", +1, "01_DESeq2_PB_mdx23_vs_mdx52.csv"),
                ("Dp427-only step (mdx23 vs WT)", "cw_full_mdx23_vs_WT.csv", -1, "01_DESeq2_PB_mdx23_vs_WT.csv"),
                ("mdx52 vs WT", "cw_full_mdx52_vs_WT.csv", -1, "01_DESeq2_PB_mdx52_vs_WT.csv")]
CW_CLASSES = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]   # index k of the G2 seeds


def pb_table(fn, key):
    """analysis_02 ranked_table for strict_keepU (keepU: unmapped genes kept)."""
    t = pd.read_csv(use(f"{PB}/{fn}")).drop_duplicates("gene")
    t["HK"] = t.gene.map(key).fillna("")
    t = t[t.gene.isin(EXPR5)]
    return t.reset_index(drop=True)


def cw_table(ci, key):
    """analysis_G2 table() for strict_keepU."""
    lab, cwf, orient, pbf = CW_CONTRASTS[ci]
    c = pd.read_csv(use(f"{CW}/{cwf}")).drop_duplicates("gene")
    pb = pd.read_csv(use(f"{PB}/{pbf}")).drop_duplicates("gene")[["gene", "baseMean"]]
    t = c.merge(pb, on="gene", how="inner")
    t = t[t.gene.isin(EXPR5)].copy()
    t["HK"] = t.gene.map(key).fillna("")
    sgn = orient * np.sign(t.avg_log2FC.values)
    t["z"] = sgn * stats.norm.isf(t.p_val.values / 2)
    t["det"] = (t["pct.1"] + t["pct.2"]) / 2
    assert np.isfinite(t.z).all()
    return t.reset_index(drop=True)


def main():
    print(f"python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}", flush=True)
    refs = hgnc_sets(); key = gene_key_strict_keepU()
    rows, port = [], []

    # (a) animal-level ranking
    pbt = {lab: pb_table(fn, key) for lab, fn, _ in PB_CONTRASTS}
    rng = np.random.default_rng(SEED)
    for lab, fn, sign in PB_CONTRASTS:
        t = pbt[lab]; statv = sign * t.stat.values
        bins = pd.qcut(t.baseMean.rank(method="first"), 20, labels=False).values
        for s in SETS:
            inset = np.isin(t.HK.values, list(refs[s]))
            sh, p, rs, sd = run_test_pb(statv, bins, inset, rng)
            rows.append(dict(ranking="animal-level (pseudo-bulk DESeq2 Wald)", contrast=lab, set=s, n_in=int(inset.sum()),
                             n_universe=len(t), ranksum_p=rs, matched_shift=sh, matched_p=p, draws=DRAWS, seed=SEED,
                             mc_se_shift=sd / np.sqrt(DRAWS)))
        print(f"animal-level {lab} done ({time.time() - T0:.0f} s)", flush=True)
    # exact-seed port check: seed 5, original order SFARI, SynGO, post-only, GENCC
    rng5 = np.random.default_rng(5)
    for lab, fn, sign in PB_CONTRASTS:
        t = pbt[lab]; statv = sign * t.stat.values
        bins = pd.qcut(t.baseMean.rank(method="first"), 20, labels=False).values
        for s in ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]:
            inset = np.isin(t.HK.values, list(refs[s]))
            sh, p, rs, _ = run_test_pb(statv, bins, inset, rng5)
            port.append(dict(ranking="animal-level", contrast=lab, set=s, n_in=int(inset.sum()), universe=len(t),
                             ranksum_p=rs, matched_shift=sh, matched_p=p))
    print(f"animal-level seed-5 port done ({time.time() - T0:.0f} s)", flush=True)

    # (b) cell-wise ranking, setting main
    cwt = [cw_table(ci, key) for ci in range(3)]
    rng = np.random.default_rng(SEED)
    for ci, (lab, *_r) in enumerate(CW_CONTRASTS):
        t = cwt[ci]; statv = t.z.to_numpy(float); bins = qbin(t.det.values, 20)
        for s in SETS:
            inset = np.isin(t.HK.values, list(refs[s]))
            sh, p, rs, cap, sd = run_test_cw(statv, bins, inset, rng)
            rows.append(dict(ranking="cell-wise (nucleus-level Wilcoxon z, main setting)", contrast=lab, set=s,
                             n_in=int(inset.sum()), n_universe=len(t), ranksum_p=rs, matched_shift=sh, matched_p=p,
                             draws=DRAWS, seed=SEED, mc_se_shift=sd / np.sqrt(DRAWS), capped_bins=cap))
        # exact-seed port check: rng([20260929, 1, ci, k]) for SFARI (k=0) and GENCC (k=3)
        for s in ["SFARI", "GENCC"]:
            k = CW_CLASSES.index(s)
            inset = np.isin(t.HK.values, list(refs[s]))
            sh, p, rs, cap, _ = run_test_cw(statv, bins, inset, np.random.default_rng([20260929, 1, ci, k]))
            port.append(dict(ranking="cell-wise", contrast=lab, set=s, n_in=int(inset.sum()), universe=len(t),
                             ranksum_p=rs, matched_shift=sh, matched_p=p))
        print(f"cell-wise {lab} done ({time.time() - T0:.0f} s)", flush=True)

    res = pd.DataFrame(rows)
    port = pd.DataFrame(port)

    # ---------------------------------------------------------------- reproduction control
    refA = pd.read_csv(use(REF_A), sep="\t").query("mode == 'strict_keepU'")
    refC = pd.read_csv(use(REF_CW), sep="\t")
    rep = []
    for _, r in res[res.set.isin(["GENCC", "SFARI"])].iterrows():
        if r.ranking.startswith("animal"):
            ref = refA[(refA.contrast == r.contrast) & (refA.set == r.set)].iloc[0]
            ref_n, ref_u, ref_rs, ref_sh, ref_p = ref.n_in, ref.universe, ref.ranksum_p, ref.matched_shift, ref.matched_p
            src = "class_tests_A_matched_draws20000.tsv (strict_keepU; seed 5)"
        else:
            ref = refC[(refC.contrast == r.contrast) & (refC.set == r.set)].iloc[0]
            ref_n, ref_u, ref_rs, ref_sh, ref_p = ref.n_in, ref.universe, ref.ranksum_p_two_sided, ref.matched_shift, ref.matched_p_one_sided
            src = "G2_class_tests_main_summary.tsv (seed [20260929,1,contrast,class])"
        se_p = np.sqrt(ref_p * (1 - ref_p) / DRAWS)
        # MC SE of the difference of two independent estimates: sqrt(2) x single-run SE
        z_sh = (r.matched_shift - ref_sh) / (np.sqrt(2) * r.mc_se_shift)
        z_p = (r.matched_p - ref_p) / (np.sqrt(2) * max(se_p, 1 / DRAWS))
        rep.append(dict(ranking=r.ranking, contrast=r.contrast, set=r.set, n_in=r.n_in, n_in_saved=int(ref_n),
                        n_universe=r.n_universe, n_universe_saved=int(ref_u), ranksum_p=r.ranksum_p, ranksum_p_saved=ref_rs,
                        matched_shift=r.matched_shift, matched_shift_saved=ref_sh, mc_se_shift=r.mc_se_shift, z_shift=z_sh,
                        matched_p=r.matched_p, matched_p_saved=ref_p, mc_se_p=se_p, z_p=z_p, saved_source=src))
    rep = pd.DataFrame(rep)
    exact_n = bool((rep.n_in == rep.n_in_saved).all() and (rep.n_universe == rep.n_universe_saved).all())
    exact_rs = bool(np.allclose(rep.ranksum_p, rep.ranksum_p_saved, rtol=1e-12, atol=0))
    within_mc = bool((rep.z_shift.abs() < 4).all() and (rep.z_p.abs() < 4).all())
    # exact-seed port against the saved values
    pe = []
    for _, r in port.iterrows():
        if r.ranking == "animal-level":
            ref = refA[(refA.contrast == r.contrast) & (refA.set == r.set)].iloc[0]
            pe.append(abs(r.matched_shift - ref.matched_shift) < 1e-12 and abs(r.matched_p - ref.matched_p) < 1e-12 and r.n_in == ref.n_in)
        else:
            ref = refC[(refC.contrast == r.contrast) & (refC.set == r.set)].iloc[0]
            pe.append(abs(r.matched_shift - ref.matched_shift) < 1e-12 and abs(r.matched_p - ref.matched_p_one_sided) < 1e-12 and r.n_in == ref.n_in)
    port["equals_saved_1e-12"] = pe
    exact_port = bool(all(pe))
    rep.to_csv(f"{OUT}/reproduction.tsv", sep="\t", index=False)
    port.to_csv(f"{OUT}/reproduction_exact_seed_port.tsv", sep="\t", index=False)
    print(f"reproduction: n exact {exact_n}; rank-sum p exact {exact_rs}; matched within MC error (|z|<4) {within_mc}; "
          f"exact-seed port equals saved values to 1e-12 {exact_port} ({sum(pe)}/{len(pe)})", flush=True)
    if not (exact_n and exact_rs and within_mc and exact_port):
        print(rep.to_string()); print(port.to_string())
        raise SystemExit("REPRODUCTION FAILED: results not written (see reproduction.tsv)")

    cols = ["ranking", "contrast", "set", "n_in", "n_universe", "ranksum_p", "matched_shift", "matched_p", "draws", "seed"]
    res[cols + ["mc_se_shift", "capped_bins"]].to_csv(f"{OUT}/sysndd_class_tests.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- overlap
    ov = []
    for uname, genes in [("animal-level universe (EXPR5)", pbt["mdx23_vs_mdx52 (DP140 step)"]),
                         ("cell-wise universe (EXPR5 in cell-wise table)", cwt[0])]:
        hk = genes.HK.values
        mem = {s: set(genes.gene[np.isin(hk, list(refs[s]))]) for s in ["SysNDD_def", "GENCC", "G2P_DD"]}
        S, G, D = mem["SysNDD_def"], mem["GENCC"], mem["G2P_DD"]
        jac = lambda a, b: len(a & b) / len(a | b)
        ov.append(dict(universe=uname, n_universe=len(genes), n_mapped_strict=int((hk != "").sum()),
                       n_SysNDD=len(S), n_GENCC=len(G), n_G2P_DD=len(D),
                       SysNDD_and_GENCC=len(S & G), SysNDD_and_G2P_DD=len(S & D), GENCC_and_G2P_DD=len(G & D),
                       all_three=len(S & G & D), Jaccard_SysNDD_GENCC=jac(S, G), Jaccard_SysNDD_G2P_DD=jac(S, D),
                       Jaccard_GENCC_G2P_DD=jac(G, D), SysNDD_only=len(S - G - D), SysNDD_not_GENCC=len(S - G)))
    ov = pd.DataFrame(ov)
    g125 = pd.read_excel(use(SD6), sheet_name="125 genes")
    assert len(g125) == 125 and g125.Gene.is_unique
    g = pd.DataFrame({"Gene": g125.Gene})
    g["strict_human_hgnc"] = g.Gene.map(key).fillna("")
    for s in ["SysNDD_def", "GENCC", "G2P_DD"]:
        g[s] = g.strict_human_hgnc.isin(refs[s])
    g["in_animal_universe"] = g.Gene.isin(EXPR5)
    g.to_csv(f"{OUT}/overlap_125_genes.tsv", sep="\t", index=False)
    sub = dict(universe="125 cell-wise genes (Supplementary Data 6)", n_universe=125, n_mapped_strict=int((g.strict_human_hgnc != "").sum()),
               n_SysNDD=int(g.SysNDD_def.sum()), n_GENCC=int(g.GENCC.sum()), n_G2P_DD=int(g.G2P_DD.sum()),
               SysNDD_and_GENCC=int((g.SysNDD_def & g.GENCC).sum()), SysNDD_and_G2P_DD=int((g.SysNDD_def & g.G2P_DD).sum()),
               GENCC_and_G2P_DD=int((g.GENCC & g.G2P_DD).sum()), all_three=int((g.SysNDD_def & g.GENCC & g.G2P_DD).sum()),
               Jaccard_SysNDD_GENCC=(g.SysNDD_def & g.GENCC).sum() / (g.SysNDD_def | g.GENCC).sum(),
               Jaccard_SysNDD_G2P_DD=(g.SysNDD_def & g.G2P_DD).sum() / (g.SysNDD_def | g.G2P_DD).sum(),
               Jaccard_GENCC_G2P_DD=(g.GENCC & g.G2P_DD).sum() / (g.GENCC | g.G2P_DD).sum(),
               SysNDD_only=int((g.SysNDD_def & ~g.GENCC & ~g.G2P_DD).sum()), SysNDD_not_GENCC=int((g.SysNDD_def & ~g.GENCC).sum()),
               members_SysNDD=";".join(g.Gene[g.SysNDD_def]), members_GENCC=";".join(g.Gene[g.GENCC]),
               members_G2P_DD=";".join(g.Gene[g.G2P_DD]))
    ov = pd.concat([ov, pd.DataFrame([sub])], ignore_index=True)
    ov.to_csv(f"{OUT}/overlap.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- run log
    sha = {}
    for p in sorted(set(INPUTS)):
        with open(p, "rb") as fh:
            sha[os.path.relpath(p, ROOT)] = hashlib.file_digest(fh, "sha256").hexdigest()
    with open(__file__, "rb") as fh:
        script_sha = hashlib.file_digest(fh, "sha256").hexdigest()
    elapsed = time.time() - T0
    with open(f"{OUT}/run_log.txt", "w") as fh:
        fh.write(f"script: {os.path.relpath(__file__, ROOT)} sha256 {script_sha}\n")
        fh.write(f"run finished: {time.strftime('%Y-%m-%dT%H:%M:%S%z')}  elapsed {elapsed:.1f} s  host {platform.node()}\n")
        fh.write(f"python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}\n")
        fh.write(f"seed {SEED} (one np.random.default_rng per ranking), draws {DRAWS}\n")
        fh.write(f"set sizes (HGNC IDs): " + json.dumps({k: len(refs[k]) for k in ["SysNDD_def", "GENCC", "SFARI", "G2P_DD"]}) + "\n")
        fh.write(f"reproduction: n exact {exact_n}; rank-sum p exact {exact_rs}; matched within MC error (|z|<4) {within_mc}; "
                 f"exact-seed port {sum(pe)}/{len(pe)} equal to 1e-12\n")
        fh.write("input sha256:\n")
        for k, v in sha.items():
            fh.write(f"  {v}  {k}\n")
    pd.set_option("display.width", 250)
    print(res[cols].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(rep[["ranking", "contrast", "set", "matched_shift", "matched_shift_saved", "matched_p", "matched_p_saved", "z_shift", "z_p"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(ov.drop(columns=[c for c in ov.columns if c.startswith("members_")]).to_string(index=False))
    print(f"done in {elapsed:.0f} s")


if __name__ == "__main__":
    main()
