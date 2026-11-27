#!/usr/bin/env python3
"""G2 (work ticket LD): class-level tests on the cell-wise (nucleus-level Wilcoxon) rankings of PN_L6_Htr2c.

Definition fixed before looking at results (task text of ticket LD, 2026-09-29):
  universe   genes of the animal-level class-test universe (PB mdx23_vs_mdx52 baseMean >= 5, 7,687 genes;
             analysis_02_class_tests.py EXPR5) that are in the cell-wise table; mapping mode strict_keepU
             (MGI strict 1:1, unmapped genes kept as non-members)
  statistic  z = sign * Phi^-1(1 - p/2) of the Wilcoxon p (norm.isf(p/2)); sign positive = lower in the
             mutant of interest (Dp140-loss step: lower in mdx52; Dp427-only step: lower in mdx23;
             mdx52 vs WT: lower in mdx52), the same orientation as the animal-level CONTRASTS signs
  classes    SFARI (score 1+2), SynGO, SynGO post-only, GenCC NDD, G2P DD (analysis_01_reference_sets)
  null       gene-label permutation, 20,000 draws, members replaced by random non-members drawn within
             20 quantile bins of the cell-wise detection rate ((pct.1 + pct.2) / 2 of that contrast)
  metric     matched shift = mean statistic of the class - mean of the matched null means;
             one-sided empirical p in the direction of the shift, (#null beyond obs + 1) / (N + 1)
             (the rule of analysis_02 section A); BH across the 5 classes within contrast x setting.
Sensitivities: (a) match on PB baseMean (20 bins); (b) detection x baseMean 5 x 5 grid; (c) 10 and 40
detection bins; (d) universe restricted to max(pct.1, pct.2) >= 0.1; (e) statistic = oriented avg_log2FC;
(f) the other four ortholog modes of the animal-level version (uppercase, strict, class, class_keepU).

Before the cell-wise runs, the animal-level check:
  R1 exact port of analysis_02 section A (seed 5, one generator, contrasts and classes in the original
     order, original per-draw sampler, 20,000 draws) on the PB DESeq2 Wald statistic; must equal
     results/class_tests_A_matched_draws20000.tsv (strict_keepU) to 1e-12, else the script stops.
  R2 the sampler used for the cell-wise runs (vectorized, matched_null_means of analysis_02 section C)
     on the same PB input and baseMean bins, 5 classes; agreement with R1 within Monte Carlo error.
Seeds: R1 seed 5 (original); all other runs np.random.default_rng([20260929, setting, contrast, class]).
Outputs (this folder): G2_reproduction_pb.tsv, G2_class_tests_all.tsv, G2_class_tests_main_summary.tsv.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, time, platform
import numpy as np, pandas as pd, scipy
from scipy import stats

ROOT = (os.environ["DMD_ROOT"])
ORTHO_DIR = DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology")  # imports of the retargeted copies
ORTHO_RES = DR.mirror("2026-09-24_mgi_strict_orthology/results")
sys.path.insert(0, ORTHO_DIR)
from analysis_01_reference_sets import gene_key, mode_refs          # noqa: E402
from analysis_02_class_tests import matched_diffs, matched_null_means, bh_adjust   # noqa: E402

OUT = DR.out("2026-09-29_cellwise_primary/results/LD")
PB = DR.mirror("2026-06-12_server_analysis/results")
CW = DR.mirror("2026-09-29_cellwise_primary/results/server")
SEED = 20260929
DRAWS = 20000
CLASSES = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]
# (label, cell-wise file, orientation on avg_log2FC, PB file, PB sign on stat)
CONTRASTS = [
    ("Dp140-loss step (mdx23 vs mdx52)", "cw_full_mdx23_vs_mdx52.csv", +1, "01_DESeq2_PB_mdx23_vs_mdx52.csv", +1),
    ("Dp427-only step (mdx23 vs WT)", "cw_full_mdx23_vs_WT.csv", -1, "01_DESeq2_PB_mdx23_vs_WT.csv", -1),
    ("mdx52 vs WT", "cw_full_mdx52_vs_WT.csv", -1, "01_DESeq2_PB_mdx52_vs_WT.csv", -1),
]
EXPR5 = set(pd.read_csv(f"{PB}/01_DESeq2_PB_mdx23_vs_mdx52.csv").query("baseMean >= 5").gene)
_spec = {}


def spec(mode):
    if mode not in _spec:
        key, keepU = gene_key(mode)
        _spec[mode] = (key, keepU, mode_refs(mode))
    return _spec[mode]


def table(ci, mode):
    """Cell-wise table of contrast ci joined to the PB baseMean, restricted to the universe of the mode."""
    lab, cwf, orient, pbf, _ = CONTRASTS[ci]
    key, keepU, _ = spec(mode)
    c = pd.read_csv(f"{CW}/{cwf}").drop_duplicates("gene")
    pb = pd.read_csv(f"{PB}/{pbf}").drop_duplicates("gene")[["gene", "baseMean"]]
    t = c.merge(pb, on="gene", how="inner")
    t = t[t.gene.isin(EXPR5)].copy()
    t["HK"] = t.gene.map(key).fillna("")
    if not keepU:
        t = t[t.HK != ""]
    sgn = orient * np.sign(t.avg_log2FC.values)
    t["z"] = sgn * stats.norm.isf(t.p_val.values / 2)
    t["lfc"] = orient * t.avg_log2FC.values
    t["det"] = (t["pct.1"] + t["pct.2"]) / 2
    t["maxpct"] = np.maximum(t["pct.1"], t["pct.2"])
    assert np.isfinite(t.z).all()
    return t.reset_index(drop=True)


def qbin(x, n):
    return pd.qcut(pd.Series(x).rank(method="first"), n, labels=False).to_numpy(int)


def null_means(stats_, bins, inset, nperm, rng, batch_size=250):
    """matched_null_means of analysis_02 section C (same draws when every bin has more non-members than
    members), except that a bin with k members >= its pool of non-members contributes its whole pool
    (the rule of the original per-draw sampler, min(k, len(pool))); the mean is over the controls drawn.
    Returns (null means, number of capped bins)."""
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


def run_test(statv, bins, inset, rng, draws=DRAWS):
    null, capped = null_means(statv, bins, inset, draws, rng)
    obs = float(statv[inset].mean()); shift = obs - float(null.mean())
    p = ((np.sum(null >= obs) + 1) if shift > 0 else (np.sum(null <= obs) + 1)) / (draws + 1)
    u = stats.mannwhitneyu(statv[inset], statv[~inset], alternative="two-sided")
    return obs, float(statv[~inset].mean()), shift, float(p), float(u.pvalue), capped


# ---------------------------------------------------------------- R1 / R2: animal-level reproduction
def reproduction():
    key, keepU, refs = spec("strict_keepU")
    REFS4 = ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]
    pbc = [("mdx23_vs_WT (DP427 loss)", "01_DESeq2_PB_mdx23_vs_WT.csv", -1),
           ("mdx52_vs_WT (DP427+DP140 loss)", "01_DESeq2_PB_mdx52_vs_WT.csv", -1),
           ("mdx23_vs_mdx52 (DP140 step)", "01_DESeq2_PB_mdx23_vs_mdx52.csv", +1)]

    def pbtab(fn):
        t = pd.read_csv(f"{PB}/{fn}").drop_duplicates("gene")
        t["HK"] = t.gene.map(key).fillna("")
        return t[t.gene.isin(EXPR5)].reset_index(drop=True)

    rng = np.random.default_rng(5); rows = []
    for lab, fn, s in pbc:                                            # R1: exact port, original order
        t = pbtab(fn); statv = s * t.stat.values
        bins = pd.qcut(t.baseMean.rank(method="first"), 20, labels=False).values
        for r in REFS4:
            inset = np.isin(t.HK.values, list(refs[r]))
            d = matched_diffs(statv, bins, inset, DRAWS, rng)
            pm = (np.sum(d <= 0) + 1) / (DRAWS + 1) if d.mean() > 0 else (np.sum(d >= 0) + 1) / (DRAWS + 1)
            rows.append(dict(run="R1_exact_port_seed5", contrast=lab, set=r, n_in=int(inset.sum()), universe=len(t),
                             matched_shift=d.mean(), matched_p=pm))
    R1 = pd.DataFrame(rows)
    ref = pd.read_csv(f"{ORTHO_RES}/class_tests_A_matched_draws20000.tsv", sep="\t").query("mode == 'strict_keepU'")
    m = R1.merge(ref, on=["contrast", "set"], suffixes=("", "_ref"))
    assert len(m) == 12 and (m.n_in == m.n_in_ref).all()
    assert np.allclose(m.matched_p, m.matched_p_ref, atol=1e-12) and np.allclose(m.matched_shift, m.matched_shift_ref, atol=1e-12), "R1 differs"
    R1["existing_matched_shift"] = m.matched_shift_ref.values; R1["existing_matched_p"] = m.matched_p_ref.values
    print("R1: exact port reproduces class_tests_A_matched_draws20000.tsv (strict_keepU) to 1e-12")
    rows = []
    for ci, (lab, fn, s) in enumerate(pbc):                          # R2: the sampler of the cell-wise runs
        t = pbtab(fn); statv = s * t.stat.values; bins = qbin(t.baseMean.values, 20)
        for k, r in enumerate(CLASSES):
            inset = np.isin(t.HK.values, list(refs[r]))
            rng = np.random.default_rng([SEED, 0, ci, k])
            obs, out, sh, p, rs, cap = run_test(statv, bins, inset, rng)
            rows.append(dict(run="R2_vectorized_sampler_PB_input", contrast=lab, set=r, n_in=int(inset.sum()),
                             universe=len(t), matched_shift=sh, matched_p=p))
            # the capped sampler equals matched_null_means of analysis_02 when no bin is capped
            if cap == 0 and ci == 0 and k == 0:
                a = matched_null_means(statv, bins, inset, 500, np.random.default_rng(1))
                b_, _ = null_means(statv, bins, inset, 500, np.random.default_rng(1))
                assert np.allclose(a, b_), "sampler differs from matched_null_means"
    R2 = pd.DataFrame(rows)
    return pd.concat([R1, R2], ignore_index=True)


# ---------------------------------------------------------------- cell-wise settings
SETTINGS = [  # (id, description, mode, statistic, matching, universe filter)
    ("main", "z; detection 20 bins; universe EXPR5 in cw; strict_keepU", "strict_keepU", "z", ("det", 20), None),
    ("a_baseMean20", "match on PB baseMean, 20 bins", "strict_keepU", "z", ("bm", 20), None),
    ("b_det5xbm5", "match on detection x baseMean, 5 x 5 grid", "strict_keepU", "z", ("grid", 5), None),
    ("c_det10", "detection 10 bins", "strict_keepU", "z", ("det", 10), None),
    ("c_det40", "detection 40 bins", "strict_keepU", "z", ("det", 40), None),
    ("d_pct0.1", "universe max(pct.1, pct.2) >= 0.1; detection 20 bins", "strict_keepU", "z", ("det", 20), 0.1),
    ("e_log2FC", "statistic oriented avg_log2FC; detection 20 bins", "strict_keepU", "lfc", ("det", 20), None),
    ("f_uppercase", "ortholog mode uppercase", "uppercase", "z", ("det", 20), None),
    ("f_strict", "ortholog mode strict (unmapped genes leave the universe)", "strict", "z", ("det", 20), None),
    ("f_class", "ortholog mode class (unmapped genes leave the universe)", "class", "z", ("det", 20), None),
    ("f_class_keepU", "ortholog mode class_keepU", "class_keepU", "z", ("det", 20), None),
]


def main():
    print(f"python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}")
    t0 = time.time()
    rep = reproduction(); rep.to_csv(f"{OUT}/G2_reproduction_pb.tsv", sep="\t", index=False)
    print(rep.to_string(index=False, float_format=lambda v: f"{v:.5g}"))
    rows = []
    # retargeted (audit stage-2 core review F09): --settings main (run_local.py, sensitivity variants r05, r15, noreinst)
    # runs the listed settings only; each keeps its index si in SETTINGS, so its seeds and draws are those of the full run
    sel = set(sys.argv[sys.argv.index("--settings") + 1].split(",")) if "--settings" in sys.argv else None
    if sel is not None:
        assert sel and sel <= {x[0] for x in SETTINGS}, f"unknown setting in --settings {sorted(sel)}"
        print(f"[retarget] settings run: {sorted(sel)} (others not run)")
    for si, (sid, desc, mode, stat, (mt, nb), pfilt) in enumerate(SETTINGS, start=1):
        if sel is not None and sid not in sel:
            continue
        refs = spec(mode)[2]
        for ci in range(3):
            t = table(ci, mode)
            if pfilt is not None:
                t = t[t.maxpct >= pfilt].reset_index(drop=True)
            statv = t[stat].to_numpy(float)
            if mt == "det":
                bins = qbin(t.det.values, nb)
            elif mt == "bm":
                bins = qbin(t.baseMean.values, nb)
            else:
                bins = qbin(t.det.values, nb) * nb + qbin(t.baseMean.values, nb)
            for k, r in enumerate(CLASSES):
                inset = np.isin(t.HK.values, list(refs[r]))
                rng = np.random.default_rng([SEED, si, ci, k])
                obs, out, sh, p, rs, cap = run_test(statv, bins, inset, rng)
                rows.append(dict(setting=sid, description=desc, mode=mode, statistic=stat, matching=f"{mt}{nb}",
                                 contrast=CONTRASTS[ci][0], set=r, universe=len(t), n_in=int(inset.sum()),
                                 mean_stat_in=obs, mean_stat_out=out, matched_shift=sh, matched_p_one_sided=p,
                                 ranksum_p_two_sided=rs, capped_bins=cap, draws=DRAWS, seed=f"[{SEED},{si},{ci},{k}]"))
        print(f"{sid} done ({time.time() - t0:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    df["BH_q_5classes"] = np.nan
    for _, idx in df.groupby(["setting", "contrast"]).groups.items():
        df.loc[idx, "BH_q_5classes"] = bh_adjust(df.loc[idx, "matched_p_one_sided"])
    df.to_csv(f"{OUT}/G2_class_tests_all.tsv", sep="\t", index=False)
    main_ = df[df.setting == "main"][["contrast", "set", "universe", "n_in", "matched_shift", "matched_p_one_sided", "BH_q_5classes", "ranksum_p_two_sided"]]
    main_.to_csv(f"{OUT}/G2_class_tests_main_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(df[["setting", "contrast", "set", "universe", "n_in", "matched_shift", "matched_p_one_sided", "BH_q_5classes"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
