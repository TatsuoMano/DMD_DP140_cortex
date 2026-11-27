#!/usr/bin/env python3
"""Class-level tests on the per-animal pseudo-bulk rankings, under each mouse-to-human mapping.

Three procedures, each a line-for-line port of the script that produced the manuscript number, with
only the gene key and the universe changed per mapping mode (analysis_01_reference_sets.MODES):

  A. rank-sum p and expression-matched shift/p (20 baseMean bins, 1,000 draws, seed 5) on the three
     contrasts, for SFARI, SynGO, postsynaptic-only SynGO and GENCC.
     Source: 2026-09-03_full_reaudit/J_pseudobulk_primary/analysis_ranked_control_contrasts.py
  B. pre-ranked weighted GSEA (5,000 gene-label permutations) and a 2,000-draw matched p, seed 11,
     on the DP140-loss step for SFARI, SynGO, post-only, pre-only, GENCC and G2P DD (the DDG2P
     matched p of the manuscript comes from here).
     Source: J_pseudobulk_primary/analysis_pseudobulk_primary.py, section 3
  C. the 10,000-draw sweep at 5, 10 and 20 bins (two-sided p, seeds 20261000 + bins) with
     Benjamini-Hochberg across the four sets within each bin specification.
     Source: 2026-09-03_full_reaudit/audit_pb/scripts/analysis_audit_pb.py, rank_tests()

The uppercase mode must reproduce the manuscript exactly; the script stops if it does not.
Outputs: results/class_tests_A_matched.tsv, results/class_tests_B_gsea.tsv,
results/class_tests_C_bin_sweep.tsv, results/stats_class_tests.tsv (long format for the comparison).

Number of matched draws (author decision 2026-09-24: 1,000 -> 20,000 to reduce Monte Carlo error):
  --draws N    draws of the seed-5 matched test of section A (default 1,000, the manuscript specification)
  --draws-b N  draws of the section-B matched p (default 2,000, the manuscript's DDG2P specification)
With the defaults the outputs above are written and reproduce the manuscript. With any other value the
outputs carry a suffix (_draws20000 for --draws 20000 --draws-b 20000) so that the default outputs are
kept, and only the draw-dependent statistics are recomputed:
  A  same seed (5) and the same sampler and draw order, N draws per class x contrast.
  B  the 2,000-draw matched p is still drawn from the shared seed-11 stream, so that the GSEA
     permutations, NES and GSEA p stay identical to the manuscript; the N-draw matched p is drawn from a
     second generator, np.random.default_rng(11), consumed only by the matched draws (sets in the order
     SFARI, SynGO, post-only, pre-only, GENCC, G2P DD). Columns matched{N}_shift, matched{N}_p.
  C  the bin sweep has its own draw count (10,000) and seeds and does not depend on --draws; it is not
     recomputed and not rewritten.
  results/class_tests_A_matched_draws{N}.tsv, results/class_tests_B_gsea_draws{N}.tsv,
  results/stats_class_tests_draws{N}.tsv (draw-dependent statistics only, labelled "[N draws]").

Number of sweep draws (2026-09-24: the strict 20-bin SFARI BH q was undecided at 10,000 draws):
  --sweep-draws N  draws of the section-C bin sweep (default 10,000). With another value and the default
     --draws/--draws-b, only section C is run, with the same seeds (20261000 + bins) and the same sampler
     (matched_null_means, batches of 250, sets in the order SFARI, SynGO, post-only, GENCC):
     results/class_tests_C_bin_sweep_sweep{N}.tsv (adds the Monte Carlo SE of p and of the BH q) and
     results/stats_class_tests_sweep{N}.tsv (labelled "[N draws]").
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, platform, argparse, time
import numpy as np, pandas as pd, scipy
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from analysis_01_reference_sets import MODES, SENS_MODES, gene_key, mode_refs

ROOT = (os.environ["DMD_ROOT"])
R = DR.mirror("2026-06-12_server_analysis/results")
RESULTS = DR.out("2026-09-24_mgi_strict_orthology/results")
CONTRASTS = [("mdx23_vs_WT (DP427 loss)", "01_DESeq2_PB_mdx23_vs_WT.csv", -1),
             ("mdx52_vs_WT (DP427+DP140 loss)", "01_DESeq2_PB_mdx52_vs_WT.csv", -1),
             ("mdx23_vs_mdx52 (DP140 step)", "01_DESeq2_PB_mdx23_vs_mdx52.csv", +1)]
EXPR5 = set(pd.read_csv(f"{R}/01_DESeq2_PB_mdx23_vs_mdx52.csv").query("baseMean >= 5").gene)


def spec_for(mode):
    """(gene key, keep unmapped genes in the universe, gene sets) of a mapping mode."""
    key, keepU = gene_key(mode)
    return key, keepU, mode_refs(mode)


def ranked_table(fn, spec):
    """DESeq2 table restricted to the universe of the mode, in file order, with key column HK."""
    key, keepU, _ = spec
    t = pd.read_csv(f"{R}/{fn}").drop_duplicates("gene")
    t["HK"] = t.gene.map(key).fillna("")
    t = t[t.gene.isin(EXPR5)]
    if not keepU:
        t = t[t.HK != ""]
    return t.reset_index(drop=True)


# ------------------------------------------------------------------ A. seed-5 matched tests
def matched_diffs(statv, bins, inset, draws, rng):
    """Per draw: mean statistic of the members minus that of a bin-matched random non-member set.
    The pool of each bin is computed once; the random-number consumption is that of the original loop
    (one rng.choice per occupied bin per draw, bins in ascending order), so the default reproduces it."""
    bl = [(np.where((bins == b) & ~inset)[0], int(((bins == b) & inset).sum())) for b in np.unique(bins[inset])]
    s_in = statv[inset].mean(); diffs = np.empty(draws)
    for i in range(draws):
        ctrl = np.zeros(len(statv), bool)
        for pool, k in bl:
            ctrl[rng.choice(pool, min(k, len(pool)), replace=False)] = True
        diffs[i] = s_in - statv[ctrl].mean()
    return diffs


def section_A(mode, spec=None, draws=1000):
    spec = spec or spec_for(mode); refs = spec[2]
    REFS = {"SFARI": refs["SFARI"], "SynGO": refs["SynGO"], "SynGO_post_only": refs["SynGO_post_only"], "GENCC": refs["GENCC"]}
    rng = np.random.default_rng(5); rows = []
    for label, fn, sign in CONTRASTS:
        t = ranked_table(fn, spec)
        statv = sign * t.stat.values
        bins = pd.qcut(t.baseMean.rank(method="first"), 20, labels=False).values; sym = t.HK.values
        for rname, ref in REFS.items():
            inset = np.isin(sym, list(ref))
            u = stats.mannwhitneyu(statv[inset], statv[~inset])
            diffs = matched_diffs(statv, bins, inset, draws, rng); pm = (np.sum(diffs <= 0) + 1) / (len(diffs) + 1) if diffs.mean() > 0 else (np.sum(diffs >= 0) + 1) / (len(diffs) + 1)
            rows.append(dict(mode=mode, contrast=label, set=rname, universe=len(sym), n_in=int(inset.sum()),
                             mean_stat_in=statv[inset].mean(), mean_stat_out=statv[~inset].mean(),
                             ranksum_p=u.pvalue, matched_shift=diffs.mean(), matched_p=pm))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ B. seed-11 GSEA and matched
def gsea_es(inset, weights, p_exp=1.0):
    w = np.abs(weights) ** p_exp; w_in = w * inset
    nh = w_in.sum(); nm = (~inset).sum()
    hit = np.cumsum(w_in) / nh if nh > 0 else np.zeros_like(w); miss = np.cumsum(~inset) / nm
    d = hit - miss; return d[np.argmax(np.abs(d))]


def section_B(mode, spec=None, draws_b=2000):
    spec = spec or spec_for(mode); refs = spec[2]
    REFS = {k: refs[k] for k in ["SFARI", "SynGO", "SynGO_post_only", "SynGO_pre_only", "GENCC", "G2P_DD"]}
    pb = ranked_table("01_DESeq2_PB_mdx23_vs_mdx52.csv", spec)
    pb["padj"] = pd.to_numeric(pb.padj, errors="coerce")
    pb = pb.sort_values("stat", ascending=False).reset_index(drop=True)
    statv = pb.stat.values; sym = pb.HK.values
    rng = np.random.default_rng(11); rows = []
    rng_m = np.random.default_rng(11) if draws_b != 2000 else None   # matched draws only (see docstring)
    for name, members in REFS.items():
        inset = np.isin(sym, list(members)); n_in = int(inset.sum())
        u = stats.mannwhitneyu(statv[inset], statv[~inset], alternative="two-sided")
        auc = u.statistic / (n_in * (~inset).sum())
        es = gsea_es(inset, statv)
        null = np.empty(5000)
        for i in range(5000):
            perm = np.zeros(len(sym), bool); perm[rng.choice(len(sym), n_in, replace=False)] = True
            null[i] = gsea_es(perm, statv)
        same = null[np.sign(null) == np.sign(es)]
        pperm = (np.sum(np.abs(same) >= abs(es)) + 1) / (len(same) + 1)
        nes = es / np.mean(np.abs(same))
        bins = pd.qcut(pb.baseMean.rank(method="first"), 20, labels=False).values
        diffs = []
        for _ in range(2000):
            ctrl = np.zeros(len(sym), bool)
            for b in np.unique(bins[inset]):
                pool = np.where((bins == b) & ~inset)[0]; k = int(((bins == b) & inset).sum())
                ctrl[rng.choice(pool, min(k, len(pool)), replace=False)] = True
            diffs.append(statv[inset].mean() - statv[ctrl].mean())
        diffs = np.array(diffs)
        pm = (np.sum(diffs <= 0) + 1) / (len(diffs) + 1) if np.mean(diffs) > 0 else (np.sum(diffs >= 0) + 1) / (len(diffs) + 1)
        row = dict(mode=mode, set=name, universe=len(sym), n_in=n_in, ranksum_p=u.pvalue, AUC=auc, GSEA_ES=es,
                   NES=nes, GSEA_perm_p=pperm, matched2000_shift=float(np.mean(diffs)), matched2000_p=float(pm))
        if rng_m is not None:
            dN = matched_diffs(statv, bins, inset, draws_b, rng_m)
            row[f"matched{draws_b}_shift"] = float(dN.mean())
            row[f"matched{draws_b}_p"] = float((np.sum(dN <= 0) + 1) / (draws_b + 1) if dN.mean() > 0 else (np.sum(dN >= 0) + 1) / (draws_b + 1))
        rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ C. 10,000-draw bin sweep
def bh_adjust(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.clip(r, 0, 1); return out


def matched_null_means(stats_, bins, inset, nperm, rng, batch_size=250):
    counts = pd.Series(bins[inset]).value_counts().sort_index()
    pools = {b: stats_[(bins == b) & ~inset] for b in counts.index}
    result = np.empty(nperm); offset = 0
    while offset < nperm:
        size = min(batch_size, nperm - offset); total = np.zeros(size)
        for b, k_raw in counts.items():
            k = int(k_raw); pool = pools[b]
            if k == 0:
                continue
            if k == len(pool):
                total += pool.sum(); continue
            chosen = np.argpartition(rng.random((size, len(pool))), kth=k - 1, axis=1)[:, :k]
            total += pool[chosen].sum(axis=1)
        result[offset: offset + size] = total / inset.sum(); offset += size
    return result


def bh_q_se(p, n_draws):
    """Monte Carlo SE of each Benjamini-Hochberg q: q_i = min over j with rank_j >= rank_i of p_j*m/rank_j,
    so its SE is (m/rank_j) * sqrt(p_j(1-p_j)/N) for the j that attains the minimum (delta method)."""
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); rk = np.empty(m, int); rk[o] = np.arange(1, m + 1)
    out = np.empty(m)
    for i in range(m):
        cand = [j for j in range(m) if rk[j] >= rk[i]]
        j = min(cand, key=lambda j: (p[j] * m / rk[j], rk[j]))
        out[i] = m / rk[j] * np.sqrt(p[j] * (1 - p[j]) / n_draws)
    return out


def section_C(mode, spec=None, sweep_draws=10000):
    spec = spec or spec_for(mode); refs = spec[2]
    REFS = {"SFARI": refs["SFARI"], "SynGO": refs["SynGO"], "SynGO_post_only": refs["SynGO_post_only"], "GENCC": refs["GENCC"]}
    rank = ranked_table("01_DESeq2_PB_mdx23_vs_mdx52.csv", spec)
    rank = rank[np.isfinite(rank.stat)].sort_values("stat", ascending=False).reset_index(drop=True)
    sym = rank.HK.to_numpy(); st = rank.stat.to_numpy(float); rows = []
    for n_bins in [5, 10, 20]:
        bins = pd.qcut(rank.baseMean.rank(method="first"), n_bins, labels=False).to_numpy(dtype=int)
        rng = np.random.default_rng(20261000 + n_bins)
        for name, genes in REFS.items():
            inset = np.isin(sym, list(genes))
            matched = matched_null_means(st, bins, inset, sweep_draws, rng)
            obs = float(st[inset].mean()); center = float(np.median(matched))
            p_two = (np.sum(np.abs(matched - center) >= abs(obs - center)) + 1) / (sweep_draws + 1)
            rows.append(dict(mode=mode, bins=n_bins, set=name, n_in=int(inset.sum()), matched_diff=obs - matched.mean(), p_two_sided=p_two))
    df = pd.DataFrame(rows)
    df["BH_q_within_bins"] = np.nan
    for _, idx in df.groupby("bins").groups.items():
        df.loc[idx, "BH_q_within_bins"] = bh_adjust(df.loc[idx, "p_two_sided"])
    if sweep_draws != 10000:   # extra columns only off the default, so the default output is unchanged
        df["draws"] = sweep_draws
        df["mc_se_p"] = np.sqrt(df.p_two_sided * (1 - df.p_two_sided) / sweep_draws)
        df["mc_se_q"] = np.nan
        for _, idx in df.groupby("bins").groups.items():
            df.loc[idx, "mc_se_q"] = bh_q_se(df.loc[idx, "p_two_sided"], sweep_draws)
    return df


# ------------------------------------------------------------------ manuscript values
LOC_104 = "manuscript.md L104"; LOC_218 = "manuscript.md L218"; LOC_4A = "Figure 4A legend (L405)"
MS = {  # (analysis, statistic): (manuscript value as printed, location)
    ("class DP140 step", "SFARI n expressed"): ("664", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "SynGO n expressed"): ("1,260", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "SynGO post-only n expressed"): ("480", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "GENCC n expressed"): ("949", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "universe"): ("7,687", f"{LOC_104}; {LOC_218}"),
    ("class DP140 step", "SFARI rank-sum p"): ("3e-15", LOC_104),
    ("class DP140 step", "SynGO rank-sum p"): ("5e-11", LOC_104),
    ("class DP140 step", "SynGO post-only rank-sum p"): ("6e-09", LOC_104),
    ("class DP140 step", "SFARI GSEA NES"): ("1.80", LOC_104),
    ("class DP140 step", "SynGO GSEA NES"): ("1.67", LOC_104),
    ("class DP140 step", "SynGO post-only GSEA NES"): ("1.87", LOC_104),
    ("class DP140 step", "SynGO post-only matched shift"): ("0.14", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "SynGO post-only matched p"): ("0.002", f"L42 Abstract; {LOC_104}; L150; L154; {LOC_4A}"),
    ("class DP140 step", "SynGO matched shift"): ("0.07", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "SynGO matched p"): ("0.004", f"{LOC_104}; L150; {LOC_4A}"),
    ("class DP140 step", "SFARI matched shift"): ("0.08", f"{LOC_104}; {LOC_4A}"),
    ("class DP140 step", "SFARI matched p"): ("0.011", f"L42 Abstract; {LOC_104}; L150; {LOC_4A}"),
    ("class DP140 step", "GENCC matched shift"): ("0.00", LOC_4A),
    ("class DP140 step", "GENCC matched p"): ("0.44", LOC_104),
    ("class DP140 step", "DDG2P matched p (2,000 draws, seed 11)"): ("0.36", LOC_104),
    ("class DP427 only (mdx23 vs WT)", "matched p range (SFARI, SynGO, post-only)"): ("0.10-0.32", f"L42 Abstract; {LOC_104}; {LOC_4A}"),
    ("class mdx52 vs WT", "matched p range (SFARI, SynGO, post-only)"): ("0.001-0.013", LOC_104),
    ("class DP427 only (mdx23 vs WT)", "GENCC matched p"): ("n.s. (legend: 'no class reaches significance')", LOC_4A),
    ("bin sweep (10,000 draws)", "SFARI p at 5 bins"): ("0.0007", f"{LOC_104}; {LOC_218}"),
    ("bin sweep (10,000 draws)", "SFARI p at 10 bins"): ("0.011", f"{LOC_104}; {LOC_218}"),
    ("bin sweep (10,000 draws)", "SFARI p at 20 bins"): ("0.031", f"{LOC_104}; {LOC_218}"),
    ("bin sweep (10,000 draws)", "SFARI BH q at 5 bins"): ("0.0009", LOC_218),
    ("bin sweep (10,000 draws)", "SFARI BH q at 10 bins"): ("0.015", LOC_218),
    ("bin sweep (10,000 draws)", "SFARI BH q at 20 bins"): ("0.041", LOC_218),
}
LAB = {"SFARI": "SFARI", "SynGO": "SynGO", "SynGO_post_only": "SynGO post-only", "SynGO_pre_only": "SynGO pre-only",
       "GENCC": "GENCC", "G2P_DD": "DDG2P"}


def fmt_p(p):
    if p < 1e-3:
        return f"{p:.1e}"
    return f"{p:.4f}"


def long_stats(A, B, C):
    out = []
    for mode in A["mode"].unique():
        a = A[A["mode"] == mode]; b = B[B["mode"] == mode]; c = C[C["mode"] == mode]
        d = a[a.contrast.str.startswith("mdx23_vs_mdx52")].set_index("set")
        add = lambda an, st, v: out.append(dict(analysis=an, statistic=st, mode=mode, value=v))
        add("class DP140 step", "universe", str(int(d.universe.iloc[0])))
        for s in ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]:
            add("class DP140 step", f"{LAB[s]} n expressed", str(int(d.loc[s, "n_in"])))
        for s in ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]:
            add("class DP140 step", f"{LAB[s]} rank-sum p", f"{d.loc[s, 'ranksum_p']:.1e}")
        bb = b.set_index("set")
        for s in ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]:
            add("class DP140 step", f"{LAB[s]} GSEA NES", f"{bb.loc[s, 'NES']:.2f}")
        for s in ["SynGO_post_only", "SynGO", "SFARI", "GENCC"]:
            add("class DP140 step", f"{LAB[s]} matched shift", f"{d.loc[s, 'matched_shift']:.3f}")
            add("class DP140 step", f"{LAB[s]} matched p", fmt_p(d.loc[s, "matched_p"]))
        add("class DP140 step", "DDG2P matched p (2,000 draws, seed 11)", fmt_p(bb.loc["G2P_DD", "matched2000_p"]))
        for lab, pre in [("class DP427 only (mdx23 vs WT)", "mdx23_vs_WT"), ("class mdx52 vs WT", "mdx52_vs_WT")]:
            e = a[a.contrast.str.startswith(pre)]
            e3 = e[e.set != "GENCC"]   # the three classes displaced on the DP140 step, as the manuscript ranges
            add(lab, "matched p range (SFARI, SynGO, post-only)", f"{e3.matched_p.min():.3f}-{e3.matched_p.max():.3f}")
            add(lab, "matched p range (4 classes incl. GENCC)", f"{e.matched_p.min():.3f}-{e.matched_p.max():.3f}")
            for _, r in e.iterrows():
                add(lab, f"{LAB[r['set']]} matched p", fmt_p(r["matched_p"]))
        for _, r in c.iterrows():
            add("bin sweep (10,000 draws)", f"{LAB[r['set']]} p at {r['bins']} bins", fmt_p(r["p_two_sided"]))
            add("bin sweep (10,000 draws)", f"{LAB[r['set']]} BH q at {r['bins']} bins", fmt_p(r["BH_q_within_bins"]))
    df = pd.DataFrame(out)
    df["manuscript"] = [MS.get((a, s), ("", ""))[0] for a, s in zip(df.analysis, df.statistic)]
    df["location"] = [MS.get((a, s), ("", ""))[1] for a, s in zip(df.analysis, df.statistic)]
    return df


def long_stats_draws(A, B, draws, draws_b):
    """Draw-dependent statistics of a non-default run, labelled '[N draws]'. Each row names, in
    'base_statistic', the default-run row it replaces, so the comparison table can pair them."""
    tag = f" [{draws:,} draws]"; out = []
    for mode in A["mode"].unique():
        a = A[A["mode"] == mode]; bb = B[B["mode"] == mode].set_index("set")
        d = a[a.contrast.str.startswith("mdx23_vs_mdx52")].set_index("set")
        add = lambda an, base, v, t=tag: out.append(dict(analysis=an, statistic=base + t, mode=mode, value=v, base_statistic=base))
        for s in ["SynGO_post_only", "SynGO", "SFARI", "GENCC"]:
            add("class DP140 step", f"{LAB[s]} matched shift", f"{d.loc[s, 'matched_shift']:.3f}")
            add("class DP140 step", f"{LAB[s]} matched p", fmt_p(d.loc[s, "matched_p"]))
        if f"matched{draws_b}_p" in bb.columns:
            out.append(dict(analysis="class DP140 step", statistic=f"DDG2P matched p [{draws_b:,} draws, seed 11 matched-only stream]",
                            mode=mode, value=fmt_p(bb.loc["G2P_DD", f"matched{draws_b}_p"]),
                            base_statistic="DDG2P matched p (2,000 draws, seed 11)"))
        for lab, pre in [("class DP427 only (mdx23 vs WT)", "mdx23_vs_WT"), ("class mdx52 vs WT", "mdx52_vs_WT")]:
            e = a[a.contrast.str.startswith(pre)]
            e3 = e[e.set != "GENCC"]
            add(lab, "matched p range (SFARI, SynGO, post-only)", f"{fmt_p(e3.matched_p.min())} to {fmt_p(e3.matched_p.max())}")
            add(lab, "matched p range (4 classes incl. GENCC)", f"{fmt_p(e.matched_p.min())} to {fmt_p(e.matched_p.max())}")
            for _, r in e.iterrows():
                add(lab, f"{LAB[r['set']]} matched p", fmt_p(r["matched_p"]))
    return pd.DataFrame(out)


def long_stats_sweep(C, n_draws):
    """Sweep rows of a non-default sweep run, labelled '[N draws]', each naming its 10,000-draw partner."""
    tag = f" [{n_draws:,} draws]"; out = []
    for _, r in C.iterrows():
        for kind, col in [("p", "p_two_sided"), ("BH q", "BH_q_within_bins"), ("SE of p", "mc_se_p"), ("SE of BH q", "mc_se_q")]:
            base = f"{LAB[r['set']]} {kind if kind in ('p', 'BH q') else ('p' if kind == 'SE of p' else 'BH q')} at {r['bins']} bins"
            st = f"{LAB[r['set']]} {kind} at {r['bins']} bins{tag}"
            v = fmt_p(r[col]) if kind in ("p", "BH q") else f"{r[col]:.5f}"
            out.append(dict(analysis=f"bin sweep ({n_draws:,} draws)", statistic=st, mode=r["mode"], value=v,
                            base_analysis="bin sweep (10,000 draws)", base_statistic=base))
    return pd.DataFrame(out)


def check_uppercase(A, B, C, default_draws=True):
    """Uppercase mode against the archived outputs that the manuscript quotes. In a non-default run only
    the draw-independent values (rank-sum p, NES, the 2,000-draw section-B matched p) are checked."""
    _refs = [DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_control_contrasts.csv", must_exist=False),
             DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_pb.csv", must_exist=False),
             DR.mirror("2026-09-03_full_reaudit/audit_pb/data/03_expression_match_bin_sensitivity.csv", must_exist=False)]
    _missing = [r for r in _refs if not os.path.exists(r)]
    if _missing:
        if DR.VARIANT in DR.REPLAY_VARIANTS:
            raise SystemExit(f"replay mirror lacks the uppercase reference outputs {_missing}")
        print(f"[retarget] uppercase reproduction check NOT RUN in the {DR.VARIANT} mirror: {_missing} absent (M04/M05 outputs)")
        return
    ref_A = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_control_contrasts.csv"))
    a = A[A["mode"] == "uppercase"].reset_index(drop=True)
    if default_draws:
        assert np.allclose(a.matched_p.values, ref_A.matched_p.values, rtol=0, atol=1e-12), "A: matched p differ"
    assert np.allclose(a.ranksum_p.values, ref_A.ranksum_p.values, rtol=1e-9), "A: rank-sum p differ"
    ref_B = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_pb.csv")).set_index("set")
    b = B[B["mode"] == "uppercase"].set_index("set")
    for s in b.index:
        assert np.isclose(b.loc[s, "NES"], ref_B.loc[s, "NES"], rtol=1e-12), f"B: NES {s}"
        assert np.isclose(b.loc[s, "matched2000_p"], ref_B.loc[s, "matched_empirical_p"], atol=1e-12), f"B: matched {s}"
    if not default_draws:
        print("uppercase mode: rank-sum p, NES and the 2,000-draw section-B matched p reproduce the archived outputs "
              "(section-A matched p not compared: different draw count)")
        return
    ref_C = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/audit_pb/data/03_expression_match_bin_sensitivity.csv"))
    c = C[C["mode"] == "uppercase"].reset_index(drop=True)
    assert np.allclose(c.p_two_sided.values, ref_C.matched_two_sided_empirical_p.values, atol=1e-12), "C: sweep p differ"
    assert np.allclose(c.BH_q_within_bins.values, ref_C.BH_q_within_4_sets_and_bin_specification.values, atol=1e-12), "C: sweep q differ"
    print("uppercase mode reproduces ranked_tests_control_contrasts.csv, ranked_tests_pb.csv and "
          "03_expression_match_bin_sensitivity.csv exactly")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draws", type=int, default=1000, help="section-A matched draws (default 1,000; seed 5)")
    ap.add_argument("--draws-b", type=int, default=2000, help="section-B matched draws (default 2,000; seed 11)")
    ap.add_argument("--sweep-draws", type=int, default=10000, help="section-C sweep draws (default 10,000; seeds 20261000 + bins)")
    args = ap.parse_args()
    if args.sweep_draws != 10000:
        assert (args.draws, args.draws_b) == (1000, 2000), "--sweep-draws is run on its own"
        sfx = f"_sweep{args.sweep_draws}"
        print(f"python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}")
        print(f"section C only: {args.sweep_draws:,} draws per class and bin specification, seeds 20261005/20261010/20261020, "
              f"sampler matched_null_means (batches of 250); output suffix '{sfx}'")
        t0 = time.time(); C = []
        for mode in MODES + SENS_MODES:
            print(f"== {mode}  ({time.time() - t0:.0f} s)", flush=True)
            C.append(section_C(mode, sweep_draws=args.sweep_draws))
        C = pd.concat(C)
        C.to_csv(f"{RESULTS}/class_tests_C_bin_sweep{sfx}.tsv", sep="\t", index=False)
        L = long_stats_sweep(C, args.sweep_draws)
        L.to_csv(f"{RESULTS}/stats_class_tests{sfx}.tsv", sep="\t", index=False)
        pd.set_option("display.width", 250)
        print(C.to_string(index=False, float_format=lambda v: f"{v:.5f}"))
        print(f"done in {time.time() - t0:.0f} s")
        sys.exit(0)
    default = (args.draws, args.draws_b) == (1000, 2000)
    suffix = "" if default else (f"_draws{args.draws}" if args.draws == args.draws_b else f"_draws{args.draws}_b{args.draws_b}")
    print(f"python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}")
    print(f"draws: A {args.draws:,} (seed 5); B matched {args.draws_b:,} (seed 11"
          f"{'' if args.draws_b == 2000 else ', matched-only generator; GSEA 5,000 permutations and the 2,000-draw matched p on the original seed-11 stream'}); "
          f"C 10,000 (seeds 20261005/20261010/20261020){'' if default else ', not recomputed'}; output suffix '{suffix}'")
    t0 = time.time(); A, B, C = [], [], []
    for mode in MODES + SENS_MODES:
        print(f"== {mode}  ({time.time() - t0:.0f} s)", flush=True)
        A.append(section_A(mode, draws=args.draws)); B.append(section_B(mode, draws_b=args.draws_b))
        if default:
            C.append(section_C(mode))
    A, B = pd.concat(A), pd.concat(B)
    C = pd.concat(C) if default else None
    check_uppercase(A, B, C, default_draws=default)
    A.to_csv(f"{RESULTS}/class_tests_A_matched{suffix}.tsv", sep="\t", index=False)
    B.to_csv(f"{RESULTS}/class_tests_B_gsea{suffix}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    if not default:
        L = long_stats_draws(A, B, args.draws, args.draws_b)
        L.to_csv(f"{RESULTS}/stats_class_tests{suffix}.tsv", sep="\t", index=False)
        piv = L.pivot_table(index=["analysis", "statistic"], columns="mode", values="value", aggfunc="first", sort=False)
        print(piv[MODES + SENS_MODES].to_string())
        print(f"done in {time.time() - t0:.0f} s")
        sys.exit(0)
    C.to_csv(f"{RESULTS}/class_tests_C_bin_sweep.tsv", sep="\t", index=False)
    L = long_stats(A, B, C)
    L.to_csv(f"{RESULTS}/stats_class_tests.tsv", sep="\t", index=False)
    piv = L.pivot_table(index=["analysis", "statistic"], columns="mode", values="value", aggfunc="first", sort=False)
    ms = L.drop_duplicates(["analysis", "statistic"]).set_index(["analysis", "statistic"])["manuscript"]
    piv.insert(0, "manuscript", ms)
    print(piv[["manuscript"] + MODES + SENS_MODES].to_string())
    print(f"done in {time.time() - t0:.0f} s")
