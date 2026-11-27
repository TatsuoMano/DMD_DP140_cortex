#!/usr/bin/env python3
"""Directional concordance of the cell-wise 136-gene signature with Gandal 2018 bulk cortex.

Port of Manuscript/Figures/figures_for_final/_A6_gandal_crossdisorder.py (join, concordance,
binomial) and of the Gandal block of 2026-09-03_full_reaudit/audit/scripts/audit_downstream_recompute.py
(Down/Up arms, fixed-margin Fisher test, median |log2FC|, FDR count, BH over the six
full-set and SFARI-subset tests), which are the sources of L156, L162 and the S15 legend.

Joins
  uppercase   uppercased mouse symbol with the four alias substitutions of the original script,
              on the Gandal hgnc_symbol (duplicates: smallest ASD FDR kept)
  strict/class  the HGNC gene that MGI gives as the ortholog is located in the Gandal table, whose
              rows are Ensembl genes annotated by biomaRt in 2018, by identifier in three steps:
              (1) its current Ensembl gene ID (HGNC complete set) on ensembl_gene_id; if absent,
              (2) its Entrez Gene ID on entrezgene; if absent, (3) its approved or a previous HGNC
              symbol on hgnc_symbol. Several matching rows: smallest ASD FDR kept, as in the
              original. Each identifier alone loses genes for reasons unrelated to orthology
              (the 2018 entrezgene column carries merged IDs such as 102466616 for ST7 and
              653464 for SRGAP2; SRGAP2 and GALNT9 have changed Ensembl IDs), so the single-route
              joins are computed only as checks (routes 'entrez' and 'ensembl').
SFARI subset: uppercase symbol in the SFARI symbol set (original) or ortholog HGNC ID in the SFARI
HGNC-ID set (MGI modes).
Outputs: results/gandal_tests.tsv, results/gandal_gene_table.tsv, results/stats_gandal.tsv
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
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from analysis_01_reference_sets import symbol_sets, hgnc_sets
from analysis_00_orthology_map import load_map

import drsets as DS   # retargeted (wave 2)
ROOT = (os.environ["DMD_ROOT"])
GANDAL = DR.orig("2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv")
F3 = DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
HGNC = DR.orig("2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt")
RES = DR.out("2026-09-24_mgi_strict_orthology/results")   # retargeted: outputs in the mirror
ALIAS = {"LARGE1": "LARGE", "ADGRB1": "BAI1", "CNTNAP5A": "CNTNAP5", "RSRP1": "C1orf63"}
DIS = ["ASD", "SCZ", "BD"]


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.clip(r, 0, 1); return out


f3 = pd.read_csv(F3); f3 = f3[f3.dp140_effect != "NS"].reset_index(drop=True)
f3["loss_sign"] = f3.dp140_effect.map({"DP140_loss_Down": -1, "DP140_loss_Up": 1})
g = pd.read_csv(GANDAL)
keep = [f"{d}.{x}" for d in DIS for x in ("beta_log2FC", "FDR")]
M = load_map().set_index("gene")
hg = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")


def joined(mode, route="hybrid"):
    x = f3[["gene", "dp140_effect", "loss_sign"]].copy()
    if mode == "uppercase":
        gs = g.dropna(subset=["hgnc_symbol"]); gs = gs[gs.hgnc_symbol.astype(str).str.len() > 0]
        gs = gs.sort_values("ASD.FDR").drop_duplicates("hgnc_symbol", keep="first")
        x["join"] = x.gene.str.upper().replace(ALIAS)
        x["is_sfari"] = x.gene.str.upper().isin(symbol_sets()["SFARI"])
        return x.merge(gs[["hgnc_symbol"] + keep], left_on="join", right_on="hgnc_symbol", how="left")
    pre = "strict" if mode == "strict" else "class"
    x["hgnc"] = x.gene.map(M[f"{pre}_human_hgnc"]).fillna("")
    x["is_sfari"] = x.hgnc.isin(hgnc_sets()["SFARI"])
    gg = g.sort_values("ASD.FDR", na_position="last").copy()
    gg["ent"] = gg.entrezgene.map(lambda v: str(int(v)) if pd.notna(v) else "")
    gg["sym"] = gg.hgnc_symbol.fillna("").astype(str).str.upper()
    by_ens = gg[gg.ensembl_gene_id.notna()].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    by_ent = gg[gg.ent != ""].drop_duplicates("ent").set_index("ent")
    by_sym = gg[gg.sym != ""].drop_duplicates("sym").set_index("sym")
    recs, how, jid = [], [], []
    for h in x.hgnc:
        r, m, j = None, "unmatched", ""
        if h:
            ens = hg.ensembl_gene_id.get(h, ""); ent = hg.entrez_id.get(h, "")
            syms = [hg.symbol.get(h, "").upper()] + [p.upper() for p in hg.prev_symbol.get(h, "").split("|") if p]
            if route in ("hybrid", "ensembl") and ens in by_ens.index:
                r, m, j = by_ens.loc[ens], "ensembl", ens
            elif route in ("hybrid", "entrez") and ent in by_ent.index:
                r, m, j = by_ent.loc[ent], "entrez", ent
            elif route == "hybrid":
                hit = [s_ for s_ in syms if s_ in by_sym.index]
                if hit:
                    cand = by_sym.loc[hit].sort_values("ASD.FDR", na_position="last")
                    r, m, j = cand.iloc[0], "symbol", ",".join(hit)
        recs.append(r[keep] if r is not None else pd.Series({k: np.nan for k in keep})); how.append(m); jid.append(j)
    x = pd.concat([x.reset_index(drop=True), pd.DataFrame(recs).reset_index(drop=True)], axis=1)
    x["join"] = jid; x["join_route"] = how
    return x


def tests(gm, mode, route):
    rows = []
    for subset, sub in (("full", gm), ("Down", gm[gm.loss_sign == -1]), ("Up", gm[gm.loss_sign == 1]), ("SFARI", gm[gm.is_sfari])):
        for d in DIS:
            col = f"{d}.beta_log2FC"
            v = sub[sub[col].notna() & (sub[col] != 0)]
            conc = np.sign(v[col]) == v.loss_sign; n, k = len(v), int(conc.sum())
            tab = pd.crosstab(v.loss_sign, np.sign(v[col])).reindex(index=[-1, 1], columns=[-1, 1], fill_value=0)
            _, fp = stats.fisher_exact(tab.to_numpy())
            dn, un = tab.sum(axis=1).tolist(); hn, hp = tab.sum(axis=0).tolist()
            rows.append(dict(mode=mode, route=route, subset=subset, disorder=d, n_set=len(sub), n=n, concordant=k,
                             fraction=k / n if n else np.nan,
                             binom_p=stats.binomtest(k, n, 0.5).pvalue if n else np.nan,
                             expected_fraction_fixed_margins=((dn * hn + un * hp) / n / n) if n else np.nan,
                             fisher_p=fp))
    T = pd.DataFrame(rows)
    m6 = T.subset.isin(["full", "SFARI"]); T["BH_q_6"] = np.nan
    T.loc[m6, "BH_q_6"] = bh(T.loc[m6, "binom_p"])
    return T


def fmt_p(p):
    return f"{p:.1e}" if p < 1e-3 else f"{p:.4f}"


MS = {
    ("full", "ASD", "concordant/n"): ("84/126", "L162; S15 legend (L463)"),
    ("full", "ASD", "percent"): ("66.7%", "L156; L162; S15 legend"),
    ("full", "ASD", "binomial p"): ("2.3e-04", "L162; S15 legend"),
    ("full", "BD", "concordant/n"): ("75/112", "S15 legend"),
    ("full", "BD", "percent"): ("67.0%", "L156; L162; S15 legend"),
    ("full", "BD", "binomial p"): ("4.2e-04", "L162; S15 legend"),
    ("full", "SCZ", "concordant/n"): ("68/112", "S15 legend"),
    ("full", "SCZ", "percent"): ("60.7%", "L156; L162; S15 legend"),
    ("full", "SCZ", "binomial p"): ("0.029", "L162; S15 legend"),
    ("Down", "ASD", "concordant/n"): ("76/103 (73.8%)", "L162; S15 legend"),
    ("Up", "ASD", "concordant/n"): ("8/23 (34.8%)", "L162; S15 legend"),
    ("full", "ASD", "expected under independence"): ("64.1%", "L162; S15 legend"),
    ("full", "ASD", "Fisher p"): ("0.44", "L162; S15 legend"),
    ("full", "ASD", "BH q (6 tests)"): ("0.0013", "L162; S15 legend"),
    ("full", "BD", "BH q (6 tests)"): ("0.0013", "L162; S15 legend"),
    ("full", "SCZ", "BH q (6 tests)"): ("0.059", "S15 legend"),
    ("SFARI", "ASD", "concordant/n"): ("18/28", "S15 legend"),
    ("SFARI", "ASD", "percent"): ("64.3%", "S15 legend"),
    ("SFARI", "ASD", "binomial p"): ("0.19", "S15 legend"),
    ("SFARI", "BD", "concordant/n"): ("18/25", "S15 legend"),
    ("SFARI", "BD", "percent"): ("72.0%", "S15 legend"),
    ("SFARI", "BD", "binomial p"): ("0.043", "S15 legend"),
    ("SFARI", "SCZ", "concordant/n"): ("15/25", "S15 legend"),
    ("SFARI", "SCZ", "percent"): ("60.0%", "S15 legend"),
    ("SFARI", "SCZ", "binomial p"): ("0.42", "S15 legend"),
    ("SFARI", "ASD", "BH q (6 tests)"): ("0.22", "S15 legend"),
    ("SFARI", "BD", "BH q (6 tests)"): ("0.065", "S15 legend"),
    ("SFARI", "SCZ", "BH q (6 tests)"): ("0.42", "S15 legend"),
}

if __name__ == "__main__":
    allT, L, genes = [], [], []
    for mode, route in [("uppercase", "symbol+alias"), ("strict", "hybrid"), ("class", "hybrid"),
                        ("strict", "entrez"), ("class", "entrez"), ("strict", "ensembl"), ("class", "ensembl")]:
        gm = joined(mode, route)
        T = tests(gm, mode, route); allT.append(T)
        if "join_route" not in gm:
            gm["join_route"] = np.where(gm["ASD.beta_log2FC"].notna(), "symbol", "unmatched")
        gcopy = gm[["gene", "dp140_effect", "join", "join_route", "is_sfari", "ASD.beta_log2FC", "ASD.FDR", "SCZ.beta_log2FC", "BD.beta_log2FC"]].copy()
        gcopy.insert(0, "mode", f"{mode}/{route}"); genes.append(gcopy)
        if route in ("ensembl", "entrez"):
            continue
        t = T.set_index(["subset", "disorder"])
        add = lambda sub, d, st, v: L.append(dict(analysis="Gandal concordance (136-gene)", statistic=f"{sub} {d} {st}",
                                                   mode=mode, value=v, manuscript=MS.get((sub, d, st), ("", ""))[0],
                                                   location=MS.get((sub, d, st), ("", ""))[1]))
        for sub in ["full", "SFARI"]:
            for d in DIS:
                r = t.loc[(sub, d)]
                add(sub, d, "concordant/n", f"{r.concordant}/{r.n}")
                add(sub, d, "percent", f"{100 * r.fraction:.1f}%")
                add(sub, d, "binomial p", fmt_p(r.binom_p))
                add(sub, d, "BH q (6 tests)", fmt_p(r.BH_q_6))
        for sub in ["Down", "Up"]:
            r = t.loc[(sub, "ASD")]
            add(sub, "ASD", "concordant/n", f"{r.concordant}/{r.n} ({100 * r.fraction:.1f}%)")
        r = t.loc[("full", "ASD")]
        add("full", "ASD", "expected under independence", f"{100 * r.expected_fraction_fixed_margins:.1f}%")
        add("full", "ASD", "Fisher p", fmt_p(r.fisher_p))
        mapped = gm[gm["ASD.beta_log2FC"].notna()]
        L.append(dict(analysis="Gandal concordance (136-gene)", statistic="median |log2FC| ASD", mode=mode,
                      value=f"{mapped['ASD.beta_log2FC'].abs().median():.4f}", manuscript="0.078", location="L162; S15 legend"))
        L.append(dict(analysis="Gandal concordance (136-gene)", statistic="ASD FDR<0.05", mode=mode,
                      value=f"{int((mapped['ASD.FDR'] < 0.05).sum())} of {len(mapped)}", manuscript="15 of 126", location="L162; S15 legend"))
        L.append(dict(analysis="Gandal concordance (136-gene)", statistic="SFARI members of the 136 / with Gandal match (ASD)", mode=mode,
                      value=f"{int(gm.is_sfari.sum())} / {int(gm.loc[gm.is_sfari, 'ASD.beta_log2FC'].notna().sum())}",
                      manuscript="30 / 28", location="S15 legend"))
        L.append(dict(analysis="Gandal concordance (136-gene)", statistic="unmatched genes (ASD)", mode=mode,
                      value=", ".join(sorted(gm.loc[gm["ASD.beta_log2FC"].isna(), "gene"])), manuscript="", location=""))
    T = pd.concat(allT); T.to_csv(f"{RES}/gandal_tests.tsv", sep="\t", index=False)
    pd.concat(genes).to_csv(f"{RES}/gandal_gene_table.tsv", sep="\t", index=False)
    D = pd.DataFrame(L)
    if not DS.replay():   # retargeted: the manuscript values belong to the old analysis; labels without the old counts
        D["manuscript"] = ""; D["location"] = ""; D = DS.relabel_frame(D, cols=["analysis", "statistic"])
    D.to_csv(f"{RES}/stats_gandal.tsv", sep="\t", index=False)
    # reproduction check (retargeted: replay mirrors only)
    _ref = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv", must_exist=False), "uppercase Gandal")
    if _ref is not None:
        ref = pd.read_csv(_ref)
        up = T[T["mode"] == "uppercase"].reset_index(drop=True)
        assert (up.n.values == ref.n.values).all() and (up.concordant.values == ref.concordant.values).all()
        assert np.allclose(up.binom_p.values, ref.binomial_two_sided_p_vs_half.values)
        assert np.allclose(up.BH_q_6.dropna().values, ref.BH_q_full_plus_SFARI_6.dropna().values)
        print("uppercase Gandal reproduces downstream_gandal_tests.csv exactly")
    piv = D.pivot_table(index="statistic", columns="mode", values="value", aggfunc="first", sort=False)
    piv.insert(0, "manuscript", D.drop_duplicates("statistic").set_index("statistic")["manuscript"])
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
    print(piv[["manuscript", "uppercase", "strict", "class"]].to_string())
    e = T[T.subset.isin(["full"])][["mode", "route", "disorder", "n", "concordant", "binom_p", "fisher_p"]]
    print("\nall routes (full set):\n", e.to_string(index=False))
    G = pd.concat(genes)
    print("\njoin routes used (strict/hybrid):", G[G["mode"] == "strict/hybrid"].join_route.value_counts().to_dict())
