#!/usr/bin/env python3
"""G19 (LB1, 2026-09-29): Gandal 2018 cross-disorder directional concordance of the PB 50 genes.

Port of the strict/hybrid join and tests of Analysis/2026-09-24_mgi_strict_orthology/analysis_04_gandal.py
(itself the port of _A6_gandal_crossdisorder.py): the MGI strict 1:1 HGNC ortholog is located in the Gandal
2018 TableS1 microarray meta-analysis by Ensembl gene ID, else Entrez ID, else approved/previous HGNC symbol;
several rows -> smallest ASD FDR. Concordance: sign(disorder log2FC) equals the Dp140-loss direction
(-1 lower in mdx52, +1 higher). Tests: two-sided binomial vs 0.5; expected concordance from the two sign
margins (independence); Fisher exact on the 2x2 sign table; BH over the six full-set and SFARI-subset tests.
Step 1 reproduces the 136-gene values in gandal_tests.tsv (strict, hybrid) and gandal_rules.tsv
(ASD 84/126, expected 64.1%, Fisher p 0.44). MAGMA for PB 50 is not part of this ticket.
Outputs: g19_gandal_gene_table.tsv, g19_gandal_tests.tsv, g19_reproduction_checks.tsv
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from _lb1_common import MGI_RES, MGI_DATA, DS, HERE, ROOT, MGI, cellwise136, pb50, ortho, hgnc_sets

GANDAL = DR.orig("2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv")
HGNC = f"{MGI_DATA}/hgnc_complete_set.txt"
DIS = ["ASD", "SCZ", "BD"]


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.clip(r, 0, 1); return out


g = pd.read_csv(GANDAL)
keep = [f"{d}.{x}" for d in DIS for x in ("beta_log2FC", "FDR")]
M = ortho()
hg = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")
SF = hgnc_sets()["SFARI"]
gg = g.sort_values("ASD.FDR", na_position="last").copy()
gg["ent"] = gg.entrezgene.map(lambda v: str(int(v)) if pd.notna(v) else "")
gg["sym"] = gg.hgnc_symbol.fillna("").astype(str).str.upper()
by_ens = gg[gg.ensembl_gene_id.notna()].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
by_ent = gg[gg.ent != ""].drop_duplicates("ent").set_index("ent")
by_sym = gg[gg.sym != ""].drop_duplicates("sym").set_index("sym")


def joined(x):
    x = x.copy()
    x["hgnc"] = x.gene.map(M["strict_human_hgnc"]).fillna("")
    x["human_symbol"] = x.hgnc.map(lambda h: hg.symbol.get(h, "") if h else "")
    x["is_sfari"] = x.hgnc.isin(SF)
    recs, how = [], []
    for h in x.hgnc:
        r, m = None, "no strict ortholog" if not h else "unmatched"
        if h:
            ens = hg.ensembl_gene_id.get(h, ""); ent = hg.entrez_id.get(h, "")
            syms = [hg.symbol.get(h, "").upper()] + [p.upper() for p in hg.prev_symbol.get(h, "").split("|") if p]
            if ens in by_ens.index:
                r, m = by_ens.loc[ens], "ensembl"
            elif ent in by_ent.index:
                r, m = by_ent.loc[ent], "entrez"
            else:
                hit = [s for s in syms if s in by_sym.index]
                if hit:
                    r, m = by_sym.loc[hit].sort_values("ASD.FDR", na_position="last").iloc[0], "symbol"
        recs.append(r[keep] if r is not None else pd.Series({k: np.nan for k in keep})); how.append(m)
    x = pd.concat([x.reset_index(drop=True), pd.DataFrame(recs).reset_index(drop=True)], axis=1)
    x["join_route"] = how
    return x


def tests(gm, label):
    rows = []
    for subset, sub in (("full", gm), ("Down", gm[gm.loss_sign == -1]), ("Up", gm[gm.loss_sign == 1]), ("SFARI", gm[gm.is_sfari])):
        for d in DIS:
            col = f"{d}.beta_log2FC"
            v = sub[sub[col].notna() & (sub[col] != 0)]
            conc = np.sign(v[col]) == v.loss_sign; n, k = len(v), int(conc.sum())
            tab = pd.crosstab(v.loss_sign, np.sign(v[col])).reindex(index=[-1, 1], columns=[-1, 1], fill_value=0)
            _, fp = stats.fisher_exact(tab.to_numpy())
            dn, un = tab.sum(axis=1).tolist(); hn, hp = tab.sum(axis=0).tolist()
            rows.append(dict(gene_set=label, subset=subset, disorder=d, n_set=len(sub), n=n, concordant=k,
                             fraction=k / n if n else np.nan, binom_p=stats.binomtest(k, n, 0.5).pvalue if n else np.nan,
                             expected_fraction_fixed_margins=((dn * hn + un * hp) / n / n) if n else np.nan,
                             fisher_p=fp, median_abs_log2FC=v[col].abs().median() if n else np.nan))
    T = pd.DataFrame(rows)
    m6 = T.subset.isin(["full", "SFARI"]); T["BH_q_6"] = np.nan
    T.loc[m6, "BH_q_6"] = bh(T.loc[m6, "binom_p"])
    return T


cw = cellwise136()
x136 = pd.DataFrame({"gene": cw.gene, "direction": cw.direction, "loss_sign": cw.direction.map({"Down": -1, "Up": 1})})
p = pb50()
x50 = pd.DataFrame({"gene": p.gene, "direction": p.direction, "loss_sign": p.direction.map({"Down": -1, "Up": 1}),
                    "PB_padj": p.padj, "PB_log2FC_mdx23_vs_mdx52": p.log2FoldChange})
x50[DS.label_key("in_cellwise136")] = x50.gene.isin(set(cw.gene))
J136, J50 = joined(x136), joined(x50)
T = pd.concat([tests(J136, DS.label("cellwise136")), tests(J50, DS.label("PB50"))], ignore_index=True)
T["test"] = "binomial two-sided vs 0.5; Fisher exact on sign table (fixed margins); BH over full+SFARI x 3 disorders"
T.to_csv(f"{HERE}/g19_gandal_tests.tsv", sep="\t", index=False)
J50.to_csv(f"{HERE}/g19_gandal_gene_table.tsv", sep="\t", index=False)

chk = []
E = pd.read_csv(f"{MGI_RES}/gandal_tests.tsv", sep="\t")   # M07j, same mirror
E = E[(E["mode"] == "strict") & (E.route == "hybrid")].set_index(["subset", "disorder"])
mine = T[T.gene_set == DS.label("cellwise136")].set_index(["subset", "disorder"])
for idx in E.index:
    a, b = mine.loc[idx], E.loc[idx]
    ok = (a.n == b.n and a.concordant == b.concordant and np.isclose(a.binom_p, b.binom_p, rtol=1e-10)
          and np.isclose(a.fisher_p, b.fisher_p, rtol=1e-10) and np.isclose(a.expected_fraction_fixed_margins, b.expected_fraction_fixed_margins, rtol=1e-10))
    chk.append(dict(check=f"136 {idx[0]} {idx[1]} vs gandal_tests.tsv strict/hybrid",
                    value=f"{a.concordant}/{a.n}, exp {a.expected_fraction_fixed_margins:.4f}, binom {a.binom_p:.4g}, fisher {a.fisher_p:.4g}", identical=bool(ok)))
_rr = DS.old_reference(DR.mirror("2026-09-27_r4_recompute/results/gandal_rules.tsv", must_exist=False), "G19 vs gandal_rules.tsv")
R = pd.read_csv(_rr, sep="\t") if _rr else None
r = R[(R["join"] == "methods_MGI_hybrid") & (R.rule == "R0_smallest_ASD_FDR") & (R.subset == "full") & (R.disorder == "ASD")].iloc[0] if _rr else None
a = mine.loc[("full", "ASD")]
if _rr: chk.append(dict(check="136 full ASD vs gandal_rules.tsv methods_MGI_hybrid R0",
                value=f"mine {a.concordant}/{a.n}, exp {100 * a.expected_fraction_fixed_margins:.2f}%, fisher {a.fisher_p:.4g} / saved {r.concordant}/{r.n}, exp {r.expected_pct_independence:.2f}%, fisher {r.fisher_p:.4g}",
                identical=bool(a.concordant == r.concordant and a.n == r.n and np.isclose(a.fisher_p, r.fisher_p, rtol=1e-10))))
chk.append(dict(check="PB50 join routes", value=str(J50.join_route.value_counts().to_dict()) + "; unmatched: " + (";".join(J50.gene[~J50.join_route.isin(["ensembl", "entrez", "symbol"])]) or "none"), identical=None))
CK = DS.relabel_frame(pd.DataFrame(chk)); CK.to_csv(f"{HERE}/g19_reproduction_checks.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(CK.to_string(index=False)); print(T.drop(columns="test").to_string(index=False))
