#!/usr/bin/env python3
"""G14 (LB1, 2026-09-29): BrainSpan developmental trajectory of the cell-wise Down-113 and Up-23 modules.

Computation: port of Analysis/2026-09-03_full_reaudit/audit/scripts/audit_brainspan_136_module.py
(BrainSpan RNA-seq Gencode v10 gene-level RPKM; each gene z-scored across all 524 samples, module = mean z;
352 neocortical samples of 42 donors; 7 developmental periods; donor-level Kruskal-Wallis over three epochs
on donor x epoch means). Figure: drawing of Manuscript/Figures/figures_for_final/_B2_brainspan_PB.py
(panel B), written to this folder instead of Fig02 (caution C14).

Gene mapping, primary (MGI strict 1:1): the mouse gene's strict HGNC ortholog is located in BrainSpan
rows_metadata by its Ensembl gene ID (HGNC complete set), else its Entrez ID, else its approved or a previous
HGNC symbol. Reproduction arm: the alias-aware uppercase mapping of the audit
(audit/data/brainspan_136_module_symbol_mapping.csv), which must reproduce the saved
brainspan_136_module_samples_recalc.csv and the donor-level p values in brainspan_136_module_summary.json.
Outputs: g14_brainspan_gene_mapping.tsv, g14_brainspan_samples.tsv, g14_brainspan_periods.tsv,
g14_brainspan_donor_tests.tsv, g14_reproduction_checks.tsv, figures/g14_brainspan_cw_module.{pdf,png}
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, json
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted: _lb1_common lives in the 06_gene_sets_genetics copy folder (the package splits LB1)
from _lb1_common import MGI_DATA, DS, HERE, ROOT, MGI, cellwise136, ortho

BS = DR.orig("2026-06-19_additional_9_analyses/brainspan")
AUDIT = DR.mirror("2026-09-03_full_reaudit/audit/data")   # M09a outputs of the same mirror
HGNC = f"{MGI_DATA}/hgnc_complete_set.txt"
CORTEX = {"DFC", "VFC", "MFC", "OFC", "M1C", "S1C", "A1C", "V1C", "IPC", "ITC", "STC"}
PERIODS = [("early fetal (8-12 pcw)", 0, 12.5), ("mid fetal (13-18 pcw)", 12.5, 18.5), ("late fetal (19-37 pcw)", 18.5, 40),
           ("infancy (0-1 yr)", 40, 93), ("childhood (2-11 yr)", 93, 650), ("adolescence (13-19 yr)", 650, 1050),
           ("adult (21-40 yr)", 1050, 3000)]
EPOCHS = ("early_fetal", "later_fetal", "postnatal")


def age_to_pcw(a):
    n, u = a.split(); n = float(n)
    return n if u == "pcw" else 40 + n * 4.345 if u == "mos" else 40 + n * 52.14


def period_for(p):
    return next(l for l, lo, hi in PERIODS if lo <= p < hi)


def epoch_for(p):
    return "early_fetal" if p < 12.5 else "later_fetal" if p < 40 else "postnatal"


def zrows(m):
    mu = m.mean(1, keepdims=True); sd = m.std(1, ddof=0, keepdims=True); sd[sd == 0] = 1
    return (m - mu) / sd


meta = pd.read_csv(f"{BS}/columns_metadata.csv")
meta["pcw"] = meta.age.map(age_to_pcw)
ctx = meta.structure_acronym.isin(CORTEX).to_numpy()
rows = pd.read_csv(f"{BS}/rows_metadata.csv", dtype={"entrez_id": str})
sym2row, ens2row, ent2row = {}, {}, {}
for r in rows.itertuples(index=False):
    sym2row.setdefault(str(r.gene_symbol).upper(), int(r.row_num))
    ens2row.setdefault(str(r.ensembl_gene_id), int(r.row_num))
    if isinstance(r.entrez_id, str) and r.entrez_id:
        ent2row.setdefault(r.entrez_id, int(r.row_num))

cw = cellwise136()
M = ortho()
hg = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")

# ---------- MGI strict mapping
mp = []
for g, d in zip(cw.gene, cw.direction):
    h = M.at[g, "strict_human_hgnc"] if g in M.index else ""
    row, route, bsym = None, "no strict ortholog" if not h else "unmatched", ""
    if h:
        ens = hg.ensembl_gene_id.get(h, ""); ent = hg.entrez_id.get(h, "")
        syms = [hg.symbol.get(h, "").upper()] + [p.upper() for p in hg.prev_symbol.get(h, "").split("|") if p]
        if ens and ens in ens2row:
            row, route = ens2row[ens], "ensembl"
        elif ent and ent in ent2row:
            row, route = ent2row[ent], "entrez"
        else:
            hit = [s for s in syms if s in sym2row]
            if hit:
                row, route = sym2row[hit[0]], "symbol"
    if row is not None:
        bsym = rows.gene_symbol[rows.row_num == row].iloc[0]
    mp.append(dict(gene=g, direction=d, human_strict=M.at[g, "strict_human_symbol"] if g in M.index else "", hgnc=h,
                   route=route, brainspan_row=row, brainspan_symbol=bsym))
MP = pd.DataFrame(mp)
alias = pd.read_csv(f"{AUDIT}/brainspan_136_module_symbol_mapping.csv")
MP["audit_alias_symbol"] = MP.gene.str.upper().map(dict(zip(alias.current_symbol, alias.brainspan_v10_symbol)))
MP["audit_alias_row"] = MP.audit_alias_symbol.map(sym2row)
MP["same_row_as_audit"] = MP.brainspan_row == MP.audit_alias_row
MP.to_csv(f"{HERE}/g14_brainspan_gene_mapping.tsv", sep="\t", index=False)

need = set(MP.brainspan_row.dropna().astype(int)) | set(MP.audit_alias_row.dropna().astype(int)) | {sym2row["DMD"]}
vals = {}
with open(f"{BS}/expression_matrix.csv") as fh:
    for line in fh:
        p = line.rstrip("\n").split(",")
        rn = int(p[0])
        if rn in need:
            vals[rn] = np.asarray(p[1:], dtype=float)


def module(rws):
    return zrows(np.vstack([vals[int(r)] for r in rws])).mean(0)


out = meta.loc[ctx, ["donor_id", "age", "pcw", "structure_acronym"]].copy().reset_index(drop=True)
out["period"] = out.pcw.map(period_for); out["epoch"] = out.pcw.map(epoch_for)
out["DMD_log2RPKM1"] = np.log2(vals[sym2row["DMD"]][ctx] + 1)
cols = {}
for arm in ["Down", "Up"]:
    s = MP[MP.direction == arm]
    cols[f"{arm}_MGIstrict"] = module(s.brainspan_row.dropna())[ctx]
    cols[f"{arm}_auditalias"] = module(s.audit_alias_row.dropna())[ctx]
for k, v in cols.items():
    out[k] = v
out.to_csv(f"{HERE}/g14_brainspan_samples.tsv", sep="\t", index=False)

# ---------- period summary
per = []
for lab, _, _ in PERIODS:
    s = out[out.period == lab]
    dn = s.groupby("donor_id")[list(cols)].mean()
    d = dict(period=lab, n_samples=len(s), n_donors=s.donor_id.nunique())
    for k in cols:
        d[f"{k}_sample_mean"] = s[k].mean(); d[f"{k}_donor_equal_mean"] = dn[k].mean()
    d["DMD_log2RPKM1_sample_mean"] = s.DMD_log2RPKM1.mean()
    per.append(d)
PER = pd.DataFrame(per)
PER.to_csv(f"{HERE}/g14_brainspan_periods.tsv", sep="\t", index=False)

# ---------- donor-level tests
de = out.groupby(["donor_id", "epoch"], as_index=False)[list(cols)].mean()
tests = []
for k in cols:
    grp = [de.loc[de.epoch == e, k] for e in EPOCHS]
    kw = stats.kruskal(*grp)
    tests.append(dict(module=k, test="Kruskal-Wallis, donor x epoch means, 3 epochs",
                      n=" / ".join(f"{e} {len(g_)}" for e, g_ in zip(EPOCHS, grp)), statistic=kw.statistic, p=kw.pvalue,
                      epoch_means=" / ".join(f"{g_.mean():.3f}" for g_ in grp)))
    fet = de.loc[de.epoch != "postnatal", k]; post = de.loc[de.epoch == "postnatal", k]
    fd = out[out.epoch != "postnatal"].groupby("donor_id")[k].mean(); pdn = out[out.epoch == "postnatal"].groupby("donor_id")[k].mean()
    mw = stats.mannwhitneyu(pdn, fd, alternative="two-sided")
    tests.append(dict(module=k, test="Mann-Whitney two-sided, donor means, postnatal vs prenatal (<40 pcw)",
                      n=f"postnatal {len(pdn)} / prenatal {len(fd)}", statistic=mw.statistic, p=mw.pvalue,
                      epoch_means=f"postnatal {pdn.mean():.3f} / prenatal {fd.mean():.3f}"))
    rho = stats.spearmanr(out[k], out.DMD_log2RPKM1)
    tests.append(dict(module=k, test="Spearman vs DMD log2(RPKM+1), samples (not independent: repeated regions per donor)",
                      n=f"samples {len(out)}", statistic=rho.statistic, p=rho.pvalue, epoch_means=""))
TS = pd.DataFrame(tests)
TS.to_csv(f"{HERE}/g14_brainspan_donor_tests.tsv", sep="\t", index=False)

# ---------- reproduction checks
chk = []
saved = pd.read_csv(f"{AUDIT}/brainspan_136_module_samples_recalc.csv")
same_order = (saved[["donor_id", "age", "structure_acronym"]].astype(str).to_numpy() == out[["donor_id", "age", "structure_acronym"]].astype(str).to_numpy()).all()
for arm, sc in [("Down", DS.label("Down_module_alias113_all524_z")), ("Up", DS.label("Up_module_alias23_all524_z"))]:
    dmax = float(np.max(np.abs(out[f"{arm}_auditalias"].to_numpy() - saved[sc].to_numpy()))) if same_order else np.nan
    chk.append(dict(check=f"audit-alias {arm} module vs brainspan_136_module_samples_recalc.csv", value=f"max abs diff {dmax:.3g}",
                    identical=bool(same_order and dmax < 1e-10)))
summ = json.load(open(f"{AUDIT}/brainspan_136_module_summary.json"))["donor_level_three_epoch_tests"]
for arm, key in [("Down", DS.label("Down_alias113_kruskal_p")), ("Up", DS.label("Up_alias23_kruskal_p"))]:
    mine = TS[(TS.module == f"{arm}_auditalias") & TS.test.str.startswith("Kruskal")].p.iloc[0]
    chk.append(dict(check=f"audit-alias {arm} donor KW p vs summary.json", value=f"mine {mine:.6g} / saved {summ[key]:.6g}",
                    identical=bool(np.isclose(mine, summ[key], rtol=1e-10))))
for arm, n in [("Down", DS.signature()[1]["down"]), ("Up", DS.signature()[1]["up"])]:
    s = MP[MP.direction == arm]
    chk.append(dict(check=f"MGI strict mapped {arm}", value=f"{int(s.brainspan_row.notna().sum())}/{n}; routes {s.route.value_counts().to_dict()}",
                    identical=None))
    diff = s[~s.same_row_as_audit]
    chk.append(dict(check=f"MGI strict vs audit alias mapping, {arm}: genes reaching a different BrainSpan row",
                    value="; ".join(f"{r.gene}: strict {r.brainspan_symbol or 'none'} / audit {r.audit_alias_symbol}" for r in diff.itertuples()) or "none",
                    identical=len(diff) == 0))
CK = pd.DataFrame(chk)
CK.to_csv(f"{HERE}/g14_reproduction_checks.tsv", sep="\t", index=False)

# ---------- figure (drawing of _B2_brainspan_PB.py panel B; output redirected here)
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess
figprov.apply_arial()
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
PERB = [(0, 12.5), (12.5, 18.5), (18.5, 40), (40, 93), (93, 650), (650, 1050), (1050, 3000)]
lx = np.log10; pcw = out.pcw.to_numpy()
XT = [8, 18, 40, 93, 650, 2200]; XL = ["8 pcw", "18", "birth", "1 yr", "11 yr", "40 yr"]
fig = plt.figure(figsize=(4.2, 2.4)); ax = fig.add_axes([0.44 / 4.2, 0.34 / 2.4, (4.2 - 0.44 - 1.6) / 4.2, (2.4 - 0.34 - 0.33) / 2.4])
ax.axvspan(lx(8), lx(24), color="#fff3cd", alpha=.7, zorder=0); ax.axvline(lx(40), color="#888", ls="--", lw=.6, zorder=1)
ax.axhline(0, color="#bbb", lw=.6, zorder=1)
for arm, col in [("Down", "#E69F00"), ("Up", "#009E73")]:
    y = out[f"{arm}_MGIstrict"].to_numpy(); nm = int(MP[MP.direction == arm].brainspan_row.notna().sum())
    ax.scatter(lx(pcw), y, s=4, color=col, alpha=.25, edgecolor="none", zorder=2, rasterized=True)
    lo = lowess(y, lx(pcw), frac=.45, return_sorted=True)
    ax.plot(lo[:, 0], lo[:, 1], color=col, lw=1.5, zorder=4, label=f"CW {arm} ({nm} of {DS.signature()[1][arm.lower()]}), LOWESS")
    bs = [(np.median(pcw[(pcw >= a) & (pcw < b)]), y[(pcw >= a) & (pcw < b)]) for a, b in PERB]
    ax.errorbar([lx(m) for m, _ in bs], [v.mean() for _, v in bs], yerr=[1.96 * v.std(ddof=1) / np.sqrt(len(v)) for _, v in bs],
                fmt="o", color=col, ms=3, capsize=2, lw=0.9, alpha=.8, zorder=5)
ax.set_xticks([lx(v) for v in XT]); ax.set_xticklabels(XL, fontsize=6); ax.tick_params(labelsize=6)
ax.set_xlabel("age (log scale)", fontsize=6.5); ax.set_ylabel("module score (mean z)", fontsize=6.5)
ax.set_title("Cell-wise Dp140-loss gene sets across development", fontsize=7)
ax.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0)
os.makedirs(f"{HERE}/figures", exist_ok=True)
figprov.save_figure(fig, f"{HERE}/figures/g14_brainspan_cw_module", inputs=[f"{BS}/expression_matrix.csv", f"{HERE}/g14_brainspan_gene_mapping.tsv"],
                    script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note="G14 BrainSpan CW Down-113 / Up-23 module, MGI strict mapping (trial panel, not a figures_for_final file)")
plt.close(fig)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(CK.to_string(index=False)); print(TS.to_string(index=False))
print(PER[["period", "n_samples", "n_donors", "Down_MGIstrict_donor_equal_mean", "Up_MGIstrict_donor_equal_mean"]].to_string(index=False))
