#!/usr/bin/env python3
"""M12 follow-up values (stage 3, M12 rest; review record stage3_regulon_followups): collect, from the files, the numbers
that the manuscript cites from the three regulon follow-up analyses (pre-specified 13-factor test, depth as a covariate,
MGI cross-species comparison) and from the mouse C2 table, new (main mirror, written by run_local.py steps M12b-M12e2) next
to old (the original analysis folders, read only), with the path and md5 of every source file.

Not a retargeted step: it reads the original folders (read only) for the old values, which the drpaths guard refuses by
design, so it is run by hand after the M12 steps and is not in run_local.py. It writes one file only:
  rerun/2026-09-29_cellwise_primary/results/LC/M12_followup_values.json   (main mirror)
Usage: python3 rerun/scripts/new/M12_followup_values.py [--variant main|replay_e2e]
"""
import os, sys, json, hashlib, argparse, re, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RERUN = os.path.normpath(os.path.join(HERE, "..", ".."))
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
ap = argparse.ArgumentParser()
ap.add_argument("--variant", default="main", choices=["main", "replay_e2e"])
a = ap.parse_args()
NEW = RERUN if a.variant == "main" else os.path.join(DR_DIR, f"rerun_{a.variant}")
SRC = {}


def path(side, rel):
    p = os.path.join(NEW if side == "new" else ANALYSIS, rel)
    if not os.path.exists(p):
        raise SystemExit(f"missing {side} file {p}")
    h = hashlib.md5(open(p, "rb").read()).hexdigest()
    SRC[f"{side}:{rel}"] = {"path": os.path.relpath(p, os.path.dirname(ANALYSIS)), "md5": h}
    return p


def ref(side, rel):
    return f"{side}:{rel}"


SPOW = "2026-09-01_scenic_power/results"
RDEP = "2026-09-28_regulon_depth/results"
XSP = "2026-09-01_crossspecies_mgi/results"
F6 = "2026-04-27_results_inventory/F6_SCENIC"
LC = "2026-09-29_cellwise_primary/results/LC"
out = {"variant_new": a.variant, "written": time.strftime("%Y-%m-%d %H:%M:%S %z"), "values": {}, "sources": SRC}
V = out["values"]


def put(key, new, old, src_new, src_old, note=""):
    V[key] = {"new": new, "old": old, "source_new": src_new, "source_old": src_old}
    if note:
        V[key]["note"] = note


def f(x, nd=6):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else (round(float(x), nd) if isinstance(x, (float, np.floating)) else x)


# ---- 1. pre-specified 13-factor test (M12c) and the nucleus-level G11a values of the three factors
s2 = {s: pd.read_csv(path(s, f"{SPOW}/S2_prespecified_TF_test.csv")) for s in ("new", "old")}
s3 = {s: dict(pd.read_csv(path(s, f"{SPOW}/S3_detection_limit.csv")).values) for s in ("new", "old")}
g11 = {s: pd.read_csv(path(s, f"{LC}/G11a_regulon_cellwise_all.tsv"), sep="\t") for s in ("new", "old")}
r2 = lambda s: ref(s, f"{SPOW}/S2_prespecified_TF_test.csv")
r3 = lambda s: ref(s, f"{SPOW}/S3_detection_limit.csv")
rg = lambda s: ref(s, f"{LC}/G11a_regulon_cellwise_all.tsv")
built = {s: s2[s].loc[s2[s].regulon_constructed == "yes", "TF"].tolist() for s in s2}
put("prespec.n_specified", len(s2["new"]), len(s2["old"]), r2("new"), r2("old"))
put("prespec.with_regulon", built["new"], built["old"], r2("new"), r2("old"))
for s in s2:
    s2[s] = s2[s][s2[s].regulon_constructed == "yes"].set_index("TF")
for tf in built["new"]:
    for col, k in (("P.Value", "limma_p"), ("BH_q_within_prespecified_family", "family_bh_q"), ("logFC", "limma_logFC")):
        put(f"prespec.{tf}.{k}", f(s2["new"].loc[tf, col]), f(s2["old"].loc[tf, col]) if tf in s2["old"].index else None, r2("new"), r2("old"))
best = {s: s2[s]["P.Value"].idxmin() for s in s2}
put("prespec.min_p", {"TF": best["new"], "p": f(s2["new"]["P.Value"].min())}, {"TF": best["old"], "p": f(s2["old"]["P.Value"].min())}, r2("new"), r2("old"))
put("prespec.min_family_q", f(s2["new"]["BH_q_within_prespecified_family"].min()), f(s2["old"]["BH_q_within_prespecified_family"].min()), r2("new"), r2("old"))
for tf in built["new"]:
    gn = g11["new"][(g11["new"].regulon == f"{tf}(+)") & (g11["new"].contrast == "mdx23_vs_mdx52")].iloc[0]
    go = g11["old"][(g11["old"].regulon == f"{tf}(+)") & (g11["old"].contrast == "mdx23_vs_mdx52")].iloc[0]
    for col in ("wilcox_q", "cohen_d_nuclei", "lmm_q_wald"):
        put(f"prespec.{tf}.nuclei_{col}", float(gn[col]), float(go[col]), rg("new"), rg("old"))
    put(f"prespec.{tf}.nuclei_q_lt_0.05", bool(gn.wilcox_q < 0.05), bool(go.wilcox_q < 0.05), rg("new"), rg("old"))
for k in ("n_regulons", "nominal_p_lt_0.05", "expected_under_null", "min_P.Value", "min_BH_q", "storey_pi0_lambda0.5",
          "storey_min_q_lambda0.5", "KS_uniformity_D", "KS_uniformity_p", "largest_observed_t", "n_per_group_required_bonferroni"):
    put(f"power.{k}", s3["new"][k], s3["old"][k], r3("new"), r3("old"))

# ---- 2. depth as a covariate (M12d)
ta = {s: pd.read_csv(path(s, f"{RDEP}/regulon_depth_all.tsv"), sep="\t", index_col=0) for s in ("new", "old")}
loo = {s: pd.read_csv(path(s, f"{RDEP}/A12_leave_one_animal_out.tsv"), sep="\t") for s in ("new", "old")}
summ = {s: open(path(s, f"{RDEP}/summary.txt")).read() for s in ("new", "old")}
ad = {s: pd.read_csv(path(s, f"{RDEP}/animal_depth.tsv"), sep="\t", index_col=0) for s in ("new", "old")}
ra = lambda s: ref(s, f"{RDEP}/regulon_depth_all.tsv")
rl = lambda s: ref(s, f"{RDEP}/A12_leave_one_animal_out.tsv")
rs = lambda s: ref(s, f"{RDEP}/summary.txt")
for reg in ("Hivep2(+)", "Zfp148(+)", "Smad1(+)"):
    for m in ("un", "A8", "A12", "U12"):
        for k in ("p", "q", "rank"):
            put(f"depth.{reg[:-3]}.{m}_{k}", f(ta["new"].loc[reg, f"{m}_{k}"], 8), f(ta["old"].loc[reg, f"{m}_{k}"], 8), ra("new"), ra("old"))
    put(f"depth.{reg[:-3]}.un_d", f(ta["new"].loc[reg, "un_d"]), f(ta["old"].loc[reg, "un_d"]), ra("new"), ra("old"))
for m in ("un", "A8", "A12", "U12", "R8", "R12"):
    put(f"depth.{m}.min_q", {"regulon": ta["new"][f"{m}_q"].idxmin(), "q": f(ta["new"][f"{m}_q"].min(), 8)},
        {"regulon": ta["old"][f"{m}_q"].idxmin(), "q": f(ta["old"][f"{m}_q"].min(), 8)}, ra("new"), ra("old"))
    put(f"depth.{m}.n_q_lt_0.05", int((ta["new"][f"{m}_q"] < 0.05).sum()), int((ta["old"][f"{m}_q"] < 0.05).sum()), ra("new"), ra("old"))
    put(f"depth.{m}.n_nominal", int((ta["new"][f"{m}_p"] < 0.05).sum()), int((ta["old"][f"{m}_p"] < 0.05).sum()), ra("new"), ra("old"))
for reg in ("Hivep2(+)", "Zfp148(+)", "Smad1(+)"):
    ln = loo["new"][(loo["new"].regulon == reg) & (loo["new"].dropped != "none")]
    lo = loo["old"][(loo["old"].regulon == reg) & (loo["old"].dropped != "none")]
    put(f"depth.{reg[:-3]}.A12_loo_q_lt_0.05_of_12", int((ln.q < 0.05).sum()), int((lo.q < 0.05).sum()), rl("new"), rl("old"))
    put(f"depth.{reg[:-3]}.A12_loo_q_range", [f(ln.q.min(), 4), f(ln.q.max(), 4)], [f(lo.q.min(), 4), f(lo.q.max(), 4)], rl("new"), rl("old"))
rx = re.compile(r"depth \(log10 median nCount\) mdx23 vs mdx52: means ([\d.]+) vs ([\d.]+), Student t ([-\d.]+), p ([\d.]+)")
dn, do = rx.search(summ["new"]).groups(), rx.search(summ["old"]).groups()
put("depth.depth_mdx23_vs_mdx52_t_test_p", float(dn[3]), float(do[3]), rs("new"), rs("old"))
put("depth.n_nuclei_by_animal", ad["new"]["n_nuclei"].to_dict(), ad["old"]["n_nuclei"].to_dict(), ref("new", f"{RDEP}/animal_depth.tsv"), ref("old", f"{RDEP}/animal_depth.tsv"))
put("depth.n_nuclei_total", int(ad["new"]["n_nuclei"].sum()), int(ad["old"]["n_nuclei"].sum()), ref("new", f"{RDEP}/animal_depth.tsv"), ref("old", f"{RDEP}/animal_depth.tsv"))

# ---- 3. cross-species (M12e1 C2, M12e2)
c4 = {s: pd.read_csv(path(s, f"{XSP}/C4_TF_overlap_concordance.csv")) for s in ("new", "old")}
xs = {s: open(path(s, f"{XSP}/summary.txt")).read() for s in ("new", "old")}
rc = lambda s: ref(s, f"{XSP}/C4_TF_overlap_concordance.csv")
rx2 = lambda s: ref(s, f"{XSP}/summary.txt")
for lab, pat in (("mgi", r"MGI curated common universe: (\d+); Spearman rho=([-\d.]+), p=([\d.]+)"),
                 ("uppercase", r"uppercase common universe: (\d+); Spearman rho=([-\d.]+), p=([\d.]+)")):
    n_, o_ = re.search(pat, xs["new"]).groups(), re.search(pat, xs["old"]).groups()
    put(f"crossspecies.{lab}.n_common", int(n_[0]), int(o_[0]), rx2("new"), rx2("old"))
    put(f"crossspecies.{lab}.spearman_rho", float(n_[1]), float(o_[1]), rx2("new"), rx2("old"))
    put(f"crossspecies.{lab}.spearman_p", float(n_[2]), float(o_[2]), rx2("new"), rx2("old"))
put("crossspecies.mgi.same_direction", f"{int(c4['new'].same_direction.sum())}/{len(c4['new'])}",
    f"{int(c4['old'].same_direction.sum())}/{len(c4['old'])}", rc("new"), rc("old"))
c3 = pd.read_csv(path("old", f"{F6}/C3_human_diff.csv"))
c3f = os.path.join(RERUN, "inputs_frozen", F6, "C3_human_diff.csv")
SRC["frozen:C3_human_diff.csv"] = {"path": os.path.relpath(c3f, os.path.dirname(ANALYSIS)), "md5": hashlib.md5(open(c3f, "rb").read()).hexdigest()}
assert SRC["frozen:C3_human_diff.csv"]["md5"] == SRC[f"old:{F6}/C3_human_diff.csv"]["md5"]
put("crossspecies.human_nominal_p_lt_0.05", c3.loc[c3.p_mwu < 0.05, "TF"].tolist(), c3.loc[c3.p_mwu < 0.05, "TF"].tolist(),
    "frozen:C3_human_diff.csv", ref("old", f"{F6}/C3_human_diff.csv"), "human side not rerun (frozen copy = original)")
c2 = {s: pd.read_csv(path(s, f"{F6}/C2_mouse_diff.csv")) for s in ("new", "old")}
path("new", f"{F6}/C2_mouse_diff_regulon_perm.csv"); path("old", f"{F6}/C2_mouse_diff_regulon_perm.csv")
rc2 = lambda s: ref(s, f"{F6}/C2_mouse_diff.csv")
for col in ("p_mdx52", "p_mdx23"):
    put(f"c2.n_perm_{col}_lt_0.05", int((c2["new"][col] < 0.05).sum()), int((c2["old"][col] < 0.05).sum()), rc2("new"), rc2("old"),
        "permutation p of 4 vs 4 animal means; new: exact p over the 70 splits (M12e1 since the audit of 2026-10-22, stage3_supp_data_audit.md); old: 5,000 shuffles, below 2/70 only through floating-point ties (stage3_regulon_followups.md)")
put("c2.min_attainable_exact_p_4v4", 2 / 70, 2 / 70, "", "", "two-sided exact permutation test over the 70 splits of 8 animals")
put("c2.n_p_below_2_of_70", int((c2["new"][["p_mdx52", "p_mdx23"]] < 2 / 70 - 1e-12).sum().sum()),
    int((c2["old"][["p_mdx52", "p_mdx23"]] < 2 / 70 - 1e-12).sum().sum()), rc2("new"), rc2("old"))

# ---- 4. G11b target overlap (M12b): file identity only (values are read by the figure task, R17)
for rel in ("G11b_target_overlap_candidates13.tsv", "G11b_target_overlap_all192.tsv"):
    path("new", f"{LC}/{rel}"); path("old", f"{LC}/{rel}")

dst = os.path.join(NEW, LC, "M12_followup_values.json")
json.dump(out, open(dst, "w"), indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(f"{len(V)} values, {len(SRC)} source files -> {dst}")
