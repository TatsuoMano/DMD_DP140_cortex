#!/usr/bin/env python3
"""M12t: the nucleus-level linear mixed model of M12a (G11a) on each of the ten AUCell seeds of L11s (stage 3, 2026-10-22;
review record stage3_lmm_seeds; preregistration addendum 8).

M12a (07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py) fits, for each of the 192 regulons and
the two contrasts (mdx23 vs mdx52, mdx23 vs WT), AUC ~ genotype + (1 | animal) by REML (statsmodels MixedLM, the highest
REML log-likelihood of lbfgs, powell and nm with a finite SE), with the Wald z p and a t p with 6 df, and BH q over the 192
regulons within each contrast. M12a has no function for this model: its tests are module-level statements, so they cannot
be imported without running the whole script. To keep the computation exactly that of M12a, this step runs M12a itself,
unchanged, once per seed (runpy.run_path of the retargeted copy), with a drpaths module whose mirror() and out() send the
three paths that M12a asks for to the seed:
  the per-nucleus AUCell table of L11            -> F6_SCENIC/L11s/seed<seed>/<the same file name>
  the F6_SCENIC folder (F6C_per_mouse_AUC.csv,  -> F6_SCENIC/L11s/seed<seed>/ (the per-animal means and the server R limma
    F6_limma_dp140_regulon_stats.csv)              table of the same seed, so that M12a's same-run checks stay same-run checks)
  the LC output folder                           -> <mirror>/_run_logs/M12t/seed<seed>/ (scratch; M12a's three files)
The three paths are read from M12a's source (its DR.mirror and DR.out calls); the step stops if M12a asks for anything else
or uses another drpaths name than install_guard, mirror, out, expected_n and VARIANT. Every other drpaths name is the real
one, and the run-time guard is the real guard (installed once by this script). No number of M12a is retyped here.

A regulon without a usable fit (no optimizer with a finite SE) gets NaN in every lmm_* value from M12a's own fit block, and
M12a's BH enters its p as 1 (fillna(1)); but M12a then asserts that every regulon has a mixed-model p and ranks the p values
as integers, which a NaN breaks (on the main data every fit had a finite SE). A seed on which the unchanged M12a stops at that
assertion is run once more with these two guard lines relaxed (the assertion without lmm_p_wald; the ranks with NaN last) and
only then; no computed value changes. The summary marks the seed (m12a.mode_per_seed) and names the regulon (lmm_no_fit).

In a seed other than 20261020 the column candidate13 of M12a marks the regulons at nominal limma p<0.05 with that seed
(M12a defines it from the limma table it reads); for 20261020 these are the nine regulons of the paper.

Checks (the step stops on failure):
  1. seed 20261020 (the fixed seed of L11) reproduces the main G11a outputs of M12a (2026-09-29_cellwise_primary/results/LC/):
     G11a_regulon_cellwise_all.tsv, G11a_regulon_cellwise_candidates13.tsv and G11a_log.txt byte for byte
  2. per seed, M12a's own checks (per-animal means against F6C_per_mouse_AUC.csv of the seed, max |diff| <= 1e-9; its limma
     re-implementation against the server R limma table of the seed)
  3. per seed, the Wilcoxon p and q (both contrasts), the nucleus mean difference and the limma p of M12a equal those of
     M12s (L11s/seeds_new_nuclei.tsv, an independent script) to the six significant digits that M12a writes (rel 5e-6)
Outputs (main mirror; refused if present, unless --force; run_local.py --redo moves them first):
  2026-04-27_results_inventory/F6_SCENIC/L11s/lmm_seed<seed>.tsv   (10) M12a's G11a_regulon_cellwise_all.tsv of the seed (byte
                                                                   copy: all columns of M12a; the mixed model is lmm_*)
  2026-04-27_results_inventory/F6_SCENIC/L11s/lmm_seeds_summary.json  per seed and contrast: regulons at Wald q<0.05 (n,
                                                                   names), at t6 q<0.05, at nominal Wald p<0.05, convergence;
                                                                   Elk4, Hivep2 and Zfp148; ranges over the seeds; checks
  2026-04-27_results_inventory/F6_SCENIC/L11s/lmm_seeds_summary.tsv   one row per seed and contrast
Run (main only; python3.13 with statsmodels 0.14.6, as M12a):
  python3 rerun/run_local.py --variant main --steps M12t
  (by hand: DR_VARIANT=main python3.13 rerun/scripts/new/M12t_lmm_seed_sweep.py)
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, ast, json, time, types, runpy, shutil, hashlib, argparse, traceback
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
if DR.VARIANT != "main":
    raise SystemExit(f"M12t: the ten-seed AUCell tables (L11s) are fetched into the main mirror only (DR_VARIANT={DR.VARIANT})")
import statsmodels
if statsmodels.__version__ != "0.14.6":
    raise SystemExit(f"M12t: run with python3.13 and statsmodels 0.14.6, as M12a (this interpreter has statsmodels {statsmodels.__version__})")

M12A = os.path.join(DR.script_dir("07_communication_regulons/cellwise_primary_LC"), "analysis_lc_regulon_cellwise.py")
SW = DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11s")
L11 = json.load(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11_aucell_run.json")))
SWEEP = json.load(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11s/L11s_sweep.json")))
M12S_TSV = DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11s/seeds_new_nuclei.tsv")
G11A_DIR = DR.mirror("2026-09-29_cellwise_primary/results/LC")
G11A_FILES = ("G11a_regulon_cellwise_all.tsv", "G11a_regulon_cellwise_candidates13.tsv", "G11a_log.txt")
AUC_NAME = "mouse_auc_matrix_with_loom_counts.csv.gz"
FOCUS = ["Elk4(+)", "Hivep2(+)", "Zfp148(+)"]
CONTRASTS = ["mdx23_vs_mdx52", "mdx23_vs_WT"]
SEEDS = [int(s) for s in SWEEP["seeds"]]
S0 = int(L11["seed"])
assert SEEDS == list(range(S0, S0 + 10)) and int(SWEEP["preregistered_seed"]) == S0, (SEEDS, S0)
assert SWEEP["reproduces_L11"].get("ok") is True, SWEEP["reproduces_L11"]
OUT_T = {s: os.path.join(SW, f"lmm_seed{s}.tsv") for s in SEEDS}
OUT_J, OUT_S = os.path.join(SW, "lmm_seeds_summary.json"), os.path.join(SW, "lmm_seeds_summary.tsv")
for f in list(OUT_T.values()) + [OUT_J, OUT_S]:
    if os.path.exists(f) and not a.force:
        raise SystemExit(f"M12t: {f} exists (--force, or run_local.py --redo)")
SRC = {}


def sha(p, rec=True):
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if rec:
        SRC[os.path.relpath(p, DR.MIRROR)] = h
    return h


# ---- the input and output paths of M12a, read from its source
src = open(M12A).read(); sha(M12A)
tree = ast.parse(src)
calls, names = {"mirror": [], "out": []}, set()
for node in ast.walk(tree):
    if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id == "DR":
        names.add(node.attr)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name) \
            and node.func.value.id == "DR" and node.func.attr in calls:
        assert len(node.args) == 1 and not node.keywords and isinstance(node.args[0], ast.Constant), ast.unparse(node)
        calls[node.func.attr].append(node.args[0].value)
assert names <= {"install_guard", "mirror", "out", "expected_n", "VARIANT"}, f"M12a uses drpaths names this step does not map: {sorted(names)}"
assert len(calls["mirror"]) == 2 and len(calls["out"]) == 1, calls
AUC_REL = [r for r in calls["mirror"] if os.path.basename(r) == AUC_NAME]
F6_REL = [r for r in calls["mirror"] if os.path.basename(r.rstrip("/")) == "F6_SCENIC"]
assert len(AUC_REL) == 1 and len(F6_REL) == 1, calls
AUC_REL, F6_REL, OUT_REL = AUC_REL[0], F6_REL[0], calls["out"][0]
assert os.path.realpath(os.path.join(G11A_DIR)) == os.path.realpath(os.path.join(DR.MIRROR, OUT_REL)), (G11A_DIR, OUT_REL)


def seed_drpaths(seed, scratch):
    """drpaths for one M12a run: the real module except mirror() and out(), which send M12a's three paths to the seed."""
    m = types.ModuleType("drpaths")
    m.__dict__.update({k: v for k, v in DR.__dict__.items() if not k.startswith("__")})
    m.__file__ = DR.__file__
    seed_dir = DR.mirror(f"2026-04-27_results_inventory/F6_SCENIC/L11s/seed{seed}")

    def mirror(rel, must_exist=True):
        if rel == AUC_REL:
            return DR.mirror(f"2026-04-27_results_inventory/F6_SCENIC/L11s/seed{seed}/{AUC_NAME}")
        if rel == F6_REL:
            return seed_dir
        raise SystemExit(f"M12t: M12a asked for {rel!r}, which has no seed copy")

    def out(rel):
        if rel != OUT_REL:
            raise SystemExit(f"M12t: M12a asked for the output folder {rel!r}")
        os.makedirs(scratch, exist_ok=True)
        return scratch
    m.mirror, m.out = mirror, out
    return m


# ---- M12a on each seed
# M12a gives a regulon without a usable fit (no optimizer with a finite SE) NaN in every lmm_* value, lmm_converged False and
# optimizer "none", and its BH enters such a p as 1 (fillna(1)). It then asserts that every regulon has a mixed-model p and
# ranks the p values as integers, which a NaN breaks; on the main data every fit had a finite SE. A seed on which the unchanged
# M12a stops at that assertion is run once more with the two guard lines below relaxed, and only then; no computed value
# changes (the fit, the p values and the BH are M12a's lines), and the seed is marked in the summary (m12a_mode, lmm_no_fit).
GUARD = [
    ('assert T[["wilcox_p", "lmm_p_wald", "limma_p"]].notna().all().all()',
     'assert T[["wilcox_p", "limma_p"]].notna().all().all()   # M12t: a regulon without a mixed-model fit keeps the NaN of the fit block'),
    ('T[k.replace("_p", "_rank").replace("_wald", "")] = T[k].rank(method="min").astype(int)',
     'T[k.replace("_p", "_rank").replace("_wald", "")] = T[k].rank(method="min", na_option="bottom").astype(int)   # M12t: NaN ranked last'),
]
for old, _ in GUARD:
    assert src.count(old) == 1, f"M12t: guard line of M12a not found once: {old}"
SRC_RELAXED = src
for old, new in GUARD:
    SRC_RELAXED = SRC_RELAXED.replace(old, new)
CODE_RELAXED = compile(SRC_RELAXED, M12A, "exec")
runs, logs, mode = {}, {}, {}
t_all = time.time()
real = sys.modules["drpaths"]


def run_m12a(seed, scratch, relaxed):
    if os.path.isdir(scratch):   # file by file with absolute paths (shutil.rmtree unlinks relative to a dir fd, which the guard resolves against the cwd)
        for f in os.listdir(scratch):
            os.remove(os.path.join(scratch, f))
    sys.modules["drpaths"] = seed_drpaths(seed, scratch)
    try:
        if relaxed:
            exec(CODE_RELAXED, {"__name__": f"M12a_seed{seed}", "__file__": M12A, "__builtins__": __builtins__})
        else:
            runpy.run_path(M12A, run_name=f"M12a_seed{seed}")
    finally:
        sys.modules["drpaths"] = real


for s in SEEDS:
    scratch = os.path.join(DR.MIRROR, "_run_logs", "M12t", f"seed{s}")
    for f in ("F6C_per_mouse_AUC.csv", "F6_limma_dp140_regulon_stats.csv", AUC_NAME):
        sha(os.path.join(SW, f"seed{s}", f))
    print(f"== M12a on seed {s} ({'fixed seed of L11' if s == S0 else 'sweep'})", flush=True)
    t0 = time.time()
    try:
        run_m12a(s, scratch, relaxed=False)
        mode[s] = "unchanged"
    except AssertionError as e:
        last = traceback.extract_tb(e.__traceback__)[-1]
        if not (os.path.realpath(last.filename) == os.path.realpath(M12A) and last.line.strip() == GUARD[0][0]):
            raise
        print(f"   seed {s}: M12a stopped at its check that every regulon has a mixed-model p; run again with the guard relaxed", flush=True)
        run_m12a(s, scratch, relaxed=True)
        mode[s] = "guard relaxed (a regulon without a mixed-model fit)"
    for f in G11A_FILES:
        assert os.path.exists(os.path.join(scratch, f)), f"M12a wrote no {f} for seed {s}"
    runs[s] = scratch
    logs[s] = open(os.path.join(scratch, "G11a_log.txt")).read().rstrip("\n").split("\n")
    print(f"   seed {s}: {time.time() - t0:.0f} s ({mode[s]})", flush=True)
assert mode[S0] == "unchanged", mode[S0]

# ---- check 1: the fixed seed reproduces the main G11a outputs of M12a
repro = {}
for f in G11A_FILES:
    a_, b_ = sha(os.path.join(runs[S0], f), rec=False), sha(os.path.join(G11A_DIR, f))
    repro[f] = dict(seed_run_sha256=a_, main_sha256=b_, identical=a_ == b_)
repro["ok"] = all(v["identical"] for v in repro.values())
print("reproduction of the main G11a by seed", S0, json.dumps({k: v["identical"] for k, v in repro.items() if k != "ok"}), flush=True)
if not repro["ok"]:
    raise SystemExit(f"M12t: seed {S0} does not reproduce the main G11a outputs of M12a byte for byte: {repro}")

# ---- check 3: Wilcoxon, mean difference and limma p against M12s (independent script)
m12s = pd.read_csv(M12S_TSV, sep="\t"); m12s = m12s[m12s.nuclei_set == "new_3298"]
cross = {}
tabs = {}
for s in SEEDS:
    t = pd.read_csv(os.path.join(runs[s], "G11a_regulon_cellwise_all.tsv"), sep="\t")
    tabs[s] = t
    ms = m12s[m12s.seed == s].set_index("regulon")
    assert len(ms) == 192, (s, len(ms))
    d = {}
    for c, comp in (("mdx23_vs_mdx52", "mdx52"), ("mdx23_vs_WT", "WT")):
        tc = t[t.contrast == c].set_index("regulon").loc[ms.index]
        pairs = [("wilcox_p", f"wilcox_p_{comp}"), ("wilcox_q", f"wilcox_q_{comp}"), ("mean_diff", f"cw_mean_diff_{comp}")]
        if comp == "mdx52":
            pairs.append(("limma_p", "limma_p"))
        for x, y in pairs:
            u, v = tc[x].to_numpy(float), ms[y].to_numpy(float)
            ok = bool(np.isclose(u, v, rtol=5e-6, atol=0).all())
            d[f"{c}:{x}"] = dict(max_rel_diff=float(np.max(np.abs(u - v) / np.maximum(np.abs(v), 1e-300))), ok=ok)
    cross[str(s)] = d
    if not all(v["ok"] for v in d.values()):
        raise SystemExit(f"M12t: seed {s}: M12a and M12s disagree beyond six significant digits: {d}")
print("M12a against M12s (Wilcoxon p and q, mean difference, limma p): all seeds within six significant digits", flush=True)


# ---- summaries
short = lambda r: r.replace("(+)", "")


def per_contrast(t, c):
    tc = t[t.contrast == c]
    wq = tc[tc.lmm_q_wald < 0.05].sort_values("lmm_q_wald"); tq = tc[tc.lmm_q_t6 < 0.05].sort_values("lmm_q_t6")
    comp = c.split("_vs_")[1]
    foc = {}
    for r in FOCUS:
        x = tc.set_index("regulon").loc[r]
        foc[r] = dict(lmm_beta=float(x.lmm_beta), lmm_se=float(x.lmm_se), lmm_z=float(x.lmm_z), lmm_p_wald=float(x.lmm_p_wald),
                      lmm_q_wald=float(x.lmm_q_wald), lmm_p_t6=float(x.lmm_p_t6), lmm_q_t6=float(x.lmm_q_t6),
                      lmm_rank_wald=int(x.lmm_rank), lmm_var_animal=float(x.lmm_var_animal), lmm_var_resid=float(x.lmm_var_resid),
                      lmm_converged=bool(x.lmm_converged), lmm_optimizer=str(x.lmm_optimizer), lmm_warnings=str(x.lmm_warnings),
                      mean_diff=float(x.mean_diff), wilcox_q=float(x.wilcox_q), limma_logFC=float(x.limma_logFC), limma_p=float(x.limma_p))
    return dict(
        lmm_wald_q05_n=int(len(wq)), lmm_wald_q05=[short(r) for r in wq.regulon],
        lmm_wald_q05_lower_in_comparator=int((wq.mean_diff > 0).sum()), lmm_wald_q05_higher_in_comparator=int((wq.mean_diff < 0).sum()),
        lmm_t6_q05_n=int(len(tq)), lmm_t6_q05=[short(r) for r in tq.regulon],
        lmm_wald_p05_n=int((tc.lmm_p_wald < 0.05).sum()), lmm_t6_p05_n=int((tc.lmm_p_t6 < 0.05).sum()),
        lmm_wald_q_min=float(tc.lmm_q_wald.min()), lmm_t6_q_min=float(tc.lmm_q_t6.min()),
        lmm_converged_n=int(tc.lmm_converged.sum()),
        lmm_no_fit=[short(r) for r in tc.regulon[tc.lmm_optimizer == "none"]],
        lmm_boundary_n=int((tc.lmm_var_animal < 1e-6 * tc.lmm_var_resid).sum()),
        lmm_optimizer=tc.lmm_optimizer.value_counts().sort_index().to_dict(),
        wilcox_q05_n=int((tc.wilcox_q < 0.05).sum()), limma_p05_n=int((tc.limma_p < 0.05).sum()),
        comparator=comp, focus=foc)


per_seed = {str(s): {c: per_contrast(tabs[s], c) for c in CONTRASTS} for s in SEEDS}
across = {}
for c in CONTRASTS:
    P = [per_seed[str(s)][c] for s in SEEDS]
    hits = pd.Series([r for p in P for r in p["lmm_wald_q05"]]).value_counts()
    rng = lambda k: [min(p[k] for p in P), max(p[k] for p in P)]
    foc = {}
    for r in FOCUS:
        v = [p["focus"][r] for p in P]
        foc[r] = dict(lmm_q_wald_range=[min(x["lmm_q_wald"] for x in v), max(x["lmm_q_wald"] for x in v)],
                      lmm_q_t6_range=[min(x["lmm_q_t6"] for x in v), max(x["lmm_q_t6"] for x in v)],
                      lmm_p_wald_range=[min(x["lmm_p_wald"] for x in v), max(x["lmm_p_wald"] for x in v)],
                      lmm_p_t6_range=[min(x["lmm_p_t6"] for x in v), max(x["lmm_p_t6"] for x in v)],
                      lmm_beta_range=[min(x["lmm_beta"] for x in v), max(x["lmm_beta"] for x in v)],
                      seeds_lmm_q_wald_below_005=[s for s, x in zip(SEEDS, v) if x["lmm_q_wald"] < 0.05],
                      seeds_lmm_q_t6_below_005=[s for s, x in zip(SEEDS, v) if x["lmm_q_t6"] < 0.05],
                      seeds_lmm_p_wald_below_005=[s for s, x in zip(SEEDS, v) if x["lmm_p_wald"] < 0.05],
                      seeds_limma_p_below_005=[s for s, x in zip(SEEDS, v) if x["limma_p"] < 0.05],
                      lmm_beta_same_sign_all=bool(len({np.sign(x["lmm_beta"]) for x in v}) == 1),
                      converged_all=bool(all(x["lmm_converged"] for x in v)))
    across[c] = dict(lmm_wald_q05_n_range=rng("lmm_wald_q05_n"), lmm_t6_q05_n_range=rng("lmm_t6_q05_n"),
                     lmm_wald_p05_n_range=rng("lmm_wald_p05_n"), lmm_converged_n_range=rng("lmm_converged_n"),
                     lmm_boundary_n_range=rng("lmm_boundary_n"),
                     lmm_no_fit={str(s): per_seed[str(s)][c]["lmm_no_fit"] for s in SEEDS if per_seed[str(s)][c]["lmm_no_fit"]},
                     regulons_lmm_wald_q05_seed_count={short(k): int(n) for k, n in hits.items()},
                     regulons_lmm_wald_q05_all_seeds=sorted(short(k) for k in hits.index[hits == len(SEEDS)]),
                     focus=foc)

rec = dict(step="M12t", written=time.strftime("%Y-%m-%d %H:%M:%S %z"), seconds=round(time.time() - t_all),
           seeds=SEEDS, fixed_seed=S0, n_nuclei=int(L11["n_nuclei"]), regulons=192, contrasts=CONTRASTS, focus=FOCUS,
           rule=("M12a (G11a) unchanged, run once per seed with its three paths sent to the seed (see the docstring of "
                 "rerun/scripts/new/M12t_lmm_seed_sweep.py): AUC ~ genotype + (1 | animal), REML, statsmodels MixedLM on the "
                 "standardized AUC, the highest REML log-likelihood of lbfgs, powell and nm with a finite SE; Wald z p and t p with "
                 "6 df; BH q over the 192 regulons within each contrast; mean_diff = mdx23 minus comparator (positive = lower in "
                 "the comparator); boundary = animal variance < 1e-6 x residual variance"),
           m12a=dict(script=os.path.relpath(M12A, DR.MIRROR), sha256=SRC[os.path.relpath(M12A, DR.MIRROR)],
                     paths_asked=dict(auc=AUC_REL, f6=F6_REL, out=OUT_REL),
                     mode_per_seed={str(s): mode[s] for s in SEEDS},
                     guard_relaxed=[dict(before=o, after=n) for o, n in GUARD]),
           python=sys.version.split()[0], statsmodels=statsmodels.__version__, pandas=pd.__version__, numpy=np.__version__,
           reproduction_fixed_seed=repro, m12s_crosscheck=cross,
           per_seed=per_seed, across_seeds=across, m12a_log={str(s): logs[s] for s in SEEDS},
           outputs=dict(per_seed_tables={str(s): os.path.relpath(OUT_T[s], DR.MIRROR) for s in SEEDS},
                        summary_tsv=os.path.relpath(OUT_S, DR.MIRROR)),
           sources=SRC)

rows = []
for s in SEEDS:
    for c in CONTRASTS:
        p = per_seed[str(s)][c]
        row = dict(seed=s, fixed_seed=s == S0, contrast=c, lmm_wald_q05_n=p["lmm_wald_q05_n"], lmm_wald_q05=",".join(p["lmm_wald_q05"]),
                   lmm_t6_q05_n=p["lmm_t6_q05_n"], lmm_t6_q05=",".join(p["lmm_t6_q05"]), lmm_wald_p05_n=p["lmm_wald_p05_n"],
                   lmm_t6_p05_n=p["lmm_t6_p05_n"], lmm_converged_n=p["lmm_converged_n"], lmm_boundary_n=p["lmm_boundary_n"],
                   lmm_no_fit=",".join(p["lmm_no_fit"]), m12a_mode=mode[s],
                   wilcox_q05_n=p["wilcox_q05_n"], limma_p05_n=p["limma_p05_n"])
        for r in FOCUS:
            f = p["focus"][r]
            for k in ("lmm_beta", "lmm_p_wald", "lmm_q_wald", "lmm_p_t6", "lmm_q_t6", "limma_p"):
                row[f"{short(r)}_{k}"] = f[k]
        rows.append(row)
for s in SEEDS:
    shutil.copyfile(os.path.join(runs[s], "G11a_regulon_cellwise_all.tsv"), OUT_T[s])
pd.DataFrame(rows).to_csv(OUT_S, sep="\t", index=False, float_format="%.10g")
json.dump(rec, open(OUT_J, "w"), indent=1, default=float)

for c in CONTRASTS:
    A = across[c]
    print(f"{c}: Wald q<0.05 per seed {[per_seed[str(s)][c]['lmm_wald_q05_n'] for s in SEEDS]} "
          f"(range {A['lmm_wald_q05_n_range']}); t6 q<0.05 range {A['lmm_t6_q05_n_range']}; regulons at Wald q<0.05 in any seed "
          f"{A['regulons_lmm_wald_q05_seed_count']}")
    for r in FOCUS:
        F = A["focus"][r]
        print(f"  {short(r):7s} Wald q {F['lmm_q_wald_range'][0]:.3g}..{F['lmm_q_wald_range'][1]:.3g} (q<0.05 in "
              f"{len(F['seeds_lmm_q_wald_below_005'])}/10), t6 q {F['lmm_q_t6_range'][0]:.3g}..{F['lmm_q_t6_range'][1]:.3g} "
              f"(q<0.05 in {len(F['seeds_lmm_q_t6_below_005'])}/10), beta same sign {F['lmm_beta_same_sign_all']}")
print("wrote", OUT_J, OUT_S, "and", len(OUT_T), "per-seed tables")
