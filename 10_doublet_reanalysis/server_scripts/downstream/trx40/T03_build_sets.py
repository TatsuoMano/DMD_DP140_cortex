#!/usr/bin/env python3
"""T03 (part 1): MAGMA set files of the re-derived signature and the detection-matched control sets (stage 2 wave 2, 2026-10-21).
Merges, without changing their rules, two scripts of the code release:
  06_gene_sets_genetics/scdrs_magma_mgi/analysis_build_mgi_inputs.py, section "136-gene MAGMA set by strict Entrez"
     -> sig_mgi.set (whole signature) and sig_dirs_mgi.set (Down, Up): strict 1:1 human Entrez of the mouse gene in the MGI
        map, kept only when the Entrez is in NCBI37.3.gene.loc; mapping table
  06_gene_sets_genetics/scdrs_scz_bd/build_magma_control_sets.py (local, run with --exclude-entrez on 2026-10-06)
     -> expressed_entrez.txt, sets_observed.set (EXPRESSED and the signature sets), sets_random_all.set and
        sets_random_down.set (1,000 detection-matched random sets each, numpy default_rng(20261005), 20 quantile bins of the
        detection (pct.1 + pct.2) / 2 of the cell-wise mdx23 vs mdx52 table, universe = cell-wise genes with pseudo-bulk
        baseMean >= 5, MHC-region Entrez removed before binning), control_build_summary.json
Changes (DR): inputs are files given on the command line (the stage-2 outputs of the variant: L02 cell-wise table, L03 DESeq2
table, L02w signature with its signature_summary.json), never the old analysis folders; the asserted counts (7,687 universe;
136/113/23) come from signature_summary.json (the universe size is written, and asserted only in replay); the set names carry
no counts in main (DP140_loss, DP140_Down, DP140_Up, R_all_0001.., R_down_0001..; addendum 1 A6 D-d) and the old names in replay
(DP140_loss_136, DP140_Down_113, DP140_Up_23, R136_.., R113_..), so that replay output is byte-comparable with 2026-09-24 and
2026-10-06; an empty signature direction writes an empty set and is reported (no random sets are drawn for an empty set).
Wave-2 fixes (audit review F07, 2026-10-21): --exclude-entrez none builds the control sets WITH the MHC region, as
build_magma_control_sets.py without --exclude-entrez wrote ctrl/ on 2026-10-05 (same universe, bins, seed and draw order;
nothing excluded), and --controls-only skips part 1 (the signature set files, written by the first call into sets/). T03 runs
it a second time into sets_MHC/ so that M13c has producers on new data.
Usage: T03_build_sets.py --cw ... --pb ... --signature ... --summary ... --map orthology_map.tsv --gene-loc NCBI37.3.gene.loc
       --exclude-entrez mhc.txt|none --mode main|replay --out DIR [--controls-only]"""
import argparse, csv, json, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for k in ["cw", "pb", "signature", "summary", "map", "gene-loc", "exclude-entrez", "out"]:
    ap.add_argument("--" + k, required=True)
ap.add_argument("--mode", choices=["main", "replay"], required=True)
ap.add_argument("--controls-only", action="store_true")
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True)
for f in ["sig_mgi.set", "sig_dirs_mgi.set", "sets_observed.set", "expressed_entrez.txt", "sets_random_all.set", "sets_random_down.set"]:
    assert not os.path.exists(os.path.join(A.out, f)), "refusing to overwrite " + f
REPLAY = A.mode == "replay"
N = dict(all="DP140_loss_136", down="DP140_Down_113", up="DP140_Up_23", rall="R136", rdown="R113") if REPLAY else \
    dict(all="DP140_loss", down="DP140_Down", up="DP140_Up", rall="R_all", rdown="R_down")
SS = json.load(open(A.summary))
F3 = pd.read_csv(A.signature).drop_duplicates("gene"); F3 = F3[F3.dp140_effect != "NS"]
sig = {"all": set(F3.gene), "down": set(F3[F3.dp140_effect == "DP140_loss_Down"].gene), "up": set(F3[F3.dp140_effect == "DP140_loss_Up"].gene)}
assert (len(sig["down"]), len(sig["up"])) == (SS["n_down"], SS["n_up"]), ("signature counts differ from signature_summary.json", len(sig["down"]), len(sig["up"]), SS)
if REPLAY:
    assert (len(sig["all"]), len(sig["down"]), len(sig["up"])) == (136, 113, 23)

# ---- part 1: strict Entrez sets in NCBI37.3 (analysis_build_mgi_inputs.py, 136-gene section) ----
M = list(csv.DictReader(open(A.map), delimiter="\t")); mouse2row = {r["gene"]: r for r in M}
if A.controls_only:   # the second call (sets_MHC/): the signature set files were written by the first call
    rows, sets = [], {"all": [], "down": [], "up": []}
else:
    loc_ez = {p[0] for p in (l.split() for l in open(A.gene_loc)) if len(p) >= 6}
    rows, sets = [], {"all": [], "down": [], "up": []}
    for _, r in pd.read_csv(A.signature).iterrows():
        if r["dp140_effect"] not in ("DP140_loss_Down", "DP140_loss_Up"):
            continue
        g = r["gene"]; m = mouse2row.get(g); ez = m["strict_human_entrez"] if m else ""
        use = bool(ez) and ez in loc_ez
        rows.append(dict(gene=g, direction=r["dp140_effect"], strict_human_entrez=ez, in_gene_loc=use,
                         status=("used" if use else "no strict 1:1 ortholog" if not ez else "ortholog Entrez not in NCBI37.3")))
        if use:
            sets["all"].append(ez); sets["down" if r["dp140_effect"] == "DP140_loss_Down" else "up"].append(ez)
    with open(os.path.join(A.out, "sig_mgi.set"), "w") as o:
        o.write(N["all"] + " " + " ".join(sets["all"]) + "\n")
    with open(os.path.join(A.out, "sig_dirs_mgi.set"), "w") as o:
        o.write(N["down"] + " " + " ".join(sets["down"]) + "\n")
        o.write(N["up"] + " " + " ".join(sets["up"]) + "\n")
    pd.DataFrame(rows).to_csv(os.path.join(A.out, "sig_mapping.tsv"), sep="\t", index=False)

# ---- part 2: controls (build_magma_control_sets.py with --exclude-entrez) ----
PB = pd.read_csv(A.pb).drop_duplicates("gene"); CW = pd.read_csv(A.cw).drop_duplicates("gene")
MAP = pd.read_csv(A.map, sep="\t")
expr5 = set(PB.query("baseMean >= 5").gene)
U = CW[CW.gene.isin(expr5)].copy(); U["det"] = (U["pct.1"] + U["pct.2"]) / 2
if REPLAY:
    assert len(U) == 7687, len(U)
ent = MAP.dropna(subset=["strict_human_entrez"]).set_index("gene")["strict_human_entrez"]
ent = ent[~ent.index.duplicated()].astype(int).astype(str)
U["entrez"] = U.gene.map(ent)
EXCL = set() if A.exclude_entrez == "none" else set(open(A.exclude_entrez).read().split())   # none: WITH the MHC region (F07)
n_excl = int(U.entrez.isin(EXCL).sum()); U = U[~U.entrez.isin(EXCL)].copy()
U["bin"] = pd.qcut(U.det.rank(method="first"), 20, labels=False)
Um = U.dropna(subset=["entrez"])
open(os.path.join(A.out, "expressed_entrez.txt"), "w").write("\n".join(Um.entrez) + "\n")
with open(os.path.join(A.out, "sets_observed.set"), "w") as o:
    o.write("EXPRESSED " + " ".join(Um.entrez) + "\n")
    for k in ("all", "down", "up"):
        e = ent.reindex(sorted(sig[k])).dropna(); o.write(N[k] + " " + " ".join(e) + "\n")
summary = {"mode": A.mode, "names": N, "controls_only": A.controls_only, "mhc_region": "included" if A.exclude_entrez == "none" else "excluded", "universe": len(U), "universe_with_strict_entrez": len(Um), "excluded_by_entrez_list": n_excl,
           "exclude_list": A.exclude_entrez, "signature": {k: len(v) for k, v in sig.items()},
           "strict_entrez_in_gene_loc": {k: len(v) for k, v in sets.items()},
           "inputs": {k: getattr(A, k.replace("-", "_")) for k in ["cw", "pb", "signature", "summary", "map", "gene-loc", "exclude-entrez"]}}
rng = np.random.default_rng(20261005)
for name, key in (("all", "rall"), ("down", "rdown")):
    g = sig[name]; obs = Um[Um.gene.isin(g)]; comp = obs.bin.value_counts().sort_index()
    pool = Um[~Um.gene.isin(sig["all"])]
    summary[f"set_{name}_in_universe_with_entrez"] = len(obs); summary[f"set_{name}_not_in_universe"] = [x for x in g if x not in set(U.gene)]
    fn = os.path.join(A.out, f"sets_random_{name}.set")
    with open(fn, "w") as o:
        if len(obs) == 0:
            summary[f"random_{name}"] = "not drawn: empty set"; continue
        for i in range(1, 1001):
            draw = []
            for b, n in comp.items():
                cand = pool[pool.bin == b].entrez.values
                draw.extend(rng.choice(cand, size=n, replace=False))
            o.write(f"{N[key]}_{i:04d} " + " ".join(draw) + "\n")
    summary[f"random_{name}_size"] = int(comp.sum()); summary[f"random_{name}_bins"] = {int(b): int(n) for b, n in comp.items()}
json.dump(summary, open(os.path.join(A.out, "control_build_summary.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if "bins" not in k and k != "inputs"}, indent=1))
