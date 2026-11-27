#!/usr/bin/env python3
"""M11 (RERUN_PLAN.md 5-3; code release GAPS 26; audit stage-2 core review F08): writer of the PN_L6_Htr2c receiver delta
table that Figure 6a-c, Supplementary Data 12 and C1 item 6 read, from the L10 CellChat tables in the mirror of $DR_VARIANT.

Inputs (placed by M00 from the server step L10, rerun/dr_fetch_map.tsv):
  2026-09-07_cellchat_rerun/data/tables/communication_{WT,mdx23,mdx52}.csv   subsetCommunication() of each genotype
  2026-09-07_cellchat_rerun/data/L10_types.tsv                               types of the fit (required outside the
                                                                             replay mirrors; absent when the mirror holds
                                                                             the 2026-09-07 tables)
Outputs (mirror):
  2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv
      columns ligand, receptor, source, target, pathway_name, x52_WT, x52_mdx52, x23_WT, x23_mdx23, delta52, delta23
  2026-09-07_cellchat_rerun/data/M11_pathway_table_PN_L6_Htr2c.tsv   pathway table onto PN_L6_Htr2c with the arithmetic of
      07_communication_regulons/lookup/L15_cellchat_pathway_table.py (unrounded, %.17g); the old table is
      Manuscript/Reviews/nc_rebuild_2026-09-28/lookup/L15_cellchat_pathway_table.tsv
  2026-09-07_cellchat_rerun/data/M11_receiver_delta_summary.json     counts, senders, types left out of L10, input md5

Definition (the 2025-10 writer was not kept, GAPS 26; reconstructed on 2026-10-21 and checked: applied to the 2026-09-07
CellChat tables, which reproduce the 2025-10 run exactly (validate_rerun.py), it reproduces the 2025-10
PN_receiver_delta_tables.csv in rows, keys, row order, pathway names and blanks, every value within 1.03e-15, the CSV
round trip of 15-digit values):
  rows   every interaction (ligand, receptor, source, target) with target PN_L6_Htr2c in at least one genotype, in the order
         of first appearance in the concatenation of the WT, mdx52 and mdx23 tables (each in its own row order); a key must
         be unique within a genotype and carry one pathway_name across the genotypes
  x52_WT = x23_WT = WT prob; x52_mdx52 = mdx52 prob; x23_mdx23 = mdx23 prob; blank when the genotype did not retain the
         interaction (filterCommunication)
  delta52 = x52_mdx52 - x52_WT; delta23 = x23_mdx23 - x23_WT; blank when either side is blank
Types left out of L10 (DR_EXCLUDED_TYPES, L10_types.tsv) have no row; nothing is filled with zeros. Values are written
with full precision (repr), the old table with R's 15 digits.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, json, math, hashlib
from collections import defaultdict
import pandas as pd

TARGET = "PN_L6_Htr2c"
GENOS = ("WT", "mdx23", "mdx52")
ORDER = ("WT", "mdx52", "mdx23")           # order of first appearance of the 2025-10 table
K = ["ligand", "receptor", "source", "target"]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def build(tables):
    """tables: genotype -> communication DataFrame. Returns the delta table (DataFrame)."""
    pn = {}
    for g, t in tables.items():
        miss = [c for c in K + ["pathway_name", "prob"] if c not in t.columns]
        if miss:
            raise SystemExit(f"M11: communication_{g}.csv lacks columns {miss}")
        p = t[t["target"] == TARGET].reset_index(drop=True)
        if p.duplicated(K).any():
            raise SystemExit(f"M11: duplicate (ligand, receptor, source, target) onto {TARGET} in {g}")
        pn[g] = p
    cat = pd.concat([pn[g] for g in ORDER], ignore_index=True)
    if (cat.groupby(K)["pathway_name"].nunique() > 1).any():
        raise SystemExit("M11: an interaction carries different pathway names across genotypes")
    keys = cat.drop_duplicates(K)[K + ["pathway_name"]].reset_index(drop=True)
    idx = pd.MultiIndex.from_frame(keys[K])
    prob = {g: pn[g].set_index(K)["prob"].astype(float) for g in GENOS}
    out = keys.copy()
    out["x52_WT"] = prob["WT"].reindex(idx).values
    out["x52_mdx52"] = prob["mdx52"].reindex(idx).values
    out["x23_WT"] = prob["WT"].reindex(idx).values
    out["x23_mdx23"] = prob["mdx23"].reindex(idx).values
    out["delta52"] = out["x52_mdx52"] - out["x52_WT"]
    out["delta23"] = out["x23_mdx23"] - out["x23_WT"]
    return out


def pathway_table(d):
    """L15_cellchat_pathway_table.py arithmetic: jointly scored = both deltas numeric; per pathway the mean of each delta;
    abs_contrast = |mean d52| - |mean d23| (Dp140-specificity), signed_diff = mean d52 - mean d23."""
    joint = d.dropna(subset=["delta52", "delta23"])
    by = defaultdict(list)
    for r in joint.itertuples():
        by[r.pathway_name].append((float(r.delta52), float(r.delta23)))
    tab = []
    for p, v in by.items():
        m52 = sum(a for a, b in v) / len(v); m23 = sum(b for a, b in v) / len(v)
        tab.append(dict(pathway=p, n_joint=len(v), mean_d23=m23, mean_d52=m52, abs_contrast=abs(m52) - abs(m23), signed_diff=m52 - m23))
    tab.sort(key=lambda t: -t["abs_contrast"])
    for i, t in enumerate(tab):
        t["rank_abs"] = i + 1
    for i, t in enumerate(sorted(tab, key=lambda t: t["signed_diff"])):
        t["rank_signed"] = i + 1
    allp = defaultdict(lambda: [0, 0, 0])
    for r in d.itertuples():
        a = allp[r.pathway_name]; a[0] += 1
        a[1] += not math.isnan(r.delta23); a[2] += not math.isnan(r.delta52)
    for t in tab:
        t["n_rows"], t["n_scored_mdx23"], t["n_scored_mdx52"] = allp[t["pathway"]]
    cols = ["rank_abs", "rank_signed", "pathway", "n_joint", "n_scored_mdx23", "n_scored_mdx52", "n_rows",
            "mean_d23", "mean_d52", "abs_contrast", "signed_diff"]
    return pd.DataFrame(tab, columns=cols), len(joint)


def main():
    tdir = DR.mirror("2026-09-07_cellchat_rerun/data/tables")
    files = {g: os.path.join(tdir, f"communication_{g}.csv") for g in GENOS}
    tables = {g: pd.read_csv(f, keep_default_na=True) for g, f in files.items()}
    types_f = DR.mirror("2026-09-07_cellchat_rerun/data/L10_types.tsv", must_exist=False)
    types = None
    if os.path.exists(types_f):
        types = pd.read_csv(types_f, sep="\t")
        inc = set(types.loc[types.status.str.startswith("included"), "cell_type"])
        if TARGET not in inc:
            raise SystemExit(f"M11: {TARGET} is not an included type of L10 ({types_f})")
        for g, t in tables.items():
            bad = sorted((set(t.source) | set(t.target)) - inc)
            if bad:
                raise SystemExit(f"M11: communication_{g}.csv names types that L10 did not include: {bad}")
    elif DR.VARIANT not in DR.REPLAY_VARIANTS:
        raise SystemExit(f"M11: {types_f} missing; outside the replay mirrors the L10 type table is required")
    d = build(tables)
    out_delta = DR.mirror("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv", must_exist=False)
    for p in (out_delta,):
        if os.path.exists(p):
            raise SystemExit(f"M11: {p} exists; outputs are never overwritten (move it first)")
    os.makedirs(os.path.dirname(out_delta), exist_ok=True)
    d.to_csv(out_delta, index=False)          # NaN -> blank, floats as repr (full precision)
    pt, n_joint = pathway_table(d)
    out_dir = DR.out("2026-09-07_cellchat_rerun/data")
    pt.to_csv(os.path.join(out_dir, "M11_pathway_table_PN_L6_Htr2c.tsv"), sep="\t", index=False, float_format="%.17g")
    summ = dict(variant=DR.VARIANT, target=TARGET, n_rows=len(d), n_delta52=int(d.delta52.notna().sum()),
                n_delta52_lower=int((d.delta52 < 0).sum()), n_delta23=int(d.delta23.notna().sum()), n_joint=n_joint,
                senders=sorted(d.source.unique()), top3_abs_contrast=pt.pathway.head(3).tolist(),
                l10_types=None if types is None else types.to_dict(orient="records"),
                inputs={os.path.relpath(f, DR.MIRROR): md5(f) for f in files.values()},
                outputs={os.path.relpath(out_delta, DR.MIRROR): md5(out_delta)})
    json.dump(summ, open(os.path.join(out_dir, "M11_receiver_delta_summary.json"), "w"), indent=1)
    print(f"{DR.VARIANT}: {len(d)} interactions onto {TARGET} ({summ['n_delta52']} scored in mdx52, {summ['n_delta52_lower']} lower; "
          f"{n_joint} jointly scored); top 3 by Dp140-specificity: {', '.join(summ['top3_abs_contrast'])}")


if __name__ == "__main__":
    main()
