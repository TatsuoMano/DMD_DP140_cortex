#!/usr/bin/env python3
"""M15 (RERUN_PLAN.md 5-3; code release GAPS 21): the values of the mouse footnotes c and d of Supplementary Table 1.

Supplementary Table 1 is written by hand in the manuscript; its mouse footnotes quote marker detection in the PN_L6_Htr2c
sub-clusters and in astrocytes. This writer computes every quoted value from the tables of the mirror:
  sub-cluster detection  fraction of nuclei with expression > 0, per kept sub-cluster (sc0-sc3), from the per-nucleus marker
                         columns g_<gene> of the L07 sub-cluster table (PN_L6_Htr2c_subclusters_markers_modules.csv)
  astrocyte Tle4         marker_detection_by_celltype.csv (L09, analysis_pt_ct_markers.R), row Astrocyte, column Tle4
  corticofugal panel     the panel of L07 (Fezf2, Bcl11b, Crym, Pcp4, Foxp2, Bhlhe22, Slc30a3, Tle4, Hcn1): per sub-cluster,
                         the share of the panel's mean expression carried by each gene, and Hcn1 detection in sc3
Writes 2026-09-03_full_reaudit/K_pb_modules/M15_supp_table1_mouse_footnote.tsv into the mirror (one row per quoted value:
footnote, quantity, value in percent, the text the footnote uses for it, and, in the replay mirrors, the check against the
2026-10 manuscript text). Replay mirrors: every quoted value must agree with the manuscript text (footnote c: Fezf2 <= 6%,
Bcl11b approximately 1%, Crym <= 2%, Syt6 <= 0.2%, Foxp2 <= 3%, Tle4 6.2-10.0% per sub-cluster and 17.8% of astrocytes;
footnote d: Hcn1 in 96% of sc3 nuclei and the largest share of the sc3 panel score). New-data mirrors: the values only.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import math
import numpy as np, pandas as pd
import drsets as DS

pm = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"))
mk = pd.read_csv(DR.mirror("2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv")).set_index("cell_type")
_sc = DR.manifest().get("PN_L6_Htr2c", {}).get("subclusters")
assert len(pm) == (sum(_sc.values()) if _sc else DR.expected_n("PN_L6_Htr2c")), (len(pm), _sc)
PANEL = ["Fezf2", "Bcl11b", "Crym", "Pcp4", "Foxp2", "Bhlhe22", "Slc30a3", "Tle4", "Hcn1"]
missing = [g for g in ["Fezf2", "Bcl11b", "Crym", "Syt6", "Foxp2", "Tle4"] + PANEL if f"g_{g}" not in pm.columns]
assert not missing, f"marker columns missing in the L07 sub-cluster table: {missing}"
pm["subcluster"] = "sc" + pm.subcluster.astype(str)
det = pm.groupby("subcluster")[[f"g_{g}" for g in dict.fromkeys(["Fezf2", "Bcl11b", "Crym", "Syt6", "Foxp2", "Tle4"] + PANEL)]].apply(lambda d: 100 * (d > 0).mean())
det.columns = [c[2:] for c in det.columns]
share = pm.groupby("subcluster")[[f"g_{g}" for g in PANEL]].mean()
share = 100 * share.div(share.sum(axis=1), axis=0); share.columns = [c[2:] for c in share.columns]

rows = []


def add(note, quantity, value, text):
    rows.append(dict(footnote=note, quantity=quantity, value_pct=float(value), footnote_text=text))


for g, text in [("Fezf2", "<=6%"), ("Bcl11b", "approximately 1%"), ("Crym", "<=2%"), ("Syt6", "<=0.2%"), ("Foxp2", "<=3%")]:
    add("c", f"{g}: highest sub-cluster detection", det[g].max(), text)
    add("c", f"{g}: lowest sub-cluster detection", det[g].min(), text)
add("c", "Tle4: lowest sub-cluster detection", det["Tle4"].min(), "6.2-10.0% of the nuclei of each sub-cluster")
add("c", "Tle4: highest sub-cluster detection", det["Tle4"].max(), "6.2-10.0% of the nuclei of each sub-cluster")
add("c", "Tle4: astrocytes", 100 * mk.loc["Astrocyte", "Tle4"], "17.8% of astrocytes")
add("d", "Hcn1: detection in sc3", det.loc["sc3", "Hcn1"], "96% of sc3 nuclei")
add("d", "Hcn1: share of the sc3 corticofugal panel mean expression", share.loc["sc3", "Hcn1"], "carried by Hcn1 alone")
second = share.loc["sc3"].drop("Hcn1").max()
add("d", "largest share of another panel gene in sc3", second, "carried by Hcn1 alone")
T = pd.DataFrame(rows)

if DS.replay():   # the 2026-10 manuscript text of footnotes c and d, on the old object
    v = {r.quantity: r.value_pct for r in T.itertuples()}
    ok = {
        "Fezf2 <= 6%": math.ceil(v["Fezf2: highest sub-cluster detection"]) <= 6,
        "Bcl11b approximately 1%": round(v["Bcl11b: highest sub-cluster detection"]) == 1 and round(v["Bcl11b: lowest sub-cluster detection"]) == 1,
        "Crym <= 2%": math.ceil(v["Crym: highest sub-cluster detection"]) <= 2,
        "Syt6 <= 0.2%": math.ceil(10 * v["Syt6: highest sub-cluster detection"]) / 10 <= 0.2,
        "Foxp2 <= 3%": math.ceil(v["Foxp2: highest sub-cluster detection"]) <= 3,
        "Tle4 6.2-10.0%": (round(v["Tle4: lowest sub-cluster detection"], 1), round(v["Tle4: highest sub-cluster detection"], 1)) == (6.2, 10.0),
        "Tle4 17.8% of astrocytes": round(v["Tle4: astrocytes"], 1) == 17.8,
        "Hcn1 96% of sc3": round(v["Hcn1: detection in sc3"]) == 96,
        "Hcn1 carries the sc3 panel": v["Hcn1: share of the sc3 corticofugal panel mean expression"] > 50 > v["largest share of another panel gene in sc3"],
    }
    for k, good in ok.items():
        print(f"{'OK  ' if good else 'FAIL'} {k}")
    assert all(ok.values()), "the footnote values of the old object differ from the manuscript text"
    T["replay_check"] = "agrees with the 2026-10 manuscript text"
out = DR.out("2026-09-03_full_reaudit/K_pb_modules")
T.to_csv(f"{out}/M15_supp_table1_mouse_footnote.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(T.to_string(index=False))
print("\nsub-cluster detection (%):\n" + det.round(2).to_string())
print("\nshare of the corticofugal panel mean expression (%):\n" + share.round(1).to_string())
