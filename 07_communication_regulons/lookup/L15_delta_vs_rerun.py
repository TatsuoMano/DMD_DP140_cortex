#!/usr/bin/env python3
"""L15: rebuild the PN_L6_Htr2c receiver deltas from the 2026-09-07 CellChat rerun
communication tables (subsetCommunication output, per genotype) and compare with
PN_receiver_delta_tables.csv (2025-10 run) that Figure 6A/6B/6C are drawn from."""
import os, pandas as pd, numpy as np
R = os.path.expanduser("~/Dropbox/Research/DMD-research")
T = f"{R}/Analysis/2026-09-07_cellchat_rerun/data/tables"
D = pd.read_csv(f"{R}/Analysis/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")
K = ["source", "ligand", "receptor"]
c = {g: pd.read_csv(f"{T}/communication_{g}.csv").query("target == 'PN_L6_Htr2c'").set_index(K)["prob"] for g in ("WT", "mdx23", "mdx52")}
for g in c: print(g, "interactions onto PN_L6_Htr2c:", len(c[g]), "dup keys:", c[g].index.duplicated().sum())
d52 = (c["mdx52"] - c["WT"]).dropna(); d23 = (c["mdx23"] - c["WT"]).dropna()
print("rerun: delta52 scored", len(d52), "lower", int((d52 < 0).sum()), "; delta23 scored", len(d23))
j = pd.concat([d52.rename("d52"), d23.rename("d23")], axis=1).dropna()
print("rerun: jointly scored", len(j))
Dj = D.dropna(subset=["delta52", "delta23"]).set_index(K)
m = Dj.join(j, how="outer")
print("keys only in figure table:", int(m.d52.isna().sum()), "; only in rerun:", int(m.delta52.isna().sum()))
both = m.dropna(subset=["d52", "delta52"])
print("max |delta52 diff|", float((both.d52 - both.delta52).abs().max()), "max |delta23 diff|", float((both.d23 - both.delta23).abs().max()))
