import os  # code release: paths read from the environment (EDITS.md)
import pandas as pd
import numpy as np
from scipy.stats import wilcoxon, mannwhitneyu, hypergeom
from pathlib import Path
import loompy as lp

mouse_dir = Path((os.environ["DMD_SCI3_ROOT"] + "/F6_production_mouse"))
human_dir = Path((os.environ["SERVER_MNT"] + "/" + "HDD2/F6_production_human"))
out = Path((os.environ["DMD_SCI3_ROOT"] + "/F6_cross_species"))
out.mkdir(exist_ok=True, parents=True)

# Load mouse
ds_m = lp.connect(str(mouse_dir / "mouse_auc.loom"), mode="r", validate=False)
mouse_auc = pd.DataFrame(ds_m.ca["RegulonsAUC"], index=ds_m.ca["CellID"])
mouse_meta = pd.DataFrame({
    "CellID": ds_m.ca["CellID"], "Sample": ds_m.ca["Sample"], "Condition": ds_m.ca["Condition"]
})
ds_m.close()

# Load human
ds_h = lp.connect(str(human_dir / "human_auc.loom"), mode="r", validate=False)
human_auc = pd.DataFrame(ds_h.ca["RegulonsAUC"], index=ds_h.ca["CellID"])
human_meta = pd.DataFrame({
    "CellID":     ds_h.ca["CellID"],
    "individual": ds_h.ca["individual"],
    "diagnosis":  ["Control" if d==1 else "ASD" for d in ds_h.ca["diagnosis"]],
    "age":        ds_h.ca["age"],
    "sex":        ds_h.ca["sex"],
})
ds_h.close()
print(f"Mouse: {mouse_auc.shape}, Human: {human_auc.shape}")

# === Mouse per-donor (works) ===
mouse_combined = pd.concat([mouse_auc, mouse_meta.set_index("CellID")], axis=1)
mouse_per_donor = mouse_combined.groupby(["Sample","Condition"], as_index=False).mean(numeric_only=True)
print(f"Mouse per-donor: {mouse_per_donor.shape}")

def perm_test(a, b, n_perm=5000, seed=42):
    rng = np.random.default_rng(seed)
    obs = abs(np.mean(a) - np.mean(b))
    pooled = np.concatenate([a, b])
    n_a = len(a)
    perms = 0
    for _ in range(n_perm):
        rng.shuffle(pooled)
        diff = abs(np.mean(pooled[:n_a]) - np.mean(pooled[n_a:]))
        if diff >= obs: perms += 1
    return perms / n_perm

mouse_results = []
for tf in mouse_auc.columns:
    wt = mouse_per_donor.loc[mouse_per_donor.Condition=="WT", tf].values
    m23 = mouse_per_donor.loc[mouse_per_donor.Condition=="mdx23", tf].values
    m52 = mouse_per_donor.loc[mouse_per_donor.Condition=="mdx52", tf].values
    d_52 = (np.mean(m52) - np.mean(wt)) / (np.std(np.concatenate([m52, wt])) + 1e-9)
    d_23 = (np.mean(m23) - np.mean(wt)) / (np.std(np.concatenate([m23, wt])) + 1e-9)
    p_52 = perm_test(wt, m52)
    p_23 = perm_test(wt, m23)
    mouse_results.append({"regulon":tf, "TF":tf.replace("(+)",""),
        "mean_WT":np.mean(wt),"mean_mdx23":np.mean(m23),"mean_mdx52":np.mean(m52),
        "d_mdx52_vs_WT":d_52, "d_mdx23_vs_WT":d_23,
        "p_mdx52":p_52, "p_mdx23":p_23})
mouse_df = pd.DataFrame(mouse_results).sort_values("p_mdx52")
mouse_df.to_csv(out / "C2_mouse_diff.csv", index=False)

# === Human per-donor: group by individual ONLY (fix bug) ===
human_combined = pd.concat([human_auc, human_meta.set_index("CellID")], axis=1)
# Get one row per individual (with diagnosis preserved)
diag_map = human_meta.drop_duplicates("individual").set_index("individual")["diagnosis"].to_dict()
human_per_donor = human_combined.groupby("individual", as_index=False).mean(numeric_only=True)
human_per_donor["diagnosis"] = human_per_donor["individual"].map(diag_map)
print(f"Human per-donor: {human_per_donor.shape}, ASD={sum(human_per_donor.diagnosis=='ASD')}, Ctrl={sum(human_per_donor.diagnosis=='Control')}")

human_results = []
for tf in human_auc.columns:
    asd = human_per_donor.loc[human_per_donor.diagnosis=="ASD", tf].dropna().values
    ctl = human_per_donor.loc[human_per_donor.diagnosis=="Control", tf].dropna().values
    if len(asd) < 5 or len(ctl) < 5:
        continue
    try: u, p = mannwhitneyu(asd, ctl)
    except: p = 1.0
    d = (np.mean(asd) - np.mean(ctl)) / (np.std(np.concatenate([asd,ctl])) + 1e-9)
    human_results.append({"regulon":tf, "TF":tf.replace("(+)",""),
        "mean_ASD":np.mean(asd), "mean_Ctrl":np.mean(ctl),
        "n_ASD":len(asd), "n_Ctrl":len(ctl),
        "d_ASD_vs_Ctrl":d, "p_mwu":p})
human_df = pd.DataFrame(human_results).sort_values("p_mwu")
human_df.to_csv(out / "C3_human_diff.csv", index=False)
print(f"Human regulons tested: {len(human_df)}")
print("\nTop 20 human ASD vs Control:")
print(human_df.head(20)[["TF","mean_ASD","mean_Ctrl","n_ASD","n_Ctrl","d_ASD_vs_Ctrl","p_mwu"]].to_string(index=False))

# === Cross-species TF overlap ===
m_top = mouse_df[mouse_df.p_mdx52 < 0.05]
h_top = human_df[human_df.p_mwu < 0.05]
print(f"\nMouse mdx52-sig TFs (p<0.05): {len(m_top)}")
print(f"Human ASD-sig TFs (p<0.05): {len(h_top)}")

# Orthology (uppercase)
m_top_up = set(m_top.TF.str.upper())
h_top_set = set(h_top.TF.str.upper())
m_all_up = set(mouse_df.TF.str.upper())
h_all_set = set(human_df.TF.str.upper())
common_universe = m_all_up & h_all_set
print(f"Common TF universe: {len(common_universe)}")

overlap = m_top_up & h_top_set
print(f"Overlap mouse-mdx52 ∩ human-ASD: {len(overlap)}: {sorted(overlap)}")

if len(overlap) > 0 and len(common_universe) > 0:
    K = len(h_top_set & common_universe)
    n = len(m_top_up & common_universe)
    p_h = hypergeom.sf(len(overlap)-1, len(common_universe), K, n)
    print(f"Hypergeometric p: {p_h:.4g}")
    print(f"Universe={len(common_universe)}, mouse_top in universe={n}, human_top in universe={K}, overlap={len(overlap)}")

# Direction concordance
m_dict = dict(zip(mouse_df.TF.str.upper(), mouse_df.d_mdx52_vs_WT))
h_dict = dict(zip(human_df.TF.str.upper(), human_df.d_ASD_vs_Ctrl))
concord = []
for tf in overlap:
    md = m_dict.get(tf, np.nan); hd = h_dict.get(tf, np.nan)
    sign_match = (md > 0 and hd > 0) or (md < 0 and hd < 0)
    concord.append({"TF":tf, "mouse_d":md, "human_d":hd, "concordant":sign_match})
concord_df = pd.DataFrame(concord)
print(f"\n=== Direction concordance ({len(concord_df)} overlapping TFs) ===")
print(concord_df.to_string(index=False))
concord_df.to_csv(out / "C4_TF_overlap_concordance.csv", index=False)

# Rank correlation across all common universe (broader signal)
common_tfs = sorted(common_universe)
m_d = pd.Series({t: m_dict.get(t, 0) for t in common_tfs})
h_d = pd.Series({t: h_dict.get(t, 0) for t in common_tfs})
rho = m_d.corr(h_d, method="spearman")
print(f"\n=== Spearman rank correlation (mouse mdx52 d vs human ASD d, all {len(common_tfs)} common TFs) ===")
print(f"  rho = {rho:.4f}")

# Save summary
with open(out / "F6_SUMMARY.md", "w") as f:
    f.write(f"""# F6 Cross-species SCENIC Summary (2026-04-28)

## Inputs
- Mouse: {mouse_auc.shape[0]} cells, {mouse_auc.shape[1]} regulons
- Human: {human_auc.shape[0]} cells, {len(human_per_donor)} donors, {human_auc.shape[1]} regulons

## Differential regulon activity
- Mouse mdx52 vs WT (perm p<0.05): {len(m_top)}
- Human ASD vs Control (mwu p<0.05): {len(h_top)}

## Cross-species
- Common TF universe (1:1 ortholog mapped): {len(common_universe)}
- Overlap (mouse-mdx52 ∩ human-ASD): {len(overlap)}: {sorted(overlap)}
- Hypergeometric p (overlap): {p_h if 'p_h' in locals() else 'N/A':.4g if 'p_h' in locals() else ''}
- Spearman rho (effect-size correlation, all {len(common_tfs)} common TFs): {rho:.4f}

## Top mouse TFs (deep PN / ASD-relevant)
""")
    f.write(mouse_df.head(20).to_markdown(index=False))
    f.write("\n\n## Top human TFs (ASD vs Control)\n")
    f.write(human_df.head(20).to_markdown(index=False) if len(human_df) > 0 else "No human TFs with sig.")
print(f"\nSummary saved: {out}/F6_SUMMARY.md")
