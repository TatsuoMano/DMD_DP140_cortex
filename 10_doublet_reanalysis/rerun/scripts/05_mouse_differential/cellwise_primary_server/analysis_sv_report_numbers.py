"""Derive the REPORT.md numbers for SV1-SV5 from the server outputs (python3.13, no randomness)."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import pandas as pd, numpy as np, json, pathlib
import drsets as DS   # retargeted (wave 2)
R = pathlib.Path(DR.mirror("2026-09-29_cellwise_primary/results/server"))   # L02 and L05a-d tables of the variant; the json is written here
can = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
can = can[can.dp140_effect != "NS"]
down = set(can.gene[can.dp140_effect == "DP140_loss_Down"]); up = set(can.gene[can.dp140_effect == "DP140_loss_Up"])
out = {}
def defcall(d):
    sig = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
    return np.where(sig & (d.avg_log2FC > 0), "hi_id1", np.where(sig & (d.avg_log2FC < 0), "lo_id1", "NS"))
for c in ["mdx23_vs_mdx52", "mdx23_vs_WT", "mdx52_vs_WT"]:
    d = pd.read_csv(R / f"cw_full_{c}.csv"); d["call"] = defcall(d)
    x = d.set_index("gene")
    o = {"n_genes": len(d), "n_id1": int(d.n_ident_1.iloc[0]) if "n_ident_1" in d else int(d["n_ident.1"].iloc[0]),
         "n_id2": int(d["n_ident.2"].iloc[0]), "def_hi_id1": int((d.call == "hi_id1").sum()), "def_lo_id1": int((d.call == "lo_id1").sum()),
         "down113_padj05": int((x.loc[list(down), "p_val_adj"] < 0.05).sum()), "up23_padj05": int((x.loc[list(up), "p_val_adj"] < 0.05).sum()),
         "down113_def_hi_id1": int((x.loc[list(down), "call"] == "hi_id1").sum()), "down113_def_lo_id1": int((x.loc[list(down), "call"] == "lo_id1").sum()),
         "up23_def_hi_id1": int((x.loc[list(up), "call"] == "hi_id1").sum()), "up23_def_lo_id1": int((x.loc[list(up), "call"] == "lo_id1").sum()),
         "down113_median_log2FC": float(x.loc[list(down), "avg_log2FC"].median()), "up23_median_log2FC": float(x.loc[list(up), "avg_log2FC"].median()),
         "down113_positive_log2FC": int((x.loc[list(down), "avg_log2FC"] > 0).sum()), "up23_positive_log2FC": int((x.loc[list(up), "avg_log2FC"] > 0).sum())}
    out[c] = o
loo = pd.read_csv(R / "cw_loo_by_mouse.csv")
out["loo"] = {k: [int(loo[k].min()), int(loo[k].max())] for k in ["kept_136_same_def", "kept_down113", "kept_up23", "sign_preserved_136", "down113_in_top5"]}
lg = pd.read_csv(R / "cw_loo_by_mouse_long.csv")
lg["kept"] = lg.def136 == lg.canon_dir
per_gene = lg.groupby("gene").kept.sum()
out["loo"]["genes_kept_all8"] = int((per_gene == 8).sum()); out["loo"]["genes_kept_0of8"] = int((per_gene == 0).sum())
mm = pd.read_csv(R / "cw136_mixed_model.csv")
mmo = {}
for c, g in mm.groupby("contrast"):
    e = np.where(g.canon_dir == "DP140_loss_Down", 1, -1)
    cv = g.glmm_converged
    mmo[c] = {"glmm_nonconv": int((~cv).sum()), "glmm_nonconv_genes": ";".join(g.gene[~cv]),
              "glmm_singular": int(g.glmm_singular.sum()),
              "glmm_q05_down": int(((g.glmm_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Down")).sum()),
              "glmm_q05_up": int(((g.glmm_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Up")).sum()),
              "glmm_q05_down_sign": int(((g.glmm_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Down") & (g.glmm_log2FC > 0)).sum()),
              "glmm_q05_up_sign": int(((g.glmm_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Up") & (g.glmm_log2FC < 0)).sum()),
              "glmm_sign_expected_converged": int((np.sign(g.glmm_log2FC[cv]) == e[cv]).sum()),
              "glmm_animal_var_median_converged": float(g.glmm_animal_var[cv].median()),
              "glmm_animal_var_range_converged": [float(g.glmm_animal_var[cv].min()), float(g.glmm_animal_var[cv].max())],
              "nebula_nonconv": int((g.nebula_convergence != 1).sum()), "nebula_nonconv_genes": ";".join(g.gene[g.nebula_convergence != 1] + ":" + g.nebula_convergence[g.nebula_convergence != 1].astype(str)),
              "nebula_HL_refit": int(g.nebula_method.str.startswith("HL").sum()),
              "nebula_q05_down": int(((g.nebula_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Down")).sum()),
              "nebula_q05_up": int(((g.nebula_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Up")).sum()),
              "nebula_q05_down_sign": int(((g.nebula_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Down") & (g.nebula_log2FC > 0)).sum()),
              "nebula_q05_up_sign": int(((g.nebula_q_BH136 < .05) & (g.canon_dir == "DP140_loss_Up") & (g.nebula_log2FC < 0)).sum()),
              "nebula_sign_expected": int((np.sign(g.nebula_log2FC) == e).sum()),
              "nebula_animal_var_median": float(g.nebula_animal_var.median()),
              "glmm_vs_nebula_log2FC_spearman_converged": float(g[cv][["glmm_log2FC", "nebula_log2FC"]].corr("spearman").iloc[0, 1]),
              "sign_disagree_glmm_nebula": ";".join(g.gene[np.sign(g.glmm_log2FC) != np.sign(g.nebula_log2FC)])}
out["mixed"] = mmo
ct = pd.read_csv(R / "cw_by_celltype_overlap.csv")
oth = ct[ct.cell_type != "PN_L6_Htr2c"]
out["celltype"] = {"n_types": len(ct), "DE_range_all": [int(ct.n_DE.min()), int(ct.n_DE.max())],
                   "DE_range_other": [int(oth.n_DE.min()), int(oth.n_DE.max())],
                   "overlap136_range_other": [int(oth.overlap136_same_dir.min()), int(oth.overlap136_same_dir.max())],
                   "spearman_nuclei_vs_DE": float(ct[["n_total", "n_DE"]].corr("spearman").iloc[0, 1])}
_ref = DS.old_reference(DR.mirror("2026-06-12_server_analysis/results/03_cell_type_specificity.csv", must_exist=False), "SV4 vs pipeline.R step 3 table")
if _ref is not None:   # retargeted: the old pipeline.R step-3 table exists for the old object only (L03 runs step 1)
    old = pd.read_csv(_ref)
    m = ct.merge(old, on="cell_type", how="outer")
    out["celltype"]["vs_03_table_nDE_equal"] = int((m.n_DE == m.n_sig_DEG).sum()); out["celltype"]["vs_03_rows"] = len(m)
    out["celltype"]["vs_03_mismatch"] = m.loc[m.n_DE != m.n_sig_DEG, ["cell_type", "n_DE", "n_sig_DEG"]].to_dict("records")
t12 = pd.read_csv(R / "cw_top12_per_mouse_cpm.csv")
top = t12.drop_duplicates("gene").sort_values("cw_rank").gene.tolist()
pb = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PB_top12_per_mouse_cpm.csv"))
pbg = pb.gene.unique().tolist()
out["top12"] = {"genes": top, "pb_top12": pbg, "shared_with_pb_top12": sorted(set(top) & set(pbg)),
                "cw_only": [g for g in top if g not in pbg], "pb_only": [g for g in pbg if g not in top]}
sh = t12.merge(pb, on=["Sample", "gene"], suffixes=("", "_pb"))
out["top12"]["shared_rows"] = len(sh); out["top12"]["max_abs_cpm_diff_shared"] = float((sh.cpm - sh.cpm_pb).abs().max())
out["top12"]["n_cells_equal"] = bool((sh.n_cells == sh.n_cells_pb).all())
g = t12.groupby(["gene", "Condition"]).cpm.mean().unstack()
out["top12"]["mean_cpm_by_genotype"] = g.round(2).to_dict("index")
if not DS.replay():   # retargeted: keys without the old counts (down113_* -> Down_* ...) in new-data mirrors
    def _rk(o):
        return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o
    out = _rk(out)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open(R / "sv_report_numbers.json", "w"), indent=1, default=str)
