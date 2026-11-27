#!/usr/bin/env python3
"""smoke.py (stage 2 wave 2, local rest): build a synthetic new-data mirror (variant smoke, rerun_smoke_w2lr/) from the replay
mirror of wave 2 and run the new-data branches of the wave-2 copies on it. Nothing here is real new data: the old outputs
are perturbed so that every count the copies used to pin (136, 113, 23, 50, 31, 3,482 ...) changes.

Perturbation (deterministic):
  signature      the first 6 Down and the first 2 Up genes (alphabetical) of the old 136 set to NS -> 107 Down, 21 Up, 128
                 called; signature_summary.json written with these counts (variant smoke)
  PB sets        padj of the first 2 PB Down genes (alphabetical) set to 0.5 in 01_DESeq2_PB_mdx23_vs_mdx52.csv -> PB Down 29
  L06 / L07      the new naming of the server replay (rerun_replay_e2e/: gene sets CW_Down ... and the frozen *_old sets, the L07
                 tables with new-named columns, L06_set_sizes.tsv, L07_set_status.tsv), with CW_Down, CW_Up and PB_Down
                 rewritten to the perturbed sets and their sizes (the module scores stay those of the old sets: code paths
                 only, the values mean nothing)
  manifest       dr_manifest.json of the server replay (allowed_cell_types, PN sub-clusters); L01 denominators from it
  references     every old output read only as a replay reference (step local_ref of the map) is removed, so a new-data
                 branch that still reads one stops
  MAGMA          the set names of the T03 tables are rewritten to the count-free names of the T03 contract
                 (DP140_loss_136 -> DP140_loss, DP140_Down_113 -> DP140_Down, DP140_Up_23 -> DP140_Up)
Usage: python3 rerun/w2_local_rest/smoke.py build | run [first step id]
"""
import os, sys, json, shutil, hashlib, subprocess
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w2common as W  # noqa: E402
import spec as SP  # noqa: E402
from harness import MIRRORS  # noqa: E402

SRC = MIRRORS["replay"]
E2E = os.path.join(W.DR_DIR, "rerun_replay_e2e")
M = MIRRORS["smoke"]
F3 = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
PB = "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
K = "2026-09-03_full_reaudit/K_pb_modules"
SKIP = {"_access_logs", "_run_logs", "_compare", "_superseded"}
# wave-1 local steps rerun on the smoke mirror (their copies, not changed here) and the wave-2 steps, in dependency order;
# M07e/M07f (100,000 draws, 17 min) are left out of the smoke run; M08f calls the STRING API (as on new data)
ORDER = ["M06u", "M07a", "M07b", "M05b", "M05a", "M04", "M07c", "M07d", "M07g", "M02p", "M02a", "M01a", "M02b", "M02c", "M02d",
         "M03a", "M03b", "M07h", "M07i", "M07j", "M07k", "M08a", "M08b", "M08c", "M08d", "M08e", "M08f", "M08g", "M09a", "M09b", "M10a",
         "M13a", "M13b", "M13c", "M13d", "M14a", "M14b", "M14c", "M14d", "M14e", "M15"]


def build():
    if os.path.exists(M):
        raise SystemExit(f"{M} exists; remove it first (it is a synthetic test mirror)")
    for root, dirs, files in os.walk(SRC):
        dirs[:] = [d for d in dirs if d not in SKIP]
        for f in files:
            s = os.path.join(root, f); d = os.path.join(M, os.path.relpath(s, SRC))
            os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(s, d)
    # references that a new-data mirror never holds
    removed = []
    for r in W.patched_map_rows():
        if r["step"] == "local_ref":
            p = os.path.join(M, r["mirror_rel"])
            if os.path.exists(p):
                os.remove(p); removed.append(r["mirror_rel"])
    # new naming of L06/L07 and the manifest from the server replay
    shutil.rmtree(os.path.join(M, K, "genesets"))
    shutil.copytree(os.path.join(E2E, K, "genesets"), os.path.join(M, K, "genesets"), copy_function=shutil.copyfile)
    for f in ["L06_set_sizes.tsv", "data/L07_set_status.tsv", "data/per_cell_modules_all_celltypes.csv", "data/per_animal_celltype_modules.csv",
              "data/PN_L6_Htr2c_subclusters_markers_modules.csv"]:
        shutil.copyfile(os.path.join(E2E, K, f), os.path.join(M, K, f))
    shutil.copyfile(os.path.join(E2E, "dr_manifest.json"), os.path.join(M, "dr_manifest.json"))
    shutil.copyfile(os.path.join(E2E, "_fetched", "L01", "L01_denominators_by_animal.csv"),
                    os.path.join(M, "2026-04-27_results_inventory", "S4_scCODA", "L01_denominators_by_animal.csv"))
    # perturbed signature
    f3 = pd.read_csv(os.path.join(M, F3))
    down = sorted(f3.gene[f3.dp140_effect == "DP140_loss_Down"])[:6]; up = sorted(f3.gene[f3.dp140_effect == "DP140_loss_Up"])[:2]
    f3.loc[f3.gene.isin(down + up), "dp140_effect"] = "NS"
    f3.to_csv(os.path.join(M, F3), index=False)
    nd, nu = int((f3.dp140_effect == "DP140_loss_Down").sum()), int((f3.dp140_effect == "DP140_loss_Up").sum())
    json.dump(dict(n_down=nd, n_up=nu, n_called=nd + nu, variant="smoke", mode="smoke", note="synthetic (rerun/w2_local_rest/smoke.py)"),
              open(os.path.join(M, os.path.dirname(F3), "signature_summary.json"), "w"), indent=1)
    # perturbed PB set
    pb = pd.read_csv(os.path.join(M, PB))
    p = pd.to_numeric(pb.padj, errors="coerce")
    pbd = sorted(pb.gene[(p < 0.05) & (pb.log2FoldChange > 0.25)])[:2]
    pb.loc[pb.gene.isin(pbd), "padj"] = 0.5
    pb.to_csv(os.path.join(M, PB), index=False)
    p = pd.to_numeric(pb.padj, errors="coerce"); keep = (p < 0.05) & (pb.log2FoldChange.abs() > 0.25)
    sets = {"CW_Down": sorted(f3.gene[f3.dp140_effect == "DP140_loss_Down"]), "CW_Up": sorted(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
            "PB_Down": sorted(pb.gene[keep & (pb.log2FoldChange > 0)]), "PB_Up": sorted(pb.gene[keep & (pb.log2FoldChange < 0)])}
    for k, g in sets.items():
        open(os.path.join(M, K, "genesets", f"{k}.txt"), "w").write("\n".join(g) + "\n")
    sz = pd.read_csv(os.path.join(M, K, "L06_set_sizes.tsv"), sep="\t")
    for k, g in sets.items():
        sz.loc[sz.set == k, "n_genes"] = len(g)
    sz.to_csv(os.path.join(M, K, "L06_set_sizes.tsv"), sep="\t", index=False)
    # MAGMA set names of the T03 contract
    n_magma = 0
    for root, _, files in os.walk(M):
        for f in files:
            if f.endswith(".gsa.out"):
                q = os.path.join(root, f); t = open(q).read()
                t2 = t.replace("DP140_loss_136", "DP140_loss").replace("DP140_Down_113", "DP140_Down").replace("DP140_Up_23", "DP140_Up")
                if t2 != t:
                    open(q, "w").write(t2); n_magma += 1
    print(f"smoke mirror {M}: signature {nd}/{nu} (removed {down + up}), PB Down {len(sets['PB_Down'])} (removed {pbd}), "
          f"{len(removed)} old references removed, {n_magma} MAGMA tables renamed")


def run(start=None):
    for sid in (ORDER[ORDER.index(start):] if start else ORDER):
        r = subprocess.run([sys.executable, os.path.join(HERE, "harness.py"), "run", "--variant", "smoke", "--steps", sid, "--redo"],
                           cwd=W.DR_DIR, capture_output=True, text=True)
        print(r.stdout.strip().split("\n")[-1] if r.stdout.strip() else "", flush=True)
        if r.returncode:
            print(r.stdout[-3000:], r.stderr[-3000:]); raise SystemExit(f"smoke {sid} failed")


if __name__ == "__main__":
    sys.path.insert(0, W.RERUN)
    if sys.argv[1] == "run":
        run(sys.argv[2] if len(sys.argv) > 2 else None)
    else:
        build()
