#!/usr/bin/env python3
"""M00 (RERUN_PLAN.md 4 and 5-3): fill the local mirror of a variant and check it against the path table.

Modes
  --freeze                          copy the old reference inputs (old 136, old module gene sets, the old tables the C1
                                    comparison reads) into rerun/inputs_frozen/ with SHA256SUMS. Run once; a frozen file
                                    that changed in the original folder stops the run instead of being refreshed.
  --variant replay --source old     build the replay mirror (rerun_replay/) from the OLD outputs that already exist in
                                    the original analysis folders (column old_rel of rerun/dr_fetch_map.tsv), plus the
                                    old local reference outputs (step local_ref), and write rerun_replay/dr_manifest.json
                                    from the old per-nucleus module table. Only the replay variant can be built this way.
  --variant V --source server       fetch downstream/V/<step>/ from ncnp-linux (rsync, read only on the server), check
                                    every file against the step's outputs.sha256 and the step's status in
                                    downstream/V/steps.tsv, and place the files into the mirror of V by the map. For
                                    main, r05, r15 and noreinst this needs DR_M00_ALLOW_NEW=1 in the environment (set only
                                    after the author's gate; wave 1 never sets it). For replay the fetched files are
                                    compared with the files already in the mirror (the old outputs) and placed only into
                                    empty slots.
  --variant replay_e2e --source server
                                    (integration 2026-10-21) fetch downstream/replay/ (the new server pipeline run on the
                                    frozen old object) into rerun_replay_e2e/ and place every file there (an end-to-end
                                    replay: the local core then runs on the server's outputs only, never on rerun_replay/).
                                    The old local reference outputs (step local_ref, not produced by any server step) are
                                    copied from the original folders as in --source old. Checks: the shared semantic
                                    checks below, with the replay-only ones (frozen old object, no 06 manifest).
  --check                           re-hash every file recorded in <mirror>/M00_manifest.tsv, then (mirrors filled from the
                                    server) run the shared semantic checks below again on <mirror>/_fetched/.

Shared semantic checks (audit stage-2 core review F05, 2026-10-21), run after every server fetch of every variant (main,
r05, r15, noreinst, replay, replay_e2e) and by --check, on the step folders as fetched (<mirror>/_fetched/<step>/, each
verified against its outputs.sha256) and on the last ok row of each step in the server's steps.tsv:
  - L00 dr_manifest.json: variant and mode of the variant (replay_e2e reads the server variant replay), smoke false; the
    copy placed in the mirror is the fetched file
  - new-data variants: the 06 manifest the run used (dr_manifest design_manifest.md5 and the design_manifest_md5 of every
    step row) is the approved one (APPROVED_06_MANIFEST_MD5), the local copy stage1b_results/06_manifest.json has that md5,
    and the object md5 of the L00 manifest is the 06 manifest's md5 of the variant's object (analysis and all-nuclei)
  - every fetched step row: object_md5 = the L00 manifest's md5 of the object the step reads (all-nuclei for L01, analysis
    otherwise); a step never starts before the last ok run of the steps it reads ends (no mixing of separate runs);
    sensitivity rows allow PN_L6_Htr2c only
  - L02w: signature_summary.json variant and mode, the signature md5, its Down/Up/called counts (dynamic, never pinned to
    the old 113/23), and source_md5 = md5 of the fetched L02 cw_full_mdx23_vs_mdx52.csv; the signature placed in the mirror
    has the same md5 (except variant replay, whose mirror holds the old outputs)
  - L06: L06_rules.json names the fetched signature and L03 tables (md5), the sizes in L06_set_sizes.tsv equal the fetched
    gene-set files and the signature counts; L07: L07_set_status.tsv sizes equal L06
Replay-only (replay, replay_e2e): the object md5 is the frozen old object (OLD_OBJECT_MD5) and no 06 manifest is named.
A check whose inputs are not fetched yet is deferred and listed; --check fails while a core-tier check is deferred.
Options: --tier core|full (rows to place; default core), --steps L02,L03 (server mode), --dry-run.
Stage 2 wave 2 (integration 2026-10-21, review record stage2_wave2_integration): semantic checks of the L05a-d and _old136
set records and the L04old8 manifest (DE extras), of L10_run.json/L10_types.tsv and L11_aucell_run.json (CellChat/AUCell);
FETCH_EXCLUDE leaves the L10 CellChat objects, the L11 looms and the L14 BAMs and chunks on the server (still listed in
outputs.sha256); T01-T03 are fetched from ncnp-trx40 (its steps.tsv staged as _fetched/steps_trx40.tsv); static_input rows
(fixed GWAS-derived inputs under a mirror prefix) are copied from the original folder into every mirror.

Wave-2 fixes (audit review of the merged wave 2, 2026-10-21; review record stage2_wave2_fixes):
  - F05: STEP_DEPS covers L12-L15 and T00-T02; map rows with mirror_rel "-" fetch light provenance only (L12 and T00 summaries
    and records, L13 summary and md5 lists), checked like any fetched step but never placed; semantic checks follow the T steps'
    inputs records (T00/T01/T02/T03_inputs.json) back to the fetched L00, L02, L02w, L03 and L12 files, the T02 h5ad md5 back to
    T00, and the L12/L13/L15 summaries to the L00 manifest (replay L15: the afterQC object, md5 41ac8d91...)
  - F10: L15 is mapped (cluster_marker_table.csv, L15_groups.tsv, L15_group_status.tsv, L15_summary.json); --check reports
    "fetched-file health" (ledger rehash, and every _fetched/<step>/ against its outputs.sha256 with the same present-files
    check as the fetch) and "tier completion" (every server step of the requested tier fetched with an ok row, no deferred or
    failed semantic check, every local step of the tier with a successful run whose output hashes are the current files)
    separately; --steps naming a step absent from the map is refused
  - F11: a local_ref slot rewritten by a local step is exempt only when run_local_steps.tsv holds a successful run of that step
    whose recorded sha256 is the current file
  - F13: T02 *.full_score.gz, T00 *.h5ad, L12 counts/obs/subset and the L13 matrix stay on the servers (sha256 kept)
Stage 3, decision D3 (2026-10-22, review record stage3_velmeshev): T04 (ncnp-trx40, Velmeshev L5/6 module scores of the L06
sets) is fetched like T01-T03; its row starts after the last ok L06 run, its inputs record is followed back to the fetched L00
and L06 files, its summary must name the variant and mode, the md5 of the fetched L06 gene-set files and a passed old-set
check (the frozen old sets reproduce the 2026-09-04 table byte for byte). The velmeshev_L56_modules.csv slot is no longer a
local_ref: the replay mirror still takes the 2026-09-04 table through old_rel, replay_e2e and the new-data mirrors take T04.

audit recheck of the wave-2 fixes (2026-10-22; review record stage3_r01_r04_fixes):
  - R01: L08 tables checked against L06 (l08_problems): both CPM tables with the schema; a zero-row table only for the new set
    PB_top12 recorded empty by L06, with the set sha256 of the fetched L06 file
  - R02: L15 cluster_marker_table.csv has the marker columns and as many rows as the per-group markers (0 allowed)
  - R04: --check prints the analysis status (ANALYSIS STATUS: items a local step reports as "not computed", the later-wave
    analyses not registered) apart from the fetched-file health and the tier completion; --require-computed makes a
    not-computed item fail the check

Every run first checks the map against the path table: each mirror_rel must lie under a prefix of rerun/dr_paths.tsv
(or be dr_manifest.json). Nothing is ever written outside rerun/inputs_frozen/ and the mirror of the variant, and no file
already in the mirror is overwritten (a different file in the same slot stops the run).
"""
import os, sys, glob, json, hashlib, shutil, argparse, subprocess, time, csv

RERUN = os.path.dirname(os.path.abspath(__file__))
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
MAP = os.path.join(RERUN, "dr_fetch_map.tsv")
FROZEN_DIR = os.path.join(RERUN, "inputs_frozen")
SERVER = "ncnp-linux"
SERVER_DS = (os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20/downstream")
OLD_OBJECT_MD5 = "38dfa88e2069746d178433025d5785f3"   # frozen 83,364-nucleus object (run_downstream.sh OLD_OBJ_MD5)
# the 06 manifest the author approved (manifest_md5 of stage1b_designA/GATE_DESIGN_A6_APPROVED.parked on ncnp-linux, equal to
# the local copy below; audit stage-2 core review 2026-10-21). M00 never reads, writes or restores the gate itself.
APPROVED_06_MANIFEST_MD5 = "4e354de73ea150ac2ae01e054fbd0836"
DESIGN_MANIFEST_COPY = os.path.join(DR_DIR, "stage1b_results", "06_manifest.json")
SERVER_VARIANT = {"replay_e2e": "replay"}
MODE_OF = {"main": "main", "r05": "sensitivity", "r15": "sensitivity", "noreinst": "sensitivity", "replay": "replay"}
REPLAY_VARIANTS = ("replay", "replay_e2e")
# steps whose outputs a step reads (run_downstream.sh environment: DR_RUN_MANIFEST, DR_CW_DIR, DR_SIGNATURE, DR_PB_DIR, DR_GENESETS)
STEP_DEPS = {"L01": ["L00"], "L02": ["L00"], "L02w": ["L02"], "L03": ["L00"], "L04": ["L00", "L02w", "L03"],
             "L06": ["L02w", "L03"], "L07": ["L00", "L06"],
             # stage 2 wave 2, CellChat/AUCell: L11 reads the PN count of the L00 manifest; L10 reads no step output
             "L10": ["L00"], "L11": ["L00"],
             # stage 2 wave 2, DE extras (review record stage2_wave2_de_extras): sv2-sv5 read the L02w signature (sv5 also
             # the L02 table); the _old136 runs read the frozen 136 instead; L08 the L06 sets; L09 the L07 sub-cluster table;
             # L04old8 the L00 manifest and the L02w signature
             "L05a": ["L02w"], "L05b": ["L02w"], "L05c": ["L02w"], "L05d": ["L02", "L02w"],
             "L05a_old136": [], "L05b_old136": [], "L05c_old136": [], "L05d_old136": ["L02"],
             "L08": ["L00", "L06"], "L09": ["L00", "L07"], "L04old8": ["L00", "L02w"],
             # wave 2 integration: T03 reads the relayed L02, L02w and L03 (ncnp-trx40 steps.tsv, same JST clock)
             "T03": ["L02", "L02w", "L03"],
             # wave-2 fixes (F05, F10): the remaining wave-2 steps (L12 parts -> T00 h5ad -> T02; L12 PN subset -> T01)
             "L12": ["L00"], "L13": ["L00"], "L14": ["L00"], "L15": ["L00"], "T00": ["L00", "L12"], "T01": ["L00", "L12"],
             "T02": ["T00"],
             # stage 3 (D3, 2026-10-22): T04 scores the relayed L06 gene sets in the Velmeshev nuclei
             "T04": ["L06"],
             # stage 3 (2026-10-22, review record stage3_aucell_seeds): the AUCell seed sweep reads the L11 loom and run record
             "L11s": ["L11"]}
REPLAY_L15_OBJECT_MD5 = "41ac8d9155813c6ed05be8d7f9369df7"   # replay L15 reads the old afterQC object (run_downstream.sh REPLAY_OBJ_L15_MD5)
AUCELL_SEED = 20261020                     # addendum 1 A6 D-g; checked in the L11 run record
FROZEN_136_REL = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
# wave 2 integration (2026-10-21): files of a step folder that M00 does not copy into the mirror (they stay on the server, listed
# with their sha256 in outputs.sha256, which M00 still checks for the files it copies): the CellChat objects of L10 (231 MB in
# replay), the two looms of L11 and the BAMs and pileup chunks of L14 (about 12 GB). None is read by a local step.
FETCH_EXCLUDE = {"L10": ["objects/"], "L11": ["*.loom", "_pyshim/"], "L11s": ["*.loom", "_pyshim/"], "L14": ["bam_rg/", "chunks/"],
                 # wave-2 fixes (F13, F10): large score and data files stay on the servers, listed with their sha256
                 "T02": ["*.full_score.gz"], "T00": ["*.h5ad"], "L12": ["counts.mtx.gz", "*.rds", "obs.csv"], "L13": ["*.mtx.gz"]}
# wave 2 integration: T steps run on ncnp-trx40 (driver DR_ROOT there), fetched directly from the Mac (ncnp-trx40 cannot reach
# ncnp-linux, the Mac reaches both); their steps.tsv is staged as _fetched/steps_trx40.tsv
SERVER_TRX40 = "ncnp-trx40"
SERVER_TRX40_DS = "projects/DMD-research/doublet_reanalysis_2026-10-20/downstream"   # relative to the home folder there

# old reference inputs frozen once for every variant (DR.frozen) and for the C1 comparison (RERUN_PLAN.md 11)
FROZEN = [
    "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv",   # old 136 (C1 items 1, 2; G3a _old sets)
    "2026-09-03_full_reaudit/K_pb_modules/genesets/*.txt",                               # old module gene sets (C1 item 4)
    "2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv",        # old per-animal modules (C1 item 4)
    "2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv",           # C1 item 3
    "2026-09-29_cellwise_primary/results/server/sv1_repro_136_genewise.csv",           # C1 item 2 reference
    "2026-09-29_cellwise_primary/results/LD/G2_class_tests_all.tsv",                   # C1 item 5
    "2026-09-29_cellwise_primary/results/LD/G2_class_tests_main_summary.tsv",          # C1 item 5
    "2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv",    # C1 item 5 (animal-level, reference)
    "2026-09-29_cellwise_primary/results/LA/G3a_pn_per_animal_summary.tsv",            # C1 item 4 (old values)
    "2026-09-29_cellwise_primary/results/LA/G3a_pn_per_animal_values.tsv",
    "2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv",          # C1 item 7
    "2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_candidates13.tsv",    # C1 item 7 (reference)
    # stage 3, M12 rest (2026-10-22, review record stage3_regulon_followups): the human half of F6_cross_species_fix.py
    # (Velmeshev ASD vs control per donor), which does not depend on the mouse data but lies under the F6_SCENIC/ prefix;
    # read by the retargeted analysis_mgi_crossspecies.py (M12e2) in every mirror
    "2026-04-27_results_inventory/F6_SCENIC/C3_human_diff.csv",
]


def sha256f(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_map():
    rows = []
    with open(MAP) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    for l in lines[1:]:
        f = l.split("\t")
        rows.append(dict(zip(head, f + [""] * (len(head) - len(f)))))
    return rows


def check_map(rows, DR):
    bad = []
    for r in rows:
        m = r["mirror_rel"]
        if m == "dr_manifest.json":
            continue
        if m == "-":   # wave-2 fixes (F05, F10): fetched for provenance and checks only, never placed
            if r["step"][:1] not in ("L", "T") or r["server_file"] in ("-", ""):
                bad.append(f"{r['step']}: a provenance-only row (mirror_rel -) needs a server step and file")
            continue
        if DR.table_prefix(m.rstrip("/") + ("/x" if m.endswith("/") else "")) is None:
            bad.append(f"{r['step']} {m}: not under a prefix of dr_paths.tsv")
        if r["old_rel"] not in ("-", "") and not r["old_rel"].endswith("*.txt") and r["old_rel"] != m:
            bad.append(f"{r['step']} {m}: old_rel {r['old_rel']} is not the same relative path")
    if bad:
        raise SystemExit("map / path-table check failed:\n  " + "\n  ".join(bad))
    print(f"map check: {len(rows)} rows, every destination under a prefix of dr_paths.tsv")


def dest_of(mirror, mirror_rel, name):
    return os.path.join(mirror, mirror_rel + name if mirror_rel.endswith("/") else mirror_rel)


class Ledger:
    def __init__(self, mirror):
        self.f = os.path.join(mirror, "M00_manifest.tsv")
        self.mirror = mirror
        self.new = not os.path.exists(self.f)

    def add(self, dest, source, h, n):
        os.makedirs(self.mirror, exist_ok=True)
        with open(self.f, "a") as fh:
            if self.new:
                fh.write("mirror_rel\tsource\tsha256\tbytes\tplaced_at\n"); self.new = False
            fh.write(f"{os.path.relpath(dest, self.mirror)}\t{source}\t{h}\t{n}\t{time.strftime('%Y-%m-%d %H:%M:%S %z')}\n")


def place(src, dest, ledger, source_label, dry):
    h = sha256f(src)
    if os.path.exists(dest):
        hd = sha256f(dest)
        if hd == h:
            print(f"  same      {os.path.relpath(dest, ledger.mirror)}")
            return "same"
        raise SystemExit(f"slot already holds another file: {dest} (sha256 {hd[:12]} vs {h[:12]} from {source_label}); not overwritten")
    print(f"  {'would place' if dry else 'place'}  {os.path.relpath(dest, ledger.mirror)}  <- {source_label}")
    if not dry:
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        shutil.copyfile(src, dest)            # a plain copy (no hard link, no metadata) inside Dropbox
        assert sha256f(dest) == h
        ledger.add(dest, source_label, h, os.path.getsize(dest))
    return "placed"


def freeze(dry):
    os.makedirs(FROZEN_DIR, exist_ok=True)
    sums_f = os.path.join(FROZEN_DIR, "SHA256SUMS")
    sums = {}
    if os.path.exists(sums_f):
        for l in open(sums_f):
            if l.strip():
                h, n = l.rstrip("\n").split("  ", 1); sums[n] = h
    for pat in FROZEN:
        hits = sorted(glob.glob(os.path.join(ANALYSIS, pat)))
        if not hits:
            raise SystemExit(f"frozen input missing in the original folder: {pat}")
        for src in hits:
            rel = os.path.relpath(src, ANALYSIS); dest = os.path.join(FROZEN_DIR, rel); h = sha256f(src)
            if rel in sums:
                if sums[rel] != h:
                    raise SystemExit(f"original of frozen {rel} changed since it was frozen ({sums[rel][:12]} -> {h[:12]})")
                if sha256f(dest) != h:
                    raise SystemExit(f"frozen copy {dest} differs from its SHA256SUMS line")
                continue
            print(f"  {'would freeze' if dry else 'freeze'}  {rel}")
            if not dry:
                os.makedirs(os.path.dirname(dest), exist_ok=True); shutil.copyfile(src, dest); sums[rel] = h
    if not dry:
        with open(sums_f, "w") as fh:
            for n in sorted(sums):
                fh.write(f"{sums[n]}  {n}\n")
    print(f"frozen inputs: {len(sums)} files listed in {sums_f}")


def replay_manifest(mirror, dry):
    """dr_manifest.json of the replay mirror built from the old outputs: counts of the old 83,364-nucleus object."""
    p = os.path.join(mirror, "dr_manifest.json")
    if os.path.exists(p):
        print("  dr_manifest.json already present"); return
    if dry:
        print("  would write dr_manifest.json from the old per-nucleus module table"); return
    import pandas as pd
    t = pd.read_csv(os.path.join(mirror, "2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv"),
                    usecols=["Sample", "Condition", "celltype42"])
    m = dict(variant="replay", mode="replay", source="M00 --source old: counts of the old per-nucleus module table "
             "(2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv) of the frozen old object",
             old_object_md5_expected=OLD_OBJECT_MD5, n_nuclei=int(len(t)),
             n_by_cell_type={k: int(v) for k, v in t.celltype42.value_counts().sort_index().items()},
             n_by_animal={k: int(v) for k, v in t.Sample.value_counts().sort_index().items()},
             n_PN_L6_Htr2c_by_animal={k: int(v) for k, v in t[t.celltype42 == "PN_L6_Htr2c"].Sample.value_counts().sort_index().items()},
             genotype_of_animal={s: c for s, c in t.drop_duplicates("Sample")[["Sample", "Condition"]].sort_values("Sample").values},
             written=time.strftime("%Y-%m-%d %H:%M:%S %z"))
    assert m["n_nuclei"] == 83364 and m["n_by_cell_type"]["PN_L6_Htr2c"] == 3482 and len(m["n_by_animal"]) == 12
    print(f"  {'would write' if dry else 'write'}  dr_manifest.json (83,364 nuclei, PN_L6_Htr2c 3,482, 12 animals)")
    if not dry:
        json.dump(m, open(p, "w"), indent=1)
        Ledger(mirror).add(p, "M00 replay manifest from the old module table", sha256f(p), os.path.getsize(p))


def from_old(rows, mirror, tiers, dry):
    led = Ledger(mirror); n = 0; missing = []
    for r in rows:
        if r["old_rel"] in ("-", "") or r["tier"] not in tiers:
            continue
        hits = sorted(glob.glob(os.path.join(ANALYSIS, r["old_rel"])))
        if not hits:
            missing.append(r["old_rel"]); continue
        for src in hits:
            dest = dest_of(mirror, r["mirror_rel"], os.path.basename(src))
            place(src, dest, led, f"old:{os.path.relpath(src, ANALYSIS)}", dry); n += 1
    if missing:
        print("  old outputs not found (rows skipped):\n    " + "\n    ".join(missing))
        if any(r["tier"] == "core" and r["old_rel"] in missing for r in rows):
            raise SystemExit("a core old output is missing")
    replay_manifest(mirror, dry)
    print(f"replay mirror from old outputs: {n} files ({'dry run' if dry else 'placed or already identical'})")


def from_server(rows, variant, mirror, tiers, steps, dry):
    if variant not in ("replay", "replay_e2e") and os.environ.get("DR_M00_ALLOW_NEW") != "1":
        raise SystemExit(f"fetching the new-data variant {variant} needs DR_M00_ALLOW_NEW=1 (only after the author's gate)")
    sel = [r for r in rows if r["server_file"] not in ("-", "") and r["tier"] in tiers and (not steps or r["step"] in steps)]
    stage = os.path.join(mirror, "_fetched")
    led = Ledger(mirror)
    remote = f"{SERVER}:{SERVER_DS}/{'replay' if variant == 'replay_e2e' else variant}"   # replay_e2e reads the server replay
    if dry:
        sv_ = "replay" if variant == "replay_e2e" else variant
        for st in sorted({r["step"] for r in sel}):
            rem_ = f"{SERVER_TRX40}:{SERVER_TRX40_DS}/{sv_}" if st.startswith("T") else remote
            ex_ = FETCH_EXCLUDE.get(st, [])
            print(f"  would rsync {rem_}/{st}/ -> {stage}/{st}/{' (excluding ' + ', '.join(ex_) + ')' if ex_ else ''} and check outputs.sha256 and steps.tsv")
        return
    os.makedirs(stage, exist_ok=True)
    sv = "replay" if variant == "replay_e2e" else variant
    remote_t = f"{SERVER_TRX40}:{SERVER_TRX40_DS}/{sv}"   # wave 2 integration: T steps from ncnp-trx40
    status = {}
    hosts = [("steps.tsv", remote)] + ([("steps_trx40.tsv", remote_t)] if any(r["step"].startswith("T") for r in sel) else [])
    for local_name, rem in hosts:
        subprocess.run(["rsync", "-a", f"{rem}/steps.tsv", f"{stage}/{local_name}"], check=True)
        with open(f"{stage}/{local_name}") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if (row["step"].startswith("T")) == (local_name == "steps_trx40.tsv"):
                    status[row["step"]] = row["status"]
    for st in sorted({r["step"] for r in sel}):
        if status.get(st) != "ok":
            raise SystemExit(f"step {st} of {variant} has status {status.get(st)!r} in steps.tsv on the server")
        excl = FETCH_EXCLUDE.get(st, [])
        rem = remote_t if st.startswith("T") else remote
        subprocess.run(["rsync", "-a", "--delete"] + [f"--exclude={e}" for e in excl] + [f"{rem}/{st}/", f"{stage}/{st}/"], check=True)
        # run_downstream.sh writes outputs.sha256 only after the step's scripts succeed and appends no row on failure, so the
        # last "ok" row of steps.tsv can belong to an earlier run when a REDO failed (integration 2026-10-21): require the
        # list and require that it covers exactly the files present
        probs_, info_ = verify_fetched_dir(stage, st)
        if probs_:
            raise SystemExit("; ".join(probs_))
        print(info_)
        for r in [r for r in sel if r["step"] == st]:
            hits = sorted(glob.glob(f"{stage}/{st}/{r['server_file']}"))
            if not hits:
                raise SystemExit(f"{st}: {r['server_file']} not in the step output")
            if r["mirror_rel"] == "-":   # provenance only (F05, F10): fetched and checked, not placed
                continue
            for src in hits:
                dest = dest_of(mirror, r["mirror_rel"], os.path.basename(src))
                if variant == "replay" and os.path.exists(dest):
                    same = sha256f(dest) == sha256f(src)
                    print(f"  replay {'IDENTICAL' if same else 'DIFFERS'}: server {st}/{os.path.basename(src)} vs mirror {os.path.relpath(dest, mirror)}")
                    continue
                place(src, dest, led, f"server:{rem}/{st}/{os.path.relpath(src, f'{stage}/{st}')}", dry)   # rem: the host of the step
    if variant == "replay_e2e":
        local_refs(rows, mirror, tiers, led, dry)
    static_inputs(rows, mirror, tiers, led, dry)   # wave 2 integration: every variant
    # every variant (audit F05): the shared semantic checks, plus the replay-only ones for replay and replay_e2e
    probs, done, deferred = semantic_checks(mirror, variant, rows)
    report_semantic(probs, done, deferred)
    if probs:
        raise SystemExit(f"semantic checks of the {variant} fetch failed (files placed so far stay in the mirror and the ledger):\n  "
                         + "\n  ".join(probs))


def verify_fetched_dir(stage, st):
    """wave-2 fixes (F11): the check of a fetched step folder, shared by the fetch and by --check. Returns (problems, info):
    outputs.sha256 present; the files present = the listed files minus those left on the server (FETCH_EXCLUDE); every
    present file has its listed sha256."""
    d = f"{stage}/{st}"; excl = FETCH_EXCLUDE.get(st, [])
    if not os.path.exists(f"{d}/outputs.sha256"):
        return [f"{st}: no outputs.sha256 (step incomplete or failed after the last ok row)"], ""
    listed = {}
    for l in open(f"{d}/outputs.sha256"):
        if l.strip():
            h, n = l.rstrip("\n").split(None, 1); listed[n.lstrip("*").removeprefix("./")] = h
    present = {os.path.relpath(os.path.join(dp, f), d) for dp, _, fs in os.walk(d) for f in fs if not f.endswith(".sha256")}
    left = {n for n in listed if excluded(n, excl)}   # listed but left on the server (FETCH_EXCLUDE)
    if present != set(listed) - left:
        return [f"{st}: files present {sorted(present ^ (set(listed) - left))[:5]} differ from outputs.sha256"], ""
    bad = [f"{st}/{n}: sha256 differs from outputs.sha256" for n, h in listed.items() if n not in left and sha256f(f"{d}/{n}") != h]
    info = f"  {st}: {len(listed)} files listed in outputs.sha256, {len(listed) - len(left)} present and matching" + \
           (f", {len(left)} left on the server ({', '.join(excl)})" if left else "")
    return bad, info


def local_run_hashes(mirror):
    """wave-2 fixes (F11): output path -> sha256 recorded by the last successful run of its local step
    (<mirror>/_run_logs/run_local_steps.tsv, exit 0, no MISSING)."""
    f = os.path.join(mirror, "_run_logs", "run_local_steps.tsv"); out = {}
    if not os.path.exists(f):
        return out
    for r in csv.DictReader(open(f), delimiter="\t"):
        try:
            hs = json.loads(r["outputs_sha256"])
        except Exception:
            continue
        if str(r.get("exit")) == "0" and "MISSING" not in hs.values():
            out.update(hs)
    return out


def rewritten_by_local_step(mirror, rel, cur_sha):
    """F11: True when rel is an output of a local step whose last successful run recorded exactly the current file."""
    return rel in local_outputs() and local_run_hashes(mirror).get(rel) == cur_sha


def local_refs(rows, mirror, tiers, led, dry):
    """replay_e2e: the old local outputs that the retargeted scripts read only as reproduction references (step local_ref)."""
    for r in rows:
        if r["step"] != "local_ref" or r["tier"] not in tiers:
            continue
        hits = sorted(glob.glob(os.path.join(ANALYSIS, r["old_rel"])))
        if not hits:
            raise SystemExit(f"local reference missing in the original folder: {r['old_rel']}")
        for src in hits:
            dest = dest_of(mirror, r["mirror_rel"], os.path.basename(src))
            if os.path.exists(dest) and sha256f(dest) != sha256f(src) and rewritten_by_local_step(mirror, os.path.relpath(dest, mirror), sha256f(dest)):
                # wave 2 integration: the slot is also the output of a local step that has run since (e.g. M02p writes
                # K_pb_modules/pn_per_animal_modules.csv, M05b ranked_tests_control_contrasts.csv); keep the step's output.
                # F11: only when run_local_steps.tsv records a successful run of that step with exactly this file
                print(f"  kept      {os.path.relpath(dest, mirror)} (local_ref slot rewritten by a successful local step run; not replaced)")
                continue
            place(src, dest, led, f"old:{os.path.relpath(src, ANALYSIS)}", dry)


def local_outputs():
    """wave 2 integration: every output path of rerun/run_local.py STEPS (relative to the mirror)."""
    sys.path.insert(0, RERUN)
    from run_local import STEPS
    return {o for st in STEPS for o in st[3]}


def excluded(name, patterns):
    """wave 2 integration: True when a path listed in outputs.sha256 matches a FETCH_EXCLUDE pattern (dir/ or glob)."""
    import fnmatch
    return any(name.startswith(p) if p.endswith("/") else fnmatch.fnmatch(os.path.basename(name), p) for p in patterns)


def static_inputs(rows, mirror, tiers, led, dry):
    """wave 2 integration: fixed inputs that do not depend on the mouse data but lie under a mirror prefix (step static_input),
    copied from the original folder into every mirror (from_old places them through old_rel)."""
    for r in rows:
        if r["step"] != "static_input" or r["tier"] not in tiers:
            continue
        hits = sorted(glob.glob(os.path.join(ANALYSIS, r["old_rel"])))
        if not hits:
            raise SystemExit(f"static input missing in the original folder: {r['old_rel']}")
        for src in hits:
            place(src, dest_of(mirror, r["mirror_rel"], os.path.basename(src)), led, f"static:{os.path.relpath(src, ANALYSIS)}", dry)


def md5f(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def last_ok_rows(stage):
    """Last ok row of each step in the fetched steps.tsv (the row M00 used to accept the step)."""
    rows = {}
    with open(os.path.join(stage, "steps.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] == "ok" and not r["step"].startswith("T"):
                rows[r["step"]] = r
    tf = os.path.join(stage, "steps_trx40.tsv")   # wave 2 integration: the T steps' rows from ncnp-trx40
    if os.path.exists(tf):
        with open(tf) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["status"] == "ok" and r["step"].startswith("T"):
                    rows[r["step"]] = r
    return rows


def semantic_checks(mirror, variant, map_rows):
    """Shared semantic checks of a mirror filled from the server (module docstring; audit F05). Returns (problems, checks
    done, checks deferred because their inputs are not fetched yet)."""
    stage = os.path.join(mirror, "_fetched")
    probs, done, deferred = [], [], []
    if not os.path.exists(os.path.join(stage, "steps.tsv")):
        deferred.append("all: no server fetch in this mirror (_fetched/steps.tsv absent)")
        return probs, done, deferred
    sv = SERVER_VARIANT.get(variant, variant); mode = MODE_OF[sv]; replay = variant in REPLAY_VARIANTS
    fetched = {d for d in os.listdir(stage) if os.path.isdir(os.path.join(stage, d)) and os.path.exists(os.path.join(stage, d, "outputs.sha256"))}
    okrows = last_ok_rows(stage)
    have = lambda st: st in fetched and st in okrows
    core_steps = sorted({r["step"] for r in map_rows if r["tier"] == "core" and r["step"].startswith("L")})

    # ---- L00 run manifest
    man = None
    if have("L00"):
        mf = os.path.join(stage, "L00", "dr_manifest.json"); man = json.load(open(mf))
        if man.get("variant") != sv or man.get("mode") != mode or man.get("smoke") is not False:
            probs.append(f"L00 dr_manifest.json variant/mode/smoke = {man.get('variant')}/{man.get('mode')}/{man.get('smoke')}, expected {sv}/{mode}/False")
        placed = os.path.join(mirror, "dr_manifest.json")
        if variant != "replay" and (not os.path.exists(placed) or sha256f(placed) != sha256f(mf)):
            probs.append("the dr_manifest.json in the mirror is not the fetched L00 manifest")
        objs = {k: man.get("objects", {}).get(k, {}).get("md5") for k in ("analysis", "all")}
        if replay:   # replay-only: the frozen old object, no 06 manifest
            if objs["analysis"] != OLD_OBJECT_MD5 or objs["all"] != OLD_OBJECT_MD5:
                probs.append(f"replay: dr_manifest objects md5 {objs} are not the frozen old object {OLD_OBJECT_MD5}")
            if man.get("design_manifest"):
                probs.append("replay: dr_manifest names a 06 manifest")
        else:
            dmd5 = (man.get("design_manifest") or {}).get("md5")
            if dmd5 != APPROVED_06_MANIFEST_MD5:
                probs.append(f"dr_manifest design_manifest.md5 {dmd5} is not the approved 06 manifest {APPROVED_06_MANIFEST_MD5}")
            if not os.path.exists(DESIGN_MANIFEST_COPY) or md5f(DESIGN_MANIFEST_COPY) != APPROVED_06_MANIFEST_MD5:
                probs.append(f"local copy {DESIGN_MANIFEST_COPY} is missing or is not the approved 06 manifest")
            else:
                dm = json.load(open(DESIGN_MANIFEST_COPY))
                want = {"analysis": dm["variants"][dm["objects"][sv]]["md5"], "all": dm["variants"][dm["objects_all"][sv]]["md5"]}
                if objs != want:
                    probs.append(f"dr_manifest objects md5 {objs} differ from the approved 06 manifest's objects of {sv} {want}")
            al = man.get("allowed_cell_types") or []
            al = [al] if isinstance(al, str) else list(al)   # R toJSON(auto_unbox) writes a one-element list as a string
            if mode == "sensitivity" and al not in (["PN_L6_Htr2c"], []):
                probs.append(f"sensitivity manifest allows {al}")
        done.append("L00 manifest (variant, mode, smoke, objects" + (", frozen old object)" if replay else ", approved 06 manifest)"))
    else:
        deferred.append("L00 manifest (L00 not fetched)")

    # ---- step rows: object md5, 06 manifest md5, run order, permission list
    for st in sorted(fetched):
        if st not in okrows:
            probs.append(f"{st}: fetched but no ok row in steps.tsv"); continue
        r = okrows[st]
        if man is not None:
            role = r["object"].split(":", 1)[0]
            want = man["objects"]["all"]["md5"] if role == "all" else man["objects"]["analysis"]["md5"]
            if replay and st == "L15":   # F10: replay L15 reads the old afterQC object, as 040 did (run_downstream.sh)
                want = REPLAY_L15_OBJECT_MD5
            if r.get("object_md5", "") != want:
                probs.append(f"{st}: steps.tsv object_md5 {r.get('object_md5')!r} is not the L00 manifest's {role} object {want}")
        dmd = r.get("design_manifest_md5", "")
        if (replay and dmd) or (not replay and dmd != APPROVED_06_MANIFEST_MD5):
            probs.append(f"{st}: steps.tsv design_manifest_md5 {dmd!r} (expected {'empty' if replay else APPROVED_06_MANIFEST_MD5})")
        if mode == "sensitivity" and r.get("allowed_types", "") != "PN_L6_Htr2c":
            probs.append(f"{st}: sensitivity row allows {r.get('allowed_types')!r}")
        for dep in STEP_DEPS.get(st, []):
            if dep not in okrows:
                probs.append(f"{st}: its input step {dep} has no ok row in steps.tsv")
            elif r["start"] < okrows[dep]["end"]:
                probs.append(f"{st} started {r['start']} before the last ok run of {dep} ended {okrows[dep]['end']} (outputs of separate runs)")
        done.append(f"{st} row (object md5, 06 manifest md5, order after {STEP_DEPS.get(st, [])})")

    # ---- L02w signature
    ss = None
    if have("L02w"):
        ss = json.load(open(os.path.join(stage, "L02w", "signature_summary.json")))
        sig = os.path.join(stage, "L02w", "F3_dr_DP140_effect.csv")
        if ss.get("variant") != sv or ss.get("mode") != mode:
            probs.append(f"signature_summary.json belongs to {ss.get('variant')}/{ss.get('mode')}")
        if md5f(sig) != ss["signature_md5"]:
            probs.append("fetched signature md5 differs from signature_summary.json")
        import pandas as pd
        d = pd.read_csv(sig, keep_default_na=False)
        nd, nu = int((d.dp140_effect == "DP140_loss_Down").sum()), int((d.dp140_effect == "DP140_loss_Up").sum())
        if (nd, nu, nd + nu, len(d)) != (ss["n_down"], ss["n_up"], ss["n_called"], ss["n_rows"]):
            probs.append(f"signature counts {nd}/{nu}/{len(d)} rows differ from signature_summary.json {ss['n_down']}/{ss['n_up']}/{ss['n_rows']}")
        if variant != "replay":
            msig = os.path.join(mirror, "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
            if not os.path.exists(msig) or md5f(msig) != ss["signature_md5"]:
                probs.append("the signature placed in the mirror is not the L02w file of signature_summary.json")
        done.append(f"L02w signature (md5, counts {nd}/{nu} from signature_summary.json)")
        if have("L02"):
            src = os.path.join(stage, "L02", "cw_full_mdx23_vs_mdx52.csv")
            if md5f(src) != ss.get("source_md5"):
                probs.append("signature_summary.json source_md5 is not the md5 of the fetched L02 cw_full_mdx23_vs_mdx52.csv")
            done.append("L02w source = fetched L02 table")
        else:
            deferred.append("L02w source_md5 (L02 not fetched)")
    else:
        deferred.append("L02w signature (L02w not fetched)")

    # ---- L06 and L07
    if have("L06"):
        import pandas as pd
        ru = json.load(open(os.path.join(stage, "L06", "L06_rules.json")))
        if ru.get("variant") != sv or ru.get("mode") != mode:
            probs.append(f"L06_rules.json belongs to {ru.get('variant')}/{ru.get('mode')}")
        if have("L02w") and ru.get("signature_md5") != md5f(os.path.join(stage, "L02w", "F3_dr_DP140_effect.csv")):
            probs.append("L06 was built from another signature than the fetched L02w file")
        if have("L03"):
            for k, h in (ru.get("deseq2_md5") or {}).items():
                if md5f(os.path.join(stage, "L03", f"01_DESeq2_PB_{k}.csv")) != h:
                    probs.append(f"L06 was built from another DESeq2 {k} table than the fetched L03 file")
        else:
            deferred.append("L06 DESeq2 inputs (L03 not fetched)")
        szf = os.path.join(stage, "L06", "L06_set_sizes.tsv")
        if not os.path.exists(szf):
            probs.append("L06_set_sizes.tsv missing (L06 older than the F02 fix)")
        else:
            sz = pd.read_csv(szf, sep="\t").set_index("set")
            for k, n in sz.n_genes.items():
                f = os.path.join(stage, "L06", "genesets", f"{k}.txt")
                if not os.path.exists(f) or len(open(f).read().split()) != int(n):
                    probs.append(f"L06 set {k}: file and L06_set_sizes.tsv differ")
            if ss is not None and (int(sz.loc["CW_Down", "n_genes"]), int(sz.loc["CW_Up", "n_genes"])) != (ss["n_down"], ss["n_up"]):
                probs.append("L06 CW set sizes differ from signature_summary.json")
            if (sz[sz.kind == "old"].n_genes <= 0).any():
                probs.append("a frozen _old set is empty in L06_set_sizes.tsv")
            if have("L07"):
                stf = os.path.join(stage, "L07", "L07_set_status.tsv")
                if not os.path.exists(stf):
                    probs.append("L07_set_status.tsv missing (L07 older than the F02 fix)")
                else:
                    stt = pd.read_csv(stf, sep="\t").set_index("set")
                    if not stt.n_genes.sort_index().equals(sz.n_genes.sort_index()):
                        probs.append("L07 set sizes differ from L06_set_sizes.tsv")
                    if set(stt.index[stt.status != "scored"]) != set(sz.index[sz.n_genes == 0]):
                        probs.append("L07 status: the not-scorable sets are not the empty L06 sets")
                done.append("L07 set status = L06 sizes")
            else:
                deferred.append("L07 set status (L07 not fetched)")
        done.append("L06 inputs and set sizes")
    else:
        deferred.append("L06 inputs and set sizes (L06 not fetched)")
    # ---- L05a-d and their _old136 runs (stage 2 wave 2, DE extras): the gene set each run used (L05_set_used.json)
    old136_md5 = md5f(os.path.join(FROZEN_DIR, FROZEN_136_REL))
    for st in ("L05a", "L05b", "L05c", "L05d", "L05a_old136", "L05b_old136", "L05c_old136", "L05d_old136"):
        if not have(st):
            continue
        rf = os.path.join(stage, st, "L05_set_used.json")
        if not os.path.exists(rf):
            probs.append(f"{st}: L05_set_used.json missing"); continue
        rec = json.load(open(rf))
        if rec.get("variant") != sv or rec.get("mode") != mode or rec.get("step") != st:
            probs.append(f"{st}: L05_set_used.json belongs to {rec.get('step')} {rec.get('variant')}/{rec.get('mode')}")
        if st.endswith("_old136"):
            if rec.get("set_md5") != old136_md5 or (rec.get("n_down"), rec.get("n_up")) != (113, 23):
                probs.append(f"{st}: the run did not use the frozen old 136 (md5 {rec.get('set_md5')})")
            done.append(f"{st} used the frozen old 136")
        elif have("L02w"):
            sigf = os.path.join(stage, "L02w", "F3_dr_DP140_effect.csv")
            if rec.get("set_md5") != md5f(sigf) or (ss is not None and (rec.get("n_down"), rec.get("n_up")) != (ss["n_down"], ss["n_up"])):
                probs.append(f"{st}: the run used another set than the fetched L02w signature (md5 {rec.get('set_md5')})")
            done.append(f"{st} used the fetched L02w signature")
        else:
            deferred.append(f"{st} set record (L02w not fetched)")
    if have("L04old8"):   # stage 2 wave 2: the old 8-animal tracking (A6 D-h) names its variant, the frozen 136 and the signature
        mf = json.load(open(os.path.join(stage, "L04old8", "L04old8_manifest.json")))
        if mf.get("variant") != sv or mf.get("mode") != mode:
            probs.append(f"L04old8 manifest belongs to {mf.get('variant')}/{mf.get('mode')}")
        if (mf.get("sets") or {}).get("old136", {}).get("md5") != old136_md5:
            probs.append("L04old8 did not use the frozen old 136")
        if have("L02w") and ((mf.get("sets") or {}).get("new_signature") or {}).get("md5") != md5f(os.path.join(stage, "L02w", "F3_dr_DP140_effect.csv")):
            probs.append("L04old8 used another signature than the fetched L02w file")
        if set((mf.get("summary") or {})) != {"counts", "data_as_old"}:
            probs.append("L04old8 manifest does not hold both inputs (counts, data_as_old)")
        done.append("L04old8 manifest (variant, frozen 136, signature, both inputs)")
    # ---- L10 and L11 run records (stage 2 wave 2, 2026-10-21)
    if have("L10"):
        run = json.load(open(os.path.join(stage, "L10", "L10_run.json")))
        al = run.get("allowed_cell_types") or []
        al = [al] if isinstance(al, str) else list(al)
        row_al = [t for t in okrows["L10"].get("allowed_types", "").split(",") if t]
        if run.get("variant") != sv or run.get("mode") != mode:
            probs.append(f"L10_run.json belongs to {run.get('variant')}/{run.get('mode')}")
        if sorted(al) != sorted(row_al):
            probs.append(f"L10 fitted the types {al}, steps.tsv allowed {row_al}")
        if "PN_L6_Htr2c" not in al or run.get("target") != "PN_L6_Htr2c":
            probs.append("L10: PN_L6_Htr2c is not the target or not among the fitted types")
        tf = os.path.join(stage, "L10", "L10_types.tsv")
        if os.path.exists(tf):
            import pandas as pd
            tt = pd.read_csv(tf, sep="\t")
            if sorted(tt.cell_type[tt.status.str.startswith("included")]) != sorted(al):
                probs.append("L10_types.tsv included types differ from L10_run.json")
        else:
            probs.append("L10_types.tsv missing")
        done.append("L10 run record (variant, fitted types = steps.tsv permission list, target)")
    if have("L11"):
        rec = json.load(open(os.path.join(stage, "L11", "L11_aucell_run.json")))
        if rec.get("variant") != sv or rec.get("mode") != mode:
            probs.append(f"L11_aucell_run.json belongs to {rec.get('variant')}/{rec.get('mode')}")
        if rec.get("seed") != AUCELL_SEED:
            probs.append(f"L11 AUCell seed {rec.get('seed')} is not {AUCELL_SEED}")
        if (rec.get("regulons") or {}).get("n") != 192 or (rec.get("features") or {}).get("n") != 6339:
            probs.append("L11 did not use the frozen 192 regulons and 6,339 features")
        if man is not None and rec.get("n_nuclei") != int(man.get("PN_L6_Htr2c", {}).get("total", -1)):
            probs.append(f"L11 scored {rec.get('n_nuclei')} nuclei, the L00 manifest has {man.get('PN_L6_Htr2c', {}).get('total')} PN_L6_Htr2c")
        done.append("L11 run record (seed, frozen regulons and features, PN count = L00 manifest)")
    # ---- wave-2 fixes (F05, F10): L12, L13, L15 summaries and the T steps' derivation back to the fetched L steps
    def jl(st, f):
        q = os.path.join(stage, st, f)
        return json.load(open(q)) if os.path.exists(q) else None
    an_md5 = man["objects"]["analysis"]["md5"] if man is not None else None
    all_md5 = man["objects"]["all"]["md5"] if man is not None else None
    for st, f, key, want in (("L12", "L12_summary.json", "object", an_md5), ("L13", "L13_summary.json", "object_all", all_md5),
                             ("L15", "L15_summary.json", "object", REPLAY_L15_OBJECT_MD5 if replay else an_md5)):
        if not have(st):
            continue
        sm = jl(st, f)
        if sm is None:
            probs.append(f"{st}: {f} missing"); continue
        if (sm.get("variant"), sm.get("mode")) != (sv, mode):
            probs.append(f"{st}: {f} belongs to {sm.get('variant')}/{sm.get('mode')}")
        if want and (sm.get(key) or {}).get("md5") != want:
            probs.append(f"{st}: {f} {key} md5 {(sm.get(key) or {}).get('md5')} is not {want}")
        if st == "L15" and (sm.get("groups_tested") != sm.get("groups_total") or sm.get("test_hook_groups") or sm.get("groups_failed", 1) != 0):
            probs.append("L15: not every group tested, a test hook used, or groups_failed missing / not 0")
        done.append(f"{st} summary (variant, mode, object md5{'' if st != 'L15' else ', every group tested'})")
    if have("L15"):   # audit recheck R02 (2026-10-22): marker columns, rows = the per-group markers (0 rows allowed)
        tab = list(csv.reader(open(os.path.join(stage, "L15", "cluster_marker_table.csv"))))
        if not tab or tab[0] != L15_COLS:
            probs.append(f"L15: cluster_marker_table.csv columns {tab[0] if tab else None}, not {L15_COLS}")
        gs = list(csv.DictReader(open(os.path.join(stage, "L15", "L15_group_status.tsv")), delimiter="\t"))
        sm = jl("L15", "L15_summary.json") or {}
        n_tab, n_gs = len(tab) - 1, sum(int(r["markers"]) for r in gs)
        if n_tab != n_gs or sm.get("markers") != n_tab or len(gs) != sm.get("groups_tested"):
            probs.append(f"L15: marker rows {n_tab}, group status sum {n_gs} over {len(gs)} groups, summary markers {sm.get('markers')} "
                         f"over {sm.get('groups_tested')} groups")
        done.append(f"L15 marker table ({n_tab} rows = group status sum; columns)")
    if have("L08"):   # audit recheck R01 (2026-10-22)
        l8 = l08_problems(os.path.join(stage, "L08"), os.path.join(stage, "L06") if have("L06") else None)
        probs += l8
        if have("L06"):
            done.append("L08 tables (schema; a zero-row table only for a set that L06 recorded empty, set sha256 = fetched L06 file)")
        else:
            deferred.append("L08 set hashes and sizes vs L06 (L06 not fetched)")
    def chain(tst, rec, need):
        """an inputs record of a T step against the fetched L step files it names (md5 of the same relative file)"""
        if rec is None:
            probs.append(f"{tst}: {tst}_inputs.json missing (T step older than the F05 fix)"); return
        if (rec.get("variant"), rec.get("mode")) != (sv, mode) or rec.get("problems"):
            probs.append(f"{tst}: inputs record {rec.get('variant')}/{rec.get('mode')} problems {rec.get('problems')}")
        for ls in need:
            fm = (rec.get("folders", {}).get(ls) or {}).get("files_md5") or {}
            if not fm:
                probs.append(f"{tst}: inputs record lists no files of {ls}"); continue
            if not have(ls):
                deferred.append(f"{tst} inputs vs fetched {ls} ({ls} not fetched)"); continue
            for n, h in fm.items():
                q = os.path.join(stage, ls, n)
                if os.path.exists(q) and md5f(q) != h:
                    probs.append(f"{tst}: read {ls}/{n} md5 {h}, the fetched {ls} file has another md5 (separate runs)")
            if not any(os.path.exists(os.path.join(stage, ls, n)) for n in fm):
                probs.append(f"{tst}: none of the {ls} files it read is in the fetched {ls}")
        if man is not None and rec.get("object_md5") and rec["object_md5"] != {"analysis": an_md5, "all": all_md5}:
            probs.append(f"{tst}: inputs record objects {rec.get('object_md5')} differ from the L00 manifest")
        done.append(f"{tst} inputs record vs fetched {need}")
    for tst, need in (("T00", ["L00", "L12"]), ("T01", ["L00", "L12"]), ("T02", ["L00", "L12"]), ("T03", ["L00", "L02", "L02w", "L03"]),
                      ("T04", ["L00", "L06"])):
        if have(tst):
            chain(tst, jl(tst, f"{tst}_inputs.json"), need)
    if have("T04"):   # stage 3 (D3): sets of the fetched L06, old sets reproduce the 2026-09-04 table
        t4 = jl("T04", "T04_summary.json") or {}
        if (t4.get("variant"), t4.get("mode")) != (sv, mode):
            probs.append(f"T04 summary belongs to {t4.get('variant')}/{t4.get('mode')}")
        if t4.get("old_sets_reproduce_old_table") is not True:
            probs.append("T04: the frozen old sets did not reproduce the 2026-09-04 Velmeshev table")
        if have("L06"):
            for n, si in (t4.get("sets") or {}).items():
                q = os.path.join(stage, "L06", "genesets", si.get("file", "") + ".txt")
                if not os.path.exists(q) or md5f(q) != si.get("md5"):
                    probs.append(f"T04 set {n}: {si.get('file')}.txt md5 {si.get('md5')} is not the fetched L06 file")
            done.append(f"T04 summary (variant, mode, {len(t4.get('sets') or {})} sets = fetched L06 files, old sets reproduce the 2026-09-04 table)")
        else:
            deferred.append("T04 sets vs fetched L06 (L06 not fetched)")
    if have("T00"):
        t0 = jl("T00", "T00_summary.json") or {}
        if (t0.get("variant"), t0.get("mode")) != (sv, mode):
            probs.append(f"T00 summary belongs to {t0.get('variant')}/{t0.get('mode')}")
        ir = os.path.join(stage, "T00", "T00_inputs.json")
        if os.path.exists(ir) and t0.get("inputs_record_md5") != md5f(ir):
            probs.append("T00_summary.json names another inputs record")
    if have("T02"):
        t2 = jl("T02", "T02_summary.json") or {}
        if t2.get("n_ctrl") != 10000 or sorted(t2.get("runs", {})) != sorted(["ASD_MHC", "ASD", "SCZ", "BD", "SCZEUR"]) or t2.get("skip_downstream"):
            probs.append(f"T02: not the full run (n_ctrl {t2.get('n_ctrl')}, runs {sorted(t2.get('runs', {}))}, skip {t2.get('skip_downstream')})")
        if any(v.get("class_test_returncode") != 0 for v in t2.get("runs", {}).values()):
            probs.append("T02: a class-level test failed or is missing")
        t0 = jl("T00", "T00_summary.json") if have("T00") else None
        cons = (jl("T02", "T02_inputs.json") or {}).get("consumed", {})
        h5 = [h for pth, h in cons.items() if pth.endswith(".h5ad")]
        if t0 is None:
            deferred.append("T02 h5ad vs T00 (T00 not fetched)")
        elif h5 != [t0.get("h5ad_md5")]:
            probs.append(f"T02 read the h5ad md5 {h5}, T00 wrote {t0.get('h5ad_md5')}")
        else:
            done.append("T02 h5ad = the fetched T00 h5ad (md5), full run with class tests")
    missing_core = [st for st in core_steps if st not in fetched]
    if missing_core:
        deferred.append(f"core steps not fetched yet: {missing_core}")
    return probs, done, deferred


L15_COLS = ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene", "cluster_gene"]
L08_COLS = ["Sample", "Condition", "n_cells", "gene", "cpm"]
L08_OUT = {"PB_top12": "PB_top12_per_mouse_cpm.csv", "PB_top12_by_padj_old": "PB_top12_per_mouse_cpm_old.csv"}


def l08_problems(d8, d6):
    """audit recheck R01 (2026-10-22): the L08 tables of a fetched L08 folder. Both tables exist with the schema (the driver and
    the fetch already require the files). A table with no row is accepted only for the new set PB_top12 with status "not
    scorable: empty set", 0 genes, and (when L06 is fetched) L06_set_sizes.tsv size 0 and the fetched L06 set file with the
    sha256 recorded by L08; a written table has 12 animals x the genes in the matrix. L08 folders written before R01 have no
    rows column (the rows are counted here)."""
    pr = []
    st = list(csv.DictReader(open(os.path.join(d8, "L08_set_status.tsv")), delimiter="\t"))
    if {r["set"]: r["output"] for r in st} != L08_OUT:
        return [f"L08: set status lists {[(r['set'], r['output']) for r in st]}"]
    sz = None
    if d6 is not None:
        sz = {r["set"]: int(r["n_genes"]) for r in csv.DictReader(open(os.path.join(d6, "L06_set_sizes.tsv")), delimiter="\t")}
    for r in st:
        k, f = r["set"], os.path.join(d8, r["output"])
        if not os.path.exists(f):
            pr.append(f"L08 {k}: {r['output']} missing"); continue
        tab = list(csv.reader(open(f))); n = len(tab) - 1
        if not tab or tab[0] != L08_COLS:
            pr.append(f"L08 {r['output']}: columns {tab[0] if tab else None}, not {L08_COLS}")
        if r.get("rows") not in (None, "") and int(r["rows"]) != n:
            pr.append(f"L08 {k}: status rows {r['rows']}, table {n}")
        if d6 is not None:
            gf = os.path.join(d6, "genesets", f"{k}.txt")
            if not os.path.exists(gf) or sha256f(gf) != r["sha256"]:
                pr.append(f"L08 {k}: set sha256 {r['sha256'][:12]} is not the fetched L06 genesets/{k}.txt (separate runs)")
            if sz.get(k) != int(r["n_genes"]):
                pr.append(f"L08 {k}: {r['n_genes']} genes, L06_set_sizes.tsv {sz.get(k)}")
        if r["status"] == "written":
            ns = len({x[0] for x in tab[1:]})
            if not (int(r["n_genes"]) > 0 and int(r["n_in_matrix"]) > 0 and ns == 12 and n == ns * int(r["n_in_matrix"])):
                pr.append(f"L08 {k}: written with {n} rows, {ns} animals, {r['n_in_matrix']} genes in the matrix")
        elif r["status"] == "not scorable: empty set":
            if k != "PB_top12" or int(r["n_genes"]) != 0 or n != 0 or (sz is not None and sz.get(k) != 0):
                pr.append(f"L08 {k}: empty-set status without an empty L06 set and a zero-row table "
                          f"(L06 {sz.get(k) if sz is not None else 'not fetched'}, rows {n})")
        else:
            pr.append(f"L08 {k}: status {r['status']!r}")
    return pr


def report_semantic(probs, done, deferred):
    print(f"  semantic checks: {len(done)} done, {len(deferred)} deferred, {len(probs)} problems")
    for d in done:
        print(f"    done      {d}")
    for d in deferred:
        print(f"    DEFERRED  {d}")
    for p in probs:
        print(f"    PROBLEM   {p}")


def check(mirror):
    """Fetched-file health, part 1: every file of the ledger re-hashed. A local_ref slot that a local step rewrote is exempt
    only when run_local_steps.tsv records a successful run of that step with exactly the current file (F11)."""
    f = os.path.join(mirror, "M00_manifest.tsv"); bad = 0; n = 0
    for row in csv.DictReader(open(f), delimiter="\t"):
        p = os.path.join(mirror, row["mirror_rel"]); n += 1
        if not os.path.exists(p) or sha256f(p) != row["sha256"]:
            if os.path.exists(p) and str(row["source"]).startswith("old:") and rewritten_by_local_step(mirror, row["mirror_rel"], sha256f(p)):
                print(f"  rewritten by a successful local step run (local_ref slot, recorded hash; not counted): {row['mirror_rel']}"); continue
            bad += 1; print(f"  CHANGED or missing: {row['mirror_rel']}")
    print(f"check: {n} recorded files, {bad} changed or missing")
    return bad == 0


def check_fetched(mirror):
    """Fetched-file health, part 2 (F11): every _fetched/<step>/ against its outputs.sha256 (the check of the fetch)."""
    stage = os.path.join(mirror, "_fetched"); bad = []
    if not os.path.isdir(stage):
        return bad, 0
    steps = sorted(d for d in os.listdir(stage) if os.path.isdir(os.path.join(stage, d)))
    for st in steps:
        p, _ = verify_fetched_dir(stage, st)
        bad += p
    print(f"check: {len(steps)} fetched step folders against their outputs.sha256, {len(bad)} problems")
    for b in bad:
        print(f"  PROBLEM {b}")
    return bad, len(steps)


def tier_completion(mirror, variant, rows, tiers, probs, deferred):
    """F10: is the requested tier complete in this mirror? Server steps of the tier (map rows of the tier with a server file)
    fetched with an ok row; no semantic problem or deferred check; every local step of the tier (run_local.py STEPS) with a
    successful last run whose recorded output hashes are the current files. Returns the list of missing items."""
    stage = os.path.join(mirror, "_fetched"); miss = []
    okrows = last_ok_rows(stage) if os.path.exists(os.path.join(stage, "steps.tsv")) else {}
    fetched = {d for d in (os.listdir(stage) if os.path.isdir(stage) else []) if os.path.exists(os.path.join(stage, d, "outputs.sha256"))}
    sv = SERVER_VARIANT.get(variant, variant)
    need = sorted({r["step"] for r in rows if r["tier"] in tiers and r["server_file"] not in ("-", "") and r["step"][:1] in ("L", "T")})
    if MODE_OF.get(sv) == "sensitivity":
        need = [st for st in need if st in ("L00", "L01", "L02", "L02w", "L03", "L06", "L07")]
    for st in need:
        if st not in fetched or st not in okrows:
            miss.append(f"server step {st} not fetched (or no ok row)")
    miss += [f"semantic problem: {p}" for p in probs] + [f"semantic check deferred: {d}" for d in deferred]
    sys.path.insert(0, RERUN)
    from run_local import STEPS
    want = "core" if tiers == {"core"} else "full"
    if MODE_OF.get(sv) == "sensitivity":
        want = "core"
    lf = os.path.join(mirror, "_run_logs", "run_local_steps.tsv")
    last = {}
    if os.path.exists(lf):
        for r in csv.DictReader(open(lf), delimiter="\t"):
            last[r["step"]] = r
    for sid, _, _, outs, st_tiers in STEPS:
        if want not in st_tiers:
            continue
        r = last.get(sid)
        if r is None:
            miss.append(f"local step {sid} not run"); continue
        if str(r.get("exit")) != "0":
            miss.append(f"local step {sid}: last run exit {r.get('exit')}"); continue
        try:
            hs = json.loads(r["outputs_sha256"])
        except Exception:
            miss.append(f"local step {sid}: unreadable output hashes"); continue
        for o in outs:
            q = os.path.join(mirror, o)
            if hs.get(o) in (None, "MISSING") or not os.path.exists(q) or sha256f(q) != hs[o]:
                miss.append(f"local step {sid}: output {o} missing or changed since its last successful run")
    return miss


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--variant", choices=["replay", "main", "r05", "r15", "noreinst", "replay_e2e"])
    ap.add_argument("--source", choices=["old", "server"])
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--tier", choices=["core", "full"], default="core")
    ap.add_argument("--steps", default="")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--require-computed", action="store_true",
                    help="--check: also fail (exit 1) when a step of the tier reports an item as not computed (R04)")
    a = ap.parse_args()
    os.environ["DR_VARIANT"] = a.variant or "replay"
    sys.path.insert(0, os.path.join(RERUN, "lib"))
    import drpaths as DR   # path table only; M00 does not install the guard (it reads the original folders on purpose)
    rows = load_map(); check_map(rows, DR)
    tiers = {"core"} if a.tier == "core" else {"core", "full"}
    if a.freeze:
        freeze(a.dry_run)
    if a.variant:
        mirror = DR.mirror_root(a.variant)
        if a.check:
            # F10 (2026-10-21): two separate verdicts. Fetched-file health: the ledger re-hashed and every fetched step
            # folder against its outputs.sha256. Tier completion: the requested tier (--tier) done in this mirror.
            health = check(mirror)
            fb, _ = check_fetched(mirror)
            health = health and not fb
            probs, deferred = [], []
            if os.path.exists(os.path.join(mirror, "_fetched", "steps.tsv")):   # mirrors filled from the server (audit F05)
                probs, done, deferred = semantic_checks(mirror, a.variant, rows)
                report_semantic(probs, done, deferred)
                health = health and not probs
                miss = tier_completion(mirror, a.variant, rows, tiers, probs, deferred)
            else:
                print("  semantic checks: not applicable (mirror built from the old outputs, no server fetch)")
                miss = ["mirror built from the old outputs (no server fetch): tier completion not applicable"] if a.variant != "replay" else []
            print(f"FETCHED-FILE HEALTH: {'ok' if health else 'FAILED'}")
            print(f"TIER COMPLETION ({a.tier}): {'complete' if not miss else 'INCOMPLETE (' + str(len(miss)) + ' items)'}")
            for m_ in miss:
                print(f"  missing: {m_}")
            # audit recheck R04 (2026-10-22): the analysis status of the local steps of the tier, apart from the two verdicts above.
            # Tier completion is the execution of the registered steps; an item a step reports as "not computed" (N10, the
            # SCZ/BD scDRS with MHC, ...) and the later-wave analyses that no step covers yet are listed here, never as complete.
            import drstatus
            from run_local import STEPS as _LS
            st_tier = "core" if a.tier == "core" or MODE_OF.get(SERVER_VARIANT.get(a.variant, a.variant)) == "sensitivity" else "full"
            nc_items = drstatus.scan_steps(mirror, [st for st in _LS if st_tier in st[4]])
            for line in drstatus.report(nc_items, st_tier):
                print(line)
            sys.exit(0 if health and not miss and not (a.require_computed and nc_items) else 1)
        if a.source == "old":
            if a.variant != "replay":
                raise SystemExit("only the replay mirror is built from the old outputs")
            from_old(rows, mirror, tiers, a.dry_run)
        elif a.source == "server":
            want_steps = {s for s in a.steps.split(",") if s}
            unknown = sorted(want_steps - {r["step"] for r in rows if r["server_file"] not in ("-", "") and r["tier"] in tiers})
            if unknown:   # F10: never ignore a step silently
                raise SystemExit(f"--steps names steps that have no server row of tier {a.tier} in dr_fetch_map.tsv: {unknown}")
            from_server(rows, a.variant, mirror, tiers, want_steps, a.dry_run)
