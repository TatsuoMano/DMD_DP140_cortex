#!/usr/bin/env python3
"""Place already-fetched server files into a mirror by rows of dr_fetch_map.tsv, without fetching again (stage 3 B1, 2026-10-22).

M00_fetch.py --source server rsyncs a step folder from the server and then places every map row of the step. When a map row
is added AFTER the fetch (here: the T03 SCZ European controls and the L01 per-nucleus metadata, which M00 fetched into
<mirror>/_fetched/ but had no row for), this helper places only the named rows from <mirror>/_fetched/<step>/, with M00's own
functions:
  verify_fetched_dir()  the step folder against its outputs.sha256 (as after a fetch)
  place()               copy into the slot, sha256 checked, ledger row in <mirror>/M00_manifest.tsv; a slot holding another
                        file stops the run (never overwritten)
The server is not contacted. The semantic checks of M00 are not re-run (nothing new is fetched); run
`M00_fetch.py --variant V --check` afterwards for the fetched-file health.

usage: python3 M00_place_fetched.py --variant main --rows <mirror_rel> [<mirror_rel> ...] [--dry-run]
"""
import os, sys, glob, argparse
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))

ap = argparse.ArgumentParser()
ap.add_argument("--variant", required=True, choices=["main", "r05", "r15", "noreinst", "replay_e2e"])
ap.add_argument("--rows", nargs="+", required=True, help="mirror_rel values of the map rows to place")
ap.add_argument("--dry-run", action="store_true")
a = ap.parse_args()
os.environ["DR_VARIANT"] = a.variant
import drpaths as DR   # path table only (as in M00)
import M00_fetch as M

rows = M.load_map(); M.check_map(rows, DR)
mirror = DR.mirror_root(a.variant)
stage = os.path.join(mirror, "_fetched")
sel = [r for r in rows if r["mirror_rel"] in set(a.rows)]
missing = sorted(set(a.rows) - {r["mirror_rel"] for r in sel})
if missing:
    raise SystemExit(f"no map row with mirror_rel {missing}")
led = M.Ledger(mirror)
for st in sorted({r["step"] for r in sel}):
    probs, info = M.verify_fetched_dir(stage, st)
    if probs:
        raise SystemExit("; ".join(probs))
    print(info)
for r in sel:
    hits = sorted(glob.glob(os.path.join(stage, r["step"], r["server_file"])))
    if len(hits) != 1:
        raise SystemExit(f"{r['step']}/{r['server_file']}: {len(hits)} files in {stage}")
    dest = M.dest_of(mirror, r["mirror_rel"], os.path.basename(hits[0]))
    M.place(hits[0], dest, led, f"fetched:{os.path.relpath(hits[0], mirror)} (M00_place_fetched.py)", a.dry_run)
