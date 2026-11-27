"""Shared helpers of rerun/w2_local_rest/ (stage 2 wave 2, local rest): the path table and the placement map as they will be
after the patch (review record stage2_wave2_local_rest_driver_patch), computed from the current shared files plus
spec.py, without editing the shared files."""
import os, sys, importlib

HERE = os.path.dirname(os.path.abspath(__file__))
RERUN = os.path.dirname(HERE)
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
sys.path.insert(0, HERE)
import spec as SP  # noqa: E402


def _lines(path):
    return open(path).read().split("\n")


def patched_paths_text():
    """dr_paths.tsv after the patch: REPLACE_PREFIX rows swapped in place, scope planned -> w2 for SCOPE_W2, PATH_ROWS appended
    in a block at the end."""
    out = []
    for l in _lines(os.path.join(RERUN, "dr_paths.tsv")):
        f = l.split("\t")
        if l and not l.startswith("#") and f[0] in SP.REPLACE_PREFIX:
            out += ["\t".join(r) for r in SP.REPLACE_PREFIX[f[0]]]
            continue
        if l and not l.startswith("#") and f[0] in SP.SCOPE_W2 and len(f) > 2:
            f[2] = "w2"; l = "\t".join(f)
        out.append(l)
    while out and out[-1] == "":
        out.pop()
    have = {l.split("\t")[0] for l in out if l and not l.startswith("#")}
    add = [r for r in SP.PATH_ROWS if r[0] not in have]
    if add:
        out.append("# wave 2, local rest (rerun/w2_local_rest/spec.py PATH_ROWS; 2026-10-21)")
        out += ["\t".join(r) for r in add]
    return "\n".join(out) + "\n"


def patched_prefixes():
    rows = [l.split("\t") for l in patched_paths_text().split("\n") if l.strip() and not l.startswith("#")]
    assert rows[0][:3] == ["prefix", "producer", "scope"], rows[0]
    return [r[0] for r in rows[1:]]


def patched_map_text():
    out = _lines(os.path.join(RERUN, "dr_fetch_map.tsv"))
    while out and out[-1] == "":
        out.pop()
    have = {tuple(l.split("\t")[:4]) for l in out if l and not l.startswith("#")}
    add = [r for r in SP.FETCH_ROWS if tuple(r[:4]) not in have]
    if add:
        out.append("# wave 2, local rest (rerun/w2_local_rest/spec.py FETCH_ROWS; 2026-10-21); step local_ref = old output read only as a reproduction reference")
        out += ["\t".join(r) for r in add]
    return "\n".join(out) + "\n"


def patched_map_rows():
    lines = [l for l in patched_map_text().split("\n") if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t") + [""] * (len(head) - len(l.split("\t"))))) for l in lines[1:]]


def apply_to_drpaths(DR):
    """In-memory: give a loaded drpaths module the patched path table (the list objects are mutated, so the guard and
    mirror() see the new prefixes)."""
    new = patched_prefixes()
    DR.PREFIXES[:] = new
    rows = [l.split("\t") for l in patched_paths_text().split("\n") if l.strip() and not l.startswith("#")]
    head = rows[0]
    DR.TABLE[:] = [dict(zip(head, r + [""] * (len(head) - len(r)))) for r in rows[1:]]
    return new


def retarget_module():
    """rerun/retarget_local.py as a module (its main() is not run)."""
    os.environ.setdefault("DR_VARIANT", "replay")
    sys.path.insert(0, RERUN)
    return importlib.import_module("retarget_local")
