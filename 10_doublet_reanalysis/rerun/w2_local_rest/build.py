#!/usr/bin/env python3
"""build.py (stage 2 wave 2, local rest): write the retargeted copies of spec.py with the machinery of rerun/retarget_local.py,
without editing any shared file.

  new copies (SPEC_W2, NEW_W2)          -> rerun/scripts/<package path>   (paths no other copy uses; refused if the path is
                                           an entry of retarget_local.py's SPEC)
  changed shared copies (SHARED_OVERRIDE) -> rerun/w2_local_rest/staged/<package path> (the shared copy in rerun/scripts/ is
                                           left as it is until the lead applies the patch and reruns retarget_local.py)
  edits                                  -> rerun/w2_local_rest/EDITS_w2_local_rest.tsv (same columns as rerun/EDITS.tsv)
Then ast.parse and the residue check of retarget_local.py with the patched path table (w2common.patched_prefixes()).
Usage: python3 rerun/w2_local_rest/build.py
"""
import os, sys, csv, copy, ast

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w2common as W  # noqa: E402
import spec as SP  # noqa: E402

RL = W.retarget_module()
STAGED = os.path.join(HERE, "staged")


def build_one(rel, edits, src_path, dst, final_dst=None):
    """final_dst: where retarget_local.py will write the copy after the patch (the preamble's lib path is computed from it, so
    that a staged copy is byte-identical to the patched retarget_local.py output; the harness preloads drpaths)."""
    src = open(src_path).read()
    text = src; rows = []
    for old, new, n, kind, reason in edits:
        c = text.count(old)
        if c != n:
            raise SystemExit(f"{rel}: expected {n} match(es) of {old[:80]!r}, found {c}")
        line = text[:text.index(old)].count("\n") + 1
        text = text.replace(old, new)
        rows.append(dict(script=rel, line_in_source=line, matches=n, kind=kind, before=old, after=new, reason=reason))
    rel_lib = os.path.relpath(os.path.join(W.RERUN, "lib"), os.path.dirname(final_dst or dst))
    lines = text.split("\n"); k = RL.docstring_end(text)
    text = "\n".join(lines[:k] + RL.preamble(rel_lib).rstrip("\n").split("\n") + lines[k:])
    rows.append(dict(script=rel, line_in_source=k + 1, matches=1, kind="preamble", before="", after=RL.preamble(rel_lib),
                     reason="import rerun/lib/drpaths.py (path table, mirror of $DR_VARIANT) and install its run-time guard"))
    ast.parse(text); compile(text, dst, "exec")   # compile also checks __future__ placement
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst, "w") as fh:
        fh.write(text)
    rows.append(dict(script=rel, line_in_source="", matches="", kind="source",
                     before=f"{os.path.relpath(src_path, W.ANALYSIS)} sha256 {RL.sha256(src.encode())}",
                     after=f"{os.path.relpath(dst, W.DR_DIR)} sha256 {RL.sha256(text.encode())}", reason="copy made by rerun/w2_local_rest/build.py"))
    return rows


def main():
    if hasattr(RL, "SRC_W2"):   # retarget_local.py already patched (it includes spec.py itself)
        spec, new, src = RL.SPEC, list(RL.NEW), RL.SRC_W2
    else:
        spec = copy.deepcopy(RL.SPEC); new = list(RL.NEW)
        src = SP.apply_w2(spec, new)
    prefixes = W.patched_prefixes()
    rows = []; written = []
    for rel in SP.SPEC_W2:
        if rel in RL.SPEC and not hasattr(RL, "SRC_W2"):
            raise SystemExit(f"{rel} is a shared copy (retarget_local.py SPEC); put its changes in SHARED_OVERRIDE")
        src_path = os.path.join(W.ANALYSIS, src[rel]) if rel in src else os.path.join(RL.PKG, rel)
        dst = os.path.join(RL.SCRIPTS, rel)
        rows += build_one(rel, spec[rel], src_path, dst); written.append(dst)
    for rel in SP.SHARED_OVERRIDE:
        dst = os.path.join(STAGED, rel)
        rows += build_one(rel, spec[rel], os.path.join(RL.PKG, rel), dst, os.path.join(RL.SCRIPTS, rel)); written.append(dst)
    for rel in SP.NEW_W2:
        p = os.path.join(RL.SCRIPTS, rel); ast.parse(open(p).read())
        rows.append(dict(script=rel, line_in_source="", matches="", kind="new", before="",
                         after=f"rerun/scripts/{rel} sha256 {RL.sha256(open(p, 'rb').read())}", reason="new script written for wave 2 (local rest)"))
        written.append(p)
    problems = []
    for p in written:
        for ln, s in RL.residue(p, prefixes):
            problems.append(f"{os.path.relpath(p, W.DR_DIR)}:{ln}: {s}")
    if problems:
        raise SystemExit("residue check failed:\n  " + "\n  ".join(problems))
    with open(os.path.join(HERE, "EDITS_w2_local_rest.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["script", "line_in_source", "matches", "kind", "before", "after", "reason"], delimiter="\t",
                           quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (str(v).replace("\n", "\\n") if isinstance(v, str) else v) for k, v in r.items()})
    n_ed = sum(1 for r in rows if r["kind"] not in ("source", "new"))
    print(f"{len(SP.SPEC_W2)} new copies, {len(SP.SHARED_OVERRIDE)} staged shared copies, {len(SP.NEW_W2)} new scripts; {n_ed} edits; "
          f"residue check clean ({len(prefixes)} prefixes); EDITS_w2_local_rest.tsv written")


if __name__ == "__main__":
    main()
