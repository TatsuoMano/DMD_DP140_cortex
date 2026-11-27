#!/usr/bin/env python3
"""Check or apply a list of edits to the BODY of the generated files (fourth version of the manuscript build, 2026-09-29: cell-wise primary).

    python3.13 Reviews/nc_rebuild_2026-09-28/v4/apply_edits.py --check v4/edits_X.json      # nothing is written
    python3.13 Reviews/nc_rebuild_2026-09-28/v4/apply_edits.py --apply v4/edits_X.json v4/edits_Y.json

An edits file is a JSON list. Each item:
    {"tag": "L1", "file": "gen2_methods_B.md", "old": "...", "new": "...", "note": "..."}
  - "file" is a file name under gen_v4/. Only the text between <!-- BODY START --> and <!-- BODY END --> is searched.
  - "old" must occur exactly once in that BODY. For a long passage give its first sentence in "old" and its last sentence in
    "old_end": the passage from the start of "old" to the end of the first "old_end" after it is replaced.
  - "new" replaces it. An empty "new" deletes the passage.
Edits are applied in the order given, so a later edit sees the text left by the earlier ones. --check simulates that order.
gen/ (third version) is not touched. Backups of gen_v4/ are taken by the caller before --apply.
"""
import json, os, re, sys

G = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gen_v4")
ALLOWED = {"gen2_methods_A.md", "gen2_methods_B.md", "gen_results_A.md", "gen_results_B.md", "gen_discussion.md", "gen_introduction.md",
           "gen_main_legends.md", "gen2_supp_legends.md", "gen3_supp_package.md", "gen4_abstract.md"}


def main():
    mode, paths = sys.argv[1], sys.argv[2:]
    assert mode in ("--check", "--apply") and paths
    cache, ok, bad = {}, [], []
    for path in paths:
        for e in json.load(open(path, encoding="utf8")):
            tag, fn = e.get("tag", "?"), e.get("file", "")
            if fn not in ALLOWED:
                bad.append((path, tag, fn, "file not allowed", "")); continue
            if fn not in cache:
                t = open(os.path.join(G, fn), encoding="utf8").read()
                m = re.search(r"(<!--\s*BODY START\s*-->)(.*?)(<!--\s*BODY END\s*-->)", t, re.S)
                cache[fn] = [t[:m.start(2)], m.group(2), t[m.end(2):]]
            body = cache[fn][1]
            old, new = e["old"], e.get("new", "")
            n = body.count(old)
            if n != 1:
                bad.append((path, tag, fn, f"'old' found {n} times", old[:80])); continue
            a = body.index(old); b = a + len(old)
            if e.get("old_end"):
                k = body.find(e["old_end"], a)
                if k < 0:
                    bad.append((path, tag, fn, "'old_end' not found after 'old'", e["old_end"][:80])); continue
                b = max(b, k + len(e["old_end"]))
            cache[fn][1] = body[:a] + new + body[b:]
            ok.append((path, tag, fn))
    for path, tag, fn, why, s in bad:
        print(f"FAIL  {os.path.basename(path)}  {tag}  {fn}: {why}  | {s}")
    print(f"{len(ok)} edits ok, {len(bad)} failed ({mode})")
    if mode == "--apply":
        for fn, (pre, body, post) in cache.items():
            open(os.path.join(G, fn), "w", encoding="utf8").write(pre + body + post)
        print("written:", ", ".join(sorted(cache)))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
