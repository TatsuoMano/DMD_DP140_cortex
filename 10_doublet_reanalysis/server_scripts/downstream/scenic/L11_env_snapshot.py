#!/usr/bin/env python3
"""L11_env_snapshot.py: snapshot of the Python environment of the L11 AUCell step and its comparison with the replay reference
(audit wave-2 review F18, 2026-10-21). Standard library only; reads, never modifies, the environment.

L11 runs pyscenic from pyscenic_env with PYTHONNOUSERSITE=1 and PYTHONPATH = links to the user-site entries not newer than the
2026-04-28 run (L11_scenic_aucell.sh). The mtime cutoff selects entries but does not fix their content, so the step now
records what it will import and stops when that differs from the environment of the approved replay (2026-10-21):
  python      version of <pyenv>/bin/python
  entries     every user-site entry the cutoff selects (find -mindepth 1 -maxdepth 1 ! -newermt CUTOFF ! -name __pycache__
              ! -name '*.pth'), with kind (file, dir, link), link target, number of files, bytes and a sha256 over the
              sorted (relative path, kind, sha256 of the content or link target) of every file under it (__pycache__ and
              *.pyc skipped: PYTHONDONTWRITEBYTECODE=1 in the step, so they are not read as code)
  dists_env   name -> version of every *.dist-info / *.egg-info in <pyenv>/lib/python*/site-packages
  dists_user  the same for the selected user-site entries
  digest      sha256 of the canonical JSON of the four fields above
Usage:
  L11_env_snapshot.py --pyenv DIR --usersite DIR --cutoff "YYYY-MM-DD HH:MM" --out FILE [--reference FILE]
With --reference: writes matches_reference and, on a difference, the differing fields; exit 1 when it differs.
--out is never overwritten."""
import argparse, hashlib, json, os, re, subprocess, sys, time

ap = argparse.ArgumentParser()
ap.add_argument("--pyenv", required=True); ap.add_argument("--usersite", required=True); ap.add_argument("--cutoff", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--reference")
A = ap.parse_args()
if os.path.exists(A.out):
    sys.exit(f"L11_env_snapshot: refusing to overwrite {A.out}")
os.environ.setdefault("TZ", "Asia/Tokyo"); time.tzset()
cut = time.mktime(time.strptime(A.cutoff, "%Y-%m-%d %H:%M"))


def fsha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def tree(p):
    """(kind, target, n_files, bytes, sha256) of a user-site entry."""
    if os.path.islink(p) and not os.path.isdir(p):
        return "link", os.readlink(p), 1, 0, hashlib.sha256(("link\t" + os.readlink(p)).encode()).hexdigest()
    if os.path.isfile(p):
        return "file", None, 1, os.path.getsize(p), fsha(p)
    lines, n, nb = [], 0, 0
    for dp, dns, fns in os.walk(p):
        dns[:] = sorted(d for d in dns if d != "__pycache__")
        for f in sorted(fns):
            if f.endswith(".pyc"):
                continue
            q = os.path.join(dp, f); rel = os.path.relpath(q, p)
            if os.path.islink(q):
                lines.append(f"{rel}\tlink\t{os.readlink(q)}")
            else:
                lines.append(f"{rel}\tfile\t{fsha(q)}"); nb += os.path.getsize(q)
            n += 1
    kind = "link-dir" if os.path.islink(p) else "dir"
    return kind, (os.readlink(p) if os.path.islink(p) else None), n, nb, hashlib.sha256("\n".join(lines).encode()).hexdigest()


def dists(site):
    out = {}
    if not os.path.isdir(site):
        return out
    for e in sorted(os.listdir(site)):
        if e.endswith(".dist-info") or e.endswith(".egg-info"):
            meta = os.path.join(site, e, "METADATA" if e.endswith(".dist-info") else "PKG-INFO")
            name = ver = None
            if os.path.isfile(meta):
                for l in open(meta, errors="replace"):
                    if l.startswith("Name:") and name is None: name = l.split(":", 1)[1].strip()
                    elif l.startswith("Version:") and ver is None: ver = l.split(":", 1)[1].strip()
                    if name and ver: break
            if name is None:
                m = re.match(r"(.+?)-([0-9][^-]*)\.(dist|egg)-info$", e); name, ver = (m.group(1), m.group(2)) if m else (e, None)
            out[name.lower().replace("_", "-")] = ver
    return out


entries = []
for e in sorted(os.listdir(A.usersite)):
    p = os.path.join(A.usersite, e)
    if e == "__pycache__" or e.endswith(".pth"):
        continue
    if os.lstat(p).st_mtime > cut:   # find ! -newermt CUTOFF keeps mtime <= CUTOFF (lstat, as find without -L)
        continue
    kind, tgt, n, nb, h = tree(p)
    entries.append(dict(name=e, kind=kind, target=tgt, n_files=n, bytes=nb, sha256=h))
py = subprocess.run([os.path.join(A.pyenv, "bin", "python"), "-c", "import sys; print(sys.version.split()[0])"],
                    capture_output=True, text=True, env={"PATH": "/usr/bin:/bin", "PYTHONNOUSERSITE": "1"}).stdout.strip()
sites = sorted(d for d in (os.path.join(A.pyenv, "lib", x, "site-packages") for x in os.listdir(os.path.join(A.pyenv, "lib")) if x.startswith("python")) if os.path.isdir(d))
dists_env = {}
for s_ in sites:
    dists_env.update(dists(s_))
dists_user = {}   # the distributions among the selected user-site entries only
for en in entries:
    e = en["name"]
    if e.endswith(".dist-info") or e.endswith(".egg-info"):
        meta = os.path.join(A.usersite, e, "METADATA" if e.endswith(".dist-info") else "PKG-INFO")
        name = ver = None
        if os.path.isfile(meta):
            for l in open(meta, errors="replace"):
                if l.startswith("Name:") and name is None: name = l.split(":", 1)[1].strip()
                elif l.startswith("Version:") and ver is None: ver = l.split(":", 1)[1].strip()
        dists_user[(name or e).lower().replace("_", "-")] = ver
core = dict(python=py, entries=[{k: en[k] for k in ("name", "kind", "target", "n_files", "bytes", "sha256")} for en in entries],
            dists_env=dists_env, dists_user=dists_user)
digest = hashlib.sha256(json.dumps(core, sort_keys=True).encode()).hexdigest()
rec = dict(written=time.strftime("%Y-%m-%d %H:%M:%S %z"), pyenv=A.pyenv, usersite=A.usersite, cutoff=A.cutoff, site_packages=sites,
           n_entries=len(entries), digest=digest, **core)
rc = 0
if A.reference:
    R = json.load(open(A.reference))
    diff = [k for k in ("python", "entries", "dists_env", "dists_user") if R.get(k) != core[k]]
    rec["reference"] = dict(file=A.reference, sha256=fsha(A.reference), digest=R.get("digest"))
    rec["matches_reference"] = not diff and R.get("digest") == digest
    if diff:
        rec["differences"] = {}
        for k in diff:
            if k == "entries":
                a = {e["name"]: e for e in R.get("entries", [])}; b = {e["name"]: e for e in core["entries"]}
                rec["differences"][k] = sorted(n for n in set(a) | set(b) if a.get(n) != b.get(n))
            elif isinstance(core[k], dict):
                a, b = R.get(k) or {}, core[k]
                rec["differences"][k] = {n: [a.get(n), b.get(n)] for n in sorted(set(a) | set(b)) if a.get(n) != b.get(n)}
            else:
                rec["differences"][k] = [R.get(k), core[k]]
        rc = 1
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)
json.dump(rec, open(A.out, "w"), indent=1)
print(f"L11 environment: python {py}, {len(entries)} user-site entries, {len(dists_env)} env distributions, digest {digest[:12]}"
      + ("" if not A.reference else f"; matches the replay reference: {rec['matches_reference']}"
         + ("" if rec["matches_reference"] else f"; differences: {json.dumps(rec.get('differences'))[:600]}")))
sys.exit(rc)
