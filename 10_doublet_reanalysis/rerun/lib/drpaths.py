"""drpaths: the one path table of the local rerun (RERUN_PLAN.md section 3-2) and its run-time guard.

Every script under rerun/scripts/ imports this module (preamble inserted by rerun/retarget_local.py) and takes its paths from:
  mirror(rel)   a mouse-dependent input under a prefix of rerun/dr_paths.tsv, read from the mirror of the variant
                ($DR_VARIANT: main -> rerun/, replay/r05/r15/noreinst -> rerun_<variant>/). A missing file stops the
                script: there is no fallback to the original folder.
  out(rel)      an output folder in the mirror (created); rel must be under a prefix of the table.
  orig(rel)     an input that does not depend on the mouse data (public gene lists, MGI/HGNC downloads), read from the
                original folder; refused when rel lies under a prefix of the table.
  frozen(rel)   a frozen copy of an old reference input (rerun/inputs_frozen/, checked against its SHA256SUMS), for the
                comparisons that must read the OLD set whatever the variant (old 136, old module gene sets).
  script_dir(p) the folder of a retargeted copy (rerun/scripts/<package path>), for imports between the copies.
  manifest(), expected_n(cell type)   the dr_manifest.json of the mirror (L00 on the server; M00 for the replay mirror).

install_guard() adds an audit hook that stops the process when it (a) opens a file of an original analysis folder under a
prefix of the table, (b) reads a .py/.pyc file of an original analysis folder (importing an original script instead of
its copy), (c) writes, creates, renames or deletes anything under $DMD_ROOT outside the mirror of its own variant (inside
the mirror only under a table prefix or the log folders), or (d) reads under a table prefix of another variant's mirror.
Every file opened under $DMD_ROOT is logged to <mirror>/_access_logs/.
"""
import os, sys, json, hashlib, atexit, time

VARIANTS = ("replay", "main", "r05", "r15", "noreinst", "smoke", "replay_e2e")   # smoke: local code-path tests on synthetic copies of the old outputs (rerun/tests/)
# replay_e2e (integration 2026-10-21): the server replay outputs (downstream/replay/, the new pipeline run on the frozen old
# object) fetched by M00 into rerun_replay_e2e/; like replay it must reproduce the old outputs, but it never reads rerun_replay/.
REPLAY_VARIANTS = ("replay", "replay_e2e")
LIB = os.path.dirname(os.path.realpath(__file__))
RERUN = os.path.dirname(LIB)
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
DMD_ROOT = os.path.dirname(ANALYSIS)
if os.environ.get("DMD_ROOT") and os.path.realpath(os.environ["DMD_ROOT"]) != DMD_ROOT:
    raise SystemExit(f"[drpaths] DMD_ROOT={os.environ['DMD_ROOT']} differs from the project root of this rerun folder ({DMD_ROOT})")
os.environ["DMD_ROOT"] = DMD_ROOT
sys.dont_write_bytecode = True

TABLE_FILE = os.path.join(RERUN, "dr_paths.tsv")
FROZEN_DIR = os.path.join(RERUN, "inputs_frozen")
SCRIPTS = os.path.join(RERUN, "scripts")
LOG_DIRS = ("_access_logs", "_run_logs")


class DRGuardError(RuntimeError):
    pass


def _read_table():
    rows = []
    with open(TABLE_FILE) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    assert head[:3] == ["prefix", "producer", "scope"], head
    for l in lines[1:]:
        f = l.split("\t")
        rows.append(dict(zip(head, f + [""] * (len(head) - len(f)))))
    return rows


TABLE = _read_table()
PREFIXES = [r["prefix"] for r in TABLE]


def variant():
    v = os.environ.get("DR_VARIANT", "")
    if v not in VARIANTS:
        raise SystemExit(f"[drpaths] set DR_VARIANT to one of {', '.join(VARIANTS)} (got {v!r})")
    return v


def mirror_root(v=None):
    v = v or variant()
    return RERUN if v == "main" else os.path.join(DR_DIR, f"rerun_{v}")


VARIANT = variant()
MIRROR = mirror_root(VARIANT)


def _norm_rel(rel):
    rel = os.path.normpath(str(rel)).lstrip("/")
    if rel.startswith("Analysis/"):
        rel = rel[len("Analysis/"):]
    if rel.startswith("..") or os.path.isabs(rel):
        raise DRGuardError(f"[drpaths] relative path expected under Analysis/: {rel}")
    return rel


def table_prefix(rel):
    """The table prefix that covers rel (relative to Analysis/), or None."""
    for p in PREFIXES:
        if p.endswith("/"):
            if rel == p[:-1] or rel.startswith(p):
                return p
        elif rel.startswith(p):
            return p
    return None


def prefix_ancestor(rel):
    """True when rel is a folder that holds a table prefix (e.g. the results folder of a file-level prefix)."""
    return rel in ("", ".") or any(p.startswith(rel.rstrip("/") + "/") for p in PREFIXES)


def mirror(rel, must_exist=True):
    rel = _norm_rel(rel)
    if table_prefix(rel) is None and not prefix_ancestor(rel):
        raise DRGuardError(f"[drpaths] {rel} is not under a prefix of {TABLE_FILE}; use orig() for inputs that do not depend on the mouse data")
    p = os.path.join(MIRROR, rel)
    if must_exist and not os.path.exists(p):
        raise SystemExit(f"[drpaths] missing in the {VARIANT} mirror: {p} (no fallback to the original folder; run M00 or the producing step first)")
    return p


def out(rel):
    p = mirror(rel, must_exist=False)
    os.makedirs(p, exist_ok=True)
    return p


def orig(rel):
    rel = _norm_rel(rel)
    if table_prefix(rel) is not None:
        raise DRGuardError(f"[drpaths] {rel} is mouse-dependent (prefix {table_prefix(rel)}); read it with mirror() or frozen()")
    return os.path.join(ANALYSIS, rel)


_frozen_sums = None


def frozen(rel):
    global _frozen_sums
    rel = _norm_rel(rel)
    if _frozen_sums is None:
        f = os.path.join(FROZEN_DIR, "SHA256SUMS")
        if not os.path.exists(f):
            raise SystemExit(f"[drpaths] {f} missing: run M00 --freeze first")
        _frozen_sums = {}
        for l in open(f):
            if l.strip():
                h, n = l.rstrip("\n").split("  ", 1)
                _frozen_sums[n] = h
    p = os.path.join(FROZEN_DIR, rel)
    if rel not in _frozen_sums:
        raise SystemExit(f"[drpaths] {rel} is not in the frozen inputs")
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if h != _frozen_sums[rel]:
        raise SystemExit(f"[drpaths] frozen input {rel} changed: sha256 {h} != {_frozen_sums[rel]}")
    return p


def script_dir(pkg_rel):
    p = os.path.join(SCRIPTS, pkg_rel)
    if not os.path.isdir(p):
        raise SystemExit(f"[drpaths] retargeted script folder missing: {p} (run rerun/retarget_local.py)")
    return p


def script(pkg_rel):
    p = os.path.join(SCRIPTS, pkg_rel)
    if not os.path.isfile(p):
        raise SystemExit(f"[drpaths] retargeted script missing: {p} (run rerun/retarget_local.py)")
    return p


def manifest():
    p = os.path.join(MIRROR, "dr_manifest.json")
    if not os.path.exists(p):
        raise SystemExit(f"[drpaths] {p} missing (L00 on the server, fetched by M00; M00 writes it for the replay mirror)")
    return json.load(open(p))


def expected_n(cell_type):
    """Number of analysed nuclei of a cell type, from dr_manifest.json (replaces the fixed counts such as 3482).
    Keys (integration 2026-10-21): the server L00_preflight.R writes cell_types_analysis (main and replay; the sensitivity
    branch writes no per-type block) and PN_L6_Htr2c.total (every mode); M00 --source old writes n_by_cell_type. When more
    than one source holds the count they must agree."""
    m = manifest()
    found = []
    for path in (("cell_types_analysis",), ("n_by_cell_type",), ("analysis", "n_by_cell_type"), ("cell_type_counts",), ("n_nuclei_by_cell_type",)):
        d = m
        try:
            for k in path:
                d = d[k]
            found.append(("/".join(path), int(d[cell_type])))
        except (KeyError, TypeError):
            continue
    if cell_type == "PN_L6_Htr2c" and isinstance(m.get("PN_L6_Htr2c"), dict) and "total" in m["PN_L6_Htr2c"]:
        found.append(("PN_L6_Htr2c/total", int(m["PN_L6_Htr2c"]["total"])))
    if not found:
        raise SystemExit(f"[drpaths] dr_manifest.json has no count for {cell_type} under cell_types_analysis, n_by_cell_type or "
                         f"PN_L6_Htr2c/total (top-level keys: {sorted(m)})")
    if len({n for _, n in found}) != 1:
        raise SystemExit(f"[drpaths] dr_manifest.json: counts of {cell_type} disagree: {found}")
    return found[0][1]


# ------------------------------------------------------------------ run-time guard
_ROOT_R = os.path.realpath(DMD_ROOT)
_AN_R = os.path.realpath(ANALYSIS)
_DR_R = os.path.realpath(DR_DIR)
_MIR_R = os.path.realpath(MIRROR)
_OTHER_MIRRORS = [os.path.realpath(mirror_root(v)) for v in VARIANTS if v != VARIANT]
_log = []
_installed = False
_in_hook = False


def _under(p, root):
    return p == root or p.startswith(root + os.sep)


def _real(path):
    if isinstance(path, int):
        return None
    try:
        path = os.fsdecode(os.fspath(path))
    except TypeError:
        return None
    return os.path.realpath(path)


def _is_write(mode, flags):
    if isinstance(mode, str):
        return any(c in mode for c in "wax+")
    if isinstance(flags, int):
        return bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC))
    return False


def _write_ok(p, event="open"):
    """A write is allowed only inside the mirror of this variant, under a table prefix or the log folders; a folder that
    holds a prefix may be created (os.mkdir) but no file may be written into it outside the prefix."""
    if not _under(p, _MIR_R):
        return False
    rel = os.path.relpath(p, _MIR_R)
    if rel.split(os.sep)[0] in LOG_DIRS:
        return True
    if event == "os.mkdir" and prefix_ancestor(rel):
        return True
    return table_prefix(rel) is not None


def _check(event, p, write):
    if p is None or not _under(p, _ROOT_R):
        return
    if write:
        if not _write_ok(p, event):
            raise DRGuardError(f"[drpaths guard] {event}: write outside the {VARIANT} mirror refused: {p}")
        _log.append((event, p, "write", "mirror"))
        return
    if _under(p, _DR_R):
        for om in _OTHER_MIRRORS:
            if _under(p, om) and not _under(p, _MIR_R):
                rel = os.path.relpath(p, om)
                if table_prefix(rel) is not None or rel == "dr_manifest.json":
                    raise DRGuardError(f"[drpaths guard] {event}: read of another variant's mirror refused: {p}")
        cls = "mirror" if _under(p, _MIR_R) else ("frozen" if _under(p, os.path.realpath(FROZEN_DIR)) else "rerun")
        _log.append((event, p, "read", cls))
        return
    if _under(p, _AN_R):
        rel = os.path.relpath(p, _AN_R)
        if p.endswith((".py", ".pyc")):
            raise DRGuardError(f"[drpaths guard] {event}: original script read refused (use the retargeted copy): {p}")
        if table_prefix(rel) is not None:
            raise DRGuardError(f"[drpaths guard] {event}: original mouse-dependent file refused (prefix {table_prefix(rel)}): {p}")
        _log.append((event, p, "read", "orig"))
        return
    _log.append((event, p, "read", "project"))


def _hook(event, args):
    global _in_hook
    if _in_hook:
        return
    if event == "open":
        path, mode, flags = (list(args) + [None, None, None])[:3]
        p = _real(path)
        if p is None:
            return
        _in_hook = True
        try:
            _check(event, p, _is_write(mode, flags))
        finally:
            _in_hook = False
    elif event in ("os.mkdir", "os.remove", "os.rmdir", "os.unlink", "shutil.rmtree", "os.truncate", "os.chmod", "os.utime"):
        p = _real(args[0]) if args else None
        _in_hook = True
        try:
            _check(event, p, True)
        finally:
            _in_hook = False
    elif event in ("os.rename", "shutil.copyfile", "shutil.copytree", "os.link", "os.symlink"):
        _in_hook = True
        try:
            if event == "os.rename":
                _check(event, _real(args[0]), True)
            _check(event, _real(args[1]), True)
        finally:
            _in_hook = False


def _write_log():
    global _in_hook
    if os.environ.get("DR_NO_ACCESS_LOG") == "1":   # guard tests only
        return
    _in_hook = True
    try:
        d = os.path.join(MIRROR, "_access_logs")
        os.makedirs(d, exist_ok=True)
        name = os.path.basename(sys.argv[0] or "python").replace(".py", "")
        f = os.path.join(d, f"{time.strftime('%Y%m%d_%H%M%S')}_{name}_{os.getpid()}.tsv")
        seen = set()
        with open(f, "w") as fh:
            fh.write("event\tpath\taccess\tclass\n")
            for e, p, a, c in _log:
                if (p, a) in seen:
                    continue
                seen.add((p, a))
                fh.write(f"{e}\t{p}\t{a}\t{c}\n")
    finally:
        _in_hook = False


def install_guard():
    global _installed
    if _installed:
        return
    _installed = True
    sys.addaudithook(_hook)
    atexit.register(_write_log)
