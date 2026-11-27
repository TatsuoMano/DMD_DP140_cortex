"""_drsd: run-time setup of the Source Data builders of stage 3 B1 (2026-10-22, review record stage3_source_data).

Used by build_parts_dr.py (mouse parts of the v3 layout, rebuilt from the mirror) and by the copy build_source_data_v4.py of
Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py (the original is not edited).

setup()
  1. takes --mirror VARIANT from the command line (or DR_VARIANT from the environment, e.g. in the determinism child process);
     no default;
  2. imports drpaths and drsets and installs the drpaths run-time guard, with the write rule widened to the Source Data
     outputs only: candidate/source_data_v4/ (workbook, DR parts, their manifest) and the two report files
     v4/source_data_manifest_v4.json and v4/report_source_data_v4.md. Reading a mouse-dependent file of an original analysis
     folder stays refused (no fallback), and so does writing anywhere else (figures_for_final/, gen_v4/, Analysis/ ...).
fixed(rel, md5, why)    an original input under a table prefix that the rerun did not recompute (the frozen SCENIC regulons, D3),
                        read only when its md5 equals the md5 recorded by the step that used it (as drfig.fixed).
fetched(step, rel, why) a server output of <mirror>/_fetched/<step>/ that has no fetch-map row, read only after its sha256
                        equals the line of _fetched/<step>/outputs.sha256 (as drfig.fetched).
"""
import os, sys, hashlib, json

LIB = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../lib"))
if LIB not in sys.path:
    sys.path.insert(0, LIB)
DMD_ROOT = (os.environ["DMD_ROOT"])
NC = f"{DMD_ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUTDIR = f"{NC}/candidate/source_data_v4"
PARTS_DR = f"{OUTDIR}/parts_DR"
WRITE_FILES = (f"{NC}/v4/source_data_manifest_v4.json", f"{NC}/v4/report_source_data_v4.md")
DR = DS = None
_FIXED_OK = set()


def _take_mirror():
    v = None
    if "--mirror" in sys.argv:
        i = sys.argv.index("--mirror")
        if i + 1 >= len(sys.argv):
            raise SystemExit("[drsd] --mirror needs a value (main, replay, replay_e2e, r05, r15, noreinst)")
        v = sys.argv[i + 1]
        del sys.argv[i:i + 2]
    v = v or os.environ.get("DR_VARIANT")
    if not v:
        raise SystemExit("[drsd] give --mirror VARIANT: the Source Data builders read the mirror only")
    os.environ["DR_VARIANT"] = v
    return v


def _md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def setup(guard=True):
    global DR, DS
    if DR is not None:
        return DR, DS
    _take_mirror()
    import drpaths as _DR
    import drsets as _DS
    DR, DS = _DR, _DS
    out_r = os.path.realpath(OUTDIR)
    files_r = {os.path.realpath(f) for f in WRITE_FILES}
    orig_write_ok, orig_check = DR._write_ok, DR._check

    def _write_ok(p, event="open"):
        if DR._under(p, out_r) or p in files_r:
            return True
        return orig_write_ok(p, event)

    def _check(event, p, write):
        if p is not None and not write and p in _FIXED_OK:
            DR._log.append((event, p, "read", "fixed"))
            return
        return orig_check(event, p, write)

    DR._write_ok, DR._check = _write_ok, _check
    if guard:
        DR.install_guard()
    return DR, DS


def fixed(rel, md5, why):
    p = os.path.join(DR.ANALYSIS, rel)
    rp = os.path.realpath(p)
    _FIXED_OK.add(rp)
    got = _md5(rp)
    if got != md5:
        _FIXED_OK.discard(rp)
        raise SystemExit(f"[drsd] fixed input {rel}: md5 {got} != {md5} recorded by the step that used it ({why})")
    return p


def regulons_file():
    rec = json.load(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11_aucell_run.json")))
    return fixed("2026-04-27_results_inventory/F6_SCENIC/mouse_regulons.csv", rec["regulons"]["md5"],
                 "L11_aucell_run.json regulons.md5 of the mirror")


def fetched(step, rel, why):
    base = os.path.join(DR.MIRROR, "_fetched", step)
    sums = {}
    for l in open(os.path.join(base, "outputs.sha256")):
        if l.strip():
            h, n = l.rstrip("\n").split(None, 1)
            sums[n.strip().lstrip("*").removeprefix("./")] = h
    p = os.path.join(base, rel)
    if rel not in sums:
        raise SystemExit(f"[drsd] {step}/{rel} is not listed in {base}/outputs.sha256")
    got = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if got != sums[rel]:
        raise SystemExit(f"[drsd] {step}/{rel}: sha256 {got} != {sums[rel]} (outputs.sha256 of the server run)")
    print(f"[drsd] fetched {step}/{rel} (sha256 checked; {why})")
    return p
