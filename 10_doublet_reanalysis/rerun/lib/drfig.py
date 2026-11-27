"""drfig: run-time setup of the figure-panel copies of stage 3 section 2 (R17 figures, 2026-10-22).

The panel scripts of the manuscript (Analysis/<old folder>/plot_*.py and Manuscript/Figures/figures_for_final/_*.py) read the
old outputs from fixed paths and some write to the Illustrator-linked fixed-name files. They are not edited. A copy of each
lives under rerun/scripts/figures/ and starts with

    import drfig; DR, DS = drfig.setup()

setup()
  1. takes --mirror VARIANT from the command line (main, replay, r05, r15, noreinst) and sets DR_VARIANT before drpaths is
     imported; a copy refuses to run without it (no silent default);
  2. imports drpaths (the path table rerun/dr_paths.tsv) and drsets, installs the drpaths run-time guard, and widens its write
     rule to one folder only: Manuscript/Figures/composite_nc_trial_v4/panels/ (figprov writes the PDF, PNG, sidecar and the
     _provenance/ snapshot there). Writes to figures_for_final/ and to any original analysis folder stay refused, and so does
     reading a mouse-dependent original file (the guard of drpaths);
  3. lets a copy read a FIXED input that lies under a table prefix but was not recomputed by the rerun, only after its md5
     equals the md5 recorded by the step that used it (fixed()).

panel(stem) gives the output stem in the panel folder (refuses any other folder). The inputs come from DR.mirror(rel); a
missing mirror file stops the copy (no fallback to the original folder).
"""
import os, sys, hashlib, json


def _take_mirror():
    argv = sys.argv
    v = None
    for flag in ("--mirror", "--paths"):
        if flag in argv:
            i = argv.index(flag)
            if i + 1 >= len(argv):
                raise SystemExit(f"[drfig] {flag} needs a value (main, replay, r05, r15, noreinst)")
            v = argv[i + 1]
            del argv[i:i + 2]
    if v is None:
        v = os.environ.get("DR_VARIANT")
    if not v:
        raise SystemExit("[drfig] give --mirror VARIANT (main, replay, r05, r15, noreinst): the panel copies read the mirror only")
    os.environ["DR_VARIANT"] = v
    return v


LIB = os.path.dirname(os.path.realpath(__file__))
if LIB not in sys.path:
    sys.path.insert(0, LIB)

_FIXED_OK = set()
DR = DS = None
PANELS = None


def _md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def setup(guard=True):
    global DR, DS, PANELS
    if DR is not None:
        return DR, DS
    _take_mirror()
    import drpaths as _DR
    import drsets as _DS
    DR, DS = _DR, _DS
    PANELS = os.path.join(DR.DMD_ROOT, "Manuscript", "Figures", "composite_nc_trial_v4", "panels")
    panels_r = os.path.realpath(PANELS)
    ffinal_r = os.path.realpath(os.path.join(DR.DMD_ROOT, "Manuscript", "Figures", "figures_for_final"))
    orig_write_ok, orig_check = DR._write_ok, DR._check

    def _write_ok(p, event="open"):
        if DR._under(p, ffinal_r):
            return False
        if DR._under(p, panels_r):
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
    sys.path.insert(0, os.path.expanduser("~/bin"))
    return DR, DS


def panel(stem):
    """Output stem (no extension) in composite_nc_trial_v4/panels/; any other folder is refused. With DRFIG_SINK=1 (check runs,
    e.g. on the replay mirror) the panel goes to <mirror>/_run_logs/R17_panels/ instead and never to the panel folder."""
    stem = os.path.splitext(os.path.basename(stem))[0] if os.path.dirname(stem) == "" else stem
    if os.environ.get("DRFIG_SINK") == "1":
        d = os.path.join(DR.MIRROR, "_run_logs", "R17_panels")
        os.makedirs(d, exist_ok=True)
        return os.path.join(d, os.path.basename(os.path.splitext(stem)[0]))
    p = os.path.realpath(os.path.splitext(stem if os.path.isabs(stem) else os.path.join(PANELS, stem))[0])
    if os.path.dirname(p) != os.path.realpath(PANELS):
        raise SystemExit(f"[drfig] panels are written to {PANELS} only (got {p})")
    return p


def fixed(rel, md5, why):
    """An original input under a table prefix that the rerun did not recompute (e.g. the frozen SCENIC regulons, D3); read
    from the original folder only when its md5 equals the md5 recorded by the step that used it."""
    p = os.path.join(DR.ANALYSIS, rel)
    rp = os.path.realpath(p)
    _FIXED_OK.add(rp)
    got = _md5(rp)
    if got != md5:
        _FIXED_OK.discard(rp)
        raise SystemExit(f"[drfig] fixed input {rel}: md5 {got} != {md5} recorded by the step that used it ({why})")
    print(f"[drfig] fixed input {rel} (md5 {md5}; {why})")
    return p


def regulons_file():
    """mouse_regulons.csv: the 192 regulons are fixed (D3); L11 scored them from the frozen copy whose md5 it recorded."""
    rec = json.load(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11_aucell_run.json")))
    return fixed("2026-04-27_results_inventory/F6_SCENIC/mouse_regulons.csv", rec["regulons"]["md5"],
                 "L11_aucell_run.json regulons.md5 of the mirror")


def counts():
    """Set sizes of the mirror for labels: cell-wise Down/Up/called (signature_summary.json), PB Down/Up/all and step
    (L06 gene sets), and the PN_L6_Htr2c nuclei (dr_manifest.json)."""
    _, sig = DS.signature()
    sz = DS.set_sizes()
    n = dict(cw_down=sig["down"], cw_up=sig["up"], cw_called=sig["called"])
    if DS.naming() == "new":
        n.update(pb_down=sz["PB_Down"], pb_up=sz["PB_Up"], pb_step=sz["PB_step"], pb_top12=sz["PB_top12"])
    else:
        n.update(pb_down=sz["PB_Down31"], pb_up=sz["PB_Up19"], pb_step=sz["PB_step17"], pb_top12=sz["PB_top12_by_padj"])
    n["pb_all"] = n["pb_down"] + n["pb_up"]
    n["pn"] = DR.expected_n("PN_L6_Htr2c")
    return n


def fetched(step, rel, why):
    """A server output that M00 fetched into <mirror>/_fetched/<step>/ but did not place in the mirror (no row in
    dr_fetch_map.tsv), read only after its sha256 equals the line of _fetched/<step>/outputs.sha256 (written on the server)."""
    base = os.path.join(DR.MIRROR, "_fetched", step)   # the _fetched/ folder of the mirror in use (main: rerun/_fetched)
    sums = {}
    for l in open(os.path.join(base, "outputs.sha256")):
        if l.strip():
            h, n = l.rstrip("\n").split(None, 1)
            sums[n.strip().lstrip("*").removeprefix("./")] = h
    p = os.path.join(base, rel)
    if rel not in sums:
        raise SystemExit(f"[drfig] {step}/{rel} is not listed in {base}/outputs.sha256")
    got = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if got != sums[rel]:
        raise SystemExit(f"[drfig] {step}/{rel}: sha256 {got} != {sums[rel]} (outputs.sha256 of the server run)")
    print(f"[drfig] fetched {step}/{rel} (sha256 checked; {why})")
    return p
