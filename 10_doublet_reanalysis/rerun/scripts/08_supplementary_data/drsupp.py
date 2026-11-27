"""drsupp: run-time setup of the Supplementary Data build copies (stage 3, B1 of RERUN_PLAN.md 5-4; 2026-10-22).

The v4 builder (Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_supp_data_v4.py and its parts sd4_*.py) read the old
outputs from fixed paths under Analysis/ and copied three mouse-dependent workbooks (build keys 3, 4, 8) from v3. The
originals are not edited. Copies live in this folder (made by make_supp_copies.py, every replacement in SUPP_EDITS.tsv), and
new parts (sd4_dr_*.py) replace the v3 copies. Every copy starts with

    import drsupp; DR, DS = drsupp.setup()

setup()
  1. takes DR_VARIANT from the environment (main, replay_e2e, ...; no default);
  2. imports rerun/lib/drpaths.py and drsets.py, installs the drpaths run-time guard and widens its write rule to the
     builder outputs only: candidate/supplementary_data_v4/ and the three files v4/supp_data_manifest_v4.json,
     v4/report_supp_data_v4.md, v4/extra2_numbers_check.json (main mirror). With DRSUPP_SINK=1 (check runs, any
     variant) the outputs go to <mirror>/_run_logs/supp_data/ instead and the candidate folder is never written.
  3. gives the counts of the mirror (NC) for labels and asserts: never typed by hand.

Reading: A (the root that the parts join with "2026-..." paths) is the mirror root, so every mouse-dependent input is read
from the mirror and a missing file stops the build (no fallback to the original folder). Inputs that do not depend on the
mouse data are read through ORIG (the original Analysis/ folder; the guard refuses a mouse-dependent file there).
"""
import os, sys, json

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.normpath(os.path.join(HERE, "../../lib"))
if LIB not in sys.path:
    sys.path.insert(0, LIB)

DR = DS = None
OUTDIR = V4 = MANIFEST = REPORT = NUMBERS = None
SINK = os.environ.get("DRSUPP_SINK") == "1"


def setup():
    global DR, DS, OUTDIR, V4, MANIFEST, REPORT, NUMBERS
    if DR is not None:
        return DR, DS
    v = os.environ.get("DR_VARIANT")
    if not v:
        raise SystemExit("[drsupp] set DR_VARIANT (main, replay_e2e, ...): the Supplementary Data copies read a mirror only")
    import drpaths as _DR
    import drsets as _DS
    DR, DS = _DR, _DS
    NR = os.path.join(DR.DMD_ROOT, "Manuscript", "Reviews", "nc_rebuild_2026-09-28")
    if SINK or DR.VARIANT != "main":
        base = os.path.join(DR.MIRROR, "_run_logs", "supp_data")
        os.makedirs(base, exist_ok=True)
        OUTDIR = os.path.join(base, "supplementary_data_v4"); V4 = base
    else:
        OUTDIR = os.path.join(NR, "candidate", "supplementary_data_v4"); V4 = os.path.join(NR, "v4")
    MANIFEST = os.path.join(V4, "supp_data_manifest_v4.json")
    REPORT = os.path.join(V4, "report_supp_data_v4.md")
    NUMBERS = os.path.join(V4, "extra2_numbers_check.json")
    out_r = os.path.realpath(OUTDIR)
    files_r = {os.path.realpath(p) for p in (MANIFEST, REPORT, NUMBERS)}
    orig_write_ok = DR._write_ok

    def _write_ok(p, event="open"):
        if DR._under(p, out_r) or p in files_r:
            return True
        return orig_write_ok(p, event)

    DR._write_ok = _write_ok
    orig_check = DR._check

    def _check(event, p, write):   # stage-3 F: a FIXED input (md5 equal to the one recorded by the step that used it) may be read from the original folder
        if p is not None and not write and p in _FIXED_OK:
            DR._log.append((event, p, "read", "fixed"))
            return
        return orig_check(event, p, write)

    DR._check = _check
    DR.install_guard()
    sys.path.insert(0, os.path.expanduser("~/bin"))
    return DR, DS


_FIXED_OK = set()


def fixed(rel, md5, why):
    """An original input under a table prefix that the rerun did not recompute (the frozen SCENIC regulons, D3): read from the
    original folder only when its md5 equals the md5 recorded by the step that used it (as drfig.fixed and _drsd.fixed)."""
    import hashlib
    p = os.path.join(DR.ANALYSIS, rel); rp = os.path.realpath(p)
    _FIXED_OK.add(rp)
    h = hashlib.md5()
    with open(rp, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    if h.hexdigest() != md5:
        _FIXED_OK.discard(rp)
        raise SystemExit(f"[drsupp] fixed input {rel}: md5 {h.hexdigest()} != {md5} recorded by the step that used it ({why})")
    return p


PROVENANCE = None


def provenance(key):
    """Row `key` of v4/R17_numbers_provenance.tsv (the record of the manuscript numbers: value, source path, md5)."""
    global PROVENANCE
    if PROVENANCE is None:
        p = os.path.join(DR.DMD_ROOT, "Manuscript", "Reviews", "nc_rebuild_2026-09-28", "v4", "R17_numbers_provenance.tsv")
        with open(p, encoding="utf8", newline="") as fh:
            PROVENANCE = {r["name"]: r for r in _csv.DictReader(fh, delimiter="\t")}
    return PROVENANCE[key]


def earlier(key, why):
    """A table of the earlier analysis (2026-09, before doublet removal) in the original folder under a table prefix, which the guard
    refuses (stage 3, 2026-10-22: the Rerun comparison sheet of key 12 sets earlier values next to the rerun). It is read only when
    its md5 equals the md5 recorded for it in v4/R17_numbers_provenance.tsv (row `key`, which also names its path and the value the
    text quotes), as fixed() does for the frozen regulons. Returns (path, provenance row). A text stating its values is written
    through old()."""
    r = provenance(key)
    rel = r["source"]
    if not rel.startswith("Analysis/") or rel.startswith("Analysis/2026-10-20_doublet_reanalysis/"):
        raise SystemExit(f"[drsupp] earlier({key}): {rel} is not a table of the earlier analysis in the original folder")
    return fixed(rel[len("Analysis/"):], r["md5"], f"earlier analysis, {why} (R17_numbers_provenance.tsv {key})"), r


def regulons_file():
    """mouse_regulons.csv: the 192 regulons are fixed (D3); L11 scored them from the copy whose md5 it recorded."""
    rec = json.load(open(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/L11_aucell_run.json")))
    return fixed("2026-04-27_results_inventory/F6_SCENIC/mouse_regulons.csv", rec["regulons"]["md5"], "L11_aucell_run.json regulons.md5 of the mirror")


def mirror_root():
    return DR.MIRROR


def orig_root():
    return DR.ANALYSIS


_NC = None


def counts():
    """Counts of the mirror. Cell-wise signature from signature_summary.json (drsets.signature), PB sets from the DESeq2
    table with the L06 rule (drsets.pb_sets), nuclei from dr_manifest.json, the expressed universe from M06."""
    global _NC
    if _NC is not None:
        return _NC
    _, sig = DS.signature()
    allg, dn, up = DS.pb_sets()
    m = DR.manifest()
    pn = m["PN_L6_Htr2c"]
    n = dict(cw=sig["called"], cw_down=sig["down"], cw_up=sig["up"], pb=len(allg), pb_down=len(dn), pb_up=len(up),
             pn=int(pn["total"]), pn_WT=int(pn["per_genotype"]["WT"]), pn_mdx23=int(pn["per_genotype"]["mdx23"]),
             pn_mdx52=int(pn["per_genotype"]["mdx52"]), univ=len(DS.universe5()))
    if "nuclei" in m:
        n.update(all_total=int(m["nuclei"]["all_total"]), analysis_total=int(m["nuclei"]["analysis_total"]))
    n["pn_23_52"] = n["pn_mdx23"] + n["pn_mdx52"]
    _NC = n
    return n


def f(x):
    """Thousands separator."""
    return f"{int(x):,}"


def labels():
    """Module labels of the manuscript: Down-104, Up-21, Down-23 (animal-level) in the main mirror."""
    n = counts()
    return {"CW_Down": f"Down-{n['cw_down']}", "CW_Up": f"Up-{n['cw_up']}", "PB_Down": f"Down-{n['pb_down']} (animal-level)"}


# ----------------------------------------------------------------------------------------------------------------------
# count-bearing phrases of the 2026-09 text (descriptions, column definitions, notes, labels) -> the counts of the mirror
#
# Audit of 2026-10-22 (review record stage3_supp_data_audit): the first version rewrote every phrase that matched a rule,
# including statements about the earlier data (the old 136 genes, the old Down-113 module, the seven GO terms selected from
# the old 113 lower genes) and a donor count that matched "the 31"; and the rules ran one after the other on the rewritten
# string, so a phrase with two counts ("113 and 23", "31 and 19") lost its second count. Since then:
#   1. a text that states a fact of the earlier data is written through old(); drtext never rewrites inside it;
#   2. every other match is a site (where, rule, the text around the match with the other digits masked) that must have a
#      decision in DRTEXT_DECISIONS.tsv (rewrite or keep, with a reason); a match without a decision is not rewritten, is
#      listed in the manifest and stops the build (driver), so a new sentence with an earlier count is read by a person first;
#   3. all rules are matched on the input string at once, phrases with several counts first, and a part already claimed
#      is never matched again (no chained rewrites).
# ----------------------------------------------------------------------------------------------------------------------
import re as _re, hashlib as _hl, csv as _csv
OPEN, CLOSE = "", ""   # old(): private-use marks around a text about the earlier data, removed by drtext
DECISIONS_FILE = os.path.join(HERE, "DRTEXT_DECISIONS.tsv")
_TEXT_LOG = {}
_SITES = {}      # site id -> dict(where, pattern, match, replacement, context, decision, n)
_PROTECTED = {}  # where -> number of old() texts passed through
_DEC = None


def old(s):
    """Mark a text that states a fact of the earlier (2026-09) data: drtext leaves it as written and removes the marks."""
    return f"{OPEN}{s}{CLOSE}" if isinstance(s, str) and s else s


def asis(s):
    """Mark a text value copied from a computed table (counts of the analysis that produced it): drtext leaves it as written."""
    return old(s)


def unmark(s):
    return s.replace(OPEN, "").replace(CLOSE, "") if isinstance(s, str) else s


def _text_rules():
    n = counts()
    if DS.replay():
        return []
    c, d, u = n["cw"], n["cw_down"], n["cw_up"]
    p, pd_, pu = n["pb"], n["pb_down"], n["pb_up"]
    R = [   # phrases with several counts first; then labels; then single counts
        (r"\b136, 113, 23 and 50\b", f"{c}, {d}, {u} and {p}"),
        (r"\b136, 113, and 23\b", f"{c}, {d}, and {u}"), (r"\b136, 113 and 23\b", f"{c}, {d} and {u}"),
        (r"\b113 lower and 23 higher\b", f"{d} lower and {u} higher"), (r"\b113 and 23\b", f"{d} and {u}"), (r"\b31 and 19\b", f"{pd_} and {pu}"),
        (r"Down-113(?!\d)", f"Down-{d}"), (r"Up-23(?!\d)", f"Up-{u}"), (r"Down-31(?!\d)", f"Down-{pd_}"), (r"Up-19(?!\d)", f"Up-{pu}"),
        (r"\bUp23\b", f"Up{u}"), (r"\bDown113\b", f"Down{d}"), (r"\b50: pseudo-bulk\b", f"{p}: pseudo-bulk"),
        (r"(?<![\w,.\-])136(?![\d,]\d)", f"{c}"),
        (r"(?<![\w,.\-])113(?![\d,]\d)", f"{d}"),
        (r"\b23 higher\b", f"{u} higher"), (r"\bthe 23\b", f"the {u}"), (r"\b23 genes higher\b", f"{u} genes higher"), (r"\(of 23\)", f"(of {u})"), (r"\bof the 23\b", f"of the {u}"),
        (r"\b50 genes\b", f"{p} genes"), (r"\bthe 50\b", f"the {p}"), (r"\b50 pseudo-bulk\b", f"{p} pseudo-bulk"), (r"\b50-gene\b", f"{p}-gene"), (r"\bof the 50\b", f"of the {p}"),
        (r"\(50\)", f"({p})"), (r"\b31 lower\b", f"{pd_} lower"), (r"\b19 higher\b", f"{pu} higher"), (r"\bthe 31\b", f"the {pd_}"), (r"\b31 genes lower\b", f"{pd_} genes lower"), (r"\bthe 19\b", f"the {pu}"),
        (r"(?<![\d,])1,095(?![\d])", f"{n['pn_mdx23']:,}"), (r"(?<![\d,])1,481(?![\d])", f"{n['pn_WT']:,}"), (r"(?<![\w,.])906(?![\d,])", f"{n['pn_mdx52']:,}"),
        (r"(?<![\d,])2,001(?![\d])", f"{n['pn_23_52']:,}"), (r"(?<![\d,])7,687(?![\d])", f"{n['univ']:,}"),
    ]
    return [(_re.compile(a), b) for a, b in R]


_RULES = None


def _decisions():
    global _DEC
    if _DEC is None:
        _DEC = {}
        if os.path.exists(DECISIONS_FILE):
            with open(DECISIONS_FILE, newline="") as fh:
                for r in _csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
                    assert r["decision"] in ("rewrite", "keep"), r
                    assert r["site"] not in _DEC, ("duplicate site", r["site"])
                    _DEC[r["site"]] = r
    return _DEC


def _site(where, pattern, s, a, b):
    """Site of a match: where, rule, and the text around it with every digit outside the match masked (so a site keeps its
    decision when only computed numbers of the same sentence change)."""
    lo, hi = max(0, a - 80), min(len(s), b + 80)
    ctx = _re.sub(r"\d", "#", unmark(s[lo:a])) + "[" + s[a:b] + "]" + _re.sub(r"\d", "#", unmark(s[b:hi]))
    sid = _hl.sha1(f"{where}|{pattern}|{ctx}".encode()).hexdigest()[:12]
    return sid, ctx


def drtext(s, where=""):
    """Rewrite the count-bearing phrases of a text cell, site by site, as decided in DRTEXT_DECISIONS.tsv (see above)."""
    global _RULES
    if not isinstance(s, str) or not s:
        return s
    if _RULES is None:
        _RULES = _text_rules()
    prot = [(m.start(), m.end()) for m in _re.finditer(_re.escape(OPEN) + ".*?" + _re.escape(CLOSE), s, _re.S)]
    if prot:
        _PROTECTED[where] = _PROTECTED.get(where, 0) + len(prot)
    claimed = list(prot); edits = []
    for rx, rep in _RULES:
        for m in rx.finditer(s):
            a, b = m.span()
            if any(a < y and x < b for x, y in claimed):
                continue
            claimed.append((a, b))
            sid, ctx = _site(where, rx.pattern, s, a, b)
            d = _decisions().get(sid)
            dec = d["decision"] if d else "unreviewed"
            st = _SITES.setdefault(sid, dict(site=sid, where=where, pattern=rx.pattern, match=m.group(0), replacement=rep,
                                             context=ctx, decision=dec, reason=(d or {}).get("reason", ""), n=0))
            st["n"] += 1
            if dec == "rewrite":
                edits.append((a, b, st["replacement"]))
                _TEXT_LOG[(where, rx.pattern)] = _TEXT_LOG.get((where, rx.pattern), 0) + 1
    out = s
    for a, b, r in sorted(edits, reverse=True):
        out = out[:a] + r + out[b:]
    return unmark(out)


def text_log():
    """Rewrites done, counted per place and rule (as in the first version)."""
    return [dict(where=w, pattern=p, n=k) for (w, p), k in sorted(_TEXT_LOG.items())]


def text_sites():
    """Every match of a rule with its site id, context and decision (rewrite, keep, unreviewed), and the old() texts per place."""
    return dict(sites=sorted(_SITES.values(), key=lambda x: (x["where"], x["site"])), protected_old_texts=dict(sorted(_PROTECTED.items())),
                decisions_file=DECISIONS_FILE, decisions_unused=sorted(set(_decisions()) - set(_SITES)))


def unreviewed():
    return [x for x in _SITES.values() if x["decision"] == "unreviewed"]


def cc2_note(n, s):
    """README notes written by the second Methods pass (v4/supp_additions_CC2.json) that state facts of the earlier object:
    rewritten for the rerun (values from dr_manifest.json), or dropped (None) when the rerun superseded them. Returns
    (text, rewritten?) ; rewritten notes do not pass through drtext (their earlier-object counts are intended)."""
    if DS.replay():
        return s, False
    m = DR.manifest(); c = counts()
    old_dbl = "A DoubletFinder step then excluded 793 nuclei without effective doublet detection (its pK was passed as an index, so every nucleus had the same doublet score), and 83,364 nuclei were analyzed."
    if int(n) == 3 and old_dbl in s:
        # wording pass (2026-10-22): the final procedure (annotation clustering of 83,364 nuclei, label transfer to the other
        # 793, doublet calls on all quality-control-passed nuclei); the DoubletFinder step of the pooled run is not described
        n_lt = int(m["doublets"]["qc_nuclei"]) - 83364
        return s.replace(old_dbl, f"The cell-type annotation used 83,364 of these nuclei (annotation clustering), and the other {n_lt} received labels by label transfer (sheet Label transfer). "
                         f"Doublets were called per animal on the {m['doublets']['qc_nuclei']:,} quality-control-passed nuclei "
                         f"(sheet Doublet calls per animal), and {m['nuclei']['all_total']:,} nuclei were retained, {m['nuclei']['analysis_total']:,} of them with a cell type."), True
    if int(n) == 3 and s.startswith("PN_L6_Htr2c comprised clusters 14, 18, and 40 (3,482 nuclei)"):
        return s.replace("PN_L6_Htr2c comprised clusters 14, 18, and 40 (3,482 nuclei)",
                         f"PN_L6_Htr2c comprised clusters 14, 18, and 40 of the annotation clustering (3,482 nuclei before doublet removal; {c['pn']:,} after doublet removal; the type kept its annotation)"), True
    if int(n) == 12 and s.startswith("The all-genes NEBULA run (row NEBULA, 2026-06-19) has no archived script."):
        return None, True   # superseded: the NEBULA row is the 12-animal fit on counts of the rerun (sd4_dr_12)
    return s, False


# labels without counts written by the retargeted analysis copies (drsets.label) -> the internal keys of the 2026-09 builders
OLDKEY = {"all": "all136", "Down": "Down113", "Up": "Up23", "cellwise": "cellwise136", "cellwise_Down": "cellwise136_Down113", "cellwise_Up": "cellwise136_Up23",
          "cellwise_full": "cellwise136_full", "PB": "PB50", "PB_Down": "PB50_Down", "PB_Up": "PB50_Up", "CW": "S136"}


def oldkeys(df, col, only=None):
    """Map the count-free labels of a table of the mirror back to the internal keys the builder code uses (identity in the replay
    mirrors and for labels not in OLDKEY). Only the column named is changed; the written sheets carry the labels of SETNAME."""
    if DS.replay():
        return df
    df = df.copy()
    m = {k: v for k, v in OLDKEY.items() if only is None or k in only}
    if col == "index":
        df.index = [m.get(x, x) for x in df.index]
    else:
        df[col] = df[col].map(lambda x: m.get(x, x))
    return df
