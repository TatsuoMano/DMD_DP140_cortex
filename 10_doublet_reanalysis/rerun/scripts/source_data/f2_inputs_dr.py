"""Mirror version of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/f2_inputs.py for the stage 3 B1 copy of build_source_data_v4.py.

The original reads Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json and joins its relative paths to that original folder. Here
the same f2_sources.json (it names files, it holds no mouse data) is joined to the mirror of the variant, so every scDRS and
MAGMA file comes from T02/T03/M13 of the rerun:
  group, magma_set, magma_dirs, random_136, random_113, bg_expressed, cond_expressed: the mirror slots of dr_fetch_map.tsv (the
  SCZ European controls were placed by M00_place_fetched.py in stage 3 B1);
  class_test: the class-level test of T02 (rerun/_fetched/T02/class_level_test_<label>.txt, sha256 checked against the server's
  outputs.sha256; no fetch-map row), whose block is named after the T02 group file (group_<label>_allowed.tsv);
  empirical: <ctrl folder>/empirical_p.tsv of M13 when present (absent for SCZ European: the check is skipped, as in v4).
compute_summary, genes_out and mapping are not used by the Source Data builder and are not resolved.
Set names of the new data (T03): DP140_loss, DP140_Down, DP140_Up (MK maps the old names; the replay mirror keeps the old ones).
F2_SCZ_DRY is refused (the dry run reads the multi-ancestry file; not part of the rerun).
"""
import os, re, json
import _drsd
DR, DS = _drsd.setup()

REL = "2026-10-05_scdrs_scz_bd"
AN = DR.mirror(REL)
SRC_JSON = DR.orig(f"{REL}/f2_sources.json")
DRY = False
if os.environ.get("F2_SCZ_DRY", "") == "1":
    raise SystemExit("[f2_inputs_dr] F2_SCZ_DRY is not supported on the mirror")
DRY_TAG = ""
TRAITS = ("ASD", "SCZ", "BD")
T02_SUMMARY = _drsd.fetched("T02", "T02_summary.json", "allowed types and control sets of the scDRS run; no fetch-map row")
_T03 = json.load(open(_drsd.fetched("T03", "T03_summary.json", "genes mapped per MAGMA set; no fetch-map row")))
MK = (lambda k: k) if DS.replay() else (lambda k: k.rsplit("_", 1)[0])          # DP140_loss_136 -> DP140_loss
EMP_SET = MK("DP140_loss_136")
CMP_COL = {"magma_136_p": "magma_136_p", "magma_Down113_p": "magma_Down113_p", "magma_Up23_p": "magma_Up23_p"} if DS.replay() else \
          {"magma_136_p": "magma_set_p", "magma_Down113_p": "magma_Down_p", "magma_Up23_p": "magma_Up_p"}


def load():
    S = json.load(open(SRC_JSON, encoding="utf8"))
    out = {}
    for t in TRAITS:
        d = dict(S["traits"][t])
        for k in ("group", "magma_set", "magma_dirs", "random_136", "random_113", "bg_expressed", "cond_expressed"):
            d[k] = DR.mirror(f"{REL}/{d[k]}")
        lab = re.search(r"group_g500_c10000_(\w+?)_noMHC\.tsv$", d["group"]).group(1)
        d["label"] = lab
        d["group_t02"] = f"group_{lab}_allowed.tsv"
        d["class_test"] = _drsd.fetched("T02", f"class_level_test_{lab}.txt", "class-level test printed in the panel; no fetch-map row")
        d["empirical"] = os.path.join(os.path.dirname(d["random_136"]), "empirical_p.tsv")
        d["dry"] = False
        out[t] = d
    return out


def missing(T):
    keys = ("group", "magma_set", "magma_dirs", "random_136", "random_113", "bg_expressed", "cond_expressed", "class_test")
    return [T[t][k] for t in TRAITS for k in keys if not os.path.exists(T[t][k])]


def ngenes(t):
    """Genes mapped of the set, Down and Up arms (MHC excluded) from T03_summary.json."""
    lab = {"ASD": "ASD", "SCZ": "SCZEUR", "BD": "BD"}[t]
    o = _T03["observed"]
    rows = {r["VARIABLE"]: int(r["NGENES"]) for r in o[f"{lab}_sig_noMHC"] + o[f"{lab}_dirs_noMHC"]}
    return [rows[MK("DP140_loss_136")], rows[MK("DP140_Down_113")], rows[MK("DP140_Up_23")]]


def read_gsa(path):
    import pandas as pd
    head = {}
    rows = []
    for ln in open(path):
        if ln.startswith("#"):
            m = re.match(r"#\s*(\w+)\s*=\s*(.*)$", ln.rstrip("\n"))
            if m:
                head[m.group(1)] = m.group(2).strip()
        else:
            rows.append(ln.split())
    d = pd.DataFrame(rows[1:], columns=rows[0])
    expressed = d[d.VARIABLE == "EXPRESSED"].copy()
    d = d[d.VARIABLE != "EXPRESSED"].drop(columns=[c for c in ("MODEL",) if c in d.columns])
    for c in ("NGENES", "BETA", "BETA_STD", "SE", "P"):
        d[c] = pd.to_numeric(d[c])
    return head, d.set_index("VARIABLE"), expressed


def class_line(path, group_name):
    name = os.path.basename(group_name)
    blk = None
    for ln in open(path):
        if ln.startswith("== "):
            blk = ln.split()[1]
        elif blk == name and ln.strip().startswith("assoc_mcz"):
            m = re.search(r"PN\(n=6\) ([+-][\d.]+)\s+others\(n=14\) ([+-][\d.]+)\s+U=(\d+)/84\s+one-sided p=(\S+)", ln)
            return float(m.group(1)), float(m.group(2)), int(m.group(3)), m.group(4)
    raise KeyError((path, name))
