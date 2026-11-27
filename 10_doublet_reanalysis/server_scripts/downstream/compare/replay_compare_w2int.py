#!/usr/bin/env python3
"""replay_compare_w2int.py: stage 2 wave 2 integration (2026-10-21; review record stage2_wave2_integration). Read only.

Compares every wave-2 step that run_downstream.sh ran on the frozen old object (downstream/replay/<step>/, the real driver
path) with the replay run outside the driver (downstream/replay_w2/<ref>/, which was compared with
the old outputs: de_extras 21 EXACT + 1 set-equal + 2 by design, L11 exact on the same seed, L12/L13/L15 exact). Per file
listed in either outputs.sha256: SAME (identical sha256), EQUAL_EXCEPT_RUN_FIELDS (json whose only differences are run
fields: time, seconds, paths of the step folder), EQUAL_VALUES (csv/tsv parsed: same columns, rows and values; max abs
diff <= 1e-12), DIFF, ONLY_DRIVER, ONLY_W2. Logs and session files are listed but not judged (RUN_RECORD).
L15 is also compared directly with the 2025-10-15 table R_output/Plots/ClusterMarkers/cluster_marker_table.csv (old
columns, file order). Writes downstream/replay_compare/w2int_<time>/compare.tsv and summary.json.
Usage: python3 replay_compare_w2int.py [step ...]   (default: every step of STEPS)
"""
import os, sys, json, time, hashlib
import numpy as np, pandas as pd

ROOT = (os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20")
DRV = f"{ROOT}/downstream/replay"
W2 = f"{ROOT}/downstream/replay_w2"
OLD_L15 = (os.environ["DMD_SCI3_ROOT"] + "/R_output/Plots/ClusterMarkers/cluster_marker_table.csv")
STEPS = {"L04old8": "L04old8", "L05a": "L05a", "L05b": "L05b", "L05c": "L05c", "L05d": "L05d", "L05a_old136": "L05a_old136",
         "L05b_old136": "L05b_old136", "L05c_old136": "L05c_old136", "L05d_old136": "L05d_old136", "L08": "L08", "L09": "L09",
         "L10": "L10", "L11": "L11_fin", "L12": "L12_v2", "L13": "L13", "L15": "L15_afterQC_full_v2"}
RUN_RECORD = ("sessionInfo", ".log", "_python_env.txt", "_pyshim_links.txt")
RUN_KEYS = {"written", "time", "seconds", "start", "end", "date", "run_time", "elapsed", "minutes", "pythonpath", "hostname", "pid"}


def listed(d):
    f = os.path.join(d, "outputs.sha256")
    if not os.path.exists(f):
        return None
    return {l.split(None, 1)[1].strip().lstrip("*").removeprefix("./"): l.split()[0] for l in open(f) if l.strip()}


def strip_run(o, d, r):
    if isinstance(o, dict):
        return {k: strip_run(v, d, r) for k, v in o.items() if k not in RUN_KEYS}
    if isinstance(o, list):
        return [strip_run(v, d, r) for v in o]
    if isinstance(o, str):
        return o.replace(d, "<STEP>").replace(r, "<STEP>")
    return o


def cmp_table(a, b):
    sep = "\t" if a.endswith((".tsv", ".tsv.gz")) else ","
    x, y = pd.read_csv(a, sep=sep, low_memory=False), pd.read_csv(b, sep=sep, low_memory=False)
    if list(x.columns) != list(y.columns) or len(x) != len(y):
        return "DIFF", f"columns or rows differ ({x.shape} vs {y.shape})"
    m = 0.0
    for c in x.columns:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            u, v = x[c].to_numpy(float), y[c].to_numpy(float)
            if not np.array_equal(np.isnan(u), np.isnan(v)):
                return "DIFF", f"NaN pattern of {c}"
            if np.any(~np.isnan(u)):
                m = max(m, float(np.nanmax(np.abs(u - v))))
        elif not x[c].astype(str).equals(y[c].astype(str)):
            return "DIFF", f"column {c} differs"
    return ("EQUAL_VALUES", f"max abs diff {m:.3g}") if m <= 1e-12 else ("DIFF", f"max abs diff {m:.3g}")


def main():
    steps = sys.argv[1:] or list(STEPS)
    out = f"{ROOT}/downstream/replay_compare/w2int_{time.strftime('%Y%m%d_%H%M%S')}"
    os.makedirs(out)
    rows = []
    for st in steps:
        d, r = f"{DRV}/{st}", f"{W2}/{STEPS[st]}"
        a, b = listed(d), listed(r)
        if a is None or b is None:
            rows.append(dict(step=st, file="-", verdict="MISSING", detail=f"outputs.sha256 driver={a is not None} w2={b is not None}")); continue
        for f in sorted(set(a) | set(b)):
            if f not in b:
                rows.append(dict(step=st, file=f, verdict="ONLY_DRIVER", detail="")); continue
            if f not in a:
                rows.append(dict(step=st, file=f, verdict="ONLY_W2", detail="")); continue
            if a[f] == b[f]:
                rows.append(dict(step=st, file=f, verdict="SAME", detail=a[f][:12])); continue
            if any(k in f for k in RUN_RECORD):
                rows.append(dict(step=st, file=f, verdict="RUN_RECORD", detail="log or session record (not judged)")); continue
            pa, pb = f"{d}/{f}", f"{r}/{f}"
            try:
                if f.endswith(".json"):
                    ja, jb = strip_run(json.load(open(pa)), d, r), strip_run(json.load(open(pb)), d, r)
                    v = ("EQUAL_EXCEPT_RUN_FIELDS", "run fields and step paths left out") if ja == jb else ("DIFF", "json differs beyond run fields")
                elif f.endswith((".csv", ".tsv", ".csv.gz", ".tsv.gz")):
                    v = cmp_table(pa, pb)
                else:
                    v = ("DIFF", "bytes differ")
            except Exception as e:
                v = ("DIFF", f"compare error {e}")
            rows.append(dict(step=st, file=f, verdict=v[0], detail=v[1]))
    if "L15" in steps and os.path.exists(f"{DRV}/L15/cluster_marker_table.csv"):
        x = pd.read_csv(f"{DRV}/L15/cluster_marker_table.csv"); y = pd.read_csv(OLD_L15)
        x = x[[c for c in y.columns if c in x.columns]]
        v = cmp_table_df(x, y)
        rows.append(dict(step="L15", file="cluster_marker_table.csv vs 2025-10-15 R_output table", verdict=v[0], detail=v[1]))
    t = pd.DataFrame(rows)
    t.to_csv(f"{out}/compare.tsv", sep="\t", index=False)
    summ = t.groupby(["step", "verdict"]).size().unstack(fill_value=0)
    json.dump({"steps": steps, "counts": {k: {c: int(n) for c, n in v.items() if n} for k, v in summ.to_dict("index").items()}},
              open(f"{out}/summary.json", "w"), indent=1)
    print(summ.to_string()); print(t[~t.verdict.isin(["SAME"])].to_string(index=False)); print("written", out)


def cmp_table_df(x, y):
    if list(x.columns) != list(y.columns) or len(x) != len(y):
        return "DIFF", f"columns or rows differ ({x.shape} vs {y.shape})"
    x = x.reset_index(drop=True); y = y.reset_index(drop=True); m = 0.0
    for c in x.columns:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            u, v = x[c].to_numpy(float), y[c].to_numpy(float)
            if not np.array_equal(np.isnan(u), np.isnan(v)):
                return "DIFF", f"NaN pattern of {c}"
            m = max(m, float(np.nanmax(np.abs(u - v))) if np.any(~np.isnan(u)) else 0.0)
        elif not x[c].astype(str).equals(y[c].astype(str)):
            return "DIFF", f"column {c} differs"
    return ("EQUAL_VALUES", f"{len(x)} rows, every old column, file order, max abs diff {m:.3g}") if m <= 1e-12 else ("DIFF", f"max abs diff {m:.3g}")


if __name__ == "__main__":
    main()
