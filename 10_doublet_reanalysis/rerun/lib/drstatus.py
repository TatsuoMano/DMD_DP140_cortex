"""drstatus.py: analysis status of the local steps apart from their execution (audit recheck R04, 2026-10-22).

A local step can finish with exit 0 and still write that an analysis item was not computed (for example the Velmeshev donor
module of the new sets, RERUN_PLAN N10, or the SCZ/BD scDRS with the MHC region). The convention of the retargeted copies is a
value that starts with "not computed" (a status column of a table, or a field of a JSON record), never an old value in its
place. This module finds those values in the outputs of a step, so that run_local.py and M00 --check can report them next to,
and apart from, the execution result and the tier completion. It reads files only.

Scanned: the step's outputs (run_local.py STEPS) that end in .tsv, .csv or .json and are at most 50 MB. Markdown and text
outputs are not scanned (they repeat the table values). Declared items and the later-wave analyses that no step covers yet
come from rerun/w2_local_rest/spec.py (NOT_COMPUTED_DECLARED, LATER_WAVES)."""
import csv, json, os, sys

MARK = "not computed"
MAX_BYTES = 50 * 1024 * 1024
_HERE = os.path.dirname(os.path.abspath(__file__))


def _spec():
    sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "w2_local_rest"))
    import spec
    return spec


def declared():
    return dict(getattr(_spec(), "NOT_COMPUTED_DECLARED", {}))


def later_waves():
    return list(getattr(_spec(), "LATER_WAVES", []))


def _is_mark(v):
    return isinstance(v, str) and v.strip().lower().startswith(MARK)


def _walk(o, path=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from _walk(v, f"{path}.{k}" if path else str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from _walk(v, f"{path}[{i}]")
    elif _is_mark(o):
        yield path, o


def scan_file(path):
    """[(where, value)] for every value of the file that starts with "not computed"."""
    if not os.path.exists(path) or os.path.getsize(path) > MAX_BYTES:
        return []
    ext = os.path.splitext(path)[1].lower()
    out = []
    if ext == ".json":
        try:
            out = list(_walk(json.load(open(path))))
        except ValueError:
            return []
    elif ext in (".tsv", ".csv"):
        with open(path, newline="") as fh:
            rows = csv.reader(fh, delimiter="\t" if ext == ".tsv" else ",")
            head = next(rows, None) or []
            for row in rows:
                for j, v in enumerate(row):
                    if _is_mark(v):
                        key = [f"{head[i]}={row[i]}" for i in range(min(len(head), len(row))) if i != j and len(row[i]) <= 40][:2]
                        out.append((f"{head[j] if j < len(head) else j} [{', '.join(key)}]", v))
    return out


def scan_step(mirror, sid, outputs):
    """Not-computed items of one step: list of dicts (step, output, where, value, declared)."""
    dec = declared()
    items = []
    for o in outputs:
        for where, v in scan_file(os.path.join(mirror, o)):
            items.append({"step": sid, "output": o, "where": where, "value": v.strip(), "declared": sid in dec})
    return items


def scan_steps(mirror, steps):
    """steps: run_local.py STEPS entries (id, script, args, outputs, tiers)."""
    items = []
    for sid, _, _, outs, _ in steps:
        items += scan_step(mirror, sid, outs)
    return items


def report(items, tier, indent="  "):
    """Lines of the analysis-status report (not part of the execution verdict)."""
    undeclared = [i for i in items if not i["declared"]]
    lw = later_waves() if tier == "full" else []
    steps = sorted({i["step"] for i in items})
    lines = [f"ANALYSIS STATUS ({tier}): not_computed={len(items)} in_steps={','.join(steps) or '-'} undeclared={len(undeclared)} "
             f"not_registered={len(lw)} (reported apart from execution and tier completion; pending items, not failures)"]
    dec = declared()
    for i in items:
        lines.append(f"{indent}not computed: {i['step']} {i['output']} {i['where']}: {i['value'][:140]}"
                     + ("" if i["declared"] else "  [UNDECLARED: add to NOT_COMPUTED_DECLARED or fix the step]"))
    for sid in sorted({i["step"] for i in items}):
        if sid in dec:
            lines.append(f"{indent}  {sid}: {dec[sid]}")
    for name, note in lw:
        lines.append(f"{indent}not registered (later wave): {name}: {note}")
    return lines
