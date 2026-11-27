"""LB2 / G10 step 1: one-shot STRING v12.0 API reference values (species 10090, required_score 400,
the settings of I_string_background/analysis_string_background.py and K_pb_modules/analysis_pb50_string_scenic.py).
Per query set: get_string_ids (limit 1), network (required_score 400), ppi_enrichment (proteome background).
Also maps the expression universe (baseMean >= 1) with get_string_ids in chunks of 1000, to audit the local mapping.
Writes api_reference.json and api_universe_mapping.tsv next to this script. No random numbers."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, json, time, requests, pandas as pd
import drsets as DS   # retargeted (wave 2)
ROOT = os.environ["DMD_ROOT"]; HERE = DR.out("2026-09-29_cellwise_primary/results/LB2")
API = "https://version-12-0.string-db.org/api"; SP = 10090; CALLER = "dmd_lb2"
f3 = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
S136 = sorted(f3.loc[f3.dp140_effect.isin(["DP140_loss_Down", "DP140_loss_Up"]), "gene"])
pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
PB50 = sorted(pb.loc[DS.pb_mask(pb), "gene"])   # retargeted: the PB rule of the mirror
assert (len(S136) == 136 and len(PB50) == 50) or not DS.replay()
assert len(S136) == DS.signature()[1]["called"] and set(PB50) == DS.pb_sets(pb.drop_duplicates("gene"))[0]

def get_ids(syms):
    out = {}
    for i in range(0, len(syms), 1000):
        r = requests.post(f"{API}/tsv/get_string_ids", data={"identifiers": "\r".join(syms[i:i + 1000]), "species": SP,
                          "limit": 1, "echo_query": 1, "caller_identity": CALLER}, timeout=300)
        r.raise_for_status()
        hdr = r.text.strip().split("\n")[0].split("\t")
        for line in r.text.strip().split("\n")[1:]:
            p = dict(zip(hdr, line.split("\t"))); out[p["queryItem"]] = (p["stringId"], p["preferredName"])
        time.sleep(1)
    return out

res = {"api": API, "species": SP, "required_score": 400}
for label, genes in [(DS.label("S136"), S136), (DS.label("PB50"), PB50)]:
    m = get_ids(genes); ids = sorted({v[0] for v in m.values()})
    r = requests.post(f"{API}/tsv/network", data={"identifiers": "\r".join(ids), "species": SP, "required_score": 400,
                      "caller_identity": CALLER}, timeout=300); r.raise_for_status(); time.sleep(1)
    hdr = r.text.strip().split("\n")[0].split("\t")
    rows = [dict(zip(hdr, l.split("\t"))) for l in r.text.strip().split("\n")[1:] if l]
    edges = {}
    for e in rows:
        k = tuple(sorted((e["stringId_A"], e["stringId_B"]))); edges[k] = float(e["score"])
    j = requests.post(f"{API}/json/ppi_enrichment", data={"identifiers": "\r".join(ids), "species": SP, "required_score": 400,
                      "caller_identity": CALLER}, timeout=300).json()[0]; time.sleep(1)
    res[label] = {"n_query": len(genes), "n_mapped": len(m), "n_unique_ids": len(ids), "unmapped": sorted(set(genes) - set(m)),
                  "mapping": {g: list(v) for g, v in m.items()}, "n_edges_network": len(edges),
                  "edges": [[a, b, s] for (a, b), s in sorted(edges.items())], "ppi_enrichment": j}
    print(label, len(genes), "mapped", len(m), "edges", len(edges), {k: j[k] for k in ["number_of_nodes", "number_of_edges", "expected_number_of_edges", "p_value"]})
U = sorted(pb.loc[pb.baseMean >= 1, "gene"].drop_duplicates())
mu = get_ids(U)
pd.DataFrame([(g, *mu[g]) if g in mu else (g, "", "") for g in U], columns=["gene", "api_stringId", "api_preferredName"]).to_csv(
    f"{HERE}/api_universe_mapping.tsv", sep="\t", index=False)
res["universe_api_mapped"] = len(mu); res["universe_n"] = len(U)
json.dump(res, open(f"{HERE}/api_reference.json", "w"), indent=1)
print("universe", len(U), "API-mapped", len(mu))
