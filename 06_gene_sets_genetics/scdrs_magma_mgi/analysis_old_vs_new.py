#!/usr/bin/env python3
"""scDRS and MAGMA: the values the manuscript reports, old map against MGI strict map.

Old  = analysis_2026-09-15_scdrs_precision/results/group_g500_c10000.tsv (HomoloGene
       first-hit map, 2026-06-12) and the 2026-06-16 uppercase-symbol MAGMA set
       (132 genes). These are the values now in manuscript.md.
New  = results/group_g500_c10000_mgi.tsv and results/asd_136*_mgi.gsa.out of the
       2026-09-24 MGI strict one-to-one rerun (run_scdrs_magma_mgi.sh).

Computes every statistic the manuscript quotes from these analyses, at the
manuscript's rounding: the class-level test, the rank and Monte Carlo p of
PN_L6_Htr2c, BH q across the 20 types, "six of the top seven", the IN_Vip rank,
the depth control (Spearman rho of median UMI against assoc_mcz, microglia's two
ranks, nearest-depth pairs), and the MAGMA set p for the 136 set and its arms.
Also the composition of the top-500 scDRS gene set, old against new.

Writes results/comparison_old_vs_new.tsv, results/per_type_old_vs_new.tsv,
results/top500_composition.tsv, results/depth_control_old_vs_new.txt and the
figure figures/scdrs_mcz_old_vs_new.{pdf,png} (figprov).
"""
import csv, math, os, sys
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RES = os.path.join(HERE, "results")
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
OLD_GROUP = os.path.join(ROOT, "Analysis/2026-09-15_scdrs_precision/results/group_g500_c10000.tsv")
NEW_GROUP = os.path.join(RES, "group_g500_c10000_mgi.tsv")
B1_GROUP = os.path.join(ROOT, "Analysis/2026-06-19_additional_9_analyses/results/B1_scDRS_celltype_summary.csv")
UMI = os.path.join(ROOT, "Analysis/2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv")
MAP = os.path.join(ROOT, "Analysis/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv")


def load_group(path):
    with open(path) as fh:
        head = fh.readline()
    delim = "," if head.count(",") > head.count("\t") else "\t"
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
    key = next(k for k in rows[0] if k in ("cell_type", "", "group", None))
    return {r[key].strip(): {k: r[k] for k in r} for r in rows if r[key] and r[key].strip()}


def bh(pvals):
    names = list(pvals)
    p = np.array([pvals[n] for n in names])
    m = len(p)
    order = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        j = order[i]
        prev = min(prev, p[j] * m / (i + 1))
        q[j] = prev
    return dict(zip(names, q))


def stats(G, umi):
    z = {ct: float(r["assoc_mcz"]) for ct, r in G.items()}
    p = {ct: float(r["assoc_mcp"]) for ct, r in G.items()}
    order = sorted(z, key=lambda c: -z[c])
    rank = {c: i + 1 for i, c in enumerate(order)}
    pn = [c for c in z if c.startswith("PN_")]
    ot = [c for c in z if not c.startswith("PN_")]
    u, pmw = mannwhitneyu([z[c] for c in pn], [z[c] for c in ot], alternative="greater")
    q = bh(p)
    top7 = order[:7]
    pn_min = min(z[c] for c in pn)
    in_pn_range = sorted(c for c in ot if z[c] >= pn_min)
    rho, prho = spearmanr([umi[c] for c in order], [z[c] for c in order])
    depth_order = sorted(umi, key=lambda c: -umi[c])
    drank = {c: i + 1 for i, c in enumerate(depth_order)}
    pairs = []
    for c in sorted(pn, key=lambda c: rank[c]):
        partner = min(ot, key=lambda o: (abs(umi[o] - umi[c]), o))
        pairs.append((c, umi[c], z[c], partner, umi[partner], z[partner], z[c] > z[partner]))
    return dict(z=z, p=p, q=q, rank=rank, order=order,
                pn_mean=float(np.mean([z[c] for c in pn])), ot_mean=float(np.mean([z[c] for c in ot])),
                U=u, Umax=len(pn) * len(ot), p_mw=pmw,
                n_pn_top7=sum(c.startswith("PN_") for c in top7), top7=top7,
                in_pn_range=in_pn_range, rho=rho, p_rho=prho, drank=drank, pairs=pairs,
                n_q05=sorted(c for c in q if q[c] < 0.05))


def read_gsa(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("VARIABLE"):
                continue
            f = line.split()
            if f:
                out[f[0]] = dict(NGENES=int(f[2]), BETA=float(f[3]), P=float(f[6]))
    return out


def fmt_p(x):
    """Two significant figures, as update_scdrs_primary.py writes Monte Carlo p."""
    return f"{x:#.2g}"


def main():
    umi = {r["cell_type"]: float(r["median_umi"]) for r in csv.DictReader(open(UMI))}
    O, N, B = load_group(OLD_GROUP), load_group(NEW_GROUP), load_group(B1_GROUP)
    so, sn, sb = stats(O, umi), stats(N, umi), stats(B, umi)
    mo_set, mo_dir = read_gsa(os.path.join(DATA, "asd_136set.gsa.out")), read_gsa(os.path.join(DATA, "asd_136dirs.gsa.out"))
    mn_set, mn_dir = read_gsa(os.path.join(RES, "asd_136set_mgi.gsa.out")), read_gsa(os.path.join(RES, "asd_136dirs_mgi.gsa.out"))

    H, IT, VIP = "PN_L6_Htr2c", "PN_L6_IT", "IN_Vip"
    rows = [
        ("class test: mean MC z, 6 PN types", f"{so['pn_mean']:+.2f}", f"{sn['pn_mean']:+.2f}", f"{so['pn_mean']:+.4f}", f"{sn['pn_mean']:+.4f}"),
        ("class test: mean MC z, other 14", f"{so['ot_mean']:+.2f}", f"{sn['ot_mean']:+.2f}", f"{so['ot_mean']:+.4f}", f"{sn['ot_mean']:+.4f}"),
        ("class test: Mann-Whitney U", f"{so['U']:.0f}/{so['Umax']}", f"{sn['U']:.0f}/{sn['Umax']}", "", ""),
        ("class test: one-sided p", f"{so['p_mw']:.1e}", f"{sn['p_mw']:.1e}", f"{so['p_mw']:.4g}", f"{sn['p_mw']:.4g}"),
        ("PN_L6_Htr2c rank of 20", so["rank"][H], sn["rank"][H], "", ""),
        ("PN_L6_Htr2c MC z", f"{so['z'][H]:.2f}", f"{sn['z'][H]:.2f}", f"{so['z'][H]:.4f}", f"{sn['z'][H]:.4f}"),
        ("PN_L6_Htr2c MC p", fmt_p(so["p"][H]), fmt_p(sn["p"][H]), f"{so['p'][H]:.6g}", f"{sn['p'][H]:.6g}"),
        ("PN_L6_Htr2c BH q (20 types)", f"{so['q'][H]:.3f}", f"{sn['q'][H]:.2f}", f"{so['q'][H]:.4g}", f"{sn['q'][H]:.4g}"),
        ("PN_L6_IT rank of 20", so["rank"][IT], sn["rank"][IT], "", ""),
        ("PN_L6_IT MC z", f"{so['z'][IT]:.2f}", f"{sn['z'][IT]:.2f}", f"{so['z'][IT]:.4f}", f"{sn['z'][IT]:.4f}"),
        ("PN_L6_IT MC p", fmt_p(so["p"][IT]), fmt_p(sn["p"][IT]), f"{so['p'][IT]:.6g}", f"{sn['p'][IT]:.6g}"),
        ("PN_L6_IT BH q (20 types)", f"{so['q'][IT]:.3f}", f"{sn['q'][IT]:.3f}", f"{so['q'][IT]:.4g}", f"{sn['q'][IT]:.4g}"),
        ("types with BH q<0.05", ",".join(so["n_q05"]), ",".join(sn["n_q05"]), "", ""),
        ("PN types in top 7", f"{so['n_pn_top7']} of 7", f"{sn['n_pn_top7']} of 7", ",".join(so["top7"]), ",".join(sn["top7"])),
        ("IN_Vip rank of 20", so["rank"][VIP], sn["rank"][VIP], "", ""),
        ("non-PN types at or above the lowest PN z", ",".join(so["in_pn_range"]), ",".join(sn["in_pn_range"]), "", ""),
        ("depth: Spearman rho (median UMI vs MC z)", f"{so['rho']:.2f}", f"{sn['rho']:.2f}", f"p={so['p_rho']:.2g}", f"p={sn['p_rho']:.2g}"),
        ("depth: Microglia score rank", so["rank"]["Microglia"], sn["rank"]["Microglia"], f"depth rank {so['drank']['Microglia']}", f"depth rank {sn['drank']['Microglia']}"),
        ("depth: PN above nearest-depth non-PN", f"{sum(p[-1] for p in so['pairs'])} of 6", f"{sum(p[-1] for p in sn['pairs'])} of 6", "", ""),
        ("MAGMA 136 set: NGENES", mo_set["DP140_loss_136"]["NGENES"], mn_set["DP140_loss_136"]["NGENES"], "", ""),
        ("MAGMA 136 set: p", f"{mo_set['DP140_loss_136']['P']:.2f}", f"{mn_set['DP140_loss_136']['P']:.2f}", f"{mo_set['DP140_loss_136']['P']:.5g}", f"{mn_set['DP140_loss_136']['P']:.5g}"),
        ("MAGMA Down arm: NGENES", mo_dir["DP140_Down_113"]["NGENES"], mn_dir["DP140_Down_113"]["NGENES"], "", ""),
        ("MAGMA Down arm: p", f"{mo_dir['DP140_Down_113']['P']:.3f}", f"{mn_dir['DP140_Down_113']['P']:.3f}", f"{mo_dir['DP140_Down_113']['P']:.5g}", f"{mn_dir['DP140_Down_113']['P']:.5g}"),
        ("MAGMA Up arm: NGENES", mo_dir["DP140_Up_23"]["NGENES"], mn_dir["DP140_Up_23"]["NGENES"], "", ""),
        ("MAGMA Up arm: p", f"{mo_dir['DP140_Up_23']['P']:.2f}", f"{mn_dir['DP140_Up_23']['P']:.2f}", f"{mo_dir['DP140_Up_23']['P']:.5g}", f"{mn_dir['DP140_Up_23']['P']:.5g}"),
    ]
    with open(os.path.join(RES, "comparison_old_vs_new.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["statistic", "old_rounded", "new_rounded", "old_exact", "new_exact"])
        w.writerows(rows)
    for r in rows:
        print("\t".join(map(str, r)))

    with open(os.path.join(RES, "per_type_old_vs_new.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["cell_type", "median_umi", "old_mcz", "old_mcp", "old_q", "old_rank", "new_mcz", "new_mcp", "new_q", "new_rank"])
        for c in sn["order"]:
            w.writerow([c, umi[c], f"{so['z'][c]:.4f}", f"{so['p'][c]:.5g}", f"{so['q'][c]:.4g}", so["rank"][c],
                        f"{sn['z'][c]:.4f}", f"{sn['p'][c]:.5g}", f"{sn['q'][c]:.4g}", sn["rank"][c]])

    # depth control, including the June B1 table the manuscript's depth sentence was computed from
    with open(os.path.join(RES, "depth_control_old_vs_new.txt"), "w") as fh:
        for tag, s in (("B1 2026-06-19 (input of the manuscript's depth sentence)", sb),
                       ("old g500_c10000 2026-09-15 (manuscript's primary scDRS condition)", so),
                       ("new g500_c10000 MGI strict 2026-09-24", sn)):
            print(f"== {tag}", file=fh)
            print(f"   Spearman rho={s['rho']:.3f} p={s['p_rho']:.4f}; Microglia depth rank {s['drank']['Microglia']}, score rank {s['rank']['Microglia']}", file=fh)
            for c, uc, zc, o, uo, zo, ok in s["pairs"]:
                print(f"   {c:12} UMI {uc:7.1f} z {zc:+.3f}  vs  {o:11} UMI {uo:7.1f} z {zo:+.3f}  {'above' if ok else 'BELOW'}", file=fh)
            print(f"   PN above nearest-depth partner: {sum(p[-1] for p in s['pairs'])} of 6", file=fh)
    print(open(os.path.join(RES, "depth_control_old_vs_new.txt")).read())

    # top-500 composition
    M = {r["gene"]: r for r in csv.DictReader(open(MAP), delimiter="\t")}
    old_z = [(l.split("\t")[0], float(l.split("\t")[1])) for l in open(os.path.join(DATA, "asd_zscore_mouse.tsv")).read().splitlines()[1:]]
    old_rank = {g: i + 1 for i, (g, _) in enumerate(sorted(old_z, key=lambda t: -t[1]))}
    old_top = {g for g, r in old_rank.items() if r <= 500}
    gs = open(os.path.join(RES, "asd_top500_mgi.gs")).read().splitlines()[1].split("\t")[1].split(",")
    new_top = {x.split(":")[0] for x in gs}
    newmap = {r["mouse_gene"]: r for r in csv.DictReader(open(os.path.join(RES, "asd_zscore_mouse_mgi_map.tsv")), delimiter="\t")}
    new_rank = {g: i + 1 for i, g in enumerate(sorted(newmap, key=lambda g: -float(newmap[g]["ZSTAT"])))}
    comp = []
    for g in sorted(old_top - new_top, key=lambda g: old_rank[g]):
        m = M.get(g, {})
        why = ("not in MGI strict 1:1 (" + (m.get("resolution", "") or "absent") + ("; class " + m["class_human_symbol"] if m.get("class_human_symbol") else "") + ")") \
            if g not in newmap else f"mapped, new rank {new_rank[g]} (>500)"
        comp.append(["only_old", g, old_rank[g], new_rank.get(g, ""), m.get("strict_human_symbol", ""), why])
    for g in sorted(new_top - old_top, key=lambda g: new_rank[g]):
        why = f"old rank {old_rank[g]} (>500)" if g in old_rank else "absent from old map"
        comp.append(["only_new", g, old_rank.get(g, ""), new_rank[g], newmap[g]["human_symbol"], why])
    with open(os.path.join(RES, "top500_composition.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["set", "mouse_gene", "old_rank", "new_rank", "strict_human_symbol", "reason"])
        w.writerows(comp)
    from collections import Counter
    print("top-500 overlap", len(old_top & new_top), "only old", len(old_top - new_top), "only new", len(new_top - old_top))
    print(Counter((r[0], r[5].split(" (")[0].split(",")[0]) for r in comp))

    # figure: per-type MC z, old map against MGI strict map
    sys.path.insert(0, os.path.expanduser("~/bin"))
    import figprov
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figprov.apply_arial()
    order = sn["order"][::-1]
    y = np.arange(len(order))
    fig = plt.figure(figsize=(4.6, 4.2))
    ax = fig.add_axes([0.30, 0.11, 0.66, 0.84])
    for i, c in enumerate(order):
        ax.plot([so["z"][c], sn["z"][c]], [i, i], color="#bbbbbb", lw=1, zorder=1)
    col = ["#b2182b" if c.startswith("PN_") else "#555555" for c in order]
    ax.scatter([so["z"][c] for c in order], y, s=22, facecolors="white", edgecolors=col, lw=1, zorder=2, label="HomoloGene first-hit map (09-15)")
    ax.scatter([sn["z"][c] for c in order], y, s=22, c=col, zorder=3, label="MGI strict one-to-one map (09-24)")
    ax.axvline(0, color="#888888", lw=0.6, zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=7)
    ax.set_xlabel("scDRS association, Monte Carlo z", fontsize=8)
    ax.tick_params(axis="x", labelsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="lower right", fontsize=6.5, frameon=False)
    figprov.save_figure(fig, os.path.join(FIG, "scdrs_mcz_old_vs_new"),
                        inputs=[OLD_GROUP, NEW_GROUP], script=__file__,
                        note="Per-cell-type scDRS Monte Carlo z, top 500 genes, 10,000 controls: HomoloGene first-hit map (open) vs MGI strict 1:1 map (filled); red = PN types")


if __name__ == "__main__":
    main()
