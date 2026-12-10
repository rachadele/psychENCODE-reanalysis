#!/usr/bin/env python3
"""Diff two gemma_state.py snapshots. Usage: diff_state.py before.json after.json [cohort ...]"""
import json, sys
b, a = (json.load(open(p)) for p in sys.argv[1:3]); only = set(sys.argv[3:])
A = {c["short_name"]: c for c in a["cohorts"]}
for cb in b["cohorts"]:
    n = cb["short_name"]
    if only and n not in only: continue
    ca = A[n]
    ids = lambda c, k: {x["id"]: x for x in c[k]}
    ctab, ctaa = ids(cb, "ctas"), ids(ca, "ctas")
    fb, fa = ids(cb, "factors"), ids(ca, "factors")
    db, da = {d["id"] for d in cb["deas"]}, {d["id"] for d in ca["deas"]}
    clcb, clca = {c["name"]: c["id"] for c in cb["clcs"]}, {c["name"]: c["id"] for c in ca["clcs"]}
    print(f"== {n} ({cb['id']})")
    print("  CTAs removed:", [ctab[i]["name"] for i in ctab.keys() - ctaa.keys()])
    print("  CTAs added:  ", [(ctaa[i]["name"], ctaa[i]["n_assigned"]) for i in sorted(ctaa.keys() - ctab.keys())])
    print("  preferred:   ", cb["preferred_cta"], "->", ca["preferred_cta"])
    print("  CLCs replaced:", sorted(k for k in clcb if clca.get(k) != clcb[k]), "| removed:", sorted(clcb.keys() - clca.keys()), "| added:", sorted(clca.keys() - clcb.keys()))
    print("  factors removed:", [(i, fb[i]["category"]) for i in fb.keys() - fa.keys()], "| added:", [(i, fa[i]["category"], fa[i]["n_values"]) for i in fa.keys() - fb.keys()])
    print(f"  DEAs {len(db)} -> {len(da)}; removed {sorted(db - da)}; added {sorted(da - db)}")
    sb = {d["subset_value"]: tuple(d["result_set_factors"]) for d in cb["deas"]}
    sa = {d["subset_value"]: tuple(d["result_set_factors"]) for d in ca["deas"]}
    print("  DEA model factors before:", sorted(set(sb.values())), "after:", sorted(set(sa.values())))
    print("  subsets only before:", sorted(sb.keys() - sa.keys()), "| only after:", sorted(sa.keys() - sb.keys()))
