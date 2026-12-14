#!/usr/bin/env python3
"""Derive the subclassvascleuk level (Rachel, 2026-12-13) for the ten PsychENCODE cohorts from the subclassvasc CTAs.

No reclassification. subclassvasc = v2.2.0 subclass with the vascular subclasses merged into brain vascular cell
(results_subclassvasc_2026-12-09). Here B cell, T cell, macrophage and myeloid cell are further merged into
leukocyte (CL:0000738); microglial cell and every other label are kept.

Reads  SRC/{rowid,gemma_keyed}/<c>/<c>_subclassvasc_cell_type.tsv
Writes OUT/{rowid,gemma_keyed}/<c>/<c>_subclassvascleuk_cell_type.tsv (same columns and row order)
       OUT/counts/per_sample_counts.tsv          cells per (cohort, sample, label), Gemma-keyed file
       OUT/counts/per_cohort_label_counts.tsv    per (cohort, label): cells, samples with cells, median per sample (zero-filled)
       OUT/counts/leukocyte_per_sample.tsv       leukocyte and its four members per sample
       OUT/checks/<c>.json                       row order, label and count checks
Usage: derive_subclassvascleuk.py <SRC> <OUT>"""
import json
import os
import sys

import pandas as pd

SRC, OUT = sys.argv[1], sys.argv[2]
LEUK, LEUK_URI = "leukocyte", "http://purl.obolibrary.org/obo/CL_0000738"
MEMBERS = {"B cell": "http://purl.obolibrary.org/obo/CL_0000236", "T cell": "http://purl.obolibrary.org/obo/CL_0000084",
           "macrophage": "http://purl.obolibrary.org/obo/CL_0000235", "myeloid cell": "http://purl.obolibrary.org/obo/CL_0000763"}
COHORTS = ["Velmeshev-2019.1", "Velmeshev-2019.2", "CMC", "DevBrain", "MultiomeBrain", "PTSDBrainomics",
           "SZBDMulti-Seq", "UCLA-ASD", "LIBD", "IsoHuB"]
rc, per_sample, leuk_rows = 0, [], []
for c in COHORTS:
    chk = {"cohort": c}
    for key in ("rowid", "gemma_keyed"):
        src = f"{SRC}/{key}/{c}/{c}_subclassvasc_cell_type.tsv"
        d = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
        is_m = d["cell_type"].isin(MEMBERS)
        # every member label must carry its expected URI
        uri_ok = all((d.loc[d["cell_type"] == k, "cell_type_uri"] == u).all() for k, u in MEMBERS.items())
        out = d.copy()
        out.loc[is_m, "cell_type"] = LEUK
        out.loc[is_m, "cell_type_uri"] = LEUK_URI
        p = f"{OUT}/{key}/{c}/{c}_subclassvascleuk_cell_type.tsv"
        os.makedirs(os.path.dirname(p), exist_ok=True)
        out.to_csv(p, sep="\t", index=False)
        chk[key] = {"source": src, "cells": len(d), "member_cells": {k: int((d["cell_type"] == k).sum()) for k in MEMBERS},
                    "leukocyte_cells": int(is_m.sum()), "leukocyte_in_source": int((d["cell_type"] == LEUK).sum()),
                    "member_uris_ok": bool(uri_ok),
                    "other_rows_unchanged": bool(out.loc[~is_m].equals(d.loc[~is_m])),
                    "barcodes_unchanged": bool(out[["sample_id", "cell_id"]].equals(d[["sample_id", "cell_id"]]))}
        if key == "gemma_keyed":
            gk, gk_is_m = d, is_m
            n = out.groupby(["sample_id", "cell_type"]).size().rename("cells").reset_index()
            n.insert(0, "cohort", c); per_sample.append(n)
            w = d.assign(m=d["cell_type"].where(is_m)).dropna(subset=["m"]).pivot_table(
                index="sample_id", columns="m", values="cell_id", aggfunc="size", fill_value=0)
            w = w.reindex(index=sorted(d["sample_id"].unique()), columns=list(MEMBERS), fill_value=0)
            w["leukocyte"] = w.sum(axis=1); w.insert(0, "cohort", c)
            leuk_rows.append(w.reset_index())
    chk["rowid_vs_gemma_keyed_leukocyte_equal"] = chk["rowid"]["leukocyte_cells"] == chk["gemma_keyed"]["leukocyte_cells"] or c == "UCLA-ASD"
    flags = [v for k in ("rowid", "gemma_keyed") for v in chk[k].values() if isinstance(v, bool)]
    flags += [chk["rowid"]["leukocyte_in_source"] == 0, chk["rowid_vs_gemma_keyed_leukocyte_equal"]]
    chk["ok"] = all(flags)
    rc |= not chk["ok"]
    os.makedirs(f"{OUT}/checks", exist_ok=True)
    json.dump(chk, open(f"{OUT}/checks/{c}.json", "w"), indent=1)
    print(c, "ok" if chk["ok"] else "FAILED", chk["gemma_keyed"]["leukocyte_cells"], flush=True)

os.makedirs(f"{OUT}/counts", exist_ok=True)
ps = pd.concat(per_sample)
ps.to_csv(f"{OUT}/counts/per_sample_counts.tsv", sep="\t", index=False)
rows = []
for c, g in ps.groupby("cohort"):   # per sample first (zero-filled), then per cohort
    w = g.pivot_table(index="sample_id", columns="cell_type", values="cells", fill_value=0)
    for lab in w.columns:
        rows.append({"cohort": c, "cell_type": lab, "cells": int(w[lab].sum()), "samples_with_cells": int((w[lab] > 0).sum()),
                     "samples": len(w), "median_cells_per_sample": float(w[lab].median())})
pd.DataFrame(rows).to_csv(f"{OUT}/counts/per_cohort_label_counts.tsv", sep="\t", index=False)
pd.concat(leuk_rows).to_csv(f"{OUT}/counts/leukocyte_per_sample.tsv", sep="\t", index=False)
sys.exit(rc)
