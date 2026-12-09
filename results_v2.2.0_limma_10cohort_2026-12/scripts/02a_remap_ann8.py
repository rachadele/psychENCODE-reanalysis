#!/usr/bin/env python3
"""Re-key the eight-cohort v2.2.0 annotation to the h5ad rows the pseudobulk builder reads.

The v2.2.0 rerun read its matrices from Gemma (use_gemma true), so its CTA, mask and CLC files name cells
by Gemma cell id (e.g. L5_IT_5958_BA9), whereas bin/build_local_pseudobulks.py matches cell_id to the
h5ad row names (0, 1, ...). Each (sample_id, Gemma cell id) is joined to (sample_id, obs.cell_id) of the
h5ad used by the v2.1.2 run; the join must be one to one and cover every cell, else the cohort fails.
Writes $OUT/annotation_ann8_rowid/<c>/{predicted_celltypes,qc}/ and $OUT/checks/remap_<c>.json with
label agreement and mask counts against the v2.1.2 annotation. Skips a cohort whose ANN8 files are absent.
QC_OVERRIDE="<cohort>=<subdir>[,...]" reads that cohort's mask and CLC from <ANN8>/<c>/<subdir>/ instead of qc/
(UCLA-ASD: qc_drop1203497, per-sample QC after dropping sample 1203497; approved by Rachel 2026-12-03).
Usage: 02a_remap_ann8.py [cohort ...]  (default: all eight)"""
import json, os, sys
import anndata as ad
import pandas as pd

OUT, REPO, ANN8, H5_8 = (os.environ[k] for k in ("OUT", "REPO", "ANN8", "H5_8"))
OLD = f"{REPO}/results_v2.1.2/annotation"
DST = f"{OUT}/annotation_ann8_rowid"
cohorts = sys.argv[1:] or open(os.environ["COHORTS_8"]).read().split()
QC_SUB = dict(x.split("=") for x in os.environ.get("QC_OVERRIDE", "").split(",") if x)
files = {"predicted_celltypes": ["class", "subclass", "family"], "qc": ["mask", "clc"]}
rc = 0
for c in cohorts:
    src = {f"{lv}": f"{ANN8}/{c}/predicted_celltypes/{c}_{lv}_cell_type.tsv" for lv in files["predicted_celltypes"]}
    src.update({k: f"{ANN8}/{c}/{QC_SUB.get(c, 'qc')}/{c}_{k}.tsv" for k in files["qc"]})
    if c in QC_SUB and not os.path.exists(src["clc"]):   # override dir without a CLC file: keep the qc/ one
        src["clc"] = f"{ANN8}/{c}/qc/{c}_clc.tsv"
    if not all(os.path.exists(p) for p in src.values()):
        print(f"{c}: v2.2.0 outputs not there yet"); continue
    if os.path.exists(f"{OUT}/checks/remap_{c}.json"):
        print(f"{c}: done"); continue
    obs = ad.read_h5ad(f"{H5_8}/{c}/{c}.h5ad", backed="r").obs
    key = pd.DataFrame({"sample_id": obs["sample_id"].astype(str).values,
                        "gemma_cell_id": obs["cell_id"].astype(str).values, "row": obs.index.astype(str)})
    rep, ok = {"cohort": c, "ann8": f"{ANN8}/{c}", "qc_dir": QC_SUB.get(c, "qc"), "mask_file": src["mask"], "clc_file": src["clc"], "h5ad": f"{H5_8}/{c}/{c}.h5ad"}, True
    if key.duplicated(["sample_id", "gemma_cell_id"]).any():
        ok = False; rep["error"] = "h5ad (sample_id, cell_id) not unique"
    out = {}
    for k, p in src.items():
        t = pd.read_csv(p, sep="\t", dtype=str)
        m = t.merge(key, left_on=["sample_id", "cell_id"], right_on=["sample_id", "gemma_cell_id"], how="outer",
                    indicator=True)
        # cells of a sample absent from the h5ad (UCLA-ASD UPIT3152: 5 cells in Gemma now, none in the h5ad
        # both runs counted from) cannot enter the pseudobulks; they are dropped and recorded. Any other
        # unmatched cell fails the cohort.
        absent = ~m["sample_id"].isin(set(key["sample_id"])) & (m["_merge"] == "left_only")
        if absent.any():
            rep[f"{k}_dropped_absent_sample"] = {s: int(n) for s, n in m.loc[absent, "sample_id"].value_counts().items()}
        n_unmatched = int(((m["_merge"] != "both") & ~absent).sum())
        per_cell = (len(t) - int(absent.sum())) if k != "clc" else (len(t) - int(absent.sum())) / t["category"].nunique()
        if n_unmatched or per_cell != len(key):
            ok = False; rep[f"{k}_unmatched"] = n_unmatched
        m = m[m["_merge"] == "both"].copy()
        m["cell_id"] = m["row"]
        out[k] = m[t.columns]
    if ok:
        old = pd.read_csv(f"{OLD}/{c}/predicted_celltypes/{c}_subclass_cell_type.tsv", sep="\t", dtype=str)
        j = out["subclass"].merge(old, on=["sample_id", "cell_id"], suffixes=("_new", "_old"))
        rep["subclass_agreement_vs_v212"] = float((j["cell_type_new"] == j["cell_type_old"]).mean())
        oq = pd.read_csv(f"{OLD}/{c}/qc/{c}_mask.tsv", sep="\t", dtype=str)
        q = out["mask"].merge(oq, on=["sample_id", "cell_id"], suffixes=("_new", "_old"))
        rep.update(cells=len(key), masked_v212=int((q["value_old"] == "true").sum()),
                   masked_v220=int((q["value_new"] == "true").sum()),
                   masked_both=int(((q["value_old"] == "true") & (q["value_new"] == "true")).sum()))
        for d in files:
            os.makedirs(f"{DST}/{c}/{d}", exist_ok=True)
        for lv in files["predicted_celltypes"]:
            out[lv].to_csv(f"{DST}/{c}/predicted_celltypes/{c}_{lv}_cell_type.tsv", sep="\t", index=False)
        for k in files["qc"]:
            out[k].to_csv(f"{DST}/{c}/qc/{c}_{k}.tsv", sep="\t", index=False)
    else:
        rc = 1
    rep["ok"] = ok
    os.makedirs(f"{OUT}/checks", exist_ok=True)
    json.dump(rep, open(f"{OUT}/checks/remap_{c}.json" if ok else f"{OUT}/checks/remap_{c}.FAILED.json", "w"), indent=1)
    print(json.dumps(rep))
sys.exit(rc)
