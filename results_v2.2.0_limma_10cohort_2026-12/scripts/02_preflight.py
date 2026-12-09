#!/usr/bin/env python3
"""Checks before pseudobulks (exit 1 on any failure), written to $OUT/checks/preflight.json:
1. per cohort: h5ad, three CTA levels, mask and metadata exist;
2. CTA and mask cover exactly the h5ad cells of every sample (cell_id = h5ad row name), so labels
   and mask line up with the counts the builder reads;
3. author label parses from cell_id for every cell;
4. metadata has the model covariates and one row per h5ad sample;
5. the annotation commit carries the Ensembl-id mito rule; v2.2.0 mito_outlier counts per cohort;
6. tally: donors and cells per cohort and disorder, masked cells, against the v2.1.2 masks."""
import json, os, re, subprocess, sys
import anndata as ad
import pandas as pd

OUT, REPO, P220 = os.environ["OUT"], os.environ["REPO"], os.environ["P220"]
OLD_ANN = f"{REPO}/results_v2.1.2/annotation"
COV = ["Disorder", "Age_death", "PMI", "Biological_Sex", "1000G_ancestry"]
cohorts = open(os.environ["COHORTS_10"]).read().split()
new = set(open(os.environ["COHORTS_2"]).read().split())
sh = lambda f, c: subprocess.run(["bash", "-c", f"{f} {c}"], capture_output=True, text=True, check=True).stdout.strip()

res, fail = {"p220_commit": subprocess.run(["git", "-C", P220, "rev-parse", "HEAD"], capture_output=True,
                                            text=True).stdout.strip(), "cohorts": {}}, []
if "flag_mito_genes" not in open(f"{P220}/bin/qc_utils.py").read():
    fail.append("P220 lacks flag_mito_genes")
for c in cohorts:
    r = {}
    h5, ann = sh("h5", c), sh("ann", c)
    paths = {"h5ad": h5, "mask": f"{ann}/qc/{c}_mask.tsv", "clc": f"{ann}/qc/{c}_clc.tsv",
             "meta": f"{os.environ['META']}/{c}_sample_meta.tsv",
             **{lv: f"{ann}/predicted_celltypes/{c}_{lv}_cell_type.tsv" for lv in ("class", "subclass", "family")}}
    miss = [k for k, p in paths.items() if not os.path.exists(p)]
    if miss:
        fail.append(f"{c}: missing {miss}"); res["cohorts"][c] = {"missing": miss}; continue
    obs = ad.read_h5ad(h5, backed="r").obs
    cells = set(zip(obs["sample_id"].astype(str), obs.index.astype(str)))
    for k in ("subclass", "class", "mask"):
        t = pd.read_csv(paths[k], sep="\t", dtype=str)
        got = set(zip(t["sample_id"], t["cell_id"]))
        if got != cells:
            fail.append(f"{c}: {k} cells != h5ad cells ({len(got - cells)} extra, {len(cells - got)} missing)")
    # as bin/build_local_pseudobulks.py --author_labels_from_cell_id: <label>[.<n>]_<sample_name>
    cid, sn = obs["cell_id"].astype(str), obs["sample_name"].astype(str)
    bad = [x for x, s in zip(cid, sn) if not x.endswith("_" + s) or len(x) <= len(s) + 1]
    if bad:
        fail.append(f"{c}: {len(bad)} cell_ids without <label>_<sample_name>, e.g. {bad[:2]}")
    r_labels = sorted({re.sub(r"\.\d+$", "", x[:-len(s) - 1]) for x, s in zip(cid, sn) if x.endswith("_" + s)})
    meta = pd.read_csv(paths["meta"], sep="\t", dtype=str)
    if [v for v in COV if v not in meta.columns]:
        fail.append(f"{c}: metadata lacks {[v for v in COV if v not in meta.columns]}")
    h5s = set(obs["sample_id"].astype(str))
    if not h5s <= set(meta["sample_id"]):
        fail.append(f"{c}: {len(h5s - set(meta['sample_id']))} h5ad samples lack metadata")
    r_meta_only = sorted(set(meta["sample_id"]) - h5s)   # donors without cells (UCLA-ASD 1203497 in v2.1.2) never enter DE
    meta = meta[meta["sample_id"].isin(h5s)]
    mask = pd.read_csv(paths["mask"], sep="\t", dtype=str)["value"].eq("true")
    clc = pd.read_csv(paths["clc"], sep="\t", dtype=str)
    r = dict(cells=len(obs), donors=int(meta["sample_id"].nunique()),
             disorder=meta["Disorder"].str.lower().value_counts().to_dict(),
             masked_v220=int(mask.sum()),
             mito_outlier_v220=int(clc.loc[clc["category"] == "mito_outlier", "value"].eq("true").sum()),
             author_labels=len(r_labels), metadata_only_samples=r_meta_only,
             pmi_missing=int(meta["PMI"].isin(["NA", ""]).sum() + meta["PMI"].isna().sum()))
    if c not in new:
        r["masked_v212"] = int(pd.read_csv(f"{OLD_ANN}/{c}/qc/{c}_mask.tsv", sep="\t", dtype=str)["value"].eq("true").sum())
    res["cohorts"][c] = r
res["failures"] = fail
os.makedirs(f"{OUT}/checks", exist_ok=True)
json.dump(res, open(f"{OUT}/checks/preflight.json", "w"), indent=1)
print(json.dumps(res, indent=1))
sys.exit(1 if fail else 0)
