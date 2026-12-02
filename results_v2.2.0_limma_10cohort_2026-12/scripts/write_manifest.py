#!/usr/bin/env python3
"""<R>/manifest/manifest.json for one cohort set of the v2.2.0 run: code commits, annotation commit,
sha256 of the h5ads (from the v2.1.2 manifest and 01_download_annotate.sh), CTAs, masks, metadata and
cell counts, and the DE design. Usage: write_manifest.py <R>"""
import datetime, glob, hashlib, json, os, subprocess, sys
R = sys.argv[1]
OUT, REPO, P220 = os.environ["OUT"], os.environ["REPO"], os.environ["P220"]
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
git = lambda d, *a: subprocess.check_output(["git", "-C", d, *a], text=True).strip()
rows = [l.rstrip("\n").split("\t") for l in open(f"{R}/cohort_paths.tsv") if l.strip()]
prev = json.load(open(f"{REPO}/results_v2.1.2/manifest/manifest.json"))
h5sha = dict(prev.get("input_h5ad_sha256_after", {}))
logf = f"{OUT}/logs/input_h5ad_sha256_after.txt"
if os.path.exists(logf):
    for l in open(logf):
        s, p = l.split(); h5sha[p] = s
files = []
for s, h5, ann in rows:
    files += sorted(glob.glob(f"{ann}/predicted_celltypes/*.tsv")) + [f"{ann}/qc/{s}_mask.tsv"]
files += sorted(glob.glob(f"{os.environ['META']}/*_sample_meta.tsv"))
files += sorted(glob.glob(f"{R}/pseudobulks/*/ct_pseudobulks/cell_counts.tsv"))
files += sorted(glob.glob(f"{R}/merged/pseudobulks/*/ct_pseudobulks/cell_counts.tsv"))
m = {"created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
     "data_version": os.environ.get("PSY_DATA_VERSION"),
     "cohorts": [r[0] for r in rows],
     "reanalysis_repo": {"branch": git(REPO, "rev-parse", "--abbrev-ref", "HEAD"), "commit": git(REPO, "rev-parse", "HEAD")},
     "annotation_pipeline": {"path": P220, "commit": git(P220, "rev-parse", "HEAD"),
                             "eight_cohorts": os.environ["ANN8"] + " (re-keyed to h5ad rows by 02a_remap_ann8.py)",
                             "libd_isohub": os.environ["ANN2"]},
     "input_h5ad_sha256": {h5: h5sha.get(h5) for _, h5, _ in rows},
     "de": {"design": "~ Disorder + Age_death + PMI + Biological_Sex + X1000G_ancestry",
            "model": "one fit per cell type over all cohorts, no cohort term; PMI median-imputed"},
     "inputs_sha256": {f: sha(f) for f in files if os.path.exists(f)}}
os.makedirs(f"{R}/manifest", exist_ok=True)
json.dump(m, open(f"{R}/manifest/manifest.json", "w"), indent=1)
print("wrote", f"{R}/manifest/manifest.json")
