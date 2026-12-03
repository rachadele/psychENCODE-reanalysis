#!/usr/bin/env python3
"""Write results_v2.1.2/manifest/manifest.json: inputs sha256, pipeline tag, params, code commits."""
import datetime, glob, hashlib, json, os, subprocess
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO, WORKSPACE  # noqa: E402  (config/paths.env)
RA = REPO
R = f"{RA}/results_v2.1.2"
P = f"{WORKSPACE}/sc-annotation-pipeline-v212"
git = lambda d, *a: subprocess.run(["git", "-C", d, *a], capture_output=True, text=True).stdout.strip()
def sha(f):
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
def read_sums(f):
    return {l.split()[1]: l.split()[0] for l in open(f)} if os.path.exists(f) else None
before = read_sums(f"{R}/manifest/input_h5ad_sha256_before.txt")
after = read_sums(f"{R}/manifest/input_h5ad_sha256_after.txt")
m = {
    "created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "data_version": "psychENCODE-reanalysis results_v2.1.2 (sc-annotation-pipeline v2.1.2 CTAs, local pseudobulks)",
    "gemma_access": "none: use_gemma=false, upload_gemma=false, GEMMA credentials unset in the run shell",
    "annotation_pipeline": {"path": P, "tag": git(P, "describe", "--tags"), "commit": git(P, "rev-parse", "HEAD"),
                            "params": json.load(open(f"{R}/annotation/run_config/params.v212.local.json")),
                            "resources_config": f"{R}/annotation/run_config/resources.config"},
    "input_h5ad_sha256_before": before, "input_h5ad_sha256_after": after,
    "inputs_unchanged": (before == after) if (before and after) else None,
    "cta_sha256": {f: sha(f) for f in sorted(glob.glob(f"{R}/annotation/*/predicted_celltypes/*_cell_type.tsv"))},
    "mask_sha256": {f: sha(f) for f in sorted(glob.glob(f"{R}/annotation/*/qc/*_mask.tsv"))},
    "reanalysis_repo": {"branch": git(RA, "rev-parse", "--abbrev-ref", "HEAD"), "commit": git(RA, "rev-parse", "HEAD")},
    "author_side": f"{RA}/results/author_submitted_true (unchanged)",
    "gemma_rows_and_metadata": [f"{RA}/results/author_submitted_false/class/experiment_pseudobulks/gemma (Probe/Sequence only)",
                                f"{RA}/gemma/metadata"],
    "scripts": sorted(glob.glob(f"{R}/scripts/*")),
}
json.dump(m, open(f"{R}/manifest/manifest.json", "w"), indent=1)
print("inputs_unchanged:", m["inputs_unchanged"], "n_cta:", len(m["cta_sha256"]), "n_mask:", len(m["mask_sha256"]))
