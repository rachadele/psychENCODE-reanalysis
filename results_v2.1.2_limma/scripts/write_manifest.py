#!/usr/bin/env python3
"""manifest/manifest.json for results_v2.1.2_limma: inputs (sha256), code commit, params, checks, summaries."""
import datetime, glob, hashlib, json, subprocess
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO, WORKSPACE  # noqa: E402  (config/paths.env)
R = f"{REPO}/results_v2.1.2_limma"
O = f"{WORKSPACE}/psychENCODE-author-de-comparison/results_v2.1.2_limma"
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
prev = json.load(open(f"{REPO}/results_v2.1.2/manifest/manifest.json"))
git = lambda *a: subprocess.check_output(["git", "-C", REPO, *a], text=True).strip()
m = {
 "created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
 "data_version": "psychENCODE-reanalysis results_v2.1.2_limma (v2.1.2 CTAs and author labels, QC-masked local pseudobulks; DESeq2 and limma-voom)",
 "gemma_access": "none (local h5ad, CTA and mask files; no Gemma reads or writes)",
 "reanalysis_repo": {"branch": git("rev-parse", "--abbrev-ref", "HEAD"), "commit": git("rev-parse", "HEAD")},
 "annotation_pipeline": prev["annotation_pipeline"],
 "input_h5ad_sha256": prev["input_h5ad_sha256_after"], "cta_sha256": prev["cta_sha256"], "mask_sha256": prev["mask_sha256"],
 "author_labels": "parsed from h5ad cell_id (<label>[.<n>]_<sample_name>); reproduces the Gemma author-submitted pseudobulks exactly (checks/author_labels_vs_gemma.tsv)",
 "label_maps": {L: {"path": f"{REPO}/assets/author_to_pipeline_map.{L}.json", "sha256": sha(f"{REPO}/assets/author_to_pipeline_map.{L}.json")} for L in ["class", "subclass"]},
 "de": {"design": "~ Disorder + Age_death + PMI + Biological_Sex + X1000G_ancestry",
        "limma_voom": {"min_cells_per_sample": 0, "min_cells_per_gene": 3, "min_variance": 0.01, "eBayes": "trend=FALSE, robust=FALSE"},
        "DESeq2_pipeline_labels": "linked from results_v2.1.2/qc_masked (input matrices identical, checks/summary.json)"},
 "checks": json.load(open(f"{R}/checks/summary.json")),
 "cell_counts_sha256": {f: sha(f) for f in sorted(glob.glob(f"{R}/pseudobulks/*/ct_pseudobulks/cell_counts.tsv"))},
 "outputs": {"label_arms_summary": f"{R}/comparison/label_arms_summary.tsv",
             "label_arms_per_celltype": f"{R}/comparison/label_arms_per_celltype.tsv",
             "author_deg_summary": f"{O}/summary_by_arm.tsv"},
 "output_sha256": {f: sha(f) for f in [f"{R}/comparison/label_arms_summary.tsv", f"{R}/comparison/label_arms_per_celltype.tsv", f"{O}/summary_by_arm.tsv"]},
 "scripts": sorted(glob.glob(f"{R}/scripts/*")),
 "tmux_sessions": ["psylimma_build", "psylimma_checks", "psylimma_de_limma_voom", "psylimma_de_deseq2", "psylimma_compare"],
}
json.dump(m, open(f"{R}/manifest/manifest.json", "w"), indent=1)
print("wrote manifest")
