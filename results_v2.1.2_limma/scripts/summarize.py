#!/usr/bin/env python3
"""Mean and median Spearman rho per run (method x level) for both comparisons, per-cell-type
tables, and limma minus DESeq2 deltas. Label-arm summaries exclude Intercept, PMI and ancestry
contrasts, as average_corr.py does for results_v2.1.2/comparison."""
import glob, json, os
import pandas as pd
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO, WORKSPACE  # noqa: E402  (config/paths.env)
R = f"{REPO}/results_v2.1.2_limma"
O = f"{WORKSPACE}/psychENCODE-author-de-comparison/results_v2.1.2_limma"
out = {}
la = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{R}/comparison/label_arms_*.tsv"))])
la = la[(la.status == "ok") & ~la.contrast.str.match(r"Intercept|PMI|X1000G_ancestry")]
la["method"] = la.run.str.rsplit("_", n=1).str[0]; la["level"] = la.run.str.rsplit("_", n=1).str[1]
mets = ["spearman_log2FoldChange", "spearman_stat", "spearman_pvalue"]
s1 = la.groupby(["level", "method"])[mets].agg(["mean", "median"]).round(3)
s1["n_pairs"] = la.groupby(["level", "method"]).size()
s1.to_csv(f"{R}/comparison/label_arms_summary.tsv", sep="\t")
pc = la.groupby(["level", "method", "ct_author", "ct_sc_pipeline"])[mets].mean().unstack("method")
pc.columns = [f"{m}__{meth}" for m, meth in pc.columns]
for m in mets:
    pc[f"{m}__limma_minus_deseq2"] = pc[f"{m}__limma_voom"] - pc[f"{m}__DESeq2"]
pc.round(3).to_csv(f"{R}/comparison/label_arms_per_celltype.tsv", sep="\t")
print(s1.to_string()); out["label_arms"] = s1

rows = []
for f in sorted(glob.glob(f"{O}/*/de_comparison_summary.tsv")):
    d = pd.read_csv(f, sep="\t"); d = d[d.status == "ok"]; d["arm"] = os.path.basename(os.path.dirname(f)); rows.append(d)
ad = pd.concat(rows)
ad["method"] = ad.arm.str.split("_").str[0].replace({"limma": "limma_voom"})
mets2 = ["spearman_log2FoldChange", "spearman_signed_wald", "spearman_pvalue"]
s2 = ad.groupby("arm")[mets2].agg(["mean", "median"]).round(3); s2["n_pairs"] = ad.groupby("arm").size()
s2.to_csv(f"{O}/summary_by_arm.tsv", sep="\t")
ad.to_csv(f"{O}/rho_by_arm_long.tsv", sep="\t", index=False)
print(s2.to_string())
