#!/usr/bin/env python3
"""Join per contrast x author cell type Spearman rho across arms, add the pipeline label each
author type maps to, and report best and median over author types that share one pipeline label."""
import json, os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO, WORKSPACE  # noqa: E402  (config/paths.env)
T = REPO
RA = f"{WORKSPACE}/psychENCODE-reanalysis"
O = f"{T}/results_v2.1.2"
norm = lambda s: str(s).replace(".", "").replace("_", "").lower()
arms = {  # arm -> (summary file, author->pipeline map or None)
    "author_labels_2.0.0_subclass": (f"{T}/results/de_comparison_summary.tsv", None),
    "pipeline_v2.0.0_subclass": (f"{O}/pipeline_v2.0.0_subclass/de_comparison_summary.tsv", f"{RA}/params.subclass.json"),
    "pipeline_v2.0.0_class": (f"{O}/pipeline_v2.0.0_class/de_comparison_summary.tsv", f"{RA}/params.class.json"),
    "pipeline_v2.1.2_subclass": (f"{O}/pipeline_v2.1.2_subclass/de_comparison_summary.tsv", f"{RA}/assets/author_to_pipeline_map.subclass.json"),
    "pipeline_v2.1.2_class": (f"{O}/pipeline_v2.1.2_class/de_comparison_summary.tsv", f"{RA}/assets/author_to_pipeline_map.class.json"),
}
metrics = ["spearman_log2FoldChange", "spearman_signed_wald", "spearman_pvalue"]
long = []
for arm, (path, mp) in arms.items():
    if not os.path.exists(path):
        continue
    df = pd.read_csv(path, sep="\t")
    df = df[df["status"] == "ok"].copy()
    df["arm"] = arm
    if mp:
        m = json.load(open(mp)); m = m.get("gemma_to_gemma_map", m)
        nm = {norm(k): v for k, v in m.items()}
        df["pipeline_label"] = df["author_cell_type"].map(lambda x: nm.get(norm(x)))
    else:
        df["pipeline_label"] = df["author_cell_type"]  # author-label arm: own label
    long.append(df[["arm", "author_contrast", "author_cell_type", "pipeline_label", "n_genes"] + metrics])
long = pd.concat(long)
long.to_csv(f"{O}/rho_by_arm_long.tsv", sep="\t", index=False)
wide = long.pivot_table(index=["author_contrast", "author_cell_type"], columns="arm",
                        values=["spearman_log2FoldChange", "spearman_signed_wald"])
wide.columns = [f"{m}__{a}" for m, a in wide.columns]
wide.reset_index().to_csv(f"{O}/rho_by_arm_wide.tsv", sep="\t", index=False)
# best and median over author types sharing a pipeline label (pipeline arms only)
g = (long[long["arm"].str.startswith("pipeline")]
     .groupby(["arm", "author_contrast", "pipeline_label"])
     .agg(n_author_types=("author_cell_type", "nunique"),
          author_types=("author_cell_type", lambda s: ",".join(sorted(s))),
          best_rho_lfc=("spearman_log2FoldChange", "max"),
          median_rho_lfc=("spearman_log2FoldChange", "median"),
          best_rho_wald=("spearman_signed_wald", "max"),
          median_rho_wald=("spearman_signed_wald", "median")).reset_index())
g.to_csv(f"{O}/rho_by_pipeline_label_best_median.tsv", sep="\t", index=False)
med = long.groupby("arm")[metrics].median().round(3)
med["n_pairs"] = long.groupby("arm").size()
med.to_csv(f"{O}/median_rho_by_arm.tsv", sep="\t")
print(med.to_string())
