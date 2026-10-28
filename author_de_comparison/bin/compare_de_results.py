#!/usr/bin/env python
"""
Compare our recomputed DESeq2 DE results against the authors' published DEGs
(Emani et al.) by Spearman correlation of log2 fold changes and p-values, per
contrast and cell type. No significance threshold is applied.

Compares the author_submitted_true arm (our DESeq2 run on author labels) so the
only difference is pipeline, not annotation scheme.
"""
import argparse
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# author DEG CSV contrast -> our results contrast dir. Aging-schizophrenia is
# intentionally omitted (no interaction term in our design).
CONTRAST_MAP = {
    "ASD": "Disorder_ASD_vs_Control",
    "Bipolar": "Disorder_Bipolar.Disorder_vs_Control",
    "Schizophrenia": "Disorder_Schizophrenia_vs_Control",
    "Aging": "Age_death",
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--author_degs_dir", required=True,
                   help="dir with <contrast>_DEGcombined.csv files")
    p.add_argument("--our_results_dir", required=True,
                   help="our DESeq2 dir: .../author_submitted_true/subclass/DESeq2/gemma")
    p.add_argument("--outdir", default="results")
    p.add_argument("--vmin", type=float, default=-1,
                   help="Lower end of the heatmap colour scale (0 when no correlation is negative)")
    p.add_argument("--title", default="Author published DE vs our DE (author_submitted_true, subclass)",
                   help="Heatmap title")
    p.add_argument("--min_genes", type=int, default=10,
                   help="skip pairs with fewer shared genes")
    return p.parse_args()


def norm_ct(s):
    """Normalize cell-type names so author dots and our underscores match."""
    return re.sub(r"[._]", "", str(s)).lower()


def load_our(path):
    df = pd.read_csv(path, sep="\t")
    df = df[["gene", "log2FoldChange", "pvalue", "lfcSE"]].dropna(subset=["gene"])
    return df.drop_duplicates(subset=["gene"]).set_index("gene")


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # normalized cell type -> actual directory name in our results
    our_ct_index = {
        norm_ct(d): d for d in os.listdir(args.our_results_dir)
        if os.path.isdir(os.path.join(args.our_results_dir, d))
    }

    rows = []
    for author_contrast, our_contrast in CONTRAST_MAP.items():
        csv = os.path.join(args.author_degs_dir, f"{author_contrast}_DEGcombined.csv")
        if not os.path.exists(csv):
            sys.stderr.write(f"[skip] author CSV not found: {csv}\n")
            continue
        adf = pd.read_csv(csv, index_col=0)

        for ct, sub in adf.groupby("cell_type"):
            our_ct = our_ct_index.get(norm_ct(ct))
            status = ""
            if our_ct is None:
                status = "no_matching_celltype"
            else:
                our_path = os.path.join(args.our_results_dir, our_ct, our_contrast,
                                        f"{our_contrast}_{our_ct}_results.tsv")
                if not os.path.exists(our_path):
                    status = "no_our_result"

            if status:
                rows.append(dict(author_contrast=author_contrast, author_cell_type=ct,
                                 our_cell_type=our_ct, n_genes=0, status=status))
                continue

            a = (sub[["gene", "log2FoldChange", "pvalue", "lfcSE"]].dropna(subset=["gene"])
                 .drop_duplicates(subset=["gene"]).set_index("gene")
                 .rename(columns={"log2FoldChange": "lfc_author", "pvalue": "p_author",
                                  "lfcSE": "se_author"}))
            o = load_our(our_path).rename(
                columns={"log2FoldChange": "lfc_our", "pvalue": "p_our", "lfcSE": "se_our"})
            merged = a.join(o, how="inner")

            # Signed Wald statistic, recomputed identically for both pipelines. The author
            # 'stat' column is the squared/unsigned statistic (stat ~ (lfc/lfcSE)^2, rho 0.97)
            # and is NOT comparable to our signed Wald z, so we derive it from lfc/lfcSE.
            merged["wald_author"] = (merged["lfc_author"] / merged["se_author"]).replace(
                [np.inf, -np.inf], np.nan)
            merged["wald_our"] = (merged["lfc_our"] / merged["se_our"]).replace(
                [np.inf, -np.inf], np.nan)

            def rho(col_a, col_b):
                pair = merged[[col_a, col_b]].dropna()
                if len(pair) < args.min_genes:
                    return np.nan, 0
                return spearmanr(pair[col_a], pair[col_b])[0], len(pair)

            rho_lfc, n_lfc = rho("lfc_author", "lfc_our")
            rho_p, n_pval = rho("p_author", "p_our")
            rho_wald, n_wald = rho("wald_author", "wald_our")

            rows.append(dict(
                author_contrast=author_contrast, author_cell_type=ct, our_cell_type=our_ct,
                n_genes=int(len(merged)), n_genes_lfc=n_lfc, n_genes_pval=n_pval,
                n_genes_wald=n_wald, spearman_log2FoldChange=rho_lfc, spearman_pvalue=rho_p,
                spearman_signed_wald=rho_wald,
                status="ok" if len(merged) >= args.min_genes else "too_few_genes"))

    res = pd.DataFrame(rows).sort_values(["author_contrast", "author_cell_type"])
    summary_path = os.path.join(args.outdir, "de_comparison_summary.tsv")
    res.to_csv(summary_path, sep="\t", index=False)
    sys.stderr.write(f"[wrote] {summary_path}  ({len(res)} rows)\n")

    # heatmaps: cell type x contrast, one per metric
    ok = res[res["status"] == "ok"]
    for metric, label in [("spearman_log2FoldChange", "Spearman rho (log2FC)"),
                          ("spearman_signed_wald", "Spearman rho (signed Wald = lfc/lfcSE)"),
                          ("spearman_pvalue", "Spearman rho (p-value)")]:
        if ok.empty:
            continue
        pivot = ok.pivot(index="author_cell_type", columns="author_contrast", values=metric)
        pivot.to_csv(os.path.join(args.outdir, f"heatmap_{metric}.tsv"), sep="\t")
        fig, ax = plt.subplots(figsize=(max(6, pivot.shape[1] * 1.3),
                                        max(6, pivot.shape[0] * 0.45)))
        sns.heatmap(pivot, cmap="RdYlBu_r", vmin=args.vmin, vmax=1,
                    center=0 if args.vmin < 0 else None,
                    annot=True, fmt=".2f", linewidths=0.5, linecolor="white",
                    cbar_kws={"label": label}, ax=ax)
        ax.set_xlabel("Contrast")
        ax.set_ylabel("Cell type")
        ax.set_title(args.title)
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, f"heatmap_{metric}.png"), dpi=150)
        plt.close(fig)
        sys.stderr.write(f"[wrote] heatmap_{metric}.png\n")


if __name__ == "__main__":
    main()
