#!/usr/bin/env python
"""
Compare our recomputed DESeq2 DE results against the authors' published DEGs
(Emani et al.) by Spearman correlation of log2 fold changes and p-values, per
contrast and cell type. No significance threshold is applied.

Compares the author_submitted_true arm (our DESeq2 run on author labels) so the
only difference is pipeline, not annotation scheme.
"""
import argparse
import json
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.lines as mlines

from figure_style import (AX, CLASS_COLORS, EDGE, LET, MM, TXT, cell_class, check_layout, class_sort_key,
                          contrast_display, ct_display, load_null, pooled_label, null_density_rows, null_legend,
                          null_legend_handles)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "config"))
from repo_paths import WORKSPACE  # noqa: E402  (config/paths.env)

# panel B of the signed Wald figure (sc-manuscript Figure S7): the three arms of de_permutation_null
NULL_ARMS = [("author_labels", "Author\nlabels"), ("pipeline_subclass", "Pipeline\nsubclass"),
             ("pipeline_class", "Pipeline\nclass")]

# author DEG CSV contrast -> our results contrast dir. Aging-schizophrenia is
# intentionally omitted (no interaction term in our design).
CONTRAST_MAP = {
    "ASD": "Disorder_ASD_vs_Control",
    "Bipolar": "Disorder_Bipolar.Disorder_vs_Control",
    "Schizophrenia": "Disorder_Schizophrenia_vs_Control",
    "Aging": "Age_death",
}


CONTRAST_ORDER = ["Schizophrenia", "Bipolar", "ASD", "Aging"]


def figure4_order(tsv):
    """Author cell type order of sc-manuscript Figure 4A (fig_de_agreement.py): mean cohort F1 of the
    author types sharing a pipeline label (descending), then pipeline label, then cohort F1 (descending).
    Cohort F1 is the f1 column (per-sample F1 over the DE donors, celltype_f1_cells.tsv)."""
    t = pd.read_csv(tsv, sep="\t")
    lab_f1 = t.groupby("pipeline_label")["f1"].mean()
    t["lab_f1"] = t["pipeline_label"].map(lab_f1).fillna(-1)
    t = t.sort_values(["lab_f1", "pipeline_label", "f1"], ascending=[False, True, False])
    return [re.sub(r"[^a-z0-9]", "", c.lower()) for c in t["ct_author"]]


def load_f1(subclass_tsv, class_tsv):
    """Annotation F1 of the pipeline labels per author type (de_donors rule, DE_AGREEMENT_DECISIONS.md:
    plain mean of per-sample F1 over the donors in the DE). Returns {level: {key: f1}} with
    key = lower-case alphanumeric author type."""
    out = {}
    for level, path in [("Subclass", subclass_tsv), ("Class", class_tsv)]:
        t = pd.read_csv(path, sep="\t")
        t = t[t["scheme"] == "author"]
        out[level] = {re.sub(r"[^a-z0-9]", "", c.lower()): v for c, v in zip(t["celltype"], t["f1"])}
    return out


def ckey(c):
    return re.sub(r"[^a-z0-9]", "", str(c).lower())


def fmt_p(p):
    return "<0.001" if p < 0.001 else f"{p:.2g}"


def load_agreement(d):
    """agreement_vs_f1_cells.py output: per-type mean rho per arm and the plain/partial rho table."""
    return (pd.read_csv(os.path.join(d, "per_type.tsv"), sep="\t"),
            pd.read_csv(os.path.join(d, "rho_ci.tsv"), sep="\t"))


def panel_rho_groups(ba, groups):
    """Grouped dot plot in the style of sc-manuscript Figure 4B (fig_de_agreement._panel_b_groups):
    a bold heading per variable, one row per arm, plain (filled) and partial (open, controlling for
    the other variable) Spearman rho with 95% CI, p plain -> partial on the right."""
    rows, ys, heads, y = [], [], [], 0
    for head, items in groups[::-1]:          # bottom-up
        for name, r in items[::-1]:
            rows.append((name, r)); ys.append(y); y += 1
        heads.append((head, y - 0.25)); y += 0.7
    off = 0.15
    tr = mpl.transforms.blended_transform_factory(ba.transAxes, ba.transData)
    for (name, r), yy in zip(rows, ys):
        for kind, dy, mfc in (("plain", off, "0.2"), ("partial", -off, "white")):
            ba.plot([r[f"{kind}_ci_low"], r[f"{kind}_ci_high"]], [yy + dy] * 2, color="0.2", lw=1.2, zorder=2,
                    solid_capstyle="butt")
            ba.plot([r[f"{kind}_rho"]], [yy + dy], marker="o", ms=7, mfc=mfc, mec="0.2", mew=1.4, ls="", zorder=4)
        ba.text(1.032, yy, f"{fmt_p(r['plain_p'])} → {fmt_p(r['partial_p'])}", transform=tr,
                ha="left", va="center", fontsize=TXT)
    for head, yy in heads:
        ba.text(-0.02, yy, head, transform=tr, ha="right", va="bottom", fontsize=TXT, fontweight="bold")
    ba.text(1.032, max(ys) + 0.45, "p", transform=tr, ha="left", va="bottom", fontsize=TXT)
    ba.axvline(0, color="0.5", lw=0.8, ls="--", zorder=1)
    ba.set_xlim(-1, 1); ba.set_xticks([-1, -0.5, 0, 0.5, 1])
    ba.set_ylim(-0.55, y - 0.2)
    ba.set_yticks(ys); ba.set_yticklabels([n for n, _ in rows])
    ba.tick_params(axis="y", length=0)
    ba.spines["left"].set_visible(False)
    ba.spines["right"].set_visible(False); ba.spines["top"].set_visible(False)
    ba.set_xlabel("Spearman ρ with mean agreement")
    ba.legend(handles=[mlines.Line2D([], [], ls="", marker="o", ms=7, mfc="0.2", mec="0.2", label="Plain"),
                       mlines.Line2D([], [], ls="", marker="o", ms=7, mfc="white", mec="0.2", mew=1.4,
                                     label="Partial, controlling for the other variable"),
                       mlines.Line2D([], [], color="0.2", lw=1.2, label="95% CI")],
              loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, borderaxespad=0.2, handlelength=1.4,
              columnspacing=0.9, handletextpad=0.4, frameon=False)


def plot_heatmap(pv, out_png, vmin=-1, order=None, null_rows=None, f1=None, agree=None):
    """Manuscript style at final size (183 mm, as Figure 4): contrasts as rows, author cell
    types as columns sorted by cell class (hierarchy order) then subclass, cell class bar on top, grey for untested pairs,
    horizontal colour bar and class legend below. With null_rows (load_null output), adds panel B
    below: per-pair rho of matched vs mismatched cell types for each arm, with the permutation null
    of the matched mean. With f1 (load_f1 output), adds subclass and class F1 bars above the cell
    class bar (YlOrRd scale of Figure 4A). With agree (load_agreement output), adds a strip below the
    heatmap with the mean rho over contrasts per type for the author-label and pipeline subclass arms,
    and panel C (rho of mean agreement with F1 and cells per donor, per arm). Blocks export if the
    layout QA fails."""
    pv = pv.loc[[c for c in CONTRAST_ORDER if c in pv.index] + [c for c in pv.index if c not in CONTRAST_ORDER]]
    if order:  # Figure 4A order, so the two heatmaps can be read column by column
        k = lambda c: re.sub(r"[^a-z0-9]", "", c.lower())
        cols = sorted(pv.columns, key=lambda c: order.index(k(c)) if k(c) in order else len(order))
    else:
        cols = sorted(pv.columns, key=class_sort_key)
    pv = pv[cols]
    nrow, ncol = pv.shape
    W = 183 * MM
    left, right = (1.45 if agree else 1.0 if f1 else 0.75), 0.1   # wider margin for the row labels
    hm_w = W - left - right
    cell_h, bar_h, gap = 0.24, 0.17, 0.05
    br_h = 0.30                            # brackets over pooled author types, as Figure 4A
    y_c, c_h = 0.62, (2.4 if agree else 0)   # panel C (only with agree)
    y_nb, nb_h = (y_c + c_h + 1.4 if agree else 0.62), 2.3   # panel B (only with null_rows)
    y_key, key_h = (y_nb + nb_h + 0.75 if null_rows else 0.08), 1.25
    st_n = 2 if agree else 0               # mean-rho strip below the heatmap: author labels, pipeline subclass
    y_st, st_gap = y_key + key_h + 1.25, 0.32   # room for rotated tick labels and axis title
    y_hm = y_st + (st_n * cell_h + st_gap if st_n else 0)
    hm_h = nrow * cell_h
    f1_levels = list(f1) if f1 else []
    nbar = 1 + len(f1_levels)
    H = y_hm + hm_h + nbar * (gap + bar_h) + gap + br_h + (0.35 if null_rows else 0.1)
    fig = plt.figure(figsize=(W, H))
    fx, fy = (lambda v: v / W), (lambda v: v / H)
    cmap = plt.cm.RdYlBu_r.copy()
    cmap.set_bad("#D8D8D8")
    ax = fig.add_axes([fx(left), fy(y_hm), fx(hm_w), fy(hm_h)])
    mesh = ax.pcolormesh(np.ma.masked_invalid(pv.values.astype(float)), cmap=cmap, vmin=vmin, vmax=1,
                         edgecolors="white", linewidth=0.5)
    ax.set_xlim(0, ncol); ax.set_ylim(nrow, 0)
    ax.set_xticks(np.arange(ncol) + 0.5)
    ax.set_xticklabels([ct_display(c) for c in cols], rotation=90, ha="right", va="center",
                       rotation_mode="anchor")
    ax.set_yticks(np.arange(nrow) + 0.5); ax.set_yticklabels([contrast_display(c) for c in pv.index])
    ax.tick_params(length=0, pad=3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_ylabel("Contrast")
    xa = ax
    if st_n:
        per_type = agree[0]
        sa = fig.add_axes([fx(left), fy(y_st), fx(hm_w), fy(st_n * cell_h)])
        sv = []
        for arm in ("limma_voom_author_labels", f"limma_voom_pipeline_{os.environ.get('PSY_PIPE_TAG', 'v2.1.2')}_subclass"):
            m = per_type[per_type["arm"] == arm]
            d = dict(zip(m["author_cell_type"].map(ckey), m["mean_rho"]))
            sv.append([d.get(ckey(c), np.nan) for c in cols])
        sa.pcolormesh(np.ma.masked_invalid(np.array(sv, float)), cmap=cmap, vmin=vmin, vmax=1,
                      edgecolors="white", linewidth=0.5)
        sa.set_xlim(0, ncol); sa.set_ylim(st_n, 0)
        sa.set_yticks(np.arange(st_n) + 0.5); sa.set_yticklabels(["Author labels", "Pipeline subclass"])
        fig.text(fx(0.05), fy(y_st + st_n * cell_h + 0.03), "Mean over contrasts", ha="left", va="bottom",
                 fontsize=TXT, fontweight="bold")
        for sp in sa.spines.values():
            sp.set_visible(False)
        ax.set_xticks([])
        xa = sa
        sa.set_xticks(np.arange(ncol) + 0.5)
        sa.set_xticklabels([ct_display(c) for c in cols], rotation=90, ha="right", va="center",
                           rotation_mode="anchor")
        sa.tick_params(length=0, pad=3)
    xa.set_xlabel("Author cell type", labelpad=4)
    b = fig.add_axes([fx(left), fy(y_hm + hm_h + gap), fx(hm_w), fy(bar_h)])
    b.imshow(np.array([[mpl.colors.to_rgba(CLASS_COLORS[cell_class(c)]) for c in cols]]), aspect="auto",
             extent=(0, ncol, 0, 1), interpolation="nearest")
    for i in range(1, ncol):
        b.axvline(i, color=EDGE, lw=0.5)
    b.add_patch(mpatches.Rectangle((0, 0), ncol, 1, fill=False, edgecolor=EDGE, lw=0.5, clip_on=False))
    b.set_xticks([]); b.set_yticks([0.5]); b.set_yticklabels(["Cell class"])
    b.tick_params(length=0, pad=3)
    for sp in b.spines.values():
        sp.set_visible(False)
    # annotation F1 bars (code and colour scale of the Figure 4A F1 bars, fig_de_agreement.py)
    if f1:
        k_ = lambda c: re.sub(r"[^a-z0-9]", "", c.lower())
        vals = [v for d in f1.values() for v in d.values()]
        f1_lo = min(0.3, np.floor(np.nanmin(vals) * 10) / 10)
        f1_cmap, f1_norm = plt.cm.YlOrRd, mpl.colors.Normalize(f1_lo, 1.0)
        for n, lev in enumerate(f1_levels, start=1):
            fb = fig.add_axes([fx(left), fy(y_hm + hm_h + n * (gap + bar_h)), fx(hm_w), fy(bar_h)])
            v = [f1[lev].get(k_(c), np.nan) for c in cols]
            fb.imshow(np.array([[f1_cmap(f1_norm(x)) if not np.isnan(x) else (0.85, 0.85, 0.85, 1) for x in v]]),
                      aspect="auto", extent=(0, ncol, 0, 1), interpolation="nearest")
            for i in range(1, ncol):
                fb.axvline(i, color="white", lw=0.5)
            fb.set_xticks([]); fb.set_yticks([0.5]); fb.set_yticklabels([f"{lev} F1"])
            fb.tick_params(length=0, pad=3)
            for sp in fb.spines.values():
                sp.set_visible(False)
    # brackets over author types pooled into one pipeline label (code and style of Figure 4A)
    bax = fig.add_axes([fx(left), fy(y_hm + hm_h + nbar * (gap + bar_h) + gap), fx(hm_w), fy(br_h)])
    bax.set_xlim(0, ncol); bax.set_ylim(0, 1); bax.axis("off")
    pool = [pooled_label(c) for c in cols]
    i = 0
    while i < ncol:
        j = i
        while j + 1 < ncol and pool[i] is not None and pool[j + 1] == pool[i]:
            j += 1
        if j > i:
            bax.plot([i + 0.15, i + 0.15, j + 0.85, j + 0.85], [0.05, 0.25, 0.25, 0.05], color="0.25", lw=0.8)
            bax.text((i + j + 1) / 2, 0.32, pool[i], ha="center", va="bottom")
        i = j + 1
    lax = fig.add_axes([fx(0.05), fy(y_key), fx(5.2), fy(key_h)])
    lax.axis("off")
    present = [k for k in CLASS_COLORS if any(cell_class(c) == k for c in cols)]
    lax.legend(handles=[mpatches.Patch(facecolor=CLASS_COLORS[k], edgecolor=EDGE, lw=0.5, label=k) for k in present]
               + [mpatches.Patch(facecolor="#D8D8D8", edgecolor=EDGE, lw=0.5, label="Not tested")],
               title="Cell class", title_fontsize=TXT, alignment="left",
               loc="center left", ncol=4, borderaxespad=0, handlelength=1.0, handleheight=0.9,
               columnspacing=0.9, labelspacing=0.4, handletextpad=0.4)
    scales = [(mesh, "Spearman ρ", [vmin, 0, 1] if vmin < 0 else [vmin, 1])]
    if f1:
        scales.append((mpl.cm.ScalarMappable(f1_norm, f1_cmap), "Annotation F1", [f1_lo, 1.0]))
    for n, (sm, lab, ticks) in enumerate(scales):  # stacked in the right column, beside the class legend
        cy0 = y_key + 0.2 + (len(scales) - 1 - n) * 0.62
        cax = fig.add_axes([fx(W - right - 1.6), fy(cy0), fx(1.5), fy(0.1)])
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
        cb.set_label(lab, fontsize=TXT, labelpad=5)
        cax.xaxis.set_label_position("top")
        cb.ax.tick_params(labelsize=TXT, length=2.5, width=0.6)
        cb.set_ticks(ticks)
        cb.outline.set_linewidth(0.6)
    title_axes = [ax] + ([xa] if xa is not ax else [])
    if agree:
        rho = agree[1]
        pick = lambda arm, var: rho[(rho["arm"] == arm) & rho["label"].str.startswith(var)].iloc[0]
        arms = [("limma_voom_author_labels", "Author labels"),
                (f"limma_voom_pipeline_{os.environ.get('PSY_PIPE_TAG', 'v2.1.2')}_subclass", "Pipeline subclass"),
                (f"limma_voom_pipeline_{os.environ.get('PSY_PIPE_TAG', 'v2.1.2')}_class", "Pipeline class")]
        groups = [(head, [(lab, pick(arm, var)) for arm, lab in arms])
                  for head, var in (("F1", "F1"), ("Cells per donor", "Cells per donor"))]
        p_col = 1.3
        ca = fig.add_axes([fx(left), fy(y_c), fx(hm_w - p_col), fy(c_h)])
        panel_rho_groups(ca, groups)
        fig.text(fx(0.03), fy(y_c + c_h + 0.68), "C", fontsize=LET, fontweight="bold", va="top")
        fig.text(fx(0.35), fy(y_c + c_h + 0.66), "Agreement with published DE vs F1 and cells per donor",
                 fontsize=AX, va="top")
        title_axes.append(ca)
    if null_rows:
        nb = fig.add_axes([fx(left), fy(y_nb), fx(hm_w), fy(nb_h)])
        nb.set_xticks(np.arange(-1, 1.01, 0.2))
        nb.set_xlabel("Spearman ρ per cell type and contrast pair")
        lo, hi = null_density_rows(nb, null_rows, [lab for _, lab in NULL_ARMS])
        pe = max(r[3]["empirical_p"] for r in null_rows)
        h = null_legend_handles("Null of matched mean (" + (f"p = {pe:.2g}" if pe >= 0.001 else "p < 0.001")
                                + " for each set of labels)")
        null_legend(nb, h, nb_h)
        fig.text(fx(0.03), fy(H - 0.03), "A", fontsize=LET, fontweight="bold", va="top")
        fig.text(fx(0.03), fy(y_nb + nb_h + 0.67), "B", fontsize=LET, fontweight="bold", va="top")
        title_axes.append(nb)
    qa = check_layout(fig, title_axes)
    json.dump(qa, open(os.path.splitext(out_png)[0] + "_layout_qa.json", "w"), indent=2)
    if qa["failures"]:
        raise RuntimeError("Figure QA failed: " + "; ".join(qa["failures"]))
    fig.savefig(out_png, dpi=600, facecolor="white")
    plt.close(fig)
    return qa


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--author_degs_dir",
                   help="dir with <contrast>_DEGcombined.csv files")
    p.add_argument("--our_results_dir",
                   help="our DESeq2 dir: .../author_submitted_true/subclass/DESeq2/gemma")
    p.add_argument("--outdir", default="results")
    p.add_argument("--vmin", type=float, default=-1,
                   help="Lower end of the heatmap colour scale (0 when no correlation is negative)")
    p.add_argument("--title", default="Author published DE vs our DE (author_submitted_true, subclass)",
                   help="Unused: manuscript-style heatmaps carry no title (kept for old commands)")
    p.add_argument("--min_genes", type=int, default=10,
                   help="skip pairs with fewer shared genes")
    p.add_argument("--order_tsv", default=None,
                   help="celltype_summary.tsv of psychENCODE-reanalysis de_agreement_vs_annotation: "
                        "order columns as in sc-manuscript Figure 4A")
    p.add_argument("--null_dir", default=None,
                   help="benchmark-post-hoc/de_permutation_null: add panel B (matched vs mismatched pairs) "
                        "to the signed Wald heatmap")
    p.add_argument("--f1_tsv", default=f"{WORKSPACE}/psychENCODE-reanalysis/"
                   "results_v2.1.2_limma/de_agreement_vs_annotation/celltype_f1_cells.tsv",
                   help="subclass annotation F1 per author type (celltype_f1_cells.tsv, scheme author)")
    p.add_argument("--class_f1_tsv", default=f"{WORKSPACE}/psychENCODE-reanalysis/"
                   "results_v2.1.2_limma/de_agreement_vs_annotation/celltype_f1_cells_class.tsv",
                   help="class annotation F1 per author type (class_f1_de_donors.py)")
    p.add_argument("--agreement_dir", default=None,
                   help="agreement_vs_f1_cells.py output dir: add the mean-rho strip below the heatmap and "
                        "panel C to the signed Wald figure")
    p.add_argument("--replot", action="store_true",
                   help="redraw the heatmaps from <outdir>/de_comparison_summary.tsv without recomputing")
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
    summary_path = os.path.join(args.outdir, "de_comparison_summary.tsv")
    if args.replot:
        plot_all(pd.read_csv(summary_path, sep="\t"), args)
        return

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
    res.to_csv(summary_path, sep="\t", index=False)
    sys.stderr.write(f"[wrote] {summary_path}  ({len(res)} rows)\n")
    plot_all(res, args)


def plot_all(res, args):
    """Heatmaps (contrast x cell type), one per metric, plus the pivot TSVs."""
    ok = res[res["status"] == "ok"]
    if ok.empty:
        return
    for metric in ["spearman_log2FoldChange", "spearman_signed_wald", "spearman_pvalue"]:
        pivot = ok.pivot(index="author_cell_type", columns="author_contrast", values=metric)
        pivot.to_csv(os.path.join(args.outdir, f"heatmap_{metric}.tsv"), sep="\t")
        png = os.path.join(args.outdir, f"heatmap_{metric}.png")
        order = figure4_order(args.order_tsv) if args.order_tsv else None
        null_rows = None
        if args.null_dir and metric == "spearman_signed_wald":
            null_rows = load_null(args.null_dir, "published", [a for a, _ in NULL_ARMS])
        f1 = load_f1(args.f1_tsv, args.class_f1_tsv) if metric == "spearman_signed_wald" else None
        agree = (load_agreement(args.agreement_dir)
                 if args.agreement_dir and metric == "spearman_signed_wald" else None)
        qa = plot_heatmap(pivot.T, png, args.vmin, order, null_rows, f1, agree)
        sys.stderr.write(f"[wrote] heatmap_{metric}.png  (layout QA: {qa['n_text']} texts, 0 failures)\n")

if __name__ == "__main__":
    main()
