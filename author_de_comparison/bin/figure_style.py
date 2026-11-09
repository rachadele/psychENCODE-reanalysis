"""Manuscript figure style shared with psychENCODE-reanalysis/bin/fig_de_agreement.py (sc-manuscript
Figure 4): final print size, text >= 10 pt, axis titles >= 12 pt, cell class colours from the shared manuscript palette (human class level),
and a rendered layout check (text sizes, page bounds, overlapping text)."""
import json
import os
import re

import matplotlib as mpl
import matplotlib.patches as mpatches
import numpy as np

TXT, AX, LET = 10, 12, 14
MM = 1 / 25.4
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": TXT, "axes.labelsize": AX, "xtick.labelsize": TXT, "ytick.labelsize": TXT,
    "legend.fontsize": TXT, "axes.linewidth": 0.8, "axes.spines.right": False,
    "axes.spines.top": False, "legend.frameon": False,
})

# Cell class = class level of the human hierarchy (annotation-benchmark/meta/census_map_human.tsv),
# read from the author -> pipeline class map of psychENCODE-reanalysis; same order as Figure 4
# (fig_de_agreement.py): excitatory, inhibitory (CGE then MGE), glia, immune, vascular. Colours come
# from the shared sc-manuscript palette (one TSV for every figure; MANUSCRIPT_PALETTE overrides the
# path), checked for colour-vision deficiencies by benchmark-post-hoc/palette_cvd_check.py.
PALETTE_TSV = os.environ.get("MANUSCRIPT_PALETTE",
                             "/space/grp/rschwartz/rschwartz/benchmark-post-hoc/manuscript_palette.tsv")
CLASS_ORDER = ["L2/3-6 IT", "Deep layer non-IT", "LAMP5", "VIP", "SNCG", "PAX6", "PVALB", "SST",
               "Chandelier", "OPC", "Oligodendrocyte", "Astrocyte", "Microglia", "Immune", "Vascular"]


def _class_colors():
    import csv
    pal = {r["label"].lower(): r["hex"] for r in csv.DictReader(open(PALETTE_TSV), delimiter="\t")
           if r["level"] == "class"}
    return {k: pal[k.lower()] for k in CLASS_ORDER}


CLASS_COLORS = _class_colors()
EDGE = "0.35"  # outline so the lightest class shades separate from white
_RA_ASSETS = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/assets"
_CLASS_LABEL = {  # pipeline class label -> class name (as PIPELINE_TO_BENCH["class"] in reanalysis utils)
    "astrocyte": "Astrocyte", "chandelier.pvalb.GABAergic.cortical.interneuron": "Chandelier",
    "brain.vascular.cell": "Vascular", "vascular": "Vascular", "immune": "Immune",
    "microglial.cell": "Microglia", "oligodendrocyte.precursor.cell": "OPC",
    "oligodendrocyte": "Oligodendrocyte", "PAX6.GABAergic.cortical.interneuron": "PAX6",
    "pvalb.GABAergic.cortical.interneuron": "PVALB", "sncg.GABAergic.cortical.interneuron": "SNCG",
    "sst.GABAergic.cortical.interneuron": "SST", "vip.GABAergic.cortical.interneuron": "VIP",
    "VIP.GABAergic.interneuron": "VIP", "deep.layer.non.IT": "Deep layer non-IT",
    "lamp5.GABAergic.cortical.interneuron": "LAMP5",
    "L2.3.6.intratelencephalic.projecting.glutamatergic.neuron": "L2/3-6 IT",
}
_SUBCLASS_LABEL = {  # pipeline subclass label -> short name, for sorting within a class
    "L5.extratelencephalic.projecting.glutamatergic.cortical.neuron": "L5 ET",
    "near.projecting.glutamatergic.cortical.neuron": "L5/6 NP",
    "corticothalamic.projecting.glutamatergic.cortical.neuron": "L6 CT",
    "L6b.glutamatergic.cortical.neuron": "L6b", "endothelial.cell": "Endothelial",
    "pericyte": "Pericyte", "smooth.muscle.cell": "SMC", "vascular.leptomeningeal.cell": "VLMC",
}


def _load(name, rename):
    m = json.load(open(os.path.join(_RA_ASSETS, name)))
    return {_key(a): rename.get(lab, lab) for a, lab in m.items()}


_DISPLAY = {"astro": "Astrocyte", "oligo": "Oligodendrocyte", "micro": "Microglia",
            "endo": "Endothelial", "pc": "Pericyte", "vip": "VIP", "pvalb": "PVALB", "sst": "SST",
            "sstchodl": "SST Chodl", "lamp5": "LAMP5", "lamp5lhx6": "LAMP5 LHX6", "sncg": "SNCG",
            "pax6": "PAX6"}
_CONTRAST = {"Schizophrenia": "SCZ", "Bipolar": "BD", "ASD": "ASD", "Aging": "Age"}


def _key(ct):
    return re.sub(r"[^a-z0-9]", "", str(ct).lower())


_CLASS_OF = _load("author_to_pipeline_map.class.json", _CLASS_LABEL)
_SUBCLASS_OF = _load("author_to_pipeline_map.subclass.json", _SUBCLASS_LABEL)


def cell_class(ct):
    return _CLASS_OF[_key(ct)]


def class_sort_key(ct):
    """Class in hierarchy order, then subclass, then author cell type."""
    k = _key(ct)
    return (list(CLASS_COLORS).index(_CLASS_OF[k]), _SUBCLASS_OF[k], ct_display(ct))


def ct_display(ct):
    """L2.3.IT -> L2/3 IT, Lamp5.Lhx6 -> LAMP5 LHX6, Astro -> Astrocyte."""
    if _key(ct) in _DISPLAY:
        return _DISPLAY[_key(ct)]
    return re.sub(r"(\d)\.(\d)", r"\1/\2", str(ct)).replace(".", " ").replace("_", " ")


def contrast_display(c):
    return _CONTRAST.get(c, c)


# Matched vs mismatched cell type pairs (benchmark-post-hoc/de_permutation_null). One row per arm:
# density of per-pair rho for matched pairs above the baseline, for mismatched pairs (other cell
# types, same contrast) below it, a tick at each per-pair mean and a red bar at the permutation
# null of the matched mean (mean +/- SD). Same drawing as psychENCODE-reanalysis/bin/fig_de_agreement.py (Figure 4E).
MATCH_C, MISMATCH_C, NULL_C = "0.45", "0.78", "#C0392B"


def load_null(null_dir, test, arms):
    """[(arm, matched rho, mismatched rho, summary row)] from pairs.tsv, null_summary.tsv and
    matched_effect_adjusted.tsv, checking that the per-pair means equal the summary."""
    import pandas as pd
    pairs = pd.read_csv(os.path.join(null_dir, "pairs.tsv"), sep="\t")
    summ = pd.read_csv(os.path.join(null_dir, "null_summary.tsv"), sep="\t")
    # matched - mismatched, unadjusted and adjusted for cells per donor (matched_effect_adjusted.py)
    eff = pd.read_csv(os.path.join(null_dir, "matched_effect_adjusted.tsv"), sep="\t")
    out = []
    for arm in arms:
        p = pairs[(pairs["test"] == test) & (pairs["arm"] == arm)]
        s = summ[(summ["test"] == test) & (summ["arm"] == arm) & (summ["null"] == "mismatched_celltype")].iloc[0]
        m, mm = p.loc[p["matched"], "rho"].values, p.loc[~p["matched"], "rho"].values
        assert len(m) == s["n_pairs"] and len(mm) == s["n_mismatched_pairs"]
        assert abs(m.mean() - s["observed_mean"]) < 1e-5 and abs(mm.mean() - s["mismatched_pair_mean"]) < 1e-5
        e = eff[(eff["test"] == test) & (eff["arm"] == arm)].set_index("model")
        s = s.copy()
        for k in ("unadjusted", "adjusted"):
            s[f"{k}_coef"], s[f"{k}_lo"], s[f"{k}_hi"] = e.loc[k, ["coef", "ci_low", "ci_high"]]
        assert abs(s["unadjusted_coef"] - (m.mean() - mm.mean())) < 1e-5
        out.append((arm, m, mm, s))
    return out


def null_density_rows(ax, rows, labels, ax_w_in, half=0.42, col_in=1.95):
    """rows from load_null; labels: y tick label per row (top to bottom); ax_w_in: axes width in
    inches. Sets the x limits, leaving a col_in-inch column on the right for matched - mismatched
    (unadjusted, and adjusted for cells per donor with 95% CI). Returns the x range of the densities."""
    from scipy.stats import gaussian_kde
    lo = min(min(r[1].min(), r[2].min()) for r in rows)
    hi = max(max(r[1].max(), r[2].max()) for r in rows)
    xs = np.linspace(lo - 0.05, min(hi + 0.05, 1.0), 400)  # tails past the data, never past rho = 1
    for i, (_, m, mm, s) in enumerate(rows):
        y0 = -i
        for v, sign, c in ((m, 1, MATCH_C), (mm, -1, MISMATCH_C)):
            d = gaussian_kde(v)(xs)
            d = d / d.max() * half
            ax.fill_between(xs, y0, y0 + sign * d, color=c, lw=0, zorder=2)
            mu = v.mean()
            ax.plot([mu, mu], [y0, y0 + sign * half * 1.05], color="black", lw=1.2, zorder=3)
            ax.text(mu, y0 + sign * half * 1.08, f"{mu:.2f}", ha="center",
                    va="bottom" if sign > 0 else "top", fontsize=TXT, zorder=4)
        nm, ns = s["null_mean"], s["null_sd"]
        ax.add_patch(mpatches.Rectangle((nm - max(ns, 0.006), y0 - half * 0.55), 2 * max(ns, 0.006), half * 1.1,
                                        color=NULL_C, lw=0, zorder=5))
        ax.plot([xs[0], xs[-1]], [y0, y0], color="0.5", lw=0.6, zorder=1)
    ax.set_yticks([-i for i in range(len(rows))])
    ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-(len(rows) - 1) - half * 1.6, half * 1.6)
    x0, x1 = xs[0], xs[-1]
    span = (x1 - x0) / (1 - col_in / ax_w_in)
    ax.set_xlim(x0, x0 + span)
    ax.spines["bottom"].set_bounds(x0, x1)
    ax.set_xticks([v for v in ax.get_xticks() if x0 - 1e-9 <= v <= x1 + 1e-9])
    ax.xaxis.label.set_x((x1 - x0) / 2 / span)   # centre the axis title under the densities
    tx = x1 + 0.1 / ax_w_in * span
    ax.text(tx, half * 1.55, "Matched − mismatched", ha="left", va="top", fontsize=TXT)
    for i, (_, _, _, s) in enumerate(rows):
        ax.text(tx, -i + 0.02, f"{s['unadjusted_coef']:.2f} unadjusted\n"
                f"{s['adjusted_coef']:.2f} [{s['adjusted_lo']:.2f}, {s['adjusted_hi']:.2f}] adj.",
                ha="left", va="center", fontsize=TXT, linespacing=1.25)
    return x0, x1


def null_legend_handles():
    return [mpatches.Patch(color=MATCH_C, label="Matched"),
            mpatches.Patch(color=MISMATCH_C, label="Mismatched"),
            mpatches.Patch(color=NULL_C, label="Null of matched mean")]


def check_layout(fig, title_axes):
    """Every visible text >= 10 pt (axis titles of title_axes >= 12 pt), inside the page, and no
    two text boxes overlapping by more than 5% of the smaller one."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    titles = {id(a.xaxis.label) for a in title_axes} | {id(a.yaxis.label) for a in title_axes}
    skip = set()
    for a in fig.axes:
        for axis, (lo, hi) in ((a.xaxis, a.get_xlim()), (a.yaxis, a.get_ylim())):
            lo, hi = min(lo, hi), max(lo, hi)
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                if not a.axison or not (lo - 1e-9 <= tk.get_loc() <= hi + 1e-9):
                    skip.update({id(tk.label1), id(tk.label2)})
    fails, texts = [], []
    for t in fig.findobj(mpl.text.Text):
        if id(t) in skip or not t.get_visible() or not t.get_text().strip():
            continue
        floor = AX if id(t) in titles else TXT
        if t.get_fontsize() < floor - 1e-6:
            fails.append(f"text {t.get_text()!r} is {t.get_fontsize()} pt (< {floor})")
        bb = t.get_window_extent(r)
        if bb.x0 < fb.x0 - 1 or bb.x1 > fb.x1 + 1 or bb.y0 < fb.y0 - 1 or bb.y1 > fb.y1 + 1:
            fails.append(f"text {t.get_text()!r} extends beyond the page")
        texts.append((t.get_text(), bb))
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a_, b_ = texts[i][1], texts[j][1]
            ov = max(0, min(a_.x1, b_.x1) - max(a_.x0, b_.x0)) * max(0, min(a_.y1, b_.y1) - max(a_.y0, b_.y0))
            if ov > 0.05 * min(a_.width * a_.height, b_.width * b_.height):
                fails.append(f"text {texts[i][0]!r} overlaps {texts[j][0]!r}")
    return {"n_text": len(texts), "width_mm": round(fig.get_size_inches()[0] * 25.4, 1),
            "height_mm": round(fig.get_size_inches()[1] * 25.4, 1), "failures": fails}
