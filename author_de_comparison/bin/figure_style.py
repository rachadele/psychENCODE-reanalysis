"""Manuscript figure style shared with psychENCODE-reanalysis/bin/fig_de_agreement.py (sc-manuscript
Figure 4): final print size, text >= 10 pt, axis titles >= 12 pt, Okabe-Ito cell class palette,
and a rendered layout check (text sizes, page bounds, overlapping text)."""
import re

import matplotlib as mpl

TXT, AX, LET = 10, 12, 14
MM = 1 / 25.4
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": TXT, "axes.labelsize": AX, "xtick.labelsize": TXT, "ytick.labelsize": TXT,
    "legend.fontsize": TXT, "axes.linewidth": 0.8, "axes.spines.right": False,
    "axes.spines.top": False, "legend.frameon": False,
})

CLASS_COLORS = {"Excitatory": "#0072B2", "Inhibitory": "#E69F00", "Glia": "#009E73",
                "Immune": "#CC79A7", "Vascular": "#7F7F7F"}
_CLASS_OF = {"opc": "Glia", "astro": "Glia", "oligo": "Glia", "micro": "Immune", "immune": "Immune",
             "endo": "Vascular", "pc": "Vascular", "smc": "Vascular", "vlmc": "Vascular"}
_DISPLAY = {"astro": "Astrocyte", "oligo": "Oligodendrocyte", "micro": "Microglia",
            "endo": "Endothelial", "pc": "Pericyte", "vip": "VIP", "pvalb": "PVALB", "sst": "SST",
            "sstchodl": "SST Chodl", "lamp5": "LAMP5", "lamp5lhx6": "LAMP5 LHX6", "sncg": "SNCG",
            "pax6": "PAX6"}
_CONTRAST = {"Schizophrenia": "SCZ", "Bipolar": "BD", "ASD": "ASD", "Aging": "Age"}


def _key(ct):
    return re.sub(r"[^a-z0-9]", "", str(ct).lower())


def cell_class(ct):
    k = _key(ct)
    if k in _CLASS_OF:
        return _CLASS_OF[k]
    return "Excitatory" if k.startswith("l") and not k.startswith("lamp") else "Inhibitory"


def ct_display(ct):
    """L2.3.IT -> L2/3 IT, Lamp5.Lhx6 -> LAMP5 LHX6, Astro -> Astrocyte."""
    if _key(ct) in _DISPLAY:
        return _DISPLAY[_key(ct)]
    return re.sub(r"(\d)\.(\d)", r"\1/\2", str(ct)).replace(".", " ").replace("_", " ")


def contrast_display(c):
    return _CONTRAST.get(c, c)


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
