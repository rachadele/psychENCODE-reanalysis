#!/usr/bin/env python3
"""Side-by-side PNGs for Rachel: the manuscript figure from the v2.1.2 run (left) and the same figure
from the v2.2.0 ten-cohort run (right), each at native resolution under a 14 pt heading.
Writes $OUT/figures/compare_<name>.png and $OUT/figures/compare_manifest.json (sha256 of every PNG)."""
import datetime, hashlib, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

ROOT = "/space/grp/rschwartz/rschwartz"
OUT = os.environ.get("OUT", f"{ROOT}/psychENCODE-reanalysis/results_v2.2.0_limma_10cohort_2026-12")
FIG = f"{OUT}/figures"
PAIRS = {
    "fig4_de_agreement_spearman_t": (
        f"{ROOT}/psychENCODE-reanalysis/results_v2.1.2_limma/merged_author_2026-11-09/de_agreement/fig_de_agreement_subclass_merged_t.png",
        f"{OUT}/de_10cohort/figures/fig4_de_agreement_spearman_t.png"),
    "figS10_published_vs_pipeline_subclass_t": (
        f"{ROOT}/psychENCODE-reanalysis/author_de_comparison/results_v2.1.2_limma/limma_voom_pipeline_v2.1.2_subclass/heatmap_spearman_signed_wald.png",
        f"{OUT}/de_10cohort/figures/figS10_published_vs_pipeline_subclass_t.png"),
}
TITLES = ("Old: pipeline v2.1.2, 8 cohorts", "New: pipeline v2.2.0, 10 cohorts")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
os.makedirs(FIG, exist_ok=True)
man = {"created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "figures": {}}
for name, (old, new) in PAIRS.items():
    if not (os.path.exists(old) and os.path.exists(new)):
        print("missing", name); continue
    a, b = mpimg.imread(old), mpimg.imread(new)
    dpi = 150
    h = max(a.shape[0], b.shape[0]) / dpi + 0.6
    w = (a.shape[1] + b.shape[1]) / dpi + 0.4
    fig, axs = plt.subplots(1, 2, figsize=(w, h), dpi=dpi,
                            gridspec_kw={"width_ratios": [a.shape[1], b.shape[1]], "wspace": 0.02})
    for ax, im, t in zip(axs, (a, b), TITLES):
        ax.imshow(im); ax.set_axis_off(); ax.set_title(t, fontsize=14, fontweight="bold", loc="left")
    out = f"{FIG}/compare_{name}.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white"); plt.close(fig)
    man["figures"][name] = {"old": {"path": old, "sha256": sha(old)}, "new": {"path": new, "sha256": sha(new)},
                            "comparison": {"path": out, "sha256": sha(out)}}
    print("wrote", out)
json.dump(man, open(f"{FIG}/compare_manifest.json", "w"), indent=1)
