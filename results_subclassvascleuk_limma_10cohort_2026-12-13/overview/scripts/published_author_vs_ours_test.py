"""Paired test: DE on author labels vs DE on our labels, agreement with published
PsychENCODE (Emani et al.) Wald statistics (Figure S10A, limma-voom, signed Wald rho).

Input:  psychENCODE-reanalysis/author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort/rho_by_arm_long.tsv (copy of results_subclassvasc_limma_10cohort_2026-12-09/overview/scripts/published_author_vs_ours_test.py, 2026-12-13) (72 author type x contrast pairs per arm)
Output: published_author_vs_ours_test.tsv (one row per comparison: subclass, class)
Diff = rho(author labels) - rho(our labels), per pair. CI and p from a cluster bootstrap
over author cell types (resample types with replacement, keep all their contrasts).
Bootstrap p: two-sided, 2*min(P(boot<=0), P(boot>=0)) over the bootstrap means,
floored at 1/B (a value of 1/B means no resample crossed zero).
"""
import hashlib, os, sys
from datetime import datetime, timezone
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
INP = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort/rho_by_arm_long.tsv"
OUT = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_subclassvascleuk_limma_10cohort_2026-12-13/overview/published_author_vs_ours_test.tsv"
METHOD, STAT, B, SEED = "limma_voom", "spearman_signed_wald", 10000, 20261207
KEY = ["author_contrast", "author_cell_type"]

df = pd.read_csv(INP, sep="\t")
df = df[(df.method == METHOD) & (df.status == "ok")]
wide = df.pivot_table(index=KEY, columns="arm", values=STAT, aggfunc="first")
author = f"{METHOD}_author_labels"
rows = []
for level in ["subclass", "class"]:
    ours = f"{METHOD}_pipeline_v2.2.0_{level}"
    w = wide[[author, ours]].dropna()
    d = (w[author] - w[ours]).rename("diff").reset_index()
    types = d.author_cell_type.unique()
    groups = {t: d.loc[d.author_cell_type == t, "diff"].to_numpy() for t in types}
    rng = np.random.default_rng(SEED)
    boot = np.empty(B)
    for b in range(B):
        pick = rng.choice(types, size=len(types), replace=True)
        boot[b] = np.concatenate([groups[t] for t in pick]).mean()
    p_boot = max(2 * min((boot <= 0).mean(), (boot >= 0).mean()), 1 / B)
    p_boot = min(p_boot, 1.0)
    wx = wilcoxon(d["diff"])
    rows.append(dict(
        comparison=f"author_labels_minus_ours_{level}", method=METHOD, statistic=STAT,
        n_pairs=len(d), n_author_types=len(types),
        mean_rho_author=round(w[author].mean(), 4), sd_rho_author=round(w[author].std(), 4),
        mean_rho_ours=round(w[ours].mean(), 4), sd_rho_ours=round(w[ours].std(), 4),
        mean_diff=round(d["diff"].mean(), 4), median_diff=round(d["diff"].median(), 4),
        ci95_low=round(np.quantile(boot, 0.025), 4), ci95_high=round(np.quantile(boot, 0.975), 4),
        p_bootstrap=p_boot, p_wilcoxon=wx.pvalue,
        n_author_gt_ours=int((d["diff"] > 0).sum()), n_ties=int((d["diff"] == 0).sum()),
        n_bootstrap=B, seed=SEED,
        input=INP, input_sha256=hashlib.sha256(open(INP, "rb").read()).hexdigest(),
        data_version="results_subclassvascleuk_limma_10cohort_2026-12-13 (pipeline subclass arm = subclassvascleuk labels)",
        run_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
    ))
out = pd.DataFrame(rows)
out.to_csv(OUT, sep="\t", index=False)
print(out.drop(columns=["input", "input_sha256"]).T.to_string())
