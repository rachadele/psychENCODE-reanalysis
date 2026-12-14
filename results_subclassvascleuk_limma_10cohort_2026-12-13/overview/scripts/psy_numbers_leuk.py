#!/usr/bin/env python3
"""Manuscript numbers of the PsychENCODE DE comparison (Figures 4, S10, Note 11): the current manuscript source
(results_subclassvasc_limma_10cohort_2026-12-09, restored 2026-12-13) vs the subclassvascleuk rerun
(results_subclassvascleuk_limma_10cohort_2026-12-13). numbers() is copied unchanged from psy_numbers_svasc.py.
Writes overview/numbers_old_vs_new.tsv here. Usage: numbers.py"""
import glob, json, os
import pandas as pd

ROOT = "/space/grp/rschwartz/rschwartz"
REPO = f"{ROOT}/psychENCODE-reanalysis"
OLDOUT = f"{REPO}/results_v2.2.0_limma_10cohort_2026-12"
V = f"{REPO}/results_subclassvasc_limma_10cohort_2026-12-09"
N = f"{REPO}/results_subclassvascleuk_limma_10cohort_2026-12-13"
RN = f"{N}/de_10cohort"
OV = f"{N}/overview"
RUNS = {
    "old_subclassvasc": dict(R=V + "/de_10cohort", M=V + "/de_10cohort/merged", pool=V + "/de_10cohort/subtype_vs_pooled",
                             O=f"{REPO}/author_de_comparison/results_subclassvasc_limma_10cohort_2026-12-09/de_10cohort",
                             tag="v2.2.0", null=V + "/de_10cohort/de_permutation_null", meta=f"{OLDOUT}/meta",
                             cc=f"{V}/pseudobulks/author/ct_10/cell_counts.tsv",
                             test=f"{V}/overview/published_author_vs_ours_test.tsv"),
    "new_subclassvascleuk": dict(R=RN, M=f"{RN}/merged", pool=f"{RN}/subtype_vs_pooled",
                             O=f"{REPO}/author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort",
                             tag="v2.2.0", null=f"{RN}/de_permutation_null", meta=f"{OLDOUT}/meta",
                             cc=f"{N}/pseudobulks/author/ct_10/cell_counts.tsv",
                             test=f"{OV}/published_author_vs_ours_test.tsv"),
}

def rd(p):
    return pd.read_csv(p, sep="\t")


def numbers(r):
    v, src = {}, {}
    def put(k, val, f):
        v[k] = val; src[k] = f
    f = f"{r['M']}/fig4_inputs/fig4_agreement_summary_t.tsv"
    if os.path.exists(f):
        t = rd(f).set_index(["set", "level"])
        MS = [x for x, _ in t.index if x.endswith("merged types")][0]; NM = MS.split()[0]
        put("L222 t rho merged types (18 old / new), mean", t.loc[(MS, "subclass"), "mean_rho"], f)
        put("L222 t rho merged types (18 old / new), SD", t.loc[(MS, "subclass"), "sd_rho"], f)
        put("L222/Note11 L214 t rho 27 author types subclass, mean", t.loc[("27 author types", "subclass"), "mean_rho"], f)
        put("L222/Note11 L214 t rho 27 author types subclass, SD", t.loc[("27 author types", "subclass"), "sd_rho"], f)
        put("L222 t rho class, mean", t.loc[("27 author types", "class"), "mean_rho"], f)
        put("L222 t rho class, SD", t.loc[("27 author types", "class"), "sd_rho"], f)
    f = f"{r['M']}/fig4_inputs/null_t/null_summary.tsv"
    if os.path.exists(f):
        t = rd(f); t = t[t["null"] == "mismatched_celltype"].iloc[0]
        put("L222 permutation null mean (Fig 4C)", t["null_mean"], f)
        put("L222 permutation empirical p", t["empirical_p"], f)
    f = f"{r['M']}/fig4_inputs/fig4b_rho_ci_merged_t.tsv"
    if os.path.exists(f):
        t = rd(f).set_index("label")
        NM = [x for x in t.index if x.startswith("F1, ") and not x.endswith("27 types")][0].split()[1]
        put("L224 rho agreement~F1 (merged types)", t.loc[f"F1, {NM} types", "plain_rho"], f)
        put("L224 rho agreement~cells per donor (merged types)", t.loc[f"Cells per donor, {NM} types", "plain_rho"], f)
        put("L224 partial rho F1 | cells", t.loc[f"F1, {NM} types", "partial_rho"], f)
        put("L224 partial p F1 | cells", t.loc[f"F1, {NM} types", "partial_p"], f)
        put("L224 partial rho cells | F1", t.loc[f"Cells per donor, {NM} types", "partial_rho"], f)
        put("L224 partial p cells | F1", t.loc[f"Cells per donor, {NM} types", "partial_p"], f)
        for lab in ("F1, 27 types", "Cells per donor, 27 types"):
            if lab in t.index:
                put(f"L224 Fig4B {lab} rho", t.loc[lab, "plain_rho"], f)
                put(f"L224 Fig4B {lab} partial rho", t.loc[lab, "partial_rho"], f)
    f = f"{r['M']}/fig4_inputs/null_t/matched_effect_adjusted.tsv"
    if os.path.exists(f):
        t = rd(f); t = t[t["model"] == "adjusted_mean"].set_index("group")["estimate"]
        put("Fig4C cells-adjusted mean rho, matched", t["matched"], f)
        put("Fig4C cells-adjusted mean rho, mismatched", t["mismatched"], f)
    f = f"{r['O']}/rho_by_arm_long.tsv"
    if os.path.exists(f):
        t = rd(f); t = t[t["status"] == "ok"]
        for arm, k in [("limma_voom_author_labels", "author labels limma"),
                       (f"limma_voom_pipeline_{r['tag']}_subclass", "pipeline subclass limma"),
                       (f"limma_voom_pipeline_{r['tag']}_class", "pipeline class limma"),
                       ("DESeq2_author_labels", "author labels DESeq2"),
                       (f"DESeq2_pipeline_{r['tag']}_subclass", "pipeline subclass DESeq2")]:
            x = t.loc[t["arm"] == arm, "spearman_signed_wald"]
            if len(x):
                put(f"L226/Note11 L214 published vs {k}, mean", x.mean(), f)
                if "limma" in k:
                    put(f"Note11 L214 published vs {k}, SD", x.std(), f)
                put(f"Note11 L212 pairs ({k})", len(x), f)
    f = f"{r['O']}/agreement_vs_f1_cells/rho_ci.tsv"
    if not os.path.exists(f):
        f = f"{r['O']}/../agreement_vs_f1_cells/rho_ci.tsv"
    if os.path.exists(f):
        t = rd(f)
        for _, x in t.iterrows():
            put(f"FigS10C {x['arm_label']}: {x['label']} rho", x["plain_rho"], f)
            put(f"FigS10C {x['arm_label']}: {x['label']} partial rho", x["partial_rho"], f)
        put("Methods L384 / S10 caption: author types with published results", int(t["n"].iloc[0]), f)
    f = f"{r['null']}/null_summary.tsv"
    if os.path.exists(f):
        t = rd(f); t = t[(t["test"] == "published") & (t["null"] == "mismatched_celltype")]
        for _, x in t.iterrows():
            put(f"Note11 L214 published null p ({x['arm']})", x["empirical_p"], f)
    f = f"{r['pool']}/summary.tsv"
    if os.path.exists(f):
        t = rd(f)
        g = t[(t["group"] == "IT") & (t["level"] == "group")].set_index("comparison")["mean_rho_t"]
        for c, k in [("subtype_vs_pooled", "pool"), ("subtype_vs_subtype", "each other"),
                     ("vs_deep_non_it", "deep non-IT"), ("vs_glia", "glia"),
                     ("published_vs_author_subtype", "published vs same type"),
                     ("published_vs_merged", "published vs pool"), ("published_vs_ours", "published vs our label")]:
            put(f"L229 IT {k}", g[c], f)
        ty = t[(t["level"] == "type")]
        sp = ty[(ty["group"] == "Sst") & (ty["comparison"] == "subtype_vs_pooled")].set_index("type_a")
        put("L229 Sst Chodl vs pooled Sst", sp.loc["Sst_Chodl", "mean_rho_t"], f)
        put("L229 median cells per donor Sst Chodl", sp.loc["Sst_Chodl", "median_cells_per_donor_a"], f)
        put("L229 median cells per donor Sst", sp.loc["Sst", "median_cells_per_donor_a"], f)
        car3 = ty[(ty["type_a"] == "L6_IT_Car3")].set_index("comparison")["mean_rho_t"]
        put("L229 L6 IT Car3 published vs same type", car3["published_vs_author_subtype"], f)
        put("L229 L6 IT Car3 published vs pool", car3["published_vs_merged"], f)
    # donors (with cells, as in the DE) and missing PMI, from the author cell counts and metadata
    f = r.get("cc", f"{r['R']}/pseudobulks/author/ct_pseudobulks/cell_counts.tsv")
    if os.path.exists(f):
        cc = rd(f); cc["sample"] = cc["sample"].astype(str)
        donors = set(cc.loc[cc["n_kept"] > 0, "sample"])
        meta = pd.concat([pd.read_csv(m, sep="\t", dtype=str) for m in glob.glob(f"{r['meta']}/*_sample_meta.tsv")])
        meta = meta[meta["sample_name"].isin(donors)].drop_duplicates("sample_name")
        put("Methods L374 cohorts (studies)", cc["study"].nunique(), f)
        put("donors with cells", len(meta), f)
        put("control donors with cells", int(meta["Disorder"].str.lower().eq("control").sum()), f)
        put("ASD donors", int(meta["Disorder"].eq("ASD").sum()), f)
        pmi = meta["PMI"].isin(["NA", ""]) | meta["PMI"].isna()
        put("Methods L380 donors missing PMI", int(pmi.sum()), f)
        put("Methods L380 donors missing PMI outside MultiomeBrain and PTSDBrainomics",
            int((pmi & ~meta["Cohort"].isin(["MultiomeBrain", "PTSDBrainomics"])).sum()), f)
        put("cells kept (all types, author labels)", int(cc["n_kept"].sum()), f)
        put("cells masked", int(cc["n_masked"].sum()), f)
    f = r.get("test")
    if f and os.path.exists(f):
        t = rd(f).set_index("comparison")
        for lev in ("subclass", "class"):
            x = t.loc[f"author_labels_minus_ours_{lev}"]
            for c in ("mean_rho_author", "mean_rho_ours", "mean_diff", "ci95_low", "ci95_high", "p_bootstrap", "p_wilcoxon", "n_author_gt_ours", "n_pairs"):
                put(f"Note11 paired test {lev}: {c}", x[c], f)
    return v, src


rows = {}
for name, r in RUNS.items():
    v, src = numbers(r)
    for k in v:
        rows.setdefault(k, {"key": k})[name] = v[k]
        rows[k][f"source_{name}"] = src[k]
t = pd.DataFrame(list(rows.values()))
cols = ["key"] + [c for c in RUNS if c in t] + [c for c in t if c.startswith("source_")]
t[cols].to_csv(f"{OV}/numbers_old_vs_new.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(t[["key"] + [c for c in RUNS if c in t]].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
