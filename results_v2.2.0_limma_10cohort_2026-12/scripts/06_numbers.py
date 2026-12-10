#!/usr/bin/env python3
"""Every manuscript number of the PsychENCODE DE comparison, read from the output files of one run.
Runs: old (results_v2.1.2_limma, 8 cohorts, v2.1.2), new8 (v2.2.0, 8 cohorts), new10 (v2.2.0, 10 cohorts).
Writes $OUT/numbers_old_vs_new.tsv (key, manuscript location, source file, value per run).
Usage: 06_numbers.py"""
import glob, json, os
import pandas as pd

ROOT = "/space/grp/rschwartz/rschwartz"
REPO = f"{ROOT}/psychENCODE-reanalysis"
OUT = os.environ.get("OUT", f"{REPO}/results_v2.2.0_limma_10cohort_2026-12")
PADE = f"{ROOT}/psychENCODE-reanalysis/author_de_comparison"
OLDR = f"{REPO}/results_v2.1.2_limma"
RUNS = {
    "old_v212_8": dict(R=OLDR, M=f"{OLDR}/merged_author_2026-11-09", pool=f"{REPO}/subtype_vs_pooled",
                       O=f"{PADE}/results_v2.1.2_limma", tag="v2.1.2", null=f"{ROOT}/benchmark-post-hoc/de_permutation_null",
                       meta=f"{REPO}/gemma/metadata"),
}
for s in (8, 10):
    R = f"{OUT}/de_{s}cohort"
    RUNS[f"new_v220_{s}"] = dict(R=R, M=f"{R}/merged", pool=f"{R}/subtype_vs_pooled",
                                 O=f"{PADE}/results_v2.2.0_limma_10cohort_2026-12/de_{s}cohort", tag="v2.2.0",
                                 null=f"{R}/de_permutation_null", meta=f"{OUT}/meta")


def rd(p):
    return pd.read_csv(p, sep="\t")


def numbers(r):
    v, src = {}, {}
    def put(k, val, f):
        v[k] = val; src[k] = f
    f = f"{r['M']}/fig4_inputs/fig4_agreement_summary_t.tsv"
    if os.path.exists(f):
        t = rd(f).set_index(["set", "level"])
        put("L222 t rho 21 merged types, mean", t.loc[("21 merged types", "subclass"), "mean_rho"], f)
        put("L222 t rho 21 merged types, SD", t.loc[("21 merged types", "subclass"), "sd_rho"], f)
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
        put("L224 rho agreement~F1 (21 types)", t.loc["F1, 21 types", "plain_rho"], f)
        put("L224 rho agreement~cells per donor (21 types)", t.loc["Cells per donor, 21 types", "plain_rho"], f)
        put("L224 partial rho F1 | cells", t.loc["F1, 21 types", "partial_rho"], f)
        put("L224 partial p F1 | cells", t.loc["F1, 21 types", "partial_p"], f)
        put("L224 partial rho cells | F1", t.loc["Cells per donor, 21 types", "partial_rho"], f)
        put("L224 partial p cells | F1", t.loc["Cells per donor, 21 types", "partial_p"], f)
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
    f = f"{r['R']}/pseudobulks/author/ct_pseudobulks/cell_counts.tsv"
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
    return v, src


rows = {}
for name, r in RUNS.items():
    v, src = numbers(r)
    for k in v:
        rows.setdefault(k, {"key": k})[name] = v[k]
        rows[k][f"source_{name}"] = src[k]
t = pd.DataFrame(list(rows.values()))
cols = ["key"] + [c for c in RUNS if c in t] + [c for c in t if c.startswith("source_")]
t[cols].to_csv(f"{OUT}/numbers_old_vs_new.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(t[["key"] + [c for c in RUNS if c in t]].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
