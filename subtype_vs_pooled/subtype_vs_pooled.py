#!/usr/bin/env python3
"""Does splitting a pooled pipeline label into author subtypes change the DE signal?

For the three pooled groups (L2/3-6 IT: five author IT types; Lamp5: Lamp5 + Lamp5_Lhx6;
Sst: Sst + Sst_Chodl) and the eight Figure 4 contrasts, Spearman rho of log2FC and of the
moderated t between:
  subtype_vs_pooled    each author subtype (unmerged author DE) and the merged author DE of its group
  subtype_vs_subtype   pairs of author subtypes within a group
  vs_<named group>     each subtype and the author types of a named group outside its own pooled
                       group (COMPARATORS: IT types, GABAergic types, deep-layer non-IT types,
                       glia, vascular and immune types)
  subtype_vs_siblings  (summary only) each subtype against its sibling subtypes: mean over its
                       subtype_vs_subtype pairs within a contrast, then over contrasts
  published_vs_*       Emani et al. 2024 published DE of each author subtype (source_data/DEGs,
                       signed Wald lfc/lfcSE, as psychENCODE-author-de-comparison
                       bin/compare_de_results.py for Figure S7) against our DE on the same author
                       subtype (published_vs_author_subtype), on the merged author type
                       (published_vs_merged) and on our pipeline label (published_vs_ours). Our
                       limma t equals lfc/lfcSE in our tables. Published contrasts: Schizophrenia,
                       Bipolar, ASD, Aging (-> Age_death); Aging-schizophrenia has no match.
                       Published tables lack Sst_Chodl, and ASD lacks L6_IT_Car3 and Lamp5_Lhx6.
  pooled_vs_ours       merged author DE of the group and our pipeline-label DE (Figure 4 value)
Genes: inner join of the two tables, as bin/aggregate_pairwise.py. The DE is one limma fit per
cell type over all eight cohorts (no cohort term), so each contrast is one table per type.
Summaries average the pairs of a comparison within each contrast, then give mean and SD over
contrasts. Cells per donor: median n_kept over donors with metadata and a nonzero library
(the de_donors rule of bin/de_agreement_vs_annotation.py).
"""
import datetime
import glob
import hashlib
import itertools
import json
import os
import subprocess

import pandas as pd

REPO = "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
# PSY_R / PSY_MERGED / PSY_POOL_OUT / PSY_META override the v2.1.2 defaults (ten-cohort v2.2.0 run, 2026-12)
R = os.environ.get("PSY_R", f"{REPO}/results_v2.1.2_limma")
M = os.environ.get("PSY_MERGED", f"{R}/merged_author_2026-11-09")
OUT = os.environ.get("PSY_POOL_OUT", f"{REPO}/subtype_vs_pooled")
META = os.environ.get("PSY_META", f"{REPO}/gemma/metadata")
DE = {"author": f"{R}/author_submitted_true/subclass/limma_voom/gemma",
      "merged": f"{M}/author_submitted_true/subclass/limma_voom/gemma",
      "ours": f"{R}/author_submitted_false/subclass/limma_voom/gemma"}
COUNTS = {"author": f"{R}/pseudobulks/author/ct_pseudobulks/cell_counts.tsv",
          "merged": f"{M}/pseudobulks/author_merged/ct_pseudobulks/cell_counts.tsv",
          "ours": f"{R}/pseudobulks/pavlab_subclass/ct_pseudobulks/cell_counts.tsv"}
PUB_DIR = f"{REPO}/source_data/DEGs"
# published contrast -> ours (CONTRAST_MAP of psychENCODE-author-de-comparison/bin/compare_de_results.py)
PUB_CONTRASTS = {"Schizophrenia": "Disorder_Schizophrenia_vs_Control", "Bipolar": "Disorder_Bipolar.Disorder_vs_Control",
                 "ASD": "Disorder_ASD_vs_Control", "Aging": "Age_death"}
MIN_GENES = 10
CONTRASTS = {"Disorder_Schizophrenia_vs_Control": "SCZ", "Disorder_Bipolar.Disorder_vs_Control": "BD",
             "Disorder_ASD_vs_Control": "ASD", "Disorder_MDD_vs_Control": "MDD",
             "Disorder_PTSD_vs_Control": "PTSD", "Disorder_Williams.Syndrome_vs_Control": "WS",
             "Age_death": "Age", "Biological_Sex_male_vs_female": "Sex"}
SHORT_PUB = {"Schizophrenia": "SCZ", "Bipolar": "BD", "ASD": "ASD", "Aging": "Age"}
GROUPS = {"IT": ("L2.3.6.intratelencephalic.projecting.glutamatergic.neuron",
                 ["L2.3_IT", "L4_IT", "L5_IT", "L6_IT", "L6_IT_Car3"]),
          "Lamp5": ("lamp5.GABAergic.cortical.interneuron", ["Lamp5", "Lamp5_Lhx6"]),
          "Sst": ("sst.GABAergic.cortical.interneuron", ["Sst", "Sst_Chodl"])}
IT_TYPES = ["L2.3_IT", "L4_IT", "L5_IT", "L6_IT", "L6_IT_Car3"]
DEEP_NON_IT = ["L5_ET", "L6_CT", "L6b", "L5.6_NP"]
GABA = ["Lamp5", "Lamp5_Lhx6", "Pax6", "Pvalb", "Sncg", "Sst", "Sst_Chodl", "Chandelier", "Vip"]
GLIA = ["Astro", "Oligo", "OPC", "Micro"]
VASC_IMMUNE = ["Endo", "PC", "SMC", "VLMC", "Immune"]
# named comparator groups; a subtype's own pooled group is always left out
COMPARATORS = {"vs_it": IT_TYPES, "vs_gaba": GABA, "vs_deep_non_it": DEEP_NON_IT,
               "vs_glia": GLIA, "vs_vascular_immune": VASC_IMMUNE}
GROUP_COMPARATORS = {"IT": ["vs_gaba", "vs_deep_non_it", "vs_glia", "vs_vascular_immune"],
                     "Lamp5": ["vs_gaba", "vs_it", "vs_deep_non_it", "vs_glia", "vs_vascular_immune"],
                     "Sst": ["vs_gaba", "vs_it", "vs_deep_non_it", "vs_glia", "vs_vascular_immune"]}


def path(scheme, ct, contrast):
    return f"{DE[scheme]}/{ct}/{contrast}/{contrast}_{ct}_results.tsv"


_cache, used = {}, set()


def table(scheme, ct, contrast):
    p = path(scheme, ct, contrast)
    if p not in _cache:
        if not os.path.exists(p):
            raise SystemExit(f"missing DE table: {p}")
        _cache[p] = pd.read_csv(p, sep="\t", usecols=["gene", "log2FoldChange", "stat"]).set_index("gene")
        used.add(p)
    return _cache[p]


def rho(a, b):
    j = a.join(b, how="inner", lsuffix="_a", rsuffix="_b")
    return (j["log2FoldChange_a"].corr(j["log2FoldChange_b"], method="spearman"),
            j["stat_a"].corr(j["stat_b"], method="spearman"), len(j))


def norm_ct(c):
    """author dots vs our underscores (compare_de_results.norm_ct)"""
    return c.replace(".", "").replace("_", "").lower()


def published_rows():
    """Spearman rho of the published signed Wald statistic with our t, per subtype and contrast."""
    rows, files = [], []
    for pub, ours in PUB_CONTRASTS.items():
        f = f"{PUB_DIR}/{pub}_DEGcombined.csv"
        files.append(f)
        adf = pd.read_csv(f, index_col=0)
        by_ct = {norm_ct(ct): sub for ct, sub in adf.groupby("cell_type")}
        for g, (label, subs) in GROUPS.items():
            for s in subs:
                sub = by_ct.get(norm_ct(s))
                if sub is None:
                    continue
                a = (sub[["gene", "log2FoldChange", "lfcSE"]].dropna(subset=["gene"])
                     .drop_duplicates(subset=["gene"]).set_index("gene"))
                a = (a["log2FoldChange"] / a["lfcSE"]).replace([float("inf"), -float("inf")], float("nan"))
                for comp, scheme, ct in [("published_vs_author_subtype", "author", s),
                                         ("published_vs_merged", "merged", label),
                                         ("published_vs_ours", "ours", label)]:
                    o = table(scheme, ct, ours)
                    o = o[~o.index.duplicated()]["stat"]
                    j = pd.concat([a.rename("pub"), o.rename("ours")], axis=1, join="inner").dropna()
                    if len(j) < MIN_GENES:
                        continue
                    rows.append({"contrast": SHORT_PUB[pub], "group": g, "comparison": comp, "type_a": s,
                                 "scheme_a": "published", "type_b": ct, "scheme_b": scheme,
                                 "rho_log2FC": float("nan"), "rho_t": j["pub"].corr(j["ours"], method="spearman"),
                                 "n_genes": len(j)})
    return rows, files


def cells_per_donor():
    ids = set(pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in
                         sorted(glob.glob(f"{META}/*_sample_meta.tsv"))])["Individual_ID"])
    out = {}
    for scheme, p in COUNTS.items():
        cc = pd.read_csv(p, sep="\t", dtype={"sample": str})
        cc = cc[(cc["lib_size"] > 0) & cc["sample"].isin(ids)]
        g = cc.groupby("ct")["n_kept"]
        for ct in g.size().index:
            out[(scheme, ct)] = (float(g.median()[ct]), int(g.size()[ct]))
    return out


def main():
    authors = sorted(a for a in os.listdir(DE["author"]) if os.path.isdir(f"{DE['author']}/{a}"))
    named = sorted(set(sum(COMPARATORS.values(), [])))
    assert named == authors, ("author types not covered by COMPARATORS", set(authors) ^ set(named))
    rows = []
    for contrast, short in CONTRASTS.items():
        def add(group, comparison, sa, a, sb, b):
            r_fc, r_t, n = rho(table(sa, a, contrast), table(sb, b, contrast))
            rows.append({"contrast": short, "group": group, "comparison": comparison, "type_a": a, "scheme_a": sa,
                         "type_b": b, "scheme_b": sb, "rho_log2FC": r_fc, "rho_t": r_t, "n_genes": n})
        for g, (label, subs) in GROUPS.items():
            for s in subs:
                add(g, "subtype_vs_pooled", "author", s, "merged", label)
            for s1, s2 in itertools.combinations(subs, 2):
                add(g, "subtype_vs_subtype", "author", s1, "author", s2)
            for comp in GROUP_COMPARATORS[g]:
                for s in subs:
                    for o in COMPARATORS[comp]:
                        if o not in subs:
                            add(g, comp, "author", s, "author", o)
            add(g, "pooled_vs_ours", "merged", label, "ours", label)
    pub_rows, pub_files = published_rows()
    pairs = pd.DataFrame(rows + pub_rows)
    pairs.to_csv(f"{OUT}/pairwise_rho.tsv", sep="\t", index=False, float_format="%.6g")

    cpd = cells_per_donor()

    def summarise(df, keys):
        per_c = df.groupby(keys + ["contrast"])[["rho_log2FC", "rho_t"]].mean().reset_index()
        s = per_c.groupby(keys).agg(mean_rho_log2FC=("rho_log2FC", "mean"), sd_rho_log2FC=("rho_log2FC", "std"),
                                    mean_rho_t=("rho_t", "mean"), sd_rho_t=("rho_t", "std"),
                                    n_contrasts=("contrast", "nunique")).reset_index()
        n_pairs = df.groupby(keys + ["contrast"]).size().groupby(keys).max().rename("pairs_per_contrast")
        genes = df.groupby(keys)["n_genes"].agg(min_n_genes="min", median_n_genes="median").reset_index()
        return s.merge(n_pairs.reset_index(), on=keys).merge(genes, on=keys)

    order = ["subtype_vs_pooled", "subtype_vs_subtype", "subtype_vs_siblings", "vs_it", "vs_gaba", "vs_deep_non_it", "vs_glia",
             "vs_vascular_immune", "pooled_vs_ours",
             "published_vs_author_subtype", "published_vs_merged", "published_vs_ours"]
    by_group = summarise(pairs, ["group", "comparison"]).assign(level="group", type_a="all")
    by_type = summarise(pairs[pairs["comparison"] != "subtype_vs_subtype"], ["group", "comparison", "type_a"]).assign(level="type")
    by_pair = summarise(pairs[pairs["comparison"] == "subtype_vs_subtype"], ["group", "comparison", "type_a", "type_b"]).assign(level="pair")
    sub = pairs[pairs["comparison"] == "subtype_vs_subtype"]
    sib = pd.concat([sub, sub.rename(columns={"type_a": "type_b", "type_b": "type_a"})], ignore_index=True)
    by_sib = summarise(sib.assign(comparison="subtype_vs_siblings"), ["group", "comparison", "type_a"]).assign(level="type")
    summ = pd.concat([by_group, by_type, by_sib, by_pair], ignore_index=True)
    summ["type_b"] = summ.get("type_b").fillna("") if "type_b" in summ else ""

    def cells(row, col):
        t = row[col]
        if not t or t == "all":
            t = GROUPS[row["group"]][0] if row["comparison"] in ("subtype_vs_pooled", "pooled_vs_ours") or t == "all" else t
            return cpd.get(("merged", t), (float("nan"), 0))
        scheme = "merged" if t == GROUPS[row["group"]][0] else "author"
        return cpd.get((scheme, t), (float("nan"), 0))

    summ["median_cells_per_donor_a"] = [cells(r, "type_a")[0] if r["level"] != "group" else float("nan") for _, r in summ.iterrows()]
    summ["n_de_donors_a"] = [cells(r, "type_a")[1] if r["level"] != "group" else 0 for _, r in summ.iterrows()]
    summ["median_cells_per_donor_b"] = [cells(r, "type_b")[0] if r["level"] == "pair" else float("nan") for _, r in summ.iterrows()]
    summ["median_cells_per_donor_pooled"] = [cpd[("merged", GROUPS[g][0])][0] for g in summ["group"]]
    summ["median_cells_per_donor_ours"] = [cpd[("ours", GROUPS[g][0])][0] for g in summ["group"]]
    summ["comparison"] = pd.Categorical(summ["comparison"], order, ordered=True)
    summ["level"] = pd.Categorical(summ["level"], ["group", "type", "pair"], ordered=True)
    summ = summ.sort_values(["group", "level", "comparison", "type_a", "type_b"])
    cols = ["group", "level", "comparison", "type_a", "type_b", "mean_rho_log2FC", "sd_rho_log2FC", "mean_rho_t",
            "sd_rho_t", "n_contrasts", "pairs_per_contrast", "min_n_genes", "median_n_genes", "median_cells_per_donor_a", "n_de_donors_a",
            "median_cells_per_donor_b", "median_cells_per_donor_pooled", "median_cells_per_donor_ours"]
    summ[cols].to_csv(f"{OUT}/summary.tsv", sep="\t", index=False, float_format="%.4g")

    cells_tab = pd.DataFrame([{"group": g, "scheme": sch, "celltype": t,
                               "median_cells_per_donor": cpd[(sch, t)][0], "n_de_donors": cpd[(sch, t)][1]}
                              for g, (lab, subs) in GROUPS.items()
                              for sch, t in [("author", s) for s in subs] + [("merged", lab), ("ours", lab)]])
    cells_tab.to_csv(f"{OUT}/cells_per_donor.tsv", sep="\t", index=False)

    # check against the Figure 4 merged-arm value for the pooled groups
    ref = pd.read_csv(f"{M}/de_agreement/celltype_merged.tsv", sep="\t").set_index("celltype")
    chk = {g: {"here": float(by_group.query("group == @g and comparison == 'pooled_vs_ours'")["mean_rho_log2FC"].iloc[0]),
               "celltype_merged.tsv": float(ref.loc[lab, "mean_rho_log2FC"])} for g, (lab, _) in GROUPS.items()}
    for g, v in chk.items():
        assert abs(v["here"] - v["celltype_merged.tsv"]) < 1e-4, (g, v)

    def sha(f):
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
        return h.hexdigest()
    ts = lambda f: datetime.datetime.fromtimestamp(os.path.getmtime(f)).astimezone().isoformat(timespec="seconds")
    rec = lambda fs: {os.path.relpath(f, REPO): {"sha256": sha(f), "mtime": ts(f)} for f in sorted(fs)}
    git = lambda *a: subprocess.check_output(["git", "-C", REPO, *a], text=True).strip()
    inputs = sorted(used) + list(COUNTS.values()) + [f"{M}/de_agreement/celltype_merged.tsv"] \
        + sorted(glob.glob(f"{META}/*_sample_meta.tsv")) + pub_files
    man = {"created": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
           "data_version": os.environ.get("PSY_DATA_VERSION", "pipeline labels sc-annotation-pipeline 2.1.2; DE results_v2.1.2_limma (limma-voom, "
                           "27 author types, our subclass labels) and merged_author_2026-11-09 (21 merged author types); "
                           "published DE: Emani et al. 2024 source_data/DEGs/*_DEGcombined.csv"),
           "repo": {"branch": git("rev-parse", "--abbrev-ref", "HEAD"), "commit_at_run": git("rev-parse", "HEAD")},
           "script": {os.path.relpath(__file__, REPO): {"sha256": sha(__file__)}},
           "check_pooled_vs_ours_equals_fig4": chk,
           "comparator_groups": {"author_types": COMPARATORS, "used_per_pooled_group": GROUP_COMPARATORS,
                                 "rule": "a subtype's own pooled group is left out of every comparator group"},
           "inputs": rec(inputs),
           "outputs": rec([f"{OUT}/pairwise_rho.tsv", f"{OUT}/summary.tsv", f"{OUT}/cells_per_donor.tsv"])}
    json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(summ.loc[summ["level"] != "pair", cols[:9] + ["median_cells_per_donor_a"]].round(3).to_string(index=False))
    print(summ.loc[summ["level"] == "pair", cols[:9] + ["median_cells_per_donor_a", "median_cells_per_donor_b"]].round(3).to_string(index=False))
    print(cells_tab.to_string(index=False))


if __name__ == "__main__":
    main()
