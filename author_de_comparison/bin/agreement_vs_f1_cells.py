#!/usr/bin/env python
"""
Agreement with the published DE vs annotation F1 and cells per donor (sc-manuscript Figure S7C).

For each limma arm (author labels, pipeline v2.1.2 subclass, pipeline v2.1.2 class) the signed Wald
Spearman rho with the published DE (rho_by_arm_long.tsv, status ok) is averaged over contrasts per
author cell type (20 types). F1 and median cells per donor come from psychENCODE-reanalysis
de_agreement_vs_annotation (scheme author, de_donors rule): the subclass F1 table for the author and
subclass arms, the class F1 table (keyed by author type) for the class arm. Cells per donor are the
same in both tables. Plain and partial Spearman (rank residuals) with 95% CIs by Fisher z use
rho_ci_row() of psychENCODE-reanalysis/bin/de_agreement_vs_annotation.py, the code behind Figure 4B.

Writes <outdir>/per_type.tsv, <outdir>/rho_ci.tsv and <outdir>/manifest.json.
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "config"))
from repo_paths import WORKSPACE  # noqa: E402  (config/paths.env)
RA = f"{WORKSPACE}/psychENCODE-reanalysis"
sys.path.insert(0, os.path.join(RA, "bin"))
from de_agreement_vs_annotation import rho_ci_row  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
# PSY_R / PSY_PIPE_TAG override the v2.1.2 defaults (ten-cohort v2.2.0 run, 2026-12)
DE_DIR = os.path.join(os.environ.get("PSY_R", os.path.join(RA, "results_v2.1.2_limma")), "de_agreement_vs_annotation")
TAG = os.environ.get("PSY_PIPE_TAG", "v2.1.2")
# arm in rho_by_arm_long.tsv -> (display label, F1 table)
ARMS = [("limma_voom_author_labels", "Author labels", "subclass"),
        (f"limma_voom_pipeline_{TAG}_subclass", "Pipeline subclass", "subclass"),
        (f"limma_voom_pipeline_{TAG}_class", "Pipeline class", "class")]


def key(s):
    """Published names use dots (L2.3.IT), the F1 tables underscores (L2.3_IT)."""
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def git_rev(path):
    try:
        d = os.path.dirname(path) if os.path.isfile(path) else path
        return subprocess.check_output(["git", "-C", d, "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rho_tsv", default=os.path.join(HERE, "..", "results_v2.1.2_limma", "rho_by_arm_long.tsv"))
    p.add_argument("--f1_tsv", default=os.path.join(DE_DIR, "celltype_f1_cells.tsv"))
    p.add_argument("--class_f1_tsv", default=os.path.join(DE_DIR, "celltype_f1_cells_class.tsv"))
    p.add_argument("--outdir", default=os.path.join(HERE, "..", "results_v2.1.2_limma", "agreement_vs_f1_cells"))
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    r = pd.read_csv(a.rho_tsv, sep="\t")
    r = r[(r["method"] == "limma_voom") & (r["status"] == "ok")]
    f1 = {}
    for lev, path in (("subclass", a.f1_tsv), ("class", a.class_f1_tsv)):
        t = pd.read_csv(path, sep="\t")
        t = t[t["scheme"] == "author"].copy()
        t["key"] = t["celltype"].map(key)
        assert t["key"].is_unique
        f1[lev] = t.set_index("key")
    assert (f1["subclass"]["log10_cells"] - f1["class"]["log10_cells"].reindex(f1["subclass"].index)).abs().max() < 1e-9

    per_type, rows = [], []
    for arm, label, lev in ARMS:
        g = r[r["arm"] == arm].groupby("author_cell_type")
        m = pd.DataFrame({"mean_rho": g["spearman_signed_wald"].mean(), "n_contrasts": g.size()}).reset_index()
        m["key"] = m["author_cell_type"].map(key)
        missing = sorted(set(m["key"]) - set(f1[lev].index))
        if missing:
            raise SystemExit(f"{arm}: author types without F1: {missing}")
        m = m.join(f1[lev][["celltype", "f1", "median_cells_per_donor", "log10_cells"]], on="key")
        m.insert(0, "arm", arm); m.insert(1, "label", label); m["f1_level"] = lev
        per_type.append(m.drop(columns="key"))
        n = len(m)
        rows.append({"arm": arm, "arm_label": label, "f1_level": lev,
                     **rho_ci_row(f"F1, {n} types", m["f1"], m["mean_rho"], m["log10_cells"], "log10 cells per donor")})
        rows.append({"arm": arm, "arm_label": label, "f1_level": lev,
                     **rho_ci_row(f"Cells per donor, {n} types", m["log10_cells"], m["mean_rho"], m["f1"], "F1")})
    per_type = pd.concat(per_type, ignore_index=True)
    rho = pd.DataFrame(rows)
    per_type.to_csv(os.path.join(a.outdir, "per_type.tsv"), sep="\t", index=False, float_format="%.6g")
    rho.to_csv(os.path.join(a.outdir, "rho_ci.tsv"), sep="\t", index=False, float_format="%.6g")

    inputs = [a.rho_tsv, a.f1_tsv, a.class_f1_tsv, os.path.join(RA, "bin", "de_agreement_vs_annotation.py")]
    man = {
        "script": os.path.abspath(__file__), "script_sha256": sha256(__file__),
        "script_git_rev": git_rev(__file__),
        "run_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "data_version": os.environ.get("PSY_DATA_VERSION", "results_v2.1.2_limma (pipeline v2.1.2, limma-voom arms)"),
        "inputs": {os.path.abspath(f): {"sha256": sha256(f), "git_rev": git_rev(f),
                                        "mtime": datetime.datetime.fromtimestamp(os.path.getmtime(f)).astimezone()
                                        .isoformat(timespec="seconds")} for f in inputs},
        "outputs": {os.path.abspath(os.path.join(a.outdir, f)): sha256(os.path.join(a.outdir, f))
                    for f in ("per_type.tsv", "rho_ci.tsv")},
        "n_types": {arm: int((per_type["arm"] == arm).sum()) for arm, _, _ in ARMS},
        "method": "mean over contrasts of spearman_signed_wald per author type; plain Spearman and partial "
                  "Spearman (Pearson of rank residuals, t on n-3 df); 95% CI by Fisher z (se 1/sqrt(n-3), "
                  "1/sqrt(n-4) for partial)",
    }
    json.dump(man, open(os.path.join(a.outdir, "manifest.json"), "w"), indent=2)
    print(rho[["arm_label", "label", "n", "plain_rho", "plain_p", "partial_rho", "partial_p"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
