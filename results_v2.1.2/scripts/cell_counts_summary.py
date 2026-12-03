#!/usr/bin/env python3
"""Cells per cohort x cell type (v2.1.2) and whether the label existed in the 2.0.0 Gemma pseudobulks."""
import gzip, glob, os
import pandas as pd
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO  # noqa: E402  (config/paths.env)
RA = REPO
R = f"{RA}/results_v2.1.2"
renamed = {"vascular": "brain.vascular.cell", "vip.GABAergic.cortical.interneuron": "VIP.GABAergic.interneuron"}
rows = []
for level in ["class", "subclass"]:
    for f in glob.glob(f"{R}/author_submitted_false/{level}/experiment_pseudobulks/local/*/*_cell_counts.tsv"):
        c = pd.read_csv(f, sep="\t")
        study = c["study"].iloc[0]
        old = f"{RA}/results/author_submitted_false/{level}/experiment_pseudobulks/gemma/{study}/{study}_aggregated_gemma.tsv.gz"
        with gzip.open(old, "rt") as fh:
            hdr = next(l for l in fh if not l.startswith("#")).rstrip("\n").split("\t")[2:]
        old_cts = {renamed.get(x.split("___")[1].split("...")[1], x.split("___")[1].split("...")[1]) for x in hdr}
        g = c.groupby("ct").agg(n_cells=("n_cells", "sum"), n_masked=("n_masked", "sum"),
                                n_samples_with_cells=("n_cells", lambda s: int((s > 0).sum()))).reset_index()
        g["level"], g["study"] = level, study
        g["in_v2.0.0"] = g["ct"].isin(old_cts)
        rows.append(g)
df = pd.concat(rows)[["level", "study", "ct", "n_cells", "n_samples_with_cells", "in_v2.0.0"]]
df.sort_values(["level", "study", "ct"]).to_csv(f"{R}/cell_counts_by_cohort.tsv", sep="\t", index=False)
new = df[~df["in_v2.0.0"]]
print(new.pivot_table(index=["level", "ct"], columns="study", values="n_cells", fill_value=0).to_string())
