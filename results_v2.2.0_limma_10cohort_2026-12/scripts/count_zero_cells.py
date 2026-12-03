#!/usr/bin/env python3
"""Cells with zero total counts per cohort h5ad (Rachel, 2026-12-03: drop cells with 0 counts or no counts in the
h5ad). Writes $OUT/checks/zero_count_cells.tsv (cohort, cells, zero-count cells, of which masked / unmasked)."""
import os, sys
import anndata as ad, numpy as np, pandas as pd
OUT = os.environ["OUT"]
rows = []
for line in open(f"{OUT}/cohort_paths_10.tsv"):
    c, h5, ann = line.rstrip("\n").split("\t")
    a = ad.read_h5ad(h5, backed="r")
    tot = np.zeros(a.n_obs)
    for i in range(0, a.n_obs, 50000):
        tot[i:i + 50000] = np.asarray(a.X[i:i + 50000].sum(axis=1)).ravel()
    zero = pd.Series(tot == 0, index=a.obs_names.astype(str))
    m = pd.read_csv(f"{ann}/qc/{c}_mask.tsv", sep="\t", dtype=str)
    masked = set(zip(m.loc[m["value"] == "true", "sample_id"], m.loc[m["value"] == "true", "cell_id"]))
    z = [(s, r) for s, r, zz in zip(a.obs["sample_id"].astype(str), zero.index, zero.values) if zz]
    rows.append(dict(cohort=c, cells=a.n_obs, zero_count=len(z), zero_masked=sum(x in masked for x in z)))
    print(rows[-1], flush=True)
pd.DataFrame(rows).assign(zero_unmasked=lambda d: d.zero_count - d.zero_masked) \
  .to_csv(f"{OUT}/checks/zero_count_cells.tsv", sep="\t", index=False)
