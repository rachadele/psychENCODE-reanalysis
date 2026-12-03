#!/usr/bin/env python3
"""Input checks for results_v2.1.2_limma, written to ../checks/:
1. author labels from cell_id vs Gemma author-submitted CTA: local unmasked author pseudobulks
   against the Gemma getSingleCellDataMatrix ones used for results/author_submitted_true;
2. masked cells left out of library size: adapter lib_size (masked) vs column sums of the
   unmasked v2.1.2 pseudobulks (results_v2.1.2/author_submitted_false), and lib_size vs the
   column sums of the masked matrices;
3. rebuilt masked pipeline-label cell-type matrices identical to results_v2.1.2/qc_masked."""
import glob, gzip, json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from repo_paths import REPO  # noqa: E402  (config/paths.env)
R = f"{REPO}/results_v2.1.2_limma"
os.makedirs(f"{R}/checks", exist_ok=True)
studies = open(f"{REPO}/shortnames.txt").read().split()
rd = lambda f: pd.read_csv(f, sep="\t", comment="#", index_col=0).drop(columns="Sequence")
out = {}

rows = []
for c in studies:
    loc = rd(f"{R}/pseudobulks/author_nomask/experiment_pseudobulks/{c}/{c}_aggregated_gemma.tsv.gz")
    gem = rd(f"{REPO}/results/author_submitted_true/class/experiment_pseudobulks/gemma/{c}/{c}_aggregated_gemma.tsv.gz")
    gem.index = gem.index.astype(str); loc.index = loc.index.astype(str)
    loc.columns = loc.columns.str.split("___").str[1]; gem.columns = gem.columns.str.split("___").str[1]
    loc = loc.loc[:, loc.sum() > 0]; gem = gem.loc[:, gem.fillna(0).sum() > 0]
    cols = sorted(set(loc.columns) & set(gem.columns)); genes = loc.index.intersection(gem.index)
    diff = (loc.loc[genes, cols] - gem.loc[genes, cols].fillna(0)).abs()
    rows.append(dict(study=c, cols_local=loc.shape[1], cols_gemma=gem.shape[1], cols_shared=len(cols),
                     genes_shared=len(genes), max_abs_diff=float(diff.values.max()),
                     frac_cells_equal=float((diff.values == 0).mean())))
t1 = pd.DataFrame(rows); t1.to_csv(f"{R}/checks/author_labels_vs_gemma.tsv", sep="\t", index=False)
print(t1.to_string())

rows = []
for c in studies:
    cc = pd.read_csv(f"{R}/pseudobulks/pavlab_class/experiment_pseudobulks/{c}/{c}_cell_counts.tsv", sep="\t", dtype={"sample": str})
    cc = cc.dropna(subset=["ct"])
    um = rd(f"{REPO}/results_v2.1.2/author_submitted_false/class/experiment_pseudobulks/local/{c}/{c}_aggregated_gemma.tsv.gz").sum()
    mk = rd(f"{R}/pseudobulks/pavlab_class/experiment_pseudobulks/{c}/{c}_aggregated_gemma.tsv.gz").sum()
    key = cc["sample"] + "..." + cc["ct"] + "___" + cc["sample"] + "..." + cc["ct"]
    cc["lib_unmasked"] = um.reindex(key).values; cc["colsum_masked"] = mk.reindex(key).values
    rows.append(cc)
t2 = pd.concat(rows); t2.to_csv(f"{R}/checks/library_size_masked_vs_unmasked.tsv", sep="\t", index=False)
w = t2[t2.n_masked > 0]; z = t2[t2.n_masked == 0]
out["lib_size_check"] = dict(
    columns=len(t2), columns_with_masked_cells=len(w),
    lib_lt_unmasked_where_masked=int((w.lib_size < w.lib_unmasked).sum()),
    lib_eq_unmasked_where_none_masked=int(np.isclose(z.lib_size, z.lib_unmasked).sum()),
    columns_without_masked=len(z),
    lib_eq_masked_colsum=int(np.isclose(t2.lib_size, t2.colsum_masked).sum()),
    median_frac_lib_removed_where_masked=float(np.median(1 - w.lib_size / w.lib_unmasked)))

rows = []
for L in ["class", "subclass"]:
    for f in sorted(glob.glob(f"{R}/pseudobulks/pavlab_{L}/ct_pseudobulks/*/*_pseudobulk_matrix.tsv.gz")):
        old = f"{REPO}/results_v2.1.2/qc_masked/author_submitted_false/{L}/ct_pseudobulks/local/{os.path.basename(os.path.dirname(f))}/{os.path.basename(f)}"
        a = pd.read_csv(f, sep="\t", index_col=0); b = pd.read_csv(old, sep="\t", index_col=0) if os.path.exists(old) else None
        same = b is not None and a.shape == b.shape and a.index.equals(b.index) and a.columns.equals(b.columns) and np.array_equal(a.values, b.values)
        rows.append(dict(level=L, cell_type=os.path.basename(os.path.dirname(f)), identical=same))
t3 = pd.DataFrame(rows); t3.to_csv(f"{R}/checks/masked_matrices_vs_results_v2.1.2.tsv", sep="\t", index=False)
out["masked_matrices_identical"] = f"{int(t3.identical.sum())}/{len(t3)}"
json.dump(out, open(f"{R}/checks/summary.json", "w"), indent=1)
print(json.dumps(out, indent=1))
