#!/bin/bash
# Comparisons for results_v2.1.2_limma (all QC-masked local pseudobulks):
# 1. pipeline-label vs author-label arm, Spearman of log2FC, statistic, p-value (bin/compare_label_arms.py)
# 2. each arm vs the published author DEGs (psychENCODE-author-de-comparison/bin/compare_de_results.py,
#    unchanged; pipeline-label arms exposed under author names through the label map, as in
#    psychENCODE-author-de-comparison/results_v2.1.2/scripts/run_author_deg_comparison.sh)
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
REPO=${REPO_ROOT}
R=$REPO/results_v2.1.2_limma
T=${WORKSPACE}/psychENCODE-author-de-comparison
O=$T/results_v2.1.2_limma
PY=${CONDA_ENVS}/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
mkdir -p $R/comparison $O
# masked pipeline-label DESeq2 from results_v2.1.2/qc_masked (inputs identical, checks/summary.json)
for L in class subclass; do
  [ -e $R/author_submitted_false/$L/DESeq2 ] || ln -s $REPO/results_v2.1.2/qc_masked/author_submitted_false/$L/DESeq2 $R/author_submitted_false/$L/DESeq2
done
de_dir() { echo $R/author_submitted_$1/$2/$3/gemma; }   # arm(true|false) level method(DESeq2|limma_voom)

for M in limma_voom DESeq2; do for L in class subclass; do
  $PY $REPO/bin/compare_label_arms.py --pavlab_dir $(de_dir false $L $M) --author_dir $(de_dir true $L $M) \
    --label_map $REPO/assets/author_to_pipeline_map.$L.json --label ${M}_$L --out $R/comparison/label_arms_${M}_$L.tsv
done; done

link_tree() {  # $1 our DE dir, $2 map json, $3 link root
  $PY -I - "$1" "$2" "$3" <<'PYEOF'
import json, os, sys, glob
src, mp, dst = sys.argv[1:]
m = json.load(open(mp)); m = m.get("gemma_to_gemma_map", m)
os.makedirs(dst, exist_ok=True)
for author, ours in m.items():
    for f in glob.glob(os.path.join(src, ours, "*", f"*_{ours}_results.tsv")):
        contrast = os.path.basename(os.path.dirname(f))
        d = os.path.join(dst, author, contrast); os.makedirs(d, exist_ok=True)
        l = os.path.join(d, f"{contrast}_{author}_results.tsv")
        if not os.path.lexists(l): os.symlink(f, l)
PYEOF
}
deg() {  # $1 arm name, $2 our dir (author names)
  mkdir -p $O/$1
  $PY $T/bin/compare_de_results.py --author_degs_dir $REPO/source_data/DEGs \
     --our_results_dir $2 --outdir $O/$1 > $O/$1/compare.log 2>&1
}
for M in limma_voom DESeq2; do
  for L in class subclass; do
    link_tree $(de_dir false $L $M) $REPO/assets/author_to_pipeline_map.$L.json $O/${M}_pipeline_v2.1.2_$L/our_results_linked
    deg ${M}_pipeline_v2.1.2_$L $O/${M}_pipeline_v2.1.2_$L/our_results_linked
  done
  deg ${M}_author_labels $(de_dir true subclass $M)
done
$PY $R/scripts/summarize.py
echo COMPARISONS DONE
