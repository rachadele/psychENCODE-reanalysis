#!/bin/bash
# Runs bin/compare_de_results.py (unchanged) on pipeline-label DE results by exposing them
# under author cell type names through a symlink tree, one tree per arm.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
T=${REPO_ROOT}
RA=${WORKSPACE}/psychENCODE-reanalysis
O=$T/results_v2.1.2
PY=${CONDA_ENVS}/scanpyenv/bin/python
link_tree() {  # $1 our DESeq2 dir, $2 map json (or params json with gemma_to_gemma_map), $3 link root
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
ONLY=${1:-}
run() {  # $1 arm name, $2 our dir, $3 map
  [ -n "$ONLY" ] && [[ "$1" != *"$ONLY"* ]] && return 0
  mkdir -p $O/$1
  link_tree "$2" "$3" $O/$1/our_results_linked
  $PY $T/bin/compare_de_results.py --author_degs_dir $RA/source_data/DEGs \
     --our_results_dir $O/$1/our_results_linked --outdir $O/$1 > $O/$1/compare.log 2>&1
}
run pipeline_v2.1.2_subclass $RA/results_v2.1.2/author_submitted_false/subclass/DESeq2/gemma $RA/assets/author_to_pipeline_map.subclass.json
run pipeline_v2.1.2_class    $RA/results_v2.1.2/author_submitted_false/class/DESeq2/gemma    $RA/assets/author_to_pipeline_map.class.json
run pipeline_v2.0.0_subclass $RA/results/author_submitted_false/subclass/DESeq2/gemma $RA/params.subclass.json
run pipeline_v2.0.0_class    $RA/results/author_submitted_false/class/DESeq2/gemma    $RA/params.class.json
echo done
