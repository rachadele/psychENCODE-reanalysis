#!/bin/bash
# Per-sample, per-cohort subclass F1 of pipeline v2.1.2 labels vs author labels (bin/per_cohort_f1.py).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
REPO=${REPO_ROOT}
ANN=$REPO/results_v2.1.2/annotation
H5=${WORKSPACE}/get_gemma_data.nf/psychencode.txt_author_false_process_samples_false/h5ad
OUT=$REPO/results_v2.1.2_limma/de_agreement_vs_annotation/per_cohort
PY=${CONDA_ENVS}/scanpyenv/bin/python
mkdir -p $OUT/logs
export PYTHONNOUSERSITE=1 REPO ANN H5 OUT PY
run() {
  c=$1
  srun -p Normal -C thrd64 --mem=32G -c 1 -J psy_f1_$c \
    $PY $REPO/bin/per_cohort_f1.py --h5ad $H5/$c/$c.h5ad \
      --cta $ANN/$c/predicted_celltypes/${c}_subclass_cell_type.tsv --mask $ANN/$c/qc/${c}_mask.tsv \
      --label_map $REPO/assets/author_to_pipeline_map.subclass.json --study $c --outdir $OUT > $OUT/logs/$c.log 2>&1
}
export -f run
cat $REPO/shortnames.txt | xargs -P 8 -I{} bash -c 'run {}'
echo PER COHORT F1 DONE
