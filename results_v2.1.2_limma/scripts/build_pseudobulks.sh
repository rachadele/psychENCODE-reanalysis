#!/bin/bash
# Per-study local pseudobulks (bin/build_local_pseudobulks.py, QC mask applied, --nnz) and their
# per-cell-type aggregation (bin/aggregate_celltypes_gemma.py) for one arm.
# Usage: build_pseudobulks.sh <arm: pavlab_class|pavlab_subclass|author|author_nomask>
#   author_nomask: author labels, no mask, no nnz; only to check the cell_id labels against
#   the Gemma author-label pseudobulks of the earlier run.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
ARM=$1
REPO=${REPO_ROOT}
OUT=$REPO/results_v2.1.2_limma/pseudobulks/$ARM
ANN=$REPO/results_v2.1.2/annotation
H5=${WORKSPACE}/get_gemma_data.nf/psychencode.txt_author_false_process_samples_false/h5ad
MEX=${WORKSPACE}/get_gemma_data.nf/all_homo_sapiens_samples/mex
OLDPB=$REPO/results/author_submitted_false/class/experiment_pseudobulks/gemma
PY=${CONDA_ENVS}/scanpyenv/bin/python
mkdir -p $OUT/experiment_pseudobulks $OUT/ct_pseudobulks $OUT/logs
export PYTHONNOUSERSITE=1

build() {
  c=$1
  d=$OUT/experiment_pseudobulks/$c; mkdir -p $d; cd $d
  [ -s ${c}_aggregated_gemma.tsv.gz ] && { echo "skip $c"; return 0; }
  feat=$MEX/$c/$(ls $MEX/$c | head -1)/features.tsv.gz
  case $ARM in
    pavlab_*) lab="--cta $ANN/$c/predicted_celltypes/${c}_${ARM#pavlab_}_cell_type.tsv";;
    author*)  lab="--author_labels_from_cell_id";;
  esac
  extra="--mask $ANN/$c/qc/${c}_mask.tsv --nnz"; [ "$ARM" = author_nomask ] && extra=""
  srun -p Normal -C thrd64 --mem=48G -c 2 -J psylimma_pb_$c \
    $PY $REPO/bin/build_local_pseudobulks.py --h5ad $H5/$c/$c.h5ad $lab \
      --mex_features $feat --gemma_rows $OLDPB/$c/${c}_aggregated_gemma.tsv.gz \
      $extra --study_name $c > $OUT/logs/build_$c.log 2>&1
}
export -f build; export OUT ANN H5 MEX OLDPB PY REPO ARM
cat $REPO/shortnames.txt | xargs -P 8 -I{} bash -c 'build {}'
[ "$ARM" = author_nomask ] && { echo "built $ARM"; exit 0; }

# combine by cell type (as AGGREGATE_CELLTYPES_GEMMA), counts and expressing cells per gene
cd $OUT/ct_pseudobulks
srun -p Normal -C thrd64 --mem=96G -c 2 -J psylimma_agg_$ARM \
  $PY $REPO/bin/aggregate_celltypes_gemma.py \
  --pseudobulk_matrices $OUT/experiment_pseudobulks/*/*_aggregated_gemma.tsv.gz \
  --metadata_files $REPO/gemma/metadata > $OUT/logs/aggregate_counts.log 2>&1
srun -p Normal -C thrd64 --mem=96G -c 2 -J psylimma_agg_$ARM \
  $PY $REPO/bin/aggregate_celltypes_gemma.py \
  --pseudobulk_matrices $OUT/experiment_pseudobulks/*/*_nnz_gemma.tsv.gz \
  --input_suffix _nnz_gemma.tsv.gz --output_suffix _gene_ncells.tsv.gz \
  --metadata_files $REPO/gemma/metadata > $OUT/logs/aggregate_nnz.log 2>&1
# one cell_counts.tsv for all studies (header once)
awk 'FNR==1 && NR!=1 {next} {print}' $OUT/experiment_pseudobulks/*/*_cell_counts.tsv > $OUT/ct_pseudobulks/cell_counts.tsv
echo "built $ARM"
