#!/bin/bash
# Per-study pseudobulks and per-cell-type aggregation, as results_v2.1.2_limma/scripts/build_pseudobulks.sh
# and merged_author_2026-11-09/scripts/run_merged_author.sh step 1, on the v2.2.0 labels and QC masks.
# Usage: 03_build_pseudobulks.sh <arm: pavlab_class|pavlab_subclass|author|author_merged> <set: 8|10>
# Per-study matrices are built once per arm (experiment_pseudobulks/<c>); the set picks the cohorts that are
# aggregated (ct_<set>/), so the 8-cohort set isolates the mask change and the 10-cohort set adds the donors.
source "$(dirname "$0")/config.sh"
ARM=$1; SET=$2
D=$OUT/pseudobulks/$ARM
mkdir -p $D/experiment_pseudobulks $D/ct_$SET $D/logs
export ARM D

build() {
  set -euo pipefail
  c=$1; d=$D/experiment_pseudobulks/$c; mkdir -p $d; cd $d
  [ -s ${c}_cell_counts.tsv ] && { echo "skip $c"; return 0; }
  a=$(ann $c)
  case $ARM in
    pavlab_*)      lab="--cta $a/predicted_celltypes/${c}_${ARM#pavlab_}_cell_type.tsv";;
    author)        lab="--author_labels_from_cell_id";;
    author_merged) lab="--author_labels_from_cell_id --label_map $MAP_SUB";;
  esac
  srun -p Normal -C thrd64 --mem=48G -c 2 -J psy220_pb_$c \
    $PY $REPO/bin/build_local_pseudobulks.py --h5ad $(h5 $c) $lab --mex_features $(mexf $c) $(rows $c) \
      --mask $a/qc/${c}_mask.tsv --nnz --study_name $c > $D/logs/build_$c.log 2>&1
}
export -f build
cohorts $SET | xargs -P 10 -I{} bash -c 'build {}'

# aggregate by cell type over the cohorts of the set (counts, then expressing cells per gene)
cd $D/ct_$SET
[ -s cell_counts.tsv ] && { echo "ct_$SET exists for $ARM"; exit 0; }
pbs=(); nnz=(); cc=()
for c in $(cohorts $SET); do
  pbs+=($D/experiment_pseudobulks/$c/${c}_aggregated_gemma.tsv.gz)
  nnz+=($D/experiment_pseudobulks/$c/${c}_nnz_gemma.tsv.gz)
  cc+=($D/experiment_pseudobulks/$c/${c}_cell_counts.tsv)
done
srun -p Normal -C thrd64 --mem=96G -c 2 -J psy220_agg_$ARM $PY $REPO/bin/aggregate_celltypes_gemma.py \
  --pseudobulk_matrices ${pbs[@]} --metadata_files $META > $D/logs/aggregate_counts_$SET.log 2>&1
srun -p Normal -C thrd64 --mem=96G -c 2 -J psy220_agg_$ARM $PY $REPO/bin/aggregate_celltypes_gemma.py \
  --pseudobulk_matrices ${nnz[@]} --input_suffix _nnz_gemma.tsv.gz --output_suffix _gene_ncells.tsv.gz \
  --metadata_files $META > $D/logs/aggregate_nnz_$SET.log 2>&1
awk 'FNR==1 && NR!=1 {next} {print}' ${cc[@]} > cell_counts.tsv
echo "built $ARM set $SET"
