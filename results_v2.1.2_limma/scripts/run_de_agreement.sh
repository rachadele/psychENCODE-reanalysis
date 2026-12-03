#!/bin/bash
# DE agreement vs benchmark F1, CMC F1 and cell support, subclass level (Figure 4 of sc-manuscript).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
REPO=${REPO_ROOT}
R=$REPO/results_v2.1.2_limma
ANN=$REPO/results_v2.1.2/annotation/CMC
cd $REPO/bin
PYTHONNOUSERSITE=1 ${CONDA_ENVS}/scanpyenv/bin/python de_agreement_vs_annotation.py \
  --combined_corr $R/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv \
  --params $REPO/params.subclass.json --label_map $REPO/assets/author_to_pipeline_map.subclass.json \
  --benchmark_f1 $R/benchmark_f1/label_f1_scvi_rf_whole_cortex_500_cutoff0.tsv \
  --h5ad ${WORKSPACE}/get_gemma_data.nf/psychencode.txt_author_false_process_samples_false/h5ad/CMC/CMC.h5ad \
  --cta $ANN/predicted_celltypes/CMC_subclass_cell_type.tsv --mask $ANN/qc/CMC_mask.tsv \
  --author_cell_counts $R/pseudobulks/author/ct_pseudobulks/cell_counts.tsv \
  --pipeline_cell_counts $R/pseudobulks/pavlab_subclass/ct_pseudobulks/cell_counts.tsv \
  --null_dir ${WORKSPACE}/benchmark-post-hoc/de_permutation_null \
  --per_cohort_dir $R/de_agreement_vs_annotation/per_cohort --meta_dir $REPO/gemma/metadata \
  --study CMC --level subclass --outdir $R/de_agreement_vs_annotation --qa_dir /scratch/claude-30130/-space-grp-rschwartz-rschwartz-benchmark-tracking/a02ca2e1-e63d-498a-9a25-e399adba1f6a/scratchpad/fig4_qa
echo DE AGREEMENT DONE
