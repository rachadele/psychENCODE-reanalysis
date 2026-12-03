#!/bin/bash
# Stage 2 (GEMMA_COMPARISON) of psychENCODE-reanalysis: v2.1.2 pipeline-label DE vs the unchanged
# author-label DE (results/author_submitted_true). Usage: run_comparison_v212.sh [nomask|mask]
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
VARIANT=${1:-nomask}
REPO=${REPO_ROOT}
R=$REPO/results_v2.1.2; [ "$VARIANT" = mask ] && R=$R/qc_masked
mkdir -p $R/comparison_run && cd $R/comparison_run
for L in class subclass; do
  nextflow run $REPO/main.nf -params-file $REPO/params.$L.json -profile conda \
    --outdir $R --skip_de_analysis \
    --pavlab_deseq_results "$R/author_submitted_false/$L/DESeq2/gemma/**tsv" \
    --author_label_deseq_results "$REPO/results/author_submitted_true/$L/DESeq2/gemma/**tsv" \
    -w ${SCRATCH_WORK}/comparison_$VARIANT -resume
done
echo COMPARISON DONE
