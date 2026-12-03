#!/bin/bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/./config/load_paths.sh"  # path roots: config/paths.env

cd ${REPO_ROOT}

F1_PATH="${REPO_ROOT}/source_data/label_metrics_stats_per_label.tsv"

echo "Running comparison-only: class level"
nextflow run main.nf \
    -params-file params.class.json \
    -profile conda \
    --outdir ./results \
    --f1_path "${F1_PATH}" \
    --skip_de_analysis \
    --pavlab_deseq_results "results/author_submitted_false/class/DESeq2/gemma/**tsv" \
    --author_label_deseq_results "results/author_submitted_true/class/DESeq2/gemma/**tsv" \
    -resume

echo "Running comparison-only: subclass level"
nextflow run main.nf \
    -params-file params.subclass.json \
    -profile conda \
    --outdir ./results \
    --f1_path "${F1_PATH}" \
    --skip_de_analysis \
    --pavlab_deseq_results "results/author_submitted_false/subclass/DESeq2/gemma/**tsv" \
    --author_label_deseq_results "results/author_submitted_true/subclass/DESeq2/gemma/**tsv" \
    -resume
