#!/bin/bash
# Stage 1 through the pipeline (GEMMA_DE_ANALYSIS with local cell-type pseudobulks), both levels.
# Usage: run_de.sh <de_method: limma_voom|deseq2>
#   limma_voom: both arms. deseq2: author arm only (masked pipeline-label DESeq2 already exists in
#   results_v2.1.2/qc_masked and is linked in after a check that its input matrices are identical).
# The author-label pseudobulks do not depend on level, so the subclass run reuses the class tasks.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../../config/load_paths.sh"  # path roots: config/paths.env
M=$1
REPO=${REPO_ROOT}
R=$REPO/results_v2.1.2_limma
PB=$R/pseudobulks
mkdir -p $R/nf_run_$M && cd $R/nf_run_$M
for L in class subclass; do
  pav=""; [ "$M" = limma_voom ] && pav="--pavlab_ct_pseudobulks $PB/pavlab_$L/ct_pseudobulks"
  nextflow run $REPO/main.nf -params-file $REPO/params.$L.json -profile conda \
    -c $R/scripts/slurm.config --outdir $R --skip_comparison --de_method $M \
    $pav --author_ct_pseudobulks $PB/author/ct_pseudobulks \
    -w ${SCRATCH_WORK}/limma_$M -resume
done
echo "DE DONE $M"
