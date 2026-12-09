#!/bin/bash
set -euo pipefail
R=/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2
P=/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-v212
# Gemma must not be contacted: clear credentials from this shell
unset GEMMA_USERNAME GEMMA_PASSWORD || true
cd $R/annotation
echo "sha256 before: $(date -Is)"
xargs -a run_config/study_paths.txt sha256sum > $R/manifest/input_h5ad_sha256_before.txt
echo "nextflow start: $(date -Is)"
nextflow run $P/main.nf -profile conda \
  -params-file run_config/params.v212.local.json \
  -c run_config/resources.config \
  --study_paths run_config/study_paths.txt \
  --outdir $R/annotation \
  -w /space/scratch/rschwartz_psyrerun_work -resume
echo "nextflow end: $(date -Is)"
xargs -a run_config/study_paths.txt sha256sum > $R/manifest/input_h5ad_sha256_after.txt
diff $R/manifest/input_h5ad_sha256_before.txt $R/manifest/input_h5ad_sha256_after.txt && echo "INPUTS UNCHANGED" || echo "INPUTS CHANGED"
echo DONE
