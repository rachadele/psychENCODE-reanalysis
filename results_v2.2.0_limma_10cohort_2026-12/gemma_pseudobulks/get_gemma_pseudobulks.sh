#!/bin/bash
# LIBD and IsoHuB Gemma pseudobulks, with the command of modules/local/get_gemma_pseudobulks (GET_GEMMA_PSEUDOBULKS)
# that produced the eight cohorts' files in results/author_submitted_false/class/experiment_pseudobulks/gemma.
# That run used --aggregate-by-cell-type-assignment sc-pipeline-2.0.0-class; these two have no 2.0.0 CTA, so the
# class CTA they do have is used. Only the Probe/Sequence gene rows are used downstream. Read only; one at a time.
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
for e in LIBD IsoHuB; do
  cd $D/$e
  [ -s ${e}_aggregated_gemma.tsv.gz ] && continue
  gemma-cli-staging getSingleCellDataMatrix -e $e --aggregate-by-assay \
    --aggregate-by-cell-type-assignment sc-pipeline-2.2.0-rf-census20240701-refb4f77c-n500-cutoff0-class \
    --output-file ${e}_aggregated_gemma.tsv.gz </dev/null > $D/logs/$e.log 2>&1
  sleep 30
done
echo DONE
