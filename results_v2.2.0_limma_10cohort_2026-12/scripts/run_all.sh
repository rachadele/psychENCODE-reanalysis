#!/bin/bash
# Launcher, NOT yet run (waits for the eight-cohort v2.2.0 rerun, docs/pipeline_220_rerun_2026-12.md).
#   tmux new -s libd_isohub_dl "ANN8=... P220=... bash scripts/01_download_annotate.sh"
#   tmux new -s psy220_de      "ANN8=... P220=... bash scripts/run_all.sh"
# Steps after 01: preflight (stops on any failure), pseudobulks for four arms and both cohort sets,
# limma-voom DE for both sets, DESeq2 for the ten-cohort set, then comparisons, nulls and figures (05_downstream.sh).
source "$(dirname "$0")/config.sh"
L=$OUT/logs; mkdir -p $L
echo "start $(date -Is)" | tee -a $L/run_all.log
$PY $S/02a_remap_ann8.py > $L/remap.log 2>&1 || { echo "REMAP FAILED" | tee -a $L/run_all.log; exit 1; }
$PY $S/02_preflight.py > $L/preflight.log 2>&1 || { echo "PREFLIGHT FAILED, see $L/preflight.log" | tee -a $L/run_all.log; exit 1; }
for SET in 8 10; do
  for ARM in pavlab_class pavlab_subclass author author_merged; do
    bash $S/03_build_pseudobulks.sh $ARM $SET >> $L/run_all.log 2>&1
  done
  bash $S/04_run_de.sh $SET limma_voom >> $L/run_all.log 2>&1
done
bash $S/04_run_de.sh 10 deseq2 >> $L/run_all.log 2>&1
for SET in 10 8; do bash $S/05_downstream.sh $SET >> $L/run_all.log 2>&1; done
$PY $S/07_compare_figs.py >> $L/run_all.log 2>&1
$PY $S/06_numbers.py > $L/numbers.log 2>&1
echo "ALL DONE $(date -Is)" | tee -a $L/run_all.log
