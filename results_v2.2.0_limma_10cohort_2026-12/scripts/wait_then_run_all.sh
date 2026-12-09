#!/bin/bash
# Waits until the eight-cohort v2.2.0 rerun has published predicted cell types and QC for every cohort
# (ANN8) and LIBD/IsoHuB are annotated (ANN2), plus 15 min without file changes, then runs run_all.sh.
# Run in tmux session psy220_de. Polls every 5 min; gives up after 48 h.
source "$(dirname "$0")/config.sh"
L=$OUT/logs; mkdir -p $L
ready() {
  for c in $(cat $COHORTS_10); do
    is_new $c && a=$ANN2/$c || a=$ANN8/$c
    for f in predicted_celltypes/${c}_class_cell_type.tsv predicted_celltypes/${c}_subclass_cell_type.tsv \
             predicted_celltypes/${c}_family_cell_type.tsv qc/${c}_mask.tsv qc/${c}_clc.tsv; do
      [ -s $a/$f ] || return 1
    done
  done
  # nothing in the annotation outputs changed in the last 15 min
  [ -z "$(find $ANN8/*/predicted_celltypes $ANN8/*/qc $ANN2/*/predicted_celltypes $ANN2/*/qc -maxdepth 1 -type f -mmin -15 2>/dev/null)" ]
}
for i in $(seq 576); do
  if ready; then echo "inputs ready $(date -Is)" | tee -a $L/run_all.log; exec bash $S/run_all.sh; fi
  sleep 300
done
echo "gave up waiting $(date -Is)" | tee -a $L/run_all.log; exit 1
