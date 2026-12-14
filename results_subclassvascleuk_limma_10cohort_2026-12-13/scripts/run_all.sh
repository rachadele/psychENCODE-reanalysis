#!/bin/bash
# Subclassvascleuk rerun, ten-cohort set only (as the 2026-12-09 subclassvasc run). Run in tmux session leuk_de.
# Rebuilt: pavlab_subclass (subclassvascleuk labels) and author_merged (author types merged by the subclassvascleuk map)
# pseudobulks. Reused read-only (symlinks): pavlab_class and author ct_10 of the old run (inputs unchanged).
# Then limma-voom and DESeq2 DE (both levels, as the old run), and 05_downstream.sh 10.
source "$(dirname "$0")/config.sh"
L=$OUT/logs; mkdir -p $L $OUT/pseudobulks/pavlab_class $OUT/pseudobulks/author
echo "start $(date -Is)" | tee -a $L/run_all.log
ln -sfn $OLDOUT/pseudobulks/pavlab_class/ct_10 $OUT/pseudobulks/pavlab_class/ct_10
ln -sfn $OLDOUT/pseudobulks/author/ct_10 $OUT/pseudobulks/author/ct_10
for ARM in pavlab_subclass author_merged; do
  bash $S/03_build_pseudobulks.sh $ARM 10 >> $L/run_all.log 2>&1
  echo "pseudobulks $ARM done $(date -Is)" | tee -a $L/run_all.log
done
bash $S/04_run_de.sh 10 limma_voom >> $L/run_all.log 2>&1
bash $S/04_run_de.sh 10 deseq2 >> $L/run_all.log 2>&1
bash $S/05_downstream.sh 10 >> $L/run_all.log 2>&1
echo "ALL DONE $(date -Is)" | tee -a $L/run_all.log
