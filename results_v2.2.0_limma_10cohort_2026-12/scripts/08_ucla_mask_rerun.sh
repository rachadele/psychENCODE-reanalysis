#!/bin/bash
# UCLA-ASD mask correction (2026-12-03). The v2.2.0 UCLA-ASD doublet calls (1,467 -> 133) came from scrublet run on
# pooled samples, triggered by the 5-cell sample 1203497. Rachel approved dropping that sample and rerunning
# UCLA-ASD QC per sample; the new mask lands in $ANN8/UCLA-ASD/qc_drop1203497/.
# This script waits for run_all.sh to end and for that mask (stable 15 min), then:
#   1. moves the run's outputs that used the old UCLA-ASD mask to $OUT/provisional_pooled_scrublet/ (and the
#      author-de-comparison side to $O_ROOT/provisional_pooled_scrublet/), so nothing is overwritten;
#   2. re-keys UCLA-ASD with the new mask (QC_OVERRIDE) and reruns run_all.sh: per-study pseudobulks are rebuilt
#      for UCLA-ASD only (the other cohorts' are reused), ct_8/ct_10 are re-aggregated, DE (-resume) and
#      downstream rerun for both cohort sets.
# Run in tmux session psy220_ucla. Polls every 5 min; gives up after 72 h.
source "$(dirname "$0")/config.sh"
L=$OUT/logs; mkdir -p $L; C=UCLA-ASD; SUB=qc_drop1203497
O_ROOT=$ROOT/psychENCODE-reanalysis/author_de_comparison/results_v2.2.0_limma_10cohort_2026-12
PROV=$OUT/provisional_pooled_scrublet
note() { echo "$1 $(date -Is)" | tee -a $L/ucla_rerun.log; }
run_done() { grep -q "^EXIT=" $L/run_all.out 2>/dev/null; }   # psy220_de writes EXIT=<rc> when run_all.sh ends
mask_ready() { [ -s $ANN8/$C/$SUB/${C}_mask.tsv ] && [ -z "$(find $ANN8/$C/$SUB -type f -mmin -15)" ]; }
for i in $(seq 864); do
  if run_done && [ ! -e $PROV ] && [ ! -e $OUT/PROVISIONAL_UCLA-ASD.txt ]; then
    printf "UCLA-ASD-dependent outputs here used the pooled-scrublet v2.2.0 mask (%s/%s/qc/%s_mask.tsv).\nThey are provisional until 08_ucla_mask_rerun.sh reruns them with %s/%s/%s.\n" \
      $ANN8 $C $C $ANN8 $C $SUB | tee $OUT/PROVISIONAL_UCLA-ASD.txt > $O_ROOT/PROVISIONAL_UCLA-ASD.txt
    note "run ended before new mask; outputs marked provisional"
  fi
  run_done && mask_ready && break
  sleep 300
done
run_done && mask_ready || { note "gave up waiting"; exit 1; }
note "new mask ready: $(sha256sum $ANN8/$C/$SUB/${C}_mask.tsv)"
mkdir -p $PROV/pseudobulks $O_ROOT/provisional_pooled_scrublet
for d in de_8cohort de_10cohort figures numbers_old_vs_new.tsv; do [ -e $OUT/$d ] && mv $OUT/$d $PROV/; done
mv $OUT/checks/remap_$C.json $PROV/ 2>/dev/null; cp $OUT/checks/preflight.json $PROV/ 2>/dev/null
for a in $OUT/pseudobulks/*/; do
  an=$(basename $a); mkdir -p $PROV/pseudobulks/$an/experiment_pseudobulks
  [ -e $a/experiment_pseudobulks/$C ] && mv $a/experiment_pseudobulks/$C $PROV/pseudobulks/$an/experiment_pseudobulks/
  for s in ct_8 ct_10; do [ -e $a/$s ] && mv $a/$s $PROV/pseudobulks/$an/; done
done
for d in de_8cohort de_10cohort; do [ -e $O_ROOT/$d ] && mv $O_ROOT/$d $O_ROOT/provisional_pooled_scrublet/; done
rm -f $OUT/PROVISIONAL_UCLA-ASD.txt $O_ROOT/PROVISIONAL_UCLA-ASD.txt
note "provisional outputs moved to $PROV; rerunning"
export QC_OVERRIDE=$C=$SUB
bash $S/run_all.sh > $L/run_all_ucla.out 2>&1; rc=$?
note "rerun EXIT=$rc"
