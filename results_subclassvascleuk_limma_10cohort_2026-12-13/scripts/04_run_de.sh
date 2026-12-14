#!/bin/bash
# Stage 1 DE through the pipeline (GEMMA_DE_ANALYSIS with local cell-type pseudobulks), as
# results_v2.1.2_limma/scripts/run_de.sh and run_merged_author.sh step 2. Model, contrasts and PMI
# imputation unchanged (bin/limma_voom_analysis.R, bin/DESeq2_analysis.R).
# Usage: 04_run_de.sh <set: 8|10> <method: limma_voom|deseq2>
#   Both arms at class and subclass, plus the merged author arm at subclass. DESeq2 now covers the
#   pipeline arm too (the v2.1.2 run linked it from results_v2.1.2/qc_masked, whose masks no longer apply).
source "$(dirname "$0")/config.sh"
SET=$1; M=$2
PB=$OUT/pseudobulks; R=$OUT/de_${SET}cohort
mkdir -p $R/nf_run_$M $R/merged && cd $R/nf_run_$M
for L in ${LEVELS:-class subclass}; do
  nextflow run $REPO/main.nf -params-file $OUT/params.$L.json -profile conda \
    -c $REPO/results_v2.1.2_limma/scripts/slurm.config --outdir $R --skip_comparison --de_method $M \
    --study_names $( [ $SET = 8 ] && echo $COHORTS_8 || echo $COHORTS_10 ) --gemma_meta_dir $META \
    --pavlab_ct_pseudobulks $PB/pavlab_$L/ct_$SET --author_ct_pseudobulks $PB/author/ct_$SET \
    -w $WORK/de_${SET}_$M -resume > $R/nf_run_$M/nf_$L.log 2>&1
done
# merged author arm (21 groups; pipeline arm skipped: no local directory given)
cd $R/merged
nextflow run $REPO/main.nf -params-file $OUT/params.subclass.json -profile conda \
  -c $REPO/results_v2.1.2_limma/scripts/slurm.config --outdir $R/merged --skip_comparison --de_method $M \
  --study_names $( [ $SET = 8 ] && echo $COHORTS_8 || echo $COHORTS_10 ) --gemma_meta_dir $META \
  --author_ct_pseudobulks $PB/author_merged/ct_$SET \
  -w $WORK/de_${SET}_${M}_merged -resume > $R/merged/nf_$M.log 2>&1
echo "DE DONE set $SET $M $(date -Is)"
