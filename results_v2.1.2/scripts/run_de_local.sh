#!/bin/bash
# Stage 1 of psychENCODE-reanalysis (GEMMA branch, gemma-mode DESeq2) on local pseudobulks built
# from the v2.1.2 annotations. Same scripts and arguments as modules AGGREGATE_CELLTYPES_GEMMA and
# DESEQ2_ANALYSIS_GEMMA; only GET_GEMMA_PSEUDOBULKS is replaced by bin/build_local_pseudobulks.py.
# Usage: run_de_local.sh <level: class|subclass> <variant: nomask|mask>
set -euo pipefail
LEVEL=$1; VARIANT=$2
REPO=/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis
R=$REPO/results_v2.1.2
ANN=$R/annotation
H5=/space/grp/rschwartz/rschwartz/get_gemma_data.nf/psychencode.txt_author_false_process_samples_false/h5ad
MEX=/space/grp/rschwartz/rschwartz/get_gemma_data.nf/all_homo_sapiens_samples/mex
OLDPB=$REPO/results/author_submitted_false/class/experiment_pseudobulks/gemma
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
RS=/home/rschwartz/anaconda3/envs/r4.3/bin/Rscript
if [ "$VARIANT" = nomask ]; then OUT=$R/author_submitted_false/$LEVEL; else OUT=$R/qc_masked/author_submitted_false/$LEVEL; fi
mkdir -p $OUT/experiment_pseudobulks/local $OUT/ct_pseudobulks/local $OUT/DESeq2/gemma $OUT/logs
export PYTHONNOUSERSITE=1

# 1. per-study pseudobulks (one slurm job each)
build() {
  c=$1
  d=$OUT/experiment_pseudobulks/local/$c; mkdir -p $d; cd $d
  [ -s ${c}_aggregated_gemma.tsv.gz ] && { echo "skip $c"; return 0; }
  feat=$MEX/$c/$(ls $MEX/$c | head -1)/features.tsv.gz
  mask=""; [ "$VARIANT" = mask ] && mask="--mask $ANN/$c/qc/${c}_mask.tsv"
  srun -p Normal -C thrd64 --mem=48G -c 2 -J psypb_$c \
    $PY $REPO/bin/build_local_pseudobulks.py --h5ad $H5/$c/$c.h5ad \
      --cta $ANN/$c/predicted_celltypes/${c}_${LEVEL}_cell_type.tsv \
      --mex_features $feat --gemma_rows $OLDPB/$c/${c}_aggregated_gemma.tsv.gz \
      $mask --study_name $c > $OUT/logs/build_$c.log 2>&1
}
export -f build; export OUT ANN H5 MEX OLDPB PY REPO VARIANT LEVEL
cat $REPO/shortnames.txt | xargs -P 8 -I{} bash -c 'build {}'

# 2. combine by cell type (AGGREGATE_CELLTYPES_GEMMA)
cd $OUT/ct_pseudobulks/local
$PY $REPO/bin/aggregate_celltypes_gemma.py \
  --pseudobulk_matrices $OUT/experiment_pseudobulks/local/*/*_aggregated_gemma.tsv.gz \
  --metadata_files $REPO/gemma/metadata > $OUT/logs/aggregate_celltypes.log 2>&1

# 3. DESeq2 per cell type (DESEQ2_ANALYSIS_GEMMA, filter_genes false)
de() {
  f=$1; ct=$(basename $f _pseudobulk_matrix.tsv.gz)
  d=$OUT/DESeq2/gemma/$ct; mkdir -p $d; cd $d
  ls */*_results.tsv >/dev/null 2>&1 && { echo "skip $ct"; return 0; }
  srun -p Normal -C thrd64 --mem=24G -c 1 -J psyde_$ct \
    $RS $REPO/bin/DESeq2_analysis.R --pseudobulk_matrix $f --metadata $REPO/gemma/metadata \
      --mode gemma --cell_type $ct > $OUT/logs/deseq2_$ct.log 2>&1 || echo "DESeq2 FAILED: $ct"
}
export -f de; export RS
ls $OUT/ct_pseudobulks/local/*/*_pseudobulk_matrix.tsv.gz | xargs -P 10 -I{} bash -c 'de {}'
echo "DE done $LEVEL $VARIANT"
