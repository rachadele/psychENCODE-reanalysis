#!/bin/bash
# Subclassvascleuk rerun (Rachel, 2026-12-13): identical to results_subclassvasc_limma_10cohort_2026-12-09/scripts/config.sh
# except OUT, WORK and the label map. The pipeline subclass label file in annotation_overlay/ is the subclassvascleuk one
# (results_subclassvascleuk_2026-12-13/rowid: subclassvasc with B cell, T cell, macrophage, myeloid cell -> leukocyte);
# MAP_SUB maps author Immune -> leukocyte. META, gene rows and h5ads are the v2.2.0 run's (read only).
set -euo pipefail
ROOT=/space/grp/rschwartz/rschwartz
REPO=$ROOT/psychENCODE-reanalysis
OLDOUT=$REPO/results_v2.2.0_limma_10cohort_2026-12
OUT=$REPO/results_subclassvascleuk_limma_10cohort_2026-12-13
S=$OUT/scripts
CODE=$OUT/code
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
ANN8=/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.2.0_gemma_2026-12/annotation   # record only
P220=/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-v220-release                               # record only
GGD=$ROOT/get_gemma_data.nf
H5_8=${H5_8:-$GGD/psychencode.txt_author_false_process_samples_false/h5ad}
MEX_8=$GGD/all_homo_sapiens_samples/mex
DL2=$GGD/psychencode_libd_isohub.txt_author_false_process_samples_false
H5_2=$DL2/h5ad
MEX_2=$DL2/mex
ANN2=$OLDOUT/annotation
OLDPB=$REPO/results/author_submitted_false/class/experiment_pseudobulks/gemma
META=$OLDOUT/meta
MAP_SUB=$OUT/assets/author_to_pipeline_map.subclass.json
COHORTS_8=$REPO/shortnames.txt
COHORTS_2=$S/psychencode_libd_isohub.txt
COHORTS_10=$OUT/cohorts_10.txt
WORK=/space/scratch/rschwartz_psyrerun_work/subclassvascleuk_10cohort_2026-12-13
{ cat $COHORTS_8; echo; cat $COHORTS_2; } | grep -v "^$" > $COHORTS_10

is_new() { grep -qx "$1" $COHORTS_2; }
h5()   { if is_new $1; then echo $H5_2/$1/$1.h5ad; else echo $H5_8/$1/$1.h5ad; fi; }
ann()  { echo $OUT/annotation_overlay/$1; }
mexf() { local d; if is_new $1; then d=$MEX_2/$1; else d=$MEX_8/$1; fi; echo $d/$(ls $d | head -1)/features.tsv.gz; }
rows() { if is_new $1; then echo "--gemma_rows $OLDOUT/gemma_pseudobulks/$1/${1}_aggregated_gemma.tsv.gz"; else echo "--gemma_rows $OLDPB/$1/${1}_aggregated_gemma.tsv.gz"; fi; }
cohorts() { case $1 in 8) cat $COHORTS_8;; 10) cat $COHORTS_10;; *) echo "set must be 8 or 10" >&2; exit 2;; esac; }
export -f is_new h5 ann mexf rows
export ROOT REPO OLDOUT OUT S CODE PY GGD H5_8 MEX_8 DL2 H5_2 MEX_2 ANN2 ANN8 P220 OLDPB META MAP_SUB COHORTS_2 COHORTS_8 COHORTS_10 WORK
