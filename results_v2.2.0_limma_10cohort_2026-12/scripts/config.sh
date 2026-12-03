#!/bin/bash
# Shared paths for the v2.2.0 ten-cohort run (docs/relaunch_libd_isohub_2026-12.md). Sourced by every step.
# Required from the caller (set once the eight-cohort v2.2.0 rerun has finished,
# docs/pipeline_220_rerun_2026-12.md):
#   ANN8  annotation outdir of that rerun, laid out <ANN8>/<c>/predicted_celltypes/<c>_<level>_cell_type.tsv
#         and <ANN8>/<c>/qc/<c>_mask.tsv
#   P220  sc-annotation-pipeline checkout that rerun used (LIBD and IsoHuB are annotated with the same one)
# Optional: H5_8 if that rerun read other h5ads than the v2.1.2 run did.
set -euo pipefail
: "${ANN8:?set ANN8 to the v2.2.0 annotation outdir of the eight-cohort rerun}"
: "${P220:?set P220 to the sc-annotation-pipeline checkout used for the eight-cohort rerun}"
ROOT=/space/grp/rschwartz/rschwartz
REPO=$ROOT/psychENCODE-reanalysis
OUT=$REPO/results_v2.2.0_limma_10cohort_2026-12
S=$OUT/scripts
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
export PYTHONNOUSERSITE=1
GGD=$ROOT/get_gemma_data.nf
H5_8=${H5_8:-$GGD/psychencode.txt_author_false_process_samples_false/h5ad}
MEX_8=$GGD/all_homo_sapiens_samples/mex
DL2=$GGD/psychencode_libd_isohub.txt_author_false_process_samples_false   # new; written by 01_download_annotate.sh
H5_2=$DL2/h5ad
MEX_2=$DL2/mex
ANN2=$OUT/annotation                    # LIBD, IsoHuB
OLDPB=$REPO/results/author_submitted_false/class/experiment_pseudobulks/gemma   # Probe/Sequence rows, eight cohorts only
META=$OUT/meta                          # ten <c>_sample_meta.tsv
MAP_SUB=$REPO/assets/author_to_pipeline_map.subclass.json
COHORTS_8=$REPO/shortnames.txt
COHORTS_2=$S/psychencode_libd_isohub.txt
COHORTS_10=$OUT/cohorts_10.txt
WORK=/space/scratch/rschwartz_psyrerun_work/v220_10cohort_2026-12
{ cat $COHORTS_8; echo; cat $COHORTS_2; } | grep -v "^$" > $COHORTS_10   # shortnames.txt lacks a final newline

is_new() { grep -qx "$1" $COHORTS_2; }
h5()   { if is_new $1; then echo $H5_2/$1/$1.h5ad; else echo $H5_8/$1/$1.h5ad; fi; }
ann()  { if is_new $1; then echo $ANN2/$1; else echo $OUT/annotation_ann8_rowid/$1; fi; }   # ANN8 re-keyed to h5ad rows by 02a_remap_ann8.py
mexf() { local d; if is_new $1; then d=$MEX_2/$1; else d=$MEX_8/$1; fi; echo $d/$(ls $d | head -1)/features.tsv.gz; }
# gene rows (Probe -> "SYMBOL [NCBI ID=..] ...") from each cohort's own Gemma pseudobulk, made with the
# GET_GEMMA_PSEUDOBULKS command (eight cohorts: results/...; LIBD, IsoHuB: gemma_pseudobulks/, 2026-12-03)
rows() { if is_new $1; then echo "--gemma_rows $OUT/gemma_pseudobulks/$1/${1}_aggregated_gemma.tsv.gz"; else echo "--gemma_rows $OLDPB/$1/${1}_aggregated_gemma.tsv.gz"; fi; }
cohorts() { case $1 in 8) cat $COHORTS_8;; 10) cat $COHORTS_10;; *) echo "set must be 8 or 10" >&2; exit 2;; esac; }
export -f is_new h5 ann mexf rows
export ROOT REPO OUT S PY GGD H5_8 MEX_8 DL2 H5_2 MEX_2 ANN2 ANN8 P220 OLDPB META MAP_SUB COHORTS_2 COHORTS_8 COHORTS_10 WORK
