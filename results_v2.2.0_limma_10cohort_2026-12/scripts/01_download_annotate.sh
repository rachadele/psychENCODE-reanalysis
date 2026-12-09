#!/bin/bash
# LIBD (Gemma 120840) and IsoHuB (120839): download through get_gemma_data.nf (new outdir), then annotate
# with the same sc-annotation-pipeline commit and params as the eight-cohort v2.2.0 rerun, Gemma off.
# Run in tmux session libd_isohub_dl. Writes only $DL2, $ANN2, $META and $OUT/logs.
source "$(dirname "$0")/config.sh"
mkdir -p $OUT/logs $ANN2 $META

# the commit must carry the Ensembl-id mito rule (some commits labelled 2.2.0 do not)
grep -q flag_mito_genes $P220/bin/qc_utils.py || { echo "P220 lacks the v2.2.0 mito fix: $P220" >&2; exit 1; }
git -C $P220 rev-parse HEAD > $OUT/logs/annotation_commit.txt

# credentials: honour pre-set env vars; otherwise stop (lab rule: OS keystore, never files or pastes)
if [ -z "${GEMMA_USERNAME:-}" ] || [ -z "${GEMMA_PASSWORD:-}" ]; then
  echo "GEMMA_USERNAME/GEMMA_PASSWORD not set; export them from the keystore (e.g. pass) before running" >&2; exit 1
fi

# 1. download (two studies; get_gemma_data.nf names its outdir after the list file)
if [ ! -s $H5_2/IsoHuB/IsoHuB.h5ad ] || [ ! -s $H5_2/LIBD/LIBD.h5ad ]; then
  cd $GGD
  trap 'rm -rf $WORK/download' EXIT   # its work files hold the credentials on command lines; removed on any exit
  nextflow run $GGD/main.nf -profile conda --study_names $COHORTS_2 \
    -w $WORK/download -resume > $OUT/logs/download.log 2>&1
  rm -rf $WORK/download        # its work files hold the credentials on command lines
fi
for c in LIBD IsoHuB; do cp -n $DL2/metadata/$c/${c}_sample_meta.tsv $META/; done
for f in $REPO/gemma/metadata/*_sample_meta.tsv; do cp -n $f $META/; done
unset GEMMA_USERNAME GEMMA_PASSWORD

# 2. annotation, as results_v2.1.2/annotation/run_config/run_annotation.sh (Gemma not contacted)
for c in LIBD IsoHuB; do echo $H5_2/$c/$c.h5ad; done > $ANN2/study_paths.txt
xargs -a $ANN2/study_paths.txt sha256sum > $OUT/logs/input_h5ad_sha256_before.txt
cd $ANN2
nextflow run $P220/main.nf -profile conda \
  -params-file $REPO/results_v2.1.2/annotation/run_config/params.v212.local.json \
  -c $REPO/results_v2.1.2/annotation/run_config/resources.config \
  --study_paths $ANN2/study_paths.txt --outdir $ANN2 \
  -w $WORK/annotation -resume > $OUT/logs/annotation.log 2>&1
xargs -a $ANN2/study_paths.txt sha256sum > $OUT/logs/input_h5ad_sha256_after.txt
diff $OUT/logs/input_h5ad_sha256_before.txt $OUT/logs/input_h5ad_sha256_after.txt && echo "INPUTS UNCHANGED"
echo "DOWNLOAD+ANNOTATION DONE $(date -Is)"
