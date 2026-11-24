#!/bin/bash
# Pipeline comparison stage (GEMMA_COMPARISON, --skip_de_analysis) on the limma-voom QC-masked arms:
# pipeline-label vs author-label, both from results_v2.1.2_limma. Mirrors results_v2.1.2/scripts/run_comparison_v212.sh.
# Writes results_v2.1.2_limma/comparison/{class,subclass}/{all_corr,average_corr,de_overlap}.
# Heatmaps carry the benchmark F1 of each pipeline label: human CMC-only three-classifier
# evaluation_summary.nf run, scVI random forest, whole cortex, 500 cells per type, cutoff 0
# (the pipeline's human default), extracted to benchmark_f1/ first.
set -euo pipefail
REPO=/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis
R=$REPO/results_v2.1.2_limma
E=/space/grp/rschwartz/rschwartz/evaluation_summary.nf/2024-07-01/homo_sapiens_three_classifier_cmc_only
F1=$R/benchmark_f1/label_f1_scvi_rf_whole_cortex_500_cutoff0.tsv
/home/rschwartz/anaconda3/envs/scanpyenv/bin/python $REPO/bin/extract_benchmark_f1.py \
  --label_summary $E/100/dataset_id/SCT/gap_false/aggregated_results/files/label_results_summary.tsv.gz \
  --run_manifest $E/manifest.json \
  --method scvi_rf --reference "whole cortex" --subsample_ref 500 --cutoff 0 --out $F1
mkdir -p $R/comparison_run && cd $R/comparison_run
for L in class subclass; do
  nextflow run $REPO/main.nf -params-file $REPO/params.$L.json -profile conda \
    --outdir $R --skip_de_analysis --f1_path $F1 \
    --pavlab_deseq_results "$R/author_submitted_false/$L/limma_voom/gemma/**tsv" \
    --author_label_deseq_results "$R/author_submitted_true/$L/limma_voom/gemma/**tsv" \
    -w /space/scratch/rschwartz_psyrerun_work/comparison_limma -resume
done
echo COMPARISON FIGS DONE
