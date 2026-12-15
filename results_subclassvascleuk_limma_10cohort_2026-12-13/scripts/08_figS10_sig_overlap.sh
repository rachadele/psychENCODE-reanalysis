#!/bin/bash
# Preview of Figure S10 with the significant-gene overlap panel (Rachel, 2026-12-14): the Figure 4B analysis
# and format against the published Emani et al. lists (our-label DE vs published, with the mismatched-type and
# size-matched nulls of de_10cohort/merged/sig_overlap), drawn as panel B on the heatmap's columns (old B, C
# become C, D). Same inputs and call as step 8 of 05_downstream.sh plus --sig_overlap_dir and --out_png.
# Code: code/pade_figS10sigoverlap = code/pade with compare_de_results.py extended (draw_sig_overlap_pub,
#  --sig_overlap_dir, --out_png; a preview run writes only the PNG and its layout QA).
# Writes de_10cohort/figures/figS10_with_sig_overlap_preview.png. Does not touch the installed S10.
# Run after $M/sig_overlap/sig_overlap.py (nulls) and sig_overlap_per_type.py (per-type nulls, per_type_null.tsv).
set -euo pipefail
source "$(dirname "$0")/config.sh"
R=$OUT/de_10cohort; M=$R/merged; FIG=$R/figures; LOG=$R/logs
O=$REPO/author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_10cohort
AG=$O/agreement_vs_f1_cells; NULL=$R/de_permutation_null
# environment of 05_downstream.sh (same values; the figure code reads PSY_PIPE_TAG and PSY_R)
export PSY_R=$R PSY_MERGED=$M PSY_META=$META PSY_COHORTS=$R/cohort_paths.tsv PSY_PADE=$O PSY_PIPE_TAG=v2.2.0 PSY_NULL_OUT=$NULL
cd $CODE/pade_figS10sigoverlap && $PY bin/compare_de_results.py --replot --outdir $O/limma_voom_pipeline_v2.2.0_subclass \
  --agreement_dir $AG --null_dir $NULL --order_tsv $R/de_agreement_vs_annotation/celltype_summary.tsv \
  --f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells.tsv \
  --class_f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells_class.tsv \
  --sig_overlap_dir $M/sig_overlap --out_png $FIG/figS10_with_sig_overlap_preview.png > $LOG/figS10_sig_overlap.log 2>&1
echo "FIGS10 SIG OVERLAP PREVIEW DONE $(date -Is)"
