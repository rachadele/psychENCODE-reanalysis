#!/bin/bash
# Preview of Figure 4 with the significant-gene overlap panel (Rachel, 2026-12-14): same inputs and call as
# 06_fig4_plain27.sh plus --sig_overlap_tsv (de_10cohort/merged/sig_overlap/a_ours_vs_author_labels.tsv),
# drawn as panel B on the heatmap's columns (old B-E become C-F).
# Code: code/rea_fig4sigoverlap = code/rea_fig4plain27 with fig_de_agreement.py extended (draw_sig_overlap,
#  --sig_overlap_tsv). Writes de_10cohort/figures/fig4_with_sig_overlap_preview.png and
#  de_10cohort/fig4_sig_overlap/ (inputs tables, manifest, QA). Approved as Figure 4 by Rachel 2026-12-14:
#  the PNG is also copied to the run's Figure 4 name, de_10cohort/figures/fig4_de_agreement_spearman_t.png
#  (rerunning 06_fig4_plain27.sh would put back the version without the overlap panel).
# Inputs: de_10cohort/merged/sig_overlap/sig_overlap.py (overlaps plus mismatched-type and size-matched nulls,
#  2026-12-14), sig_overlap_per_type.py (per-type nulls) and sig_overlap_fig.py (standalone panels with the nulls); run them with $PY -I first. The installed
#  Figure 4B does not yet draw the nulls; 08_figS10_sig_overlap.sh draws the published-list panel with them.
set -euo pipefail
source "$(dirname "$0")/config.sh"
R=$OUT/de_10cohort; M=$R/merged; POOL=$R/subtype_vs_pooled; FIG=$R/figures
P27=$REPO/results_subclass27_plainDE_2026-12-10
V22=$REPO/results_v2.2.0_limma_10cohort_2026-12
C27=$V22/overview/rebuild_10/de_10cohort/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv
F=$R/fig4_sig_overlap; C=$CODE/rea_fig4sigoverlap; mkdir -p $F/logs
export PSY_DATA_VERSION="Figure 4 preview with significant-gene overlap (panel B, $M/sig_overlap/a_ours_vs_author_labels.tsv): 18 merged types (subclassvascleuk, leukocyte) from $M; 27 author types at the plain same-name subclass level: F1 and cells from $P27/de_agreement_vs_annotation, DE agreement from $C27; sc-annotation-pipeline v2.2.0 (d463c91); limma-voom moderated t"
cd $C/bin && $PY fig_de_agreement.py --stat t --merged_dir $M \
  --subclass_map $OUT/assets/author_to_pipeline_map.subclass.json --fig4_inputs_out $F/fig4_inputs \
  --current_rho_ci $P27/de_agreement_vs_annotation/fig4b_rho_ci.tsv --current_corr $C27 \
  --pooling_dir $POOL --sig_overlap_tsv $M/sig_overlap/a_ours_vs_author_labels.tsv \
  --out_png $FIG/fig4_with_sig_overlap_preview.png --qa_dir $F/qa_fig4 > $F/logs/fig4.log 2>&1
# copy to the run's Figure 4 name only on request (INSTALL=1); previews of the null bars stay previews (2026-12-14)
if [ "${INSTALL:-0}" = 1 ]; then cp $FIG/fig4_with_sig_overlap_preview.png $FIG/fig4_de_agreement_spearman_t.png; fi
echo "FIG4 SIG OVERLAP PREVIEW DONE $(date -Is)"
