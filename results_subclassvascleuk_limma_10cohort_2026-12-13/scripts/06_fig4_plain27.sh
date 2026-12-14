#!/bin/bash
# Figure 4 redrawn with the 27-type rows at the plain same-name subclass level (decided by Rachel 2026-12-13):
#  27 author types: F1 and cells per donor from results_subclass27_plainDE_2026-12-10/de_agreement_vs_annotation
#  (celltype_summary.tsv beside fig4b_rho_ci.tsv) and DE agreement from the plain-subclass v2.2.0 comparison
#  (results_v2.2.0_limma_10cohort_2026-12/overview/rebuild_10), the inputs of results_subclass27_plainDE_2026-12-10/scripts/run.sh.
#  Everything else (18 merged types incl. leukocyte, 4A, 4C, 4D/E) from this run, as in 05_downstream.sh step 8.
# Code: code/rea/bin with fig_de_agreement.py from commit cb1f5e11 (adds --subclass_map, --fig4_inputs_out,
#  --current_corr; no other change). Overwrites de_10cohort/figures/fig4_de_agreement_spearman_t.png; writes
#  the rest under de_10cohort/fig4_plain27/.
set -euo pipefail
source "$(dirname "$0")/config.sh"
R=$OUT/de_10cohort; M=$R/merged; POOL=$R/subtype_vs_pooled; FIG=$R/figures
P27=$REPO/results_subclass27_plainDE_2026-12-10
V22=$REPO/results_v2.2.0_limma_10cohort_2026-12
C27=$V22/overview/rebuild_10/de_10cohort/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv
F=$R/fig4_plain27; C=$CODE/rea_fig4plain27; mkdir -p $F/logs
mkdir -p $C/bin $C/assets
cp -p $CODE/rea/bin/*.py $CODE/rea/bin/*.R $C/bin/ 2>/dev/null || true
cp -p $CODE/rea/assets/* $C/assets/
git -C $REPO show cb1f5e11:bin/fig_de_agreement.py > $C/bin/fig_de_agreement.py
export PSY_DATA_VERSION="Figure 4: 18 merged types (subclassvascleuk, leukocyte) from $M; 27 author types at the plain same-name subclass level: F1 and cells from $P27/de_agreement_vs_annotation, DE agreement from $C27; sc-annotation-pipeline v2.2.0 (d463c91); limma-voom moderated t; decided by Rachel 2026-12-13"
cd $C/bin && $PY fig_de_agreement.py --stat t --merged_dir $M \
  --subclass_map $OUT/assets/author_to_pipeline_map.subclass.json --fig4_inputs_out $F/fig4_inputs \
  --current_rho_ci $P27/de_agreement_vs_annotation/fig4b_rho_ci.tsv --current_corr $C27 \
  --pooling_dir $POOL --out_png $FIG/fig4_de_agreement_spearman_t.png --qa_dir $F/qa_fig4 > $F/logs/fig4.log 2>&1
echo "FIG4 PLAIN27 DONE $(date -Is)"
