#!/bin/bash
# Everything after DE for one cohort set, as the v2.1.2 run did it, written only under $OUT/de_<set>cohort
# and author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_<set>cohort:
#  1. comparisons (results_v2.1.2_limma/scripts/run_comparisons.sh): label arms; each arm vs published DEGs
#  2. pipeline comparison stage (run_comparison_figs.sh): combined_filtered_corr.tsv, class and subclass
#  3. per-sample F1 (run_per_cohort_f1.sh; --merge_author for the merged arm)
#  4. permutation null + cells-adjusted matched effect (benchmark-post-hoc/de_permutation_null, PSY_NULL_OUT)
#  5. DE agreement vs F1 and cells (run_de_agreement.sh) and class F1 (class_f1_de_donors.py)
#  6. merged arm: comparison stage, merged_author_de_agreement.py, merged_author_fig4_inputs.py --stat t
#  7. subtype_vs_pooled.py (Figure 4D, E)
#  8. Figure 4 (fig_de_agreement.py --stat t) and Figure S10 (agreement_vs_f1_cells.py, compare_de_results.py --replot)
# Scripts with fixed paths read PSY_* environment overrides (defaults = the v2.1.2 run).
# Usage: 05_downstream.sh <set: 8|10>
source "$(dirname "$0")/config.sh"
SET=$1
R=$OUT/de_${SET}cohort; M=$R/merged; PB=$OUT/pseudobulks
# patched code from the add-libd-isohub worktrees of the two other repos (their main checkouts stay on main)
T=$CODE/pade
O=$REPO/author_de_comparison/results_subclassvascleuk_limma_10cohort_2026-12-13/de_${SET}cohort   # psychENCODE-author-de-comparison moved to author_de_comparison/ (2026-12-09)
BPH=$CODE/bph/de_permutation_null
BPH_OLD=$ROOT/benchmark-post-hoc/de_permutation_null   # v2.1.2 null outputs (pass 1 only)
NULL=$R/de_permutation_null; POOL=$R/subtype_vs_pooled; FIG=$R/figures
LOG=$R/logs; mkdir -p $R/comparison $O $NULL $POOL/split_half $FIG $LOG
OLD=$REPO/results_v2.1.2_limma
F1B=$OLD/benchmark_f1/label_f1_scvi_rf_whole_cortex_500_cutoff0.tsv   # benchmark F1 (unchanged input)

# cohort paths file and the v2.1.2 directory layout the scripts expect (ct_pseudobulks/)
cohorts $SET | while read c; do printf "%s\t%s\t%s\n" $c $(h5 $c) $(ann $c); done > $R/cohort_paths.tsv
for a in author pavlab_class pavlab_subclass; do mkdir -p $R/pseudobulks/$a; ln -sfn $PB/$a/ct_$SET $R/pseudobulks/$a/ct_pseudobulks; done
mkdir -p $M/pseudobulks/author_merged; ln -sfn $PB/author_merged/ct_$SET $M/pseudobulks/author_merged/ct_pseudobulks
export PSY_R=$R PSY_MERGED=$M PSY_META=$META PSY_COHORTS=$R/cohort_paths.tsv PSY_PADE=$O PSY_PIPE_TAG=v2.2.0 \
       PSY_NULL_OUT=$NULL PSY_POOL_OUT=$POOL PSY_NULL_REPO=$BPH
export PSY_DATA_VERSION="sc-annotation-pipeline v2.2.0 (d463c91) labels at the subclassvascleuk level (subclassvasc + B, T, macrophage, myeloid -> leukocyte; results_subclassvascleuk_2026-12-13/rowid) and v2.2.0 QC masks; ${SET} PsychENCODE cohorts; limma-voom; $R"
$PY $S/write_manifest.py $R > $LOG/manifest.log 2>&1      # $R/manifest/manifest.json (read by de_permutation_null)

de_dir() { echo $R/author_submitted_$1/$2/$3/gemma; }   # arm(true|false) level method
METHODS="limma_voom"; [ -d $(de_dir true subclass DESeq2) ] && METHODS="limma_voom DESeq2"

# 1. label arms and published DEGs
for Mth in $METHODS; do for L in class subclass; do
  $PY $CODE/rea/bin/compare_label_arms.py --pavlab_dir $(de_dir false $L $Mth) --author_dir $(de_dir true $L $Mth) \
    --label_map $OUT/assets/author_to_pipeline_map.$L.json --label ${Mth}_$L --out $R/comparison/label_arms_${Mth}_$L.tsv
done; done
link_tree() {
  $PY -I - "$1" "$2" "$3" <<'PYEOF'
import json, os, sys, glob
src, mp, dst = sys.argv[1:]
m = json.load(open(mp)); m = m.get("gemma_to_gemma_map", m)
os.makedirs(dst, exist_ok=True)
for author, ours in m.items():
    for f in glob.glob(os.path.join(src, ours, "*", f"*_{ours}_results.tsv")):
        contrast = os.path.basename(os.path.dirname(f))
        d = os.path.join(dst, author, contrast); os.makedirs(d, exist_ok=True)
        l = os.path.join(d, f"{contrast}_{author}_results.tsv")
        if not os.path.lexists(l): os.symlink(f, l)
PYEOF
}
deg() { mkdir -p $O/$1; $PY $T/bin/compare_de_results.py --author_degs_dir $REPO/source_data/DEGs \
          --our_results_dir $2 --outdir $O/$1 > $O/$1/compare.log 2>&1; }
for Mth in $METHODS; do
  for L in class subclass; do
    link_tree $(de_dir false $L $Mth) $OUT/assets/author_to_pipeline_map.$L.json $O/${Mth}_pipeline_v2.2.0_$L/our_results_linked
    deg ${Mth}_pipeline_v2.2.0_$L $O/${Mth}_pipeline_v2.2.0_$L/our_results_linked
  done
  deg ${Mth}_author_labels $(de_dir true subclass $Mth)
done
$PY $S/summarize.py $R $O > $LOG/summarize.log 2>&1

# 2. comparison stage (combined_filtered_corr.tsv)
mkdir -p $R/comparison_run && cd $R/comparison_run
for L in class subclass; do
  nextflow run $REPO/main.nf -params-file $OUT/params.$L.json -profile conda \
    --outdir $R --skip_de_analysis --f1_path $F1B \
    --pavlab_deseq_results "$R/author_submitted_false/$L/limma_voom/gemma/**tsv" \
    --author_label_deseq_results "$R/author_submitted_true/$L/limma_voom/gemma/**tsv" \
    -w $WORK/comparison_$SET -resume > $LOG/comparison_$L.log 2>&1
done

# 3. per-sample F1 (subclass, 27 author types; and merged author types)
PC=$R/de_agreement_vs_annotation/per_cohort; MF=$M/per_cohort_f1; mkdir -p $PC/logs $MF/logs
f1() {
  set -euo pipefail
  c=$1 out=$2 extra=${3:-}
  ls $out/${c}_per_sample_f1.tsv >/dev/null 2>&1 && return 0
  a=$(ann $c)
  srun -p Normal -C thrd64 --mem=32G -c 1 -J psy220_f1_$c $PY $CODE/rea/bin/per_cohort_f1.py --h5ad $(h5 $c) \
    --cta $a/predicted_celltypes/${c}_subclass_cell_type.tsv --mask $a/qc/${c}_mask.tsv \
    --label_map $MAP_SUB $extra --study $c --outdir $out > $out/logs/$c.log 2>&1
}
export -f f1
cohorts $SET | xargs -P 10 -I{} bash -c "f1 {} $PC"
cohorts $SET | xargs -P 10 -I{} bash -c "f1 {} $MF --merge_author"

# 4-5. null (pairs + summaries), agreement tables, adjusted matched effect, then agreement again with the new null
cd $BPH && $PY -c "import de_permutation_null as d; d.main()" > $LOG/null.log 2>&1
CMC_ANN=$(ann CMC)
agree() {  # $1 null dir for the legacy figure of de_agreement_vs_annotation.py
  cd $CODE/rea/bin && $PY de_agreement_vs_annotation.py \
    --combined_corr $R/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv \
    --params $OUT/params.subclass.json --label_map $MAP_SUB --benchmark_f1 $F1B \
    --h5ad $(h5 CMC) --cta $CMC_ANN/predicted_celltypes/CMC_subclass_cell_type.tsv --mask $CMC_ANN/qc/CMC_mask.tsv \
    --author_cell_counts $R/pseudobulks/author/ct_pseudobulks/cell_counts.tsv \
    --pipeline_cell_counts $R/pseudobulks/pavlab_subclass/ct_pseudobulks/cell_counts.tsv \
    --null_dir $1 --per_cohort_dir $PC --meta_dir $META \
    --study CMC --level subclass --outdir $R/de_agreement_vs_annotation --qa_dir $LOG/qa_de_agreement
}
# FIX 1 (as overview/scripts/finish_downstream.sh, 2026-12-04): class F1 first; the de_agreement figure needs
# celltype_f1_cells_class.tsv, and the original order stopped the old run here.
mkdir -p $R/de_agreement_vs_annotation
cd $CODE/rea/bin && $PY class_f1_de_donors.py --annotation_dir /dev/null --h5ad_dir /dev/null \
  --author_cell_counts $R/pseudobulks/author/ct_pseudobulks/cell_counts.tsv --meta_dir $META \
  --outdir $R/de_agreement_vs_annotation > $LOG/class_f1.log 2>&1
# pass 1 only draws its own legacy figure with the v2.1.2 null; tables do not depend on it
[ -s $NULL/matched_effect_adjusted.tsv ] || { agree $BPH_OLD > $LOG/de_agreement_pass1.log 2>&1
  cd $BPH && $PY -c "import matched_effect_adjusted as m; m.main()" > $LOG/matched_effect.log 2>&1; }
agree $NULL > $LOG/de_agreement.log 2>&1

# 6. merged arm
cd $REPO
$PY -I -c "import json,sys; m=json.load(open(sys.argv[1])); json.dump({v: v for v in sorted(set(m.values()))}, open(sys.argv[2], 'w'), indent=1)" \
  $MAP_SUB $M/identity_map.subclass.json
P=$R/author_submitted_false/subclass/limma_voom/gemma; A=$M/author_submitted_true/subclass/limma_voom/gemma
C=$M/comparison/subclass; mkdir -p $C/all_corr $C/average_corr
for d in $A/*/*/; do basename $d; done | sort -u | while read k; do
  mkdir -p $C/all_corr/$k; cd $C/all_corr/$k
  [ -s ${k}_pairwise_corr.tsv ] && continue
  $PY $CODE/rea/bin/aggregate_pairwise.py --contrast $k --pavlab_paths $P/*/$k/*_results.tsv \
    --author_paths $A/*/$k/*_results.tsv --params $OUT/params.subclass.json \
    --label_map $M/identity_map.subclass.json > $LOG/pairwise_$k.log 2>&1
done
cd $C/average_corr
$PY $CODE/rea/bin/average_corr.py --corr_tables $C/all_corr/*/*_pairwise_corr.tsv --annotation_level subclass \
  --params $OUT/params.subclass.json --label_map $M/identity_map.subclass.json > $LOG/average_corr.log 2>&1
$PY $CODE/rea/bin/merged_author_de_agreement.py \
  --merged_corr $C/average_corr/combined_filtered_corr.tsv \
  --current_corr $R/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv \
  --current_correlations $R/de_agreement_vs_annotation/correlations_per_cohort.tsv \
  --current_f1_cells $R/de_agreement_vs_annotation/celltype_f1_cells.tsv \
  --label_map $MAP_SUB --per_sample_dir $MF --merged_cell_counts $M/pseudobulks/author_merged/ct_pseudobulks/cell_counts.tsv \
  --current_author_de $R/author_submitted_true/subclass/limma_voom/gemma --merged_author_de $A \
  --meta_dir $META --outdir $M/de_agreement > $LOG/merged_agreement.log 2>&1
# FIX 2 (as finish_downstream.sh): matched_effect_adjusted.py writes to PSY_NULL_OUT; without this the merged
# result overwrites the 27-type one in $NULL
cd $CODE/rea/bin && PSY_NULL_OUT=$M/fig4_inputs/null_t $PY merged_author_fig4_inputs.py --stat t > $LOG/fig4_inputs_t.log 2>&1

# 7. subtype vs pooled (Figure 4D, E); the figure imports split_half/plot_split_half_t.py for subtype shades
for f in plot_split_half_t.py common.py; do ln -sfn $CODE/rea/subtype_vs_pooled/split_half/$f $POOL/split_half/$f; done
cd $CODE/rea/subtype_vs_pooled && $PY subtype_vs_pooled.py > $LOG/subtype_vs_pooled.log 2>&1

# 8. figures (PNG only)
cd $CODE/rea/bin && $PY fig_de_agreement.py --stat t --merged_dir $M \
  --current_rho_ci $R/de_agreement_vs_annotation/fig4b_rho_ci.tsv --pooling_dir $POOL \
  --out_png $FIG/fig4_de_agreement_spearman_t.png --qa_dir $LOG/qa_fig4 > $LOG/fig4.log 2>&1
AG=$O/agreement_vs_f1_cells
cd $T && $PY bin/agreement_vs_f1_cells.py --rho_tsv $O/rho_by_arm_long.tsv \
  --f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells.tsv \
  --class_f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells_class.tsv --outdir $AG > $LOG/agreement_vs_f1.log 2>&1
cd $T && $PY bin/compare_de_results.py --replot --outdir $O/limma_voom_pipeline_v2.2.0_subclass --agreement_dir $AG \
  --null_dir $NULL --order_tsv $R/de_agreement_vs_annotation/celltype_summary.tsv \
  --f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells.tsv \
  --class_f1_tsv $R/de_agreement_vs_annotation/celltype_f1_cells_class.tsv > $LOG/figS10.log 2>&1
cp $O/limma_voom_pipeline_v2.2.0_subclass/heatmap_spearman_signed_wald.png $FIG/figS10_published_vs_pipeline_subclass_t.png
echo "DOWNSTREAM DONE set $SET $(date -Is)"
