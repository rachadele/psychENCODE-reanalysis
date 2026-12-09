# psychENCODE-author-de-comparison

Compares our **recomputed DESeq2 DE results** against the **authors' published DEGs**
(Emani et al., PsychENCODE) for matched contrasts and cell types — Spearman concordance of
log2 fold change, signed Wald statistic, and p-value (no significance threshold).

## Inputs

- **Author published DEGs**: `psychENCODE-reanalysis/source_data/DEGs/<contrast>_DEGcombined.csv`
  (columns: `gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, cell_type`).
- **Our DE results**: `psychENCODE-reanalysis/results/author_submitted_{true,false}/{class,subclass}/DESeq2/gemma/<ct>/<contrast>/*_results.tsv`
  (same column schema).

## Contrast mapping (author → ours)

| Author CSV | Our contrast |
|---|---|
| `ASD` | `Disorder_ASD_vs_Control` |
| `Bipolar` | `Disorder_Bipolar.Disorder_vs_Control` |
| `Schizophrenia` | `Disorder_Schizophrenia_vs_Control` |
| `Aging` | `Age_death` (continuous covariate term) |
| `Aging-schizophrenia` | no direct equivalent (interaction term not in our design) |

## Method

Compares the **`author_submitted_true`** arm (our DESeq2 on author labels) at **subclass**
level, so the only difference vs the published DEGs is pipeline, not annotation. For each
(contrast, cell type) pair present in both:
1. Inner-join author vs our results on `gene` (~12–15k shared genes per pair).
2. Spearman correlation of `log2FoldChange`.
3. Spearman correlation of the **signed Wald statistic**, recomputed identically as
   `log2FoldChange / lfcSE` for both. The author CSV's own `stat` column is the
   *squared/unsigned* statistic (`stat ≈ (lfc/lfcSE)²`, ρ 0.97), so it is not comparable to
   our signed Wald z and is **not** used directly.
4. Spearman correlation of `pvalue` (unsigned; weaker, kept for reference).

No significance threshold is applied. `Aging-schizophrenia` is skipped (no interaction term
in our design).

## Layout

```
bin/compare_de_results.py          # the comparison (correlation + heatmaps; --replot redraws from de_comparison_summary.tsv)
bin/figure_style.py                # manuscript figure style; Figure S6: --replot (columns by cell class, then subclass; reads the class map in psychENCODE-reanalysis/assets); (183 mm, >= 10 pt text, class colours from benchmark-post-hoc/manuscript_palette.tsv, layout QA)
bin/wrangle_author_de_results.py   # helper: splits author DEG CSV into per-cell-type tables
results/
    de_comparison_summary.tsv      # per contrast×cell-type: n_genes, spearman rho, status
    heatmap_spearman_log2FoldChange.{png,tsv}
    heatmap_spearman_signed_wald.{png,tsv}
    heatmap_spearman_pvalue.{png,tsv}
```

## Running

```bash
conda run -n scanpyenv python bin/compare_de_results.py \
    --author_degs_dir /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/source_data/DEGs \
    --our_results_dir /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results/author_submitted_true/subclass/DESeq2/gemma \
    --outdir results
```

## Software environment

Create the conda env with `conda env create -f envs/scanpyenv.yml`.

## Paths

We moved every absolute path out of the code. Paths inside this repo resolve from the repo root. Sibling repos (psychENCODE-reanalysis, benchmark-post-hoc) sit under `WORKSPACE` and conda envs under `CONDA_ENVS`; both come from `config/paths.env`, and an environment variable of the same name overrides the file. Python reads them through `config/repo_paths.py` and shell scripts through `config/load_paths.sh`. The defaults equal the locations used for the manuscript runs, so behavior did not change.

## Manuscript outputs, license and citation

This repository produced Figure S10 (`bin/agreement_vs_f1_cells.py`, then `bin/compare_de_results.py --replot`). The scripts run with `$CONDA_ENVS/scanpyenv/bin/python`, so create the env from `envs/scanpyenv.yml` under that directory. The code is released under the Apache License 2.0 (`LICENSE`); cite it with `CITATION.cff`.
