# Relaunch: add LIBD and IsoHuB to the PsychENCODE DE comparison (2026-12-02)

Status: PLANNED, not launched. Rachel chose Option B (2026-12-02): all ten cohorts on pipeline v2.2.0. Launch waits for the v2.2.0 rerun of the eight cohorts (docs/pipeline_220_rerun_2026-12.md, separate agent).

## 1. Prior run (inventory)

| step | command / script | version, params | output |
|---|---|---|---|
| download | get_gemma_data.nf, `study_lists/psychencode.txt` (8 cohorts), author_submitted false, process_samples false; MEX via `gemma-cli-staging getSingleCellDataMatrix --format mex --scale-type count --use-ensembl-ids` | get_gemma_data.nf (then HEAD 59bd309) | `/space/grp/rschwartz/rschwartz/get_gemma_data.nf/psychencode.txt_author_false_process_samples_false/h5ad/<c>/<c>.h5ad`, `.../all_homo_sapiens_samples/mex/<c>` |
| annotation | `results_v2.1.2/annotation/run_config/run_annotation.sh`, run locally, Gemma not contacted | sc-annotation-pipeline v2.1.2 (ecf37cd), census 2024-07-01, ref b4f77c (3 collections), rf, subsample_ref 500, cutoff 0, nmads mito 20 / umi, genes, counts 5, seed 42 | `results_v2.1.2/annotation/<c>/{predicted_celltypes,qc}` (2026-10-27, about 2 h for 8 cohorts) |
| pseudobulks | `results_v2.1.2_limma/scripts/build_pseudobulks.sh {pavlab_class,pavlab_subclass,author}`; merged arm `merged_author_2026-11-09/scripts/run_merged_author.sh` | QC mask applied, `--nnz`, metadata `gemma/metadata/` | `results_v2.1.2_limma/pseudobulks/*`, `merged_author_2026-11-09/pseudobulks/author_merged` |
| DE | `scripts/run_de.sh limma_voom` and `deseq2` (main.nf, GEMMA_DE_ANALYSIS) | `~ Disorder + Age_death + PMI + Biological_Sex + X1000G_ancestry`, one fit per type over all cohorts, no cohort term, PMI median-imputed | `results_v2.1.2_limma/author_submitted_{true,false}/{class,subclass}/{limma_voom,DESeq2}` |
| comparisons | `scripts/run_comparisons.sh`, `run_comparison_figs.sh`, `run_de_agreement.sh`, `run_per_cohort_f1.sh` | | `comparison/`, `de_agreement_vs_annotation/` |
| Figure 4 | `bin/merged_author_fig4_inputs.py --stat t`, `bin/fig_de_agreement.py --stat t`; 4D, E from `subtype_vs_pooled/` | | `merged_author_2026-11-09/fig4_inputs` |
| Figure S10 | psychENCODE-author-de-comparison `bin/compare_de_results.py`, `bin/agreement_vs_f1_cells.py`; 10B null from benchmark-post-hoc/de_permutation_null | | `psychENCODE-author-de-comparison/results_v2.1.2_limma/` |

sha256 of key prior outputs (2026-12-02):

```
68ee15f47aef2c685be31f0fb6395dc3ba22c48f096b198ab176bde557d3c466  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/comparison/subclass/average_corr/combined/combined_filtered_corr.tsv
e5d0a41bf4dc5fdbb7cf747f6722d759d048d0f162e8c9add682e69da6980f13  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/comparison/class/average_corr/combined/combined_filtered_corr.tsv
268f99ba867713054d57028ccb6e155dcea10dbd37b155738bedceb366a185ed  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/merged_author_2026-11-09/comparison/subclass/average_corr/combined_filtered_corr.tsv
cbd63bb976943453c2e82698661b914e85c0ffbb16de648da0226af26a0a24ce  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/merged_author_2026-11-09/de_agreement/celltype_merged.tsv
051ef7f05da9ecdf831c2aa58a04a693f1bfd6fe1f03a43f392f9e612fdf9b39  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/merged_author_2026-11-09/fig4_inputs/fig4b_rho_ci_merged_t.tsv
8f6c93e23239f7b495337efde275b4ef3b6a769230914db2976d3440c3c4214d  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/de_agreement_vs_annotation/fig4b_rho_ci.tsv
8adc74f2ec8c1c274fb860067409792b9245abad9cae8ebbabbf9850f1b0c13e  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/pseudobulks/author/ct_pseudobulks/cell_counts.tsv
7ca73d31341c5846c799350bf138cfe68fa0abb6d825e95ca9de1b63c3df92e4  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/results_v2.1.2_limma/pseudobulks/pavlab_subclass/ct_pseudobulks/cell_counts.tsv
6051962cbe10c611ba9397593d2b2064528b6439c94d5f8f060dec1f3c0ed600  /space/grp/rschwartz/rschwartz/psychENCODE-author-de-comparison/results_v2.1.2_limma/summary_by_arm.tsv
c9a70d2feb32e330dd41e12ccfc58d0c61bc66ef2af5ce580f9e5466449c635a  /space/grp/rschwartz/rschwartz/psychENCODE-reanalysis/subtype_vs_pooled/summary.tsv
1d75f104842c94f87e792ae81a8b00e8577a9cdaeb55cf8479f1234ce9047e7b  /space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/psychencode_reproducibility_figures/de_agreement_spearman_t.png
a6e0f9117f35efd2e5c328cda88888e1a5735d352b49ddbb9deaab65c8a2efab  /space/grp/rschwartz/rschwartz/sc-manuscript/assets/images/psychencode_reproducibility_figures/published_vs_pipeline_subclass_t.png
```

## 2. Tally of what will run

| cohort | Gemma id | samples = donors | cells (Gemma) | disorder | in released author pseudobulks |
|---|---|---|---|---|---|
| LIBD | 120840 | 10 | 52,214 | 10 control | 10 |
| IsoHuB | 120839 | 4 | 22,106 | 4 control | 3 (UMB5376 absent) |

Gemma metadata (Disorder, Age_death, PMI, Biological_Sex, 1000G_ancestry) match `source_data/PEC2_sample_metadata.txt`. LIBD PMI is NA for all 10 donors and will be median-imputed as for other cohorts. Author labels are in the cell ids (`<label>[.<n>]_<donor>`) and in an `author-submitted` CTA with the same 27 types. Cell types: 27 author types, 21 merged types, pipeline subclass and class labels as before.

## 3. Delta vs prior run

Cohorts 8 -> 10; donors with cells 306 -> 320 (controls 133 -> 147; no cases added). Metadata list 307 donors for the eight; UCLA-ASD UPIT3152 (control) has no cells and never entered the DE. The two cohorts add controls to every disorder contrast and donors to the aging contrast. Our donors matched by name in the released author pseudobulks 278 -> 291. Released donors from cohorts we lack 74 (five cohorts) -> 61 (ROSMAP 43, Girgenti 16, Ma 2). Donors missing PMI 51 -> 61 (all 10 LIBD donors), imputed as before.

## 4. Pipeline version: Option B (v2.2.0 for all ten)

Between v2.1.2 and v2.2.0 the reference (b4f77c), census 2024-07-01, classifier (rf), rename map, label sets and subsample size (500) are unchanged, so labels should not change. The QC mask changes in one criterion. v2.1.2 flagged mitochondrial genes by an `MT` symbol prefix. v2.2.0 flags them by Ensembl id against the chrM list (`assets/mito_genes_hs.tsv`).

None of the eight Gemma matrices contains a chrM gene (0 of about 21,000 genes in each h5ad). The v2.1.2 rule matched 60 to 62 nuclear genes (MTOR, MTDH, MTRNR2L1...). Under v2.2.0, pct mito is 0 for every cell and the mito criterion flags nothing. In the v2.1.2 masks, 2,147 cells were masked by the mito criterion alone (`results_v2.1.2/annotation/<c>/qc/<c>_clc.tsv`). These cells return under v2.2.0:

| cohort | cells | masked v2.1.2 | mito only |
|---|---|---|---|
| CMC | 456,460 | 5,793 | 302 |
| DevBrain | 102,936 | 1,885 | 1,341 |
| MultiomeBrain | 134,645 | 2,811 | 7 |
| PTSDBrainomics | 198,572 | 1,494 | 216 |
| SZBDMulti-Seq | 603,209 | 10,679 | 43 |
| UCLA-ASD | 438,751 | 4,084 | 160 |
| Velmeshev-2019.1 | 22,196 | 30 | 9 |
| Velmeshev-2019.2 | 41,439 | 140 | 69 |

This is the expected mask change if the other QC flags reproduce. The preflight checks the actual masks.

Commits labelled 2.2.0 differ. `nextflow.config` reads `version = '2.2.0'` from d985985 (checkout sc-annotation-pipeline-v220-frozen) onward, but the mito fix is only in 008b67d and the tag v2.2.0 (d463c91). Gemma's `sc-pipeline-2.2.0` calls for LIBD and IsoHuB do not record which commit made them. We will therefore not use them. LIBD and IsoHuB will be annotated with the same commit the eight-cohort rerun uses, and the preflight refuses a commit without `flag_mito_genes`.

Old vs new therefore differs by two things at once: the mito mask (all cohorts) and the added donors. To separate them, the run builds two DE sets: (i) eight cohorts on v2.2.0, and (ii) ten cohorts on v2.2.0. (i) vs the old run isolates the mask, and (ii) vs (i) isolates the added donors.

## 5. Manifest of changes

- New outputs only, under `results_v2.2.0_limma_10cohort_2026-12/` (`de_8cohort/` and `de_10cohort/`). Nothing under `results_v2.1.2*`, `gemma/metadata/`, `subtype_vs_pooled/`, get_gemma_data.nf's psychencode.txt outputs or sc-manuscript is written.
- Download: `get_gemma_data.nf --study_names results_v2.2.0_limma_10cohort_2026-12/scripts/psychencode_libd_isohub.txt`; outdir `get_gemma_data.nf/psychencode_libd_isohub.txt_author_false_process_samples_false/` (new). Host checked 2026-12-02: gemma.msl.ubc.ca build 2.0.2 (06c1b5f).
- Annotation: eight cohorts from the separate v2.2.0 rerun; LIBD and IsoHuB with the same commit and params (`params.v212.local.json` values: census 2024-07-01, rf, n500, cutoff 0, mito 20 MADs, others 5, seed 42), use_gemma false.
- Metadata: ten-cohort copy in the new dir (eight from `gemma/metadata/`, two from Gemma).
- Code: run scripts in `results_v2.2.0_limma_10cohort_2026-12/scripts/` (copies of `results_v2.1.2_limma/scripts/*` with paths as variables). Model, contrasts, PMI imputation and statistics are unchanged. Downstream figure scripts with hardcoded paths (`bin/merged_author_fig4_inputs.py`, `bin/class_f1_de_donors.py`, psychENCODE-author-de-comparison `bin/agreement_vs_f1_cells.py`, benchmark-post-hoc `de_permutation_null`) need path arguments. These changes will be proposed after DE.
- Manuscript text that changes: Methods line 374, "We annotated each cohort with the pipeline (release 2.1.2, human default configuration)", becomes release 2.2.0 and lists ten cohorts. Line 380, PMI missing for "11 other donors", rises with the 10 LIBD donors. Section 3 above lists the other numbers.

## 6. Runtime estimate

Download 0.5 h; LIBD and IsoHuB annotation 0.5-1 h; pseudobulks (four arms, ten cohorts) 1 h; DE (limma-voom for both sets, DESeq2 for the ten-cohort set, two levels) 2-3 h; comparisons, F1, nulls and figures 1-2 h. Total 5-7 h after the eight-cohort rerun finishes. tmux sessions: `libd_isohub_dl` (download and annotation), `psy220_de` (preflight, pseudobulks, DE).

## 7. Notes

- get_gemma_data.nf passes Gemma credentials on the command line of `getGemmaMeta` and `downloadCelltypes`, so they appear in Nextflow work files (`.command.sh`). Its `nextflow { clean { afterRun = true } }` block is not a Nextflow setting and removes nothing. The download script uses its own work dir and deletes it after the run. It takes credentials from the environment or `pass`, and nothing in our scripts logs them. Separately, `~/.bashrc` exports GEMMA_PASSWORD in plain text, against the lab rule (flagged; not changed).
- Preflight control (2026-12-02): `02_preflight.py` run against the v2.1.2 annotation and checkout (`results_v2.2.0_limma_10cohort_2026-12/checks/preflight_control_v212.json`). For all eight cohorts, the CTA and mask cells matched the h5ad cells and the 27 author labels parsed. It failed, as intended, on the v2.1.2 commit (no Ensembl-id mito rule) and on the not-yet-downloaded LIBD and IsoHuB. Donors with cells: 306.
- Alignment with the eight-cohort rerun (docs/pipeline_220_rerun_2026-12.md): commit d463c91, checkout `/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-v220-release` (P220), outdir `results_v2.2.0_gemma_2026-12/annotation` (ANN8). Its `params.hs.json` matches `params.v212.local.json` apart from the Gemma switches (classifier rf is the default), so LIBD and IsoHuB run locally with the same settings. That rerun reads its matrices from Gemma (use_gemma true), not from our h5ads. If its cell order differs from `get_gemma_data.nf/psychencode.txt_.../h5ad`, the preflight stops, and we need h5ads that match its cell ids before building pseudobulks.
