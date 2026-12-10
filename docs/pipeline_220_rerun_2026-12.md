# Rerun of eight PsychENCODE cohorts with sc-annotation-pipeline 2.2.0, with upload to Gemma (2026-12-02)

Status: NOT LAUNCHED. The upload would change more than the CTA list (section 4). Waiting for Rachel.

## 1. Cohorts

Gemma short name = id: Velmeshev-2019.1 = 51577, Velmeshev-2019.2 = 51578, CMC = 51178, DevBrain = 51182, MultiomeBrain = 51181, PTSDBrainomics = 51186, SZBDMulti-Seq = 51180, UCLA-ASD = 51185. Each holds sc-pipeline-2.0.0-{class,subclass,family} (class preferred), plus 1.2.0, 2.0.0dev (not DevBrain) and author-submitted CTAs, seven CLCs (mask, non_outlier, five outlier flags) and 14 DEAs, each a subset analysis on its cell type factor. Before-image (REST, gemma.msl.ubc.ca build 2.0.2 06c1b5f, 2026-12-02): `pipeline_220_rerun_2026-12_gemma_before/`.

## 2. Command

Worktree `/space/grp/rschwartz/rschwartz/sc-annotation-pipeline-v220-release` at tag v2.2.0 (d463c91). `params.hs.json` gives the protocol `sc-pipeline-2.2.0-rf-census20240701-refb4f77c-n500-cutoff0`, the same as on LIBD (120840) and IsoHuB (120839), whose protocol description lists the same settings. No local log of the LIBD/IsoHuB run was found.

```
nextflow run .../sc-annotation-pipeline-v220-release/main.nf -profile conda \
  -params-file params.hs.json --study_names <one cohort, then the other seven> \
  --outdir .../psychENCODE-reanalysis/results_v2.2.0_gemma_2026-12/annotation \
  -w /space/scratch/rschwartz_psy220_work -resume
```

Upload defaults: use_gemma, upload_gemma, upload_cta, upload_clc, upload_mask, upload_multiqc all true; use_staging true. Both gemma-cli and gemma-cli-staging read `~/Gemma.properties` (db host prod-db, gemd), so either one writes to production.

## 3. What Gemma would contain afterwards

- CTAs: `-replaceCta` replaces only a CTA with the same name. Three new CTAs are added; 1.2.0, 2.0.0dev and 2.0.0 CTAs stay.
- Preferred: `-preferredCta` goes on 2.2.0-class, so 2.0.0-class becomes non-preferred.
- CLCs: `-replaceClc` replaces CLCs with the same names. The 2.0.0 mask and the six QC flags would be overwritten by the 2.2.0 versions.
- MultiQC report: replaced (`--force`).

## 4. Blockers

1. Cell type factor. Without `-keepCtf`, loadSingleCellData re-creates the cell type factor when it is misaligned with the new preferred CTA. Each cohort's 14 DEAs (112 in all) are subset analyses on that factor; a re-created factor would delete them and their subsets. Whether the 2.2.0 labels count as misaligned is unclear.
2. CLC overwrite: the 2.0.0 masks would be lost.

Options: (a) upload the CTAs without making one preferred, so the factor is not touched, with `--upload_clc false --upload_mask false`. The schema limits `preferredCtaLevel` to subclass, class or family, so this needs `--validate_params false --preferredCtaLevel none` or a code change; (b) run as for LIBD and accept both effects; (c) add `-keepCtf` to LOAD_CTA (a code change to the release).

## 5. Runtime

The v2.1.2 run of these eight cohorts took about 2 h. Uploads to datasets of 0.1 to 0.6 million cells add an estimated 1 to 2 h. Total 3 to 4 h.

## 6. Canary outcome (2026-12-02, Velmeshev-2019.2 = 51578): STOPPED

The coordinator relayed Rachel's choice to run the full upload as for LIBD. Before the run, all eight cohorts held six to eight old cell type factors; earlier uploads had left their DEAs (on the 1.2.0-class factor) in place, so we ran one canary. The canary ran in tmux session `psy220_annot`, from 15:05 to 16:13. Three 2.2.0 CTAs were added (41,439 cells each), 2.2.0-class became preferred, the 2.0.0 CTAs stayed, and the seven CLCs were replaced. The LOAD_CTA log (work `a1/5ad6ac`) shows the CLI (build 2.0.2-SNAPSHOT d4f62d8) removed all six cell type factors, including 68523, which the DEAs used, and all 14 DEAs (416160 to 416173), then created factor 87521. The REST design endpoint still lists the old factors, apparently from a stale cache. The other seven cohorts were not run, and no DEA was rerun. Snapshots: `gemma_state_before_220_2026-12.json`, `gemma_state_after_canary_220_2026-12.json`; diff: `scripts_220/diff_state.py`. Scan of work and output dirs: no credentials.

## 7. Canary DEA rebuild (2026-12-02, tmux `psy220_dea`): does not match; seven uploads NOT run

The coordinator relayed Rachel's go-ahead. We ran `aggregateSingleCellData -e 51578 -p`, which auto-detected the 2.2.0 mask and created QT 627576, then `diffExAnalyze -e 51578 -subset 87521 -factors 62757,62759,62756 -ignoreFailingSubsets` (production CLI 06c1b5f). The 2.2.0 class CTA gave 15 subsets: the 14 before, with vip relabelled "VIP GABAergic interneuron", plus "immune". Seven DEAs were fitted (438736 to 438742), each with the same model as before (disease + age + biological sex). Eight subsets failed. Four (PAX6, chandelier, sncg, immune) failed because the build's default of at least 100 cells per pseudobulk sample removed every sample. Lamp5 had no data after the same filter. Three (brain vascular, deep layer non-IT, microglia) failed with "no valid values of variance" in eBayes. The 2025 DEAs evidently ran without this filter. Matching them needs a chosen `-filterMinNumberOfCellsPerSample`. Logs are in `results_v2.2.0_gemma_2026-12/dea_rebuild/logs/` and the snapshot is `gemma_state_after_canary_dea_220_2026-12.json`.

## 8. Decisions relayed by the coordinator (2026-12-02)

- The seven remaining cohorts were run locally first with uploads off (`--upload_gemma false`, which skips the whole GEMMA_UPLOAD subworkflow; v2.2.0 `workflows/scannotate.nf` line 150), at d463c91 with `params.hs.json`, into `results_v2.2.0_gemma_2026-12/annotation/<cohort>`, so the paper DE could start. Gemma uploads and DEA rebuilds wait for a separate go-ahead.
- The Gemma DEA rebuild will use `-filterMinNumberOfCellsPerSample 0`, as the 2025 DEAs did, for all eight cohorts. On 51578 this means deleting the seven DEAs fitted at the default of 100 (438736 to 438742, by `-deleteAnalysis`) and rerunning. Caveat: three 51578 subsets (brain vascular, deep layer non-IT, microglia) failed on eBayes variance, not on the cell filter, so they may still fail at 0.

## 9. Local runs and the UCLA-ASD scrublet fix (2026-12-03)

The seven cohorts ran locally with uploads off and finished at 01:43. PROCESS_QC for UCLA-ASD and SZBDMulti-Seq first died (a cn16 node failure, then an OOM kill at 480 GB). They completed after `-c run_config/qc_mem.config` (480 GB, exclusive node): UCLA-ASD in 4 h 33 min with a 438 GB peak (v2.1.2: 1.5 h, 226 GB), SZBDMulti-Seq with a 411 GB peak. UCLA-ASD sample 1203497 has 5 cells; any sample under 30 cells makes `qc_utils.qc_preprocess` run scrublet over the whole cohort, which gave 133 doublets against 1,467 in v2.1.2. No other cohort (including LIBD and IsoHuB) has a sample under 30 cells. With Rachel's approval, UCLA-ASD QC was rerun on input without 1203497 into `annotation/UCLA-ASD/qc_drop1203497/` (see PROVENANCE.txt there); `annotation/UCLA-ASD/qc/` is kept.
