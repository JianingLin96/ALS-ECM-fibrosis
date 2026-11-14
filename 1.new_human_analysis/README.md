# 1.new_human_analysis -- reconstructed human arm

Replaces `1.1-human-NYGC-153960/` (discovery) and `1.2-validation_GSE272626/` (validation).
Those folders are **left untouched** as the reference the new outputs were diffed against
(see `VERIFICATION.md`). Inputs are the pre-filtered exports from `1.0_human_integration/`.

---

## One template per stage, rendered per cohort

Each analysis stage is one parameterised R Markdown file. Stages 1-5 are rendered once per
cohort with identical code; stages 4.2 and 6 run once, after both cohorts. Anything that differs
between cohorts lives in `R/config.R` -- and after reconstruction, the only per-cohort entries
are the input file, a label and the (GSE272626-only) subtype table. Design, filters,
thresholds, covariates and methods are shared.

| Stage | File | Per cohort? | Replaces |
|---|---|---|---|
| 1 | `1_de.Rmd` -- DESeq2, Table 1, PCA, concordance, signature, all-gene overlap | yes | B sec.0-5, 5B, 6C, 6E; val-1 sec.1-2.4 |
| 2 | `2_enrichment.Rmd` -- GSEA (GO/KEGG/matrisome), ORA with 3 backgrounds | yes | B sec.5.E, 6, 6B, 6D, 6D.1, 6D.2; val-1 sec.2.5-2.7 |
| 3 | `3_signature.Rmd` -- 8 scores x 3 signatures, ALS-vs-control distinguishing AUC, phenotype, KM, Cox, PH check, AFT | yes | C; val-1 sec.3-9 |
| 4.1 | `4.1_prognostic.Rmd` -- per-gene Cox (+ PH check), 7-learner CV (KM / ROC on out-of-fold risk), stability, consensus, shared panel | yes | D sec.1-7; val-2 sec.5, 7.0 |
| 5 | `5_tf.Rmd` -- CollecTRI ULM, regulon ORA (gated), TF->duration Cox, PROGENy, networks | yes | E; val-1 sec.10 |
| 6 | `6_concordance.Rmd` -- cross-cohort replication, ECM families, NES, signature performance | once | val-3; val-1 sec.2.8 |
| 4.2 | `4.2_crosscohort_ml.Rmd` -- leakage-free two-way ranking over the 4 datasets (held-out KM / ROC; no discovery refit), shared-panel derivation | once | val-2 sec.7b, 7b.1, 7b.2, 7c |

Not ported by design: model freezing (D sec.9) and frozen-model transfer (val-2 sec.6-7a),
replaced by stage 4.2; nomogram / calibration / DCA (already disabled); cell composition (discarded).

**The analysis signature is derived once, in discovery** (`SIGNATURE_FROM`), and applied
unchanged to GSE272626 in stages 3-5. Each cohort's own concordant matrisome set is still
computed in stage 1 and used for that cohort's descriptive ORA in stage 2.

## Layout

```
R/            packages.R config.R io.R de.R enrichment.R scoring.R survival.R tf.R concordance.R
              (figures.R is at the project root: ../R/figures.R)
tools/        diff_csv.R -- old-vs-new verification
1_de.Rmd ... 6_concordance.Rmd (4.1, 4.2 between 3 and 5)
render_all.R  dependency-ordered driver + md5 manifest (results/manifest.csv)
results/<cohort>/<tag>/<stage>/     per-cohort outputs; tag = primary | adj_<covars>
results/crosscohort/<tag>/{concordance,ml}/
logs/         one HTML per stage x cohort
VERIFICATION.md   old vs new, every output, every difference classified
```

Stages hand over through `<stage>_stage.rds` files read with `load_stage()`; there is no
hand-copying between folders any more.

## Starting from any stage -- inputs, outputs, skipped steps

Each stage begins with `check_inputs()`: it prints the files it needs with their dates and stops
with "render <stage> for <cohort>" if one is missing. A stage can therefore be run on its own
whenever its inputs below exist. `<c>` = `results/<cohort>/primary`.

| Stage | Reads | Writes (hand-off in bold) | Slow steps cached (skipped if present) |
|---|---|---|---|
| 1 | `1.0_human_integration/<cohort>_ALS_vs_pooledControl.Rdata`, Naba masterlist, (GSE272626) subtype table | **`<c>/de/de_stage.rds`**, DE/DEG/signature CSVs | `de_cervical.Rdata`, `de_lumbar.Rdata` (DESeq2), `PCA_overall_VST.Rdata` |
| 2 | `<c>/de/de_stage.rds` | **`<c>/enrichment/enrichment_stage.rds`**, GSEA/ORA CSVs | `gsea_all_regions.Rdata` (gseGO+simplify, gseKEGG, matrisome GSEA; ~30 min), `ORA_updown_2BG.Rdata`, `ORA_updown_2BG_simplifiedGO.Rdata`, `ORA_GO_by_division_3BG.Rdata` |
| 3 | cohort Rdata, discovery `de_stage.rds` | **`<c>/signature/signature_stage.rds`**, score / AUC / Cox CSVs | `normalized_data.Rdata` (VST + limma; shared with 4-5) |
| 4 | cohort Rdata, discovery `de_stage.rds`, (stage-3 `normalized_data.Rdata`, else recomputed) | **`<c>/prognostic/prognostic_stage.rds`**, Cox / CV / stability CSVs | `cache_ml_cv.Rdata`, `cache_stability.Rdata`, `cache_full_fits.Rdata` |
| 5 | cohort Rdata, own + discovery `de_stage.rds` | **`<c>/tf/tf_stage.rds`**, ULM/ORA/survival CSVs, per-sample activity CSVs | `collectri_net.Rdata`, `progeny_net.Rdata`, `cache_ulm_activity.Rdata`, `cache_progeny_activity.Rdata` |
| 6 | both cohorts' `de_stage.rds` (+ optional `enrichment_`, `signature_stage.rds`) | `results/crosscohort/primary/concordance/` | none needed (< 1 min) |
| 4.2 | both cohorts. `prognostic_stage.rds` | `results/crosscohort/primary/ml/` | `cache_rank_<mode>.Rdata` x 3 (~5 min each) |

A cache is reused only if the inputs and settings it was built from are unchanged (its key is
stored inside it); otherwise the step recomputes automatically. Each knitted report states for
every slow step `[cache] LOADED ... -- step skipped` or `computing`. To force a recompute: delete
that `.Rdata`, or set `FORCE_RERUN <- TRUE` in `R/config.R` for everything.

## Running

From this folder (Rscript is not on PATH: use `"C:/Program Files/R/R-4.4.3/bin/Rscript.exe"`,
and set `RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"`):

```
Rscript render_all.R                 # everything, in order
Rscript render_all.R 3 4             # selected stages
Rscript render_all.R 1 --cohort GSE272626
```

Caches (`cached()` in `R/io.R`) are keyed on their inputs and settings, so a changed setting
recomputes instead of silently reusing a stale object. Runtime: stage 2 (GSEA + GOSemSim) is
the slow one, ~30 min per cohort.

## Switches in `R/config.R`

| Setting | Default | Effect |
|---|---|---|
| `EXTRA_COVARS` | none | e.g. `c("age_at_death","RIN","PMI")`, or env var `EXTRA_COVARS=RIN` for one run: confounder sensitivity run into `results/<cohort>/adj_.../` (numeric terms centred / scaled). render_all.R writes its HTML to `logs/` under the primary name, so render adjusted runs to `logs/adj_<covars>/` (done for adj_RIN). |
| `SHRINK_LFC` | FALSE | apeglm-shrunken reported log2FC; GSEA always ranks on the unshrunken Wald stat |
| `CV_SCALING` | `per_dataset` | AUDIT C1; stage 4.2 always reports all three modes |
| `SIGNATURE_FROM` | GSE153960 | cohort whose concordant set is the analysis signature |
| `SHARED_PANEL` | 6 genes | pre-specified; stage 4.2 re-derives it and warns on mismatch |
| `AFT_DISTS` | weibull, lognormal, loglogistic | AFT error distributions fitted next to every score Cox (stage 3 sec.9.3) |
| `PH_ALPHA` | 0.05 | cox.zph p below this flags a proportional-hazards violation |
| `EXCLUDE_SUBJECTS` | none | donor-exclusion sensitivity (env var too); results to `results/<cohort>/excl_.../` |
| `DESEQ_ALPHA` | 0.05 (= PADJ_CUT) | DESeq2 `results(alpha)` for independent filtering (vs default 0.1: GSE153960 identical, GSE272626 lumbar DEGs 175 -> 172) |
| `P_ADJUST` | BH | the multiple-testing method of every enrichment call and stage 3 FDR column |
