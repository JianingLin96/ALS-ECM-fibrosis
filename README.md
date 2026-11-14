# ALS spinal cord matrisome / ECM RNA-seq

Human ALS spinal-cord bulk RNA-seq, discovery **GSE153960** (NYGC ALS Consortium) and
validation **GSE272626**, built around a 142-gene concordant matrisome signature (84 up / 58
down; 41 core / 101 associated), plus a mouse arm (four ALS models). Keep this file pure ASCII.

## Where things are

| Folder / file | What |
|---|---|
| `1.0_human_integration/` | Cohort cleanup and integration: `0.0_GSE153960cleanup.Rmd`, `0.1_GSE153960_272626integration.Rmd`. Writes `<cohort>_ALS_vs_pooledControl.Rdata`, the input of everything human. |
| `1.new_human_analysis/` | **The human analysis.** Seven stage templates (1 DE, 2 enrichment, 3 signature scoring + Cox / AFT, 4.1 per-region duration models, 4.2 cross-cohort ML, 5 TF activity, 6 cross-cohort concordance); per-cohort stages run for both cohorts with identical code. How to run: its `README.md`. Old-vs-new proof: its `VERIFICATION.md`. |
| `2.ALS_mice/` | Mouse arm: one notebook (`1.analysis_template_combined.Rmd`), rendered once per dataset and once in integrated mode (ECM family / cross-species section). Its `input/` holds copies of the human signature and DE tables. See its `README.md`. |
| `3.Repeat_SPP1_project/` | `SPP1_replication.Rmd`: SPP1/CD44 gene-pair, module and phenotype correlations + PCA/variancePartition (SPP1 project sec. 1.3-1.5) in the four human datasets (ALS only). Reads the `1.0` exports. |
| `R/figures.R` | Shared figure helper (`save_fig`, palettes), sourced by the human stages. |

The old human notebooks (`1.1-human-NYGC-153960/`, `1.2-validation_GSE272626/`) are no longer
in this folder and no code uses them; `1.new_human_analysis/VERIFICATION.md` documents that
every result they produced is reproduced, and `1.new_human_analysis/OLD147_vs_NEW142_results.md`
compares the old 147-gene and current 142-gene results.

## Run order

1. `1.0_human_integration/0.1_GSE153960_272626integration.Rmd` (only if the inputs change).
2. `1.new_human_analysis/`: `Rscript render_all.R`, or knit `1_de.Rmd` ... `6_concordance.Rmd` (4.1 = per-cohort duration models, 4.2 = cross-cohort ML)
   in order (cohort chosen with Knit with Parameters). Slow steps are cached and skipped.
   `render_all.R` writes its reports to `1.new_human_analysis/logs/`.
3. After re-knitting human stage 1, copy into `2.ALS_mice/input/`:
   `results/GSE153960/primary/de/matrisome_concordant_signature.csv` ->
   `human_signature_GSE153960.csv`, and `results/<cohort>/primary/de/DE_results_full_<region>.csv`
   -> `human_DE_<cohort>_<region>.csv`.
4. `2.ALS_mice/`: `source("render_all.R")` (four per-dataset renders, then the integrated section of the same template).
5. `3.Repeat_SPP1_project/SPP1_replication.Rmd`: knit (needs only step 1).

## Data and code availability

This repository holds the analysis code only. Input data, donor-level clinical metadata and
all generated results are excluded (see `.gitignore`); the inputs are public and are placed in
the folders below before running.

| Folder | Files expected | Source |
|---|---|---|
| `1.0_human_integration/input_GSE153960/` | `GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt`, `GSE153960-GPL16791_series_matrix.txt`, `GSE153960-GPL24676_series_matrix.txt` | GEO GSE153960 (supplementary file and series matrices) |
| `1.0_human_integration/input_GSE153960/` | `NYGC_Flagship_ST_1_3_Metadata_ST1.csv`, `NYGC_Flagship_ST_1_3_Metadata_ST3_RNAseq.csv` | NYGC ALS Consortium supplementary tables ST1 (donor clinical / genetic data) and ST3 (RNA-seq sample metadata); access terms of the consortium apply |
| `1.0_human_integration/input_GSE272626/` | `GSE272626_RAW.tar`, `GSE272626_series_matrix.txt.gz`, sample / patient tables (`272626-supple-*.csv`, Table S1 `.xlsx`) | GEO GSE272626 and the supplementary tables of the associated publication |
| `2.ALS_mice/data/` | `GSE112629_RAW.tar`, `GSE135539_gene_counts.csv.gz`, GSE18597 series matrix + `GPL1261` annotation, `GSE289729_*counttable*.csv.gz` | GEO GSE112629, GSE135539, GSE18597, GSE289729 |
| `1.new_human_analysis/reference/`, `2.ALS_mice/reference/` | Naba matrisome masterlists (human, mouse) | Included (public; Naba et al. 2012, Matrisome Project) |

`0.0_GSE153960cleanup.Rmd` builds `GSE153960_workspace.Rdata` from the GSE153960 files above;
`0.1_GSE153960_272626integration.Rmd` then writes the per-cohort inputs used by every later stage.

Software: R 4.4.3 with Bioconductor 3.20 (DESeq2 1.46.0, limma 3.62.2, clusterProfiler 4.14.6,
fgsea 1.32.4, survival 3.8.3, glmnet 5.0); each knitted report ends with its `sessionInfo()`.

Code: <GitHub URL> (archived release: <Zenodo DOI>).

---

## Methods notes (for the manuscript)

### Design
- **Pooled controls.** Each cohort's export = that cohort's ALS + the **same pooled control
  set** (GSE153960 + GSE272626 controls) per region. ALS arms are person-disjoint (two donors
  present in both cohorts are kept in discovery only, `0.1` sec.4a.1); controls are shared, so
  ALS-vs-control replication is a half-replication: the two cohorts share their control samples.
- **Batch = `platform`**, 3 levels in **both** cohorts after pooling. DE design
  `~ platform + Sex + Group` in both; constant terms drop automatically (platform within
  GSE272626 ALS-only models).
- **DE:** DESeq2 per region; >= 10 counts in at least floor(0.25 x n) of the region's n samples
  (minimum 3; e.g. discovery 30 of 121 / 24 of 99, validation 29 of 116 / 25 of 101 -- write it this way in Methods,
  not ">= 25%"; the one expression rule, applied up front; the TF stage keeps >= 10% for its
  own VST); DEG =
  `padj < 0.05 & |log2FC| > 0.5`; unshrunken MLE log2FC.
- **Signature:** matrisome genes significant and same-direction in cervical and lumbar of
  GSE153960 -- the concordant overlap itself, with no second filter (since 2026-10-01; counts in
  `results/GSE153960/primary/de/signature_counts_byDivision.csv`). Derived once in discovery,
  applied unchanged to GSE272626.
  Cervical/lumbar agreement is largely within-donor consistency, because most donors contribute both regions.

### Enrichment
- GSEA on the unshrunken Wald statistic: gseGO (ALL), gseKEGG, matrisome whole / core /
  associated. General GO redundancy-reduced (GOSemSim Wang, cutoff 0.7) for display; full
  tables retained.
- ORA of the concordant matrisome DEGs under three backgrounds: all DE-tested genes, the
  measured matrisome, and the measured genes of the query's own division (removes the subset
  artefact). KEGG is a live API -- record the access date.

### Terminology (all tissue is postmortem)
- ALS vs control AUCs are the **distinguishing performance** of end-stage tissue, not
  diagnostic accuracy -- do not write "diagnostic".
- Every donor died and duration is fully observed: the outcome is **disease duration** (onset
  to death). Cox / AFT / KM results are cross-sectional **associations with disease
  duration**, not survival prediction or prognosis. KM y-axis = proportion of patients with
  duration > t.

### Scoring and association with duration
- Eight per-sample scores x three signatures (all / core / associated): Eigengene PC1,
  singscore whole / up / down (main text), ssGSEA whole / up / down and deltaZ (supplement).
- ALS-vs-control (distinguishing) and phenotype analyses use VST +
  `limma::removeBatchEffect(platform, Sex, design = ~Group)` -- an adjusted-descriptive
  analysis, not a deployable classifier.
- Cox models run on the **uncorrected** VST with covariates in-formula, per 1 SD:
  `Surv(duration) ~ x + age at onset + onset site (Limb/Bulbar) + sex [+ platform where it
  varies]`. Onset site other than Limb/Bulbar -> NA (excluded from that fit).
- **Postmortem tissue, fully observed duration** (every donor an event, no censoring): all
  duration analyses are cross-sectional associations, not prospective prognosis. Nomogram /
  calibration / decision-curve analyses are disabled for this reason.
- **Proportional hazards** (added 2026-11-01): every score, clinical and per-gene Cox model is
  tested with `survival::cox.zph` (scaled Schoenfeld residuals vs KM-transformed time; p <
  `PH_ALPHA` = 0.05 flagged; an unadjusted diagnostic). Stage 3 sec.9.2, stage 4.1 sec.2.1.
- **Accelerated failure time** (added 2026-11-01): stage 3 sec.9.3 refits every score model
  with `survival::survreg` (Weibull, log-normal, log-logistic; `AFT_DISTS`, best by AIC) on the
  same patients and covariates as the Cox. Effect = time ratio (TR) per 1 SD; TR < 1 = shorter
  duration (the counterpart of HR > 1). Log-normal / log-logistic do not assume PH; with no
  censoring the log-normal AFT is OLS on log(duration). `aft_vs_cox_summary.csv` sets TR
  next to HR.

### Machine learning (NOT mlr3proba)
Seven survival learners called directly from their packages -- LASSO / ridge / elastic-net
Cox (glmnet), random survival forest (randomForestSRC), CoxBoost, PLS-Cox (plsRcox),
supervised PCs (superpc); C-index via `survival::concordance(reverse = TRUE)` (can fall below
0.5). Per region: 3 x repeated 5-fold CV (genes standardised on the training folds); KM /
time-ROC / adjusted HR on the out-of-fold consensus risk (never in-sample); bootstrap Lasso
stability selection. Across cohorts: leakage-free two-way cohort split (train one cohort's
ALS, test the other's two datasets, both directions), bootstrap 95% CIs, each dataset z-scored
within itself; no model is refit on discovery and carried to validation. Report the learners
as tied: their mean held-out C-indices differ by less than one SD. Exact package versions are printed in stage 4.1.
Hyperparameters: glmnet lambda.min by inner 10-fold CV (Enet alpha 0.5); RSF 500 trees;
CoxBoost 100 steps; plsRcox 2 components; superpc threshold 1.0, 1 component.

Drop-in sentence: "The association of the complete 142-gene matrisome-DEG signature with disease
duration was further evaluated using a machine-learning framework comprising seven survival learners --
LASSO-, ridge- and elastic-net-penalized Cox regression (glmnet vX.X), random survival forests
(randomForestSRC vX.X), CoxBoost (vX.X), partial least squares Cox regression (plsRcox vX.X)
and supervised principal components (superpc vX.X) -- with discrimination assessed by Harrell's
concordance index under repeated cross-validation (survival vX.X)."

**Shared replicated panel:** PLAU, HTRA4, CTSB, CTSL, CTSZ, HPSE (6 genes with the 142-gene
signature; CTSH and CTSS dropped) -- per-gene Cox p < 0.05 and HR > 1 in all four cohort x
region analyses (re-derived in stage 4.2). Selected and
evaluated on the same data: a descriptive replicated-gene set, not a validated classifier.

### TF activity
- **Q1, ULM activity:** CollecTRI regulons, per-sample ULM on the uncorrected per-region VST;
  limma contrast `activity ~ disease + sex [+ platform]`; FDR < 0.1. The same activities feed
  the TF -> duration Cox.
- **Q2, regulon ORA** of four query sets: (A) the 142-gene signature, (B) the measured matrisome,
  (C) each region's own DEGs, (D) all expressed genes (null). The "gated" correction restricts
  ORA to a region's ULM-significant TFs and recomputes BH there -- a focused selection
  heuristic, **not** controlled FDR.
- PROGENy pathway activity (MLM), same contrast.

### Multiple testing
Every adjusted p-value in the project is Benjamini-Hochberg FDR (`P_ADJUST = "BH"`): DESeq2
`padj`, limma `adj.P.Val`, clusterProfiler `p.adjust` (GSEA and ORA; the Storey q-value filter
is switched off since 2026-11-01), maSigPro (`MT.adjust = "BH"`) and every explicit
`p.adjust(..., "BH")` (per-gene Cox, TF ULM / regulon ORA / TF-duration, SPP1 correlations).
Stage 3 reports BH FDR within region (24 signature x method tests) next to every score-level
p (`wilcox_FDR`, `pearson_FDR`, `logrank_FDR`, `score_FDR`, `LRT_FDR`, `TR_FDR`). To state in
Methods: the TF "gated" FDR is BH within the ULM-selected TFs (a selection heuristic); Table 1,
Fisher overlap and PH diagnostics are unadjusted.

### Sensitivity analyses (discovery, stage 1 only; compared in stage 1 sec.5)
- RIN, and RIN + age at death, as extra DE covariates (`EXTRA_COVARS`): sensitivity only (user
  decision 2026-11-01); stage 1 sec.1.3 shows RIN is a minor axis of sample variation.
- Possible PLS donor NEUAG831KFQ excluded, and control 17-225-99 (suspected-ALS symptoms in its
  comorbidity record) excluded (`EXCLUDE_SUBJECTS`).
- Run as e.g. `EXTRA_COVARS=RIN,age_at_death` / `EXCLUDE_SUBJECTS=NEUAG831KFQ` with the HTML
  sent to `logs/<tag>/`; results land in `results/GSE153960/<tag>/`; the stage 1 report compares each run with the primary signature.

### Direction-agnostic enrichment (stage 2 sec.2.1b)
The 142 signature genes (up + down together) as one ORA query, GO + KEGG, genome and
matrisome backgrounds, discovery only; each term lists its up / down genes and whether the
up / down split (sec.2.1) already found it.

### Cross-cohort concordance
Discovery and validation agree in direction (~100% of shared DEGs; Fisher OR 9-22; pi1
0.91-0.96) while global log2FC Spearman is lower (~0.6-0.75) because GSE272626 is noisier
(~1.5x higher lfcSE). Because the cohorts share their controls, these agreement measures are inflated.
