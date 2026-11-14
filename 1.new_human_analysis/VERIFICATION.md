# VERIFICATION -- old vs new, stage by stage

Every output of the reconstructed pipeline is diffed against the corresponding
old output (`tools/diff_csv.R`). Each difference is classified as exactly one of:

- **H** harmonisation -- the two old notebooks disagreed; the discovery (1.1)
  version is now used for both cohorts (user decision 2026-09-28), so the
  validation number changes.
- **F** audit fix -- intended behavioural change, documented in code.
- **C** cosmetic -- labels / column names / file layout only; values identical.
- **S** stale baseline -- the old output predates a change in its own inputs.
- **N** numerical noise -- permutation-based statistic, seeded differently.

Anything else would be a bug.

---

## Stage 1 -- differential expression (`1_de.Rmd`)

Rendered for both cohorts via `render_all.R 1` (first ever run of the driver:
works, manifest written).

| Output | GSE153960 vs B | GSE272626 vs val-1 |
|---|---|---|
| `DE_results_full_<region>.csv` | identical (log2FC, padj max diff 0) | identical (17,323 / 17,411 genes, all columns 0) |
| `matrisome_concordant_signature.csv` | identical, 147 genes | (this cohort's own set; no old counterpart) |
| `..._overlap_allconcordant.csv` (154) | identical | - |
| `matrisome_DEG_cervical_lumbar(_wide).csv` | identical (C: region label `Cervical` not `Cervical_Spinal_Cord`) | - |
| `matrisome_overlap_LFCthresholds.csv`, `..._genes_by_LFCthreshold.csv` | identical | - |
| `allgene_DEG_cervical_lumbar_overlap.csv` (1,665) | identical | - |
| `DEG_padj05_<region>.csv`, `matrisome_allECMgenes_DEstats_<region>.csv` | identical | - |
| Table 1 per region | identical | now includes RIN and PatientSubtype (H) |
| `DEG_concordance/concordance_ALLsets_summary.csv` | see below | see below |

**Design fix (config).** HANDOFF said GSE272626 omits `platform`. Wrong: its
export carries the pooled GSE153960 controls, so `platform` has 3 levels there
too, and the old validation notebook used `~ platform + Sex + Group`. Config now
declares `c("platform","Sex")` for both cohorts, and the DE reproduces val-1
exactly. Within-ALS analyses drop `platform` automatically (constant).

**Concordance (H + F).** Old discovery counted "significant in both regions" by
padj only; old validation by padj AND |log2FC| (the project DEG definition).
`n_sig_both` / `pct_concordant_dir` now use the project definition; the old
discovery values are reproduced exactly in `n_sig_both_padjonly` /
`pct_concordant_dir_padjonly` (6684 / 2414 / 253). Old validation's "All
matrisome genes" set was the 147-gene signature (n = 147), discovery's was the
whole Naba matrisome (n = 725); discovery wins, so GSE272626 now reports n = 746.

---

## Stage 3 -- signature scoring (`3_signature.Rmd`)

| Output | GSE153960 vs C | GSE272626 vs val-1 |
|---|---|---|
| `signature_scores_long.csv` (limma) / `_vst_long.csv` | identical, all 5,424 scores | identical, all 5,328 scores |
| `diagnostic_summary.csv` | identical | identical |
| `duration_` / `onset_correlation_summary.csv` | identical | identical |
| `duration_class_roc_summary.csv` | identical | new (was discovery-only) |
| `km_logrank_summary.csv` | identical | identical |
| `cox_summary.csv` | identical | identical |
| `cox_demographic_summary.csv` | identical | 3 rows differ (H, below) |
| `eigengene_variance_explained.csv`, `clinical_completeness.csv` | identical | identical |

**Stale baseline (S).** The old C / val-1 CSVs lack the AUC CI, Cliff's delta and
C-index CI columns that their own code writes (README "effect sizes" pass), i.e.
they were not re-knitted after that edit. The new tables carry the columns; every
shared value is identical.

**Demographic Cox (H).** Discovery restricts this cohort to Limb/Bulbar onset;
validation did not. One GSE272626 cervical patient with unknown onset site is now
excluded from the Sex and Age univariate models and the subtype univariate model
(n 79 -> 78; e.g. age HR 1.0322 -> 1.0319, p 0.0077 -> 0.0084). Multivariate rows
were already restricted and are unchanged.

**Environment fixes found while running.** (1) `R/figures.R::save_fig()` crashed
instead of warning when `ggsave` failed (`attr(ok, ...) <<-` before `ok`
existed) -- fixed, now reports the underlying error. (2) With ggplot2 4.x,
`ggpubr::stat_compare_means()` only works if ggpubr is attached -- now attached
in `R/packages.R`.

---

## Stage 4 -- per-region duration models (`4_prognostic.Rmd`)

| Output | GSE153960 vs D | GSE272626 vs val-2 |
|---|---|---|
| `per_gene_multivariate_cox_<region>.csv` | identical (147 genes x 2) | identical |
| `shared_panel_performance.csv` | identical | identical |
| `ML_cv_cindex_by_learner.csv` | 6/14 cells differ, max 0.004 (S, below) | new (was discovery-only) |
| `stability_selection_<region>.csv` | sel_freq differs <= 0.02 (S) | sel_freq <= 0.02 (S) |
| `model_performance_by_region.csv` | apparent C / AUC differ <= 0.002 (S) | not comparable: old = frozen transfer (dropped by design) |

**Stale baseline (S), proven.** The old `matrisome_DEG_cervical_lumbar_overlap.csv`
on disk predates B's effect-size edit (it lacks the log2FC columns) and lists the
147 genes Up-first in p-value order; B's current code -- and the port -- sort
Down-first by |mean log2FC|. Gene COLUMN order changes RSF's random feature
draws and glmnet's numerical path. Re-running the new `cv_cindex()` and
`stability_select()` with the old gene order reproduces D's CV C-index for all
7 learners x 2 regions to 1e-16 and the stability selection exactly. The port is
correct; the ML numbers are sensitive to an arbitrary column order at the third
decimal (e.g. RSF cervical CV C 0.6467 vs 0.6427), which is itself worth stating
as a robustness caveat.

Dropped by design (user decision): model freezing (D sec.9) and frozen-model
transfer (val-2 sec.6 / 7a, `external_cindex_by_learner.csv`,
`algorithm_ranking_discovery_plus_validation.csv`). Stage 7 replaces them.

---

## Stage 2 -- enrichment (`2_enrichment.Rmd`)

### GSE153960 vs B sec.5.E / 6 / 6D / 6D.1

| Output | Result |
|---|---|
| GSEA (GO full, GO simplified, KEGG, matrisome x3, ECM terms), both regions | enrichment score, set size and leading-edge genes **identical** for every shared term; NES / p differ within permutation noise (N) |
| `GSEA_matrisome_NES_summary.csv` | NES within 0.013, identical significance calls |
| ORA GO (up/down x genomeBG/matrisomeBG, full + simplified) | identical terms, counts, p, q; `geneID` strings list the same genes in a different order (C: input order follows the signature order) |
| ORA KEGG | same terms; KEGG universe 6,883 -> 6,882 genes, p shifts <= 2e-5 (live API) |
| `ORA_GO_byDivision_*_backgroundComparison.csv` (3 backgrounds) | identical |

**GSEA seeding (N, behavioural change).** Every gseGO / gseKEGG / GSEA call is
now preceded by `set.seed(SEED)`; the old notebooks seeded once at the top, so
their permutation p-values depended on how many RNG draws preceded them (which
depended on which caches existed). Consequence seen here: lumbar GO has 2,207
terms under the 0.25 inclusion cut vs 2,490 before; all 283 dropped terms had
p.adj 0.20-0.25 (a BH boundary effect), and significance at 0.05 agrees for 96%
of shared terms (1,107 vs 1,073 significant). This size of permutation noise
suggests raising `nPermSimple` / `eps = 0` before publication.

**Added:** fold enrichment column on every ORA table (README "known gap").

---

## Stage 5 -- TF activity (`5_tf.Rmd`)

**Bit-identical in both cohorts** (vs E and val-1 sec.10): ULM differential activity
(1,436 / 1,437 TF x region rows), gated regulon ORA, focused intersections (per region and
both-region), all four `TFactivity_survival_Q2-*.csv`, the selected-TF per-region Cox forest,
and PROGENy. CollecTRI was read from the local OmnipathR cache (the same network version).

Harmonised without numerical effect: E's TF-survival Cox read onset site from the raw column
(so "Axial and Limb" would have become NA) while C/D recoded it to Limb; neither cohort
contains that value. The regulon-network TF panel now uses discovery's list for both cohorts
(validation's copy had drifted) -- figures only.

---

## Stage 7 -- cross-cohort ML ranking (`7_crosscohort_ml.Rmd`)

| Check | Result |
|---|---|
| `test_self` ranking vs old `crosscohort_cindex_ranking.csv` | 6/7 learners identical incl. bootstrap CIs; RSF 0.653 -> 0.647 (S: gene order) |
| Same, fed the old gene order | **all 7 learners identical** (RSF 0.6526) -- port proven exact |
| Shared panel re-derived from the four new per-gene Cox tables | CTSB CTSH CTSL CTSS CTSZ HPSE HTRA4 PLAU = config `SHARED_PANEL` |

**Finding: the old "winner" is not robust.** RSF (0.653) and Ridge (0.650) were tied; which
one ranks first depends on the (arbitrary) gene column order. With the current signature order
Ridge ranks first under `test_self` and `per_dataset`, RSF under `train`. The parsimonious
within-1-SD rule picks Lasso (or Enet) throughout. The old reported signature
(`crosscohort_signature_RSF*.csv`) is therefore one draw of a tie.

**AUDIT C1 -- scaling modes (mean held-out C over the 4 datasets):**

| learner | test_self (old) | train (HANDOFF fix) | per_dataset (default) |
|---|---|---|---|
| Ridge | 0.650 | 0.644 | 0.652 |
| RSF | 0.647 | 0.646 | 0.648 |
| Enet | 0.641 | 0.635 | 0.643 |
| plsRcox | 0.635 | 0.631 | 0.637 |
| CoxBoost | 0.635 | 0.629 | 0.634 |
| Lasso | 0.631 | 0.625 | 0.631 |
| SuperPC | 0.620 | 0.618 | 0.617 |

C1 is real but small (<= 0.006). Applying the training cohort's centre/scale to the other
platform (`train`) is uniformly the worst, as expected from uncorrected cross-platform offsets.
`per_dataset` (every dataset z-scored within itself, training and test alike) removes the
train/test inconsistency and is the default. Compact top-15 signatures agree across modes on
PLAU, HTRA4, IL1A, HPSE, FGF20, CLEC7A, ADAM28, CTSC, SRPX.

---

## Mouse arm (`../2.ALS_mice/`) -- bug review

Every sample label was checked against the GEO metadata stored in the `*_beforeDE.Rdata`
checkpoints.

| Item | Finding | Action | Effect on current results |
|---|---|---|---|
| GSE112629 labels (positional) | match GEO titles for all 24 samples | none | none |
| GSE289729 labels | title-derived, match `genotype:ch1` | none | none |
| GSE135539 count columns | labelled by POSITION; correct today (Sample_N == title "Sample N:") | parser now matches on N | none (verified identical) |
| GSE18597 probe collapse | `by()` grouped expression rows by an annotation vector in GPL order, not matrix order | aligned explicitly | none (only 3 symbol-less AFFX probes differ; verified identical) |
| GSE18597 log scale | series matrix is linear (max 13.3 after log2) | none | no double-log |
| Cross-species matching (integrated sec.2.2/2.3) | `toupper()` missed 61 Naba genes, added 17 without 1:1 orthologs, and mis-paired 16 (e.g. CXCL2->Cxcl2; true ortholog Cxcl1) | `mouse_to_human()` (babelgene) | mouse category NES moved <= 0.105; no significance flips; family gene rows unchanged |
| Human DEG rings in human+mouse plots | used the mouse threshold 0.263 | human rows use 0.5 | 29 human cells (0.27 < |log2FC| < 0.50) lose the ring |
| Core/associated overlay colours | palette indexed by p-value row order | indexed by set name | figure only; applies at next per-dataset render |
| `scripts/export_ecm_deg_files.R` | looked for object names the template no longer saves -> skipped all | reads `DEG` | utility only (nothing consumes its output) |
| TF-network plot title, "14 TFs" text | counts swapped; 8 TFs not 14 | fixed | cosmetic |

Flagged, not changed: mouse GSEA ranks on apeglm-shrunken log2FC (human: Wald stat); mouse
GSEA is unseeded; maSigPro k chosen by k-means silhouette but cut by hclust; maSigPro reads
the signature from the old `1.1` folder.

---

## Stage 2 -- GSE272626 vs val-1 sec.2.5-2.6

Matrisome NES within 0.009 of val-1, identical significance calls (N). ORA of GSE272626's
own concordant set and the three-background tables are new (no old counterpart).

Environment fix: MatrisomeAnalyzeR must be attached (`matriannotate()` looks up
`matrisome.list` on the search path).

## Stage 6 -- cross-cohort concordance (`6_concordance.Rmd`) vs val-3

**Identical, every table**: concordance summary, Fisher overlap (+ OR CI), reciprocal
replication, merged LFC (1,457 rows), UpSet memberships (any/up/down), four-way correlations
and summary, pi1, expression-filtered Spearman, noise summary, RRHO curves, ECM family dotplot
data and reproducibility. Inputs now come from the stage outputs instead of the hand-copied
CSVs in `1.2/input/discovery_GSE153960/` (which were verified in sync).

---

## Summary

No unexplained difference remains. Stages 1, 3, 5, 6 are bit-identical; stage 2 differs
only by permutation noise and a live KEGG update; stages 4 and 7 are identical given the old
gene column order (proven), and the order sensitivity is itself a finding.

---

## Caching / restartability pass (2026-09-28, late)

Every slow step is wrapped in `cached()` (skip if the result exists and was built from the
same inputs + settings; `FORCE_RERUN` overrides). Added this round: stage 4 CV, stability
selection and full-data refits; stage 5 ULM / PROGENy activities (now also exported per
sample); stage 7 ranking per scaling mode. Every stage starts with `check_inputs()`.

Two consecutive full `render_all.R` runs: all 12 renders ok both times; the second run loaded
every cache (0 slow steps recomputed), 6.2 min end to end, almost all figure rendering.

Each cached ML block now seeds itself (`set.seed(SEED)`), so a result is identical whether
computed or loaded. Side effect: stage-4 apparent (full-data) metrics use a different RNG draw
than before (same class of change as the GSEA seeding; CV and stability tables unchanged).

**Bug found (latent in D):** in GSE272626 lumbar the full-data Elastic-net selected no gene, so
its risk was constant; `scale()` turned it into NaN, the consensus risk became NaN and the KM
plot crashed. Learners with constant risk are now excluded from the consensus and reported.

---

## ML recheck (2026-09-30)

**Learner health.** All seven learners were tested directly: risk orientation (higher = shorter
duration; SuperPC orients its component by the sign of its Cox coefficient), prediction on new
data equal to prediction inside the training call, no crash. Per region x learner, every CV
repeat completes (`ML_learner_status.csv`); failures, if any, are now printed and tabulated
instead of silently dropping the repeat. The one "failing" learner is a null model, not an
error: in GSE272626 lumbar Elastic net selects no gene in 5/15 CV folds and in the full-data
refit (Lasso: 3/15 folds), i.e. the signature carries almost no learnable duration signal
there (all learners CV C 0.50-0.55).

**Stage 4 -- KM / time-ROC / adjusted HR now use out-of-fold risk.** Previously they used the
consensus of models refit on the whole region (apparent, in-sample). Now each patient's risk
comes from the CV models that did not see them (averaged over 3 repeats). CV C-index tables
are bit-identical to before. Effect (consensus risk, median split):

| | apparent (old) KM p | out-of-fold KM p | out-of-fold C | adj. HR per SD |
|---|---|---|---|---|
| GSE153960 cervical | 2.6e-07 | 6.1e-04 | 0.675 | 1.52 |
| GSE153960 lumbar | 4.7e-05 | 0.070 | 0.631 | 1.31 |
| GSE272626 cervical | 1.7e-08 | 2.3e-04 | 0.655 | 2.10 |
| GSE272626 lumbar | 3.3e-05 | 0.83 | 0.536 | 1.05 |

The apparent C is kept in `model_performance_by_region.csv` for reference only.

**Stage 7 -- discovery -> validation transfer removed.** The winner refit on pooled
discovery, the `crosscohort_signature_<learner>_*.csv` weight tables, the top-15 compact
multivariable Cox signature (fitted on discovery, applied to all four datasets) and its forest
plot are gone (files deleted, `CROSSCOHORT_TOPN` removed). The KM / time-ROC figures now use
the held-out risks the ranking already produced (each dataset scored by the model trained on
the other cohort). Ranking tables under all three scaling modes: identical to before.
Held-out KM for the top learner (Ridge, per_dataset): GSE153960 cervical p = 0.014, lumbar
p = 0.008; GSE272626 cervical p = 0.057, lumbar p = 0.025.
