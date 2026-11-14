# =============================================================================
# R/config.R -- every tunable in the human arm, in one place.
#
# Rule: if a number or a design choice differs between cohorts, or might be
# changed for a sensitivity analysis, it belongs HERE and not inside a chunk.
# That is what makes "did discovery and validation run the same code?" an
# answerable question.
# =============================================================================

## ---- caching ------------------------------------------------------------------
## Slow steps (DESeq2, GSEA, GOSemSim, ORA, ML CV, bootstraps, cross-cohort ranking,
## TF activity) are wrapped in cached(): if their .Rdata exists and was built from
## the same inputs and settings, it is loaded and the step is skipped. Set TRUE to
## recompute everything regardless (or delete a single .Rdata to redo one step).
FORCE_RERUN <- FALSE

## ---- paths ------------------------------------------------------------------
## Resolved relative to 1.new_human_analysis/, which is the working directory
## when render_all.R runs.
DIR_INTEGRATION <- "../1.0_human_integration"
DIR_ROOT_R      <- "../R"                      # figures.R lives at project root
DIR_RESULTS     <- "results"
MATRISOME_CSV   <- "reference/Hs_Matrisome_Masterlist_Naba_et_al_2012.csv"   # Naba et al. 2012

## ---- cohorts ----------------------------------------------------------------
## `covars` are the DESeq2 design terms that precede Group. They are IDENTICAL
## for both cohorts: although GSE272626's own samples come from one platform,
## its export carries the pooled GSE153960 controls, so `platform` has 3 levels
## there too (the old validation notebook sec.2.1 also used ~ platform + Sex +
## Group). run_de() drops any term that turns out to be constant in a given
## subset (e.g. platform within GSE272626 ALS-only analyses), and says so.
##
## IMPORTANT (AUDIT S2): both cohorts' exports contain the SAME pooled controls
## (49 from GSE153960 + 15 from GSE272626). Only the ALS arm differs. The
## ALS-vs-control comparison is therefore a half-replication, and the genuinely
## independent validation is the within-ALS prognostic analysis. `shared_controls`
## is recorded here so downstream text can state it rather than assume it.
COHORTS <- list(
  GSE153960 = list(
    id              = "GSE153960",
    label           = "Discovery (NYGC)",
    rdata           = file.path(DIR_INTEGRATION, "GSE153960_ALS_vs_pooledControl.Rdata"),
    covars          = c("platform", "Sex"),
    subtype_csv     = NULL,                     # no molecular-subtype table
    shared_controls = TRUE
  ),
  GSE272626 = list(
    id              = "GSE272626",
    label           = "Validation",
    rdata           = file.path(DIR_INTEGRATION, "GSE272626_ALS_vs_pooledControl.Rdata"),
    covars          = c("platform", "Sex"),     # 3 levels via pooled controls
    ## PatientSubtype (ALS-Glia / ALS-Ox / ALS-TD) is not in the pooled export;
    ## load_cohort() attaches it by Subject -- an annotation lookup, not a filter.
    subtype_csv     = file.path(DIR_INTEGRATION, "input_GSE272626",
                                "GSE272626_SC_pdata_extension.csv"),
    shared_controls = TRUE
  )
)

REGIONS <- c(Cervical = "cervical", Lumbar = "lumbar")

## ---- differential expression -------------------------------------------------
## ONE expression rule, applied up front (user decision 2026-10-01):
##   DE      -- DESeq2 low-count filter, per region: >= 10 counts in at least
##              max(3, floor(0.25 * n)) of the region's n samples (floor kept, described as
##              such in Methods -- user decision 2026-11-03, review E01). Every DE-derived number (DEG counts, matrisome DEGs,
##              cervical x lumbar overlap, LFC sweep, signature) rests on it, so the
##              concordant overlap IS the signature -- no second filter at the signature.
##              (Was 10% here + a separate 25% pooled filter at the signature, which made
##              the overlap 149 and the signature 142.)
##   SCORING -- the same threshold on the pooled matrix that stage 3 VST-scores; a gene
##              passing 25% in each region passes it pooled, so it drops no signature gene.
##   TF (stage 5) keeps its own >= 10 counts in >= 10% rule (user decision 2026-10-01).
FILTER_DE      <- list(min_count = 10, min_frac = 0.25)
FILTER_SCORING <- list(min_count = 10, min_frac = 0.25)

PADJ_CUT <- 0.05
LFC_CUT  <- 0.5

## Robustness sweep of the cervical/lumbar matrisome overlap (old B sec.6C).
## 0.263 ~ log2(1.2); 1 = log2(2).
LFC_SWEEP <- c(0, 0.263, 0.5, 1)

## The ANALYSIS signature is derived once, in discovery, and applied unchanged
## to every cohort (stages 3-5). Each cohort's own concordant matrisome DEG set
## is still computed in stage 1 and used for that cohort's descriptive ORA.
SIGNATURE_FROM <- "GSE153960"

## Table 1 variables (tableone). Variables absent or all-NA in a cohort are
## dropped with a message, so both cohorts run the same call.
TABLE1_VARS    <- c("Sex", "OnsetSite", "Age.at.Symptom.Onset", "Age.at.Death", "RIN",
                    "Disease.Duration.in.Months", "PMI", "PatientSubtype")
TABLE1_FACTORS <- c("Sex", "OnsetSite", "PatientSubtype")
TABLE1_NONNORM <- c("PMI", "Disease.Duration.in.Months")

## AUDIT M1. FALSE reproduces the published analysis (unshrunken MLE log2FC).
## TRUE applies apeglm shrinkage to the REPORTED effect sizes; the Wald stat
## used to rank genes for GSEA is taken from the unshrunken fit either way,
## which is the correct pairing.
SHRINK_LFC   <- FALSE
SHRINK_TYPE  <- "apeglm"

## AUDIT S1. Extra covariates for the confounder SENSITIVITY analysis (user decision
## 2026-11-01: RIN and age at death are sensitivity analyses, not the primary design).
## Setting this to e.g. c("RIN", "age_at_death") reruns the arm adjusted; results go
## to a separate directory (see RESULT_TAG) so the primary analysis is never
## overwritten. Numeric terms are centred / scaled in run_de().
##
## NOTE: RIN is complete in both cohorts and age at death nearly so (run_de() drops
## samples with a missing model term and reports how many); PMI is missing for ~25%
## of GSE153960 and ~75% of GSE272626 ALS, so a PMI run is meaningful in GSE153960 only.
## Can also be set for one run without editing this file, e.g. from the shell:
##   EXTRA_COVARS=RIN,age_at_death Rscript render_all.R 1 --cohort GSE153960
EXTRA_COVARS <- if (nzchar(Sys.getenv("EXTRA_COVARS"))) strsplit(Sys.getenv("EXTRA_COVARS"), "[,+ ]+")[[1]] else character(0)

## Donor-exclusion sensitivity (Subject IDs, every sample of the donor in every region).
## 2026-11-01: NEUAG831KFQ, cause of death "Complications from ALS/PLS" (possible PLS).
## Set here or per run: EXCLUDE_SUBJECTS=NEUAG831KFQ Rscript render_all.R 1 --cohort GSE153960
EXCLUDE_SUBJECTS <- if (nzchar(Sys.getenv("EXCLUDE_SUBJECTS"))) strsplit(Sys.getenv("EXCLUDE_SUBJECTS"), "[,+ ]+")[[1]] else character(0)

RESULT_TAG <- if (!length(EXTRA_COVARS) && !length(EXCLUDE_SUBJECTS)) "primary" else
  paste(c(if (length(EXTRA_COVARS)) paste0("adj_", paste(EXTRA_COVARS, collapse = "_")),
          if (length(EXCLUDE_SUBJECTS)) paste0("excl_", paste(EXCLUDE_SUBJECTS, collapse = "_"))), collapse = "__")

## DESeq2 results(alpha): the FDR target independent filtering optimises for. DESeq2's
## default is 0.1; the DEG cut is PADJ_CUT = 0.05. Checked 2026-11-01: alpha = 0.05 leaves
## GSE153960 (DEGs, 142-gene signature) identical and removes 3 GSE272626 lumbar DEGs
## (175 -> 172; its own concordant set unchanged at 12). Set to 0.05 = PADJ_CUT (user decision
## 2026-11-01), so independent filtering targets the FDR the DEGs are called at.
DESEQ_ALPHA <- PADJ_CUT

## ---- enrichment --------------------------------------------------------------
GO_SIMPLIFY <- list(cutoff = 0.7, measure = "Wang")
## GSEA (gseGO / gseKEGG): identical in both old notebooks.
GSEA_PARAMS <- list(minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.25)
## GO terms whose Description matches this pattern form the "ECM layer".
ECM_TERM_PATTERN <- "extracellular matrix"
ECM_DOT_PADJ     <- 0.10    # an ECM GO term enters the combined dotplot if p.adj < this
ECM_DOT_TOP      <- 10      # ... and is among the top-N by min p.adj
## BH only (user decision 2026-11-01): clusterProfiler keeps a term if pvalue < cut AND
## p.adjust (BH) < cut AND Storey qvalue < qvalue; qvalue = 1 switches the Storey filter
## off, so every ORA call is BH FDR < 0.05. (Was qvalue = 0.10.)
ORA_CUT     <- list(pvalue = 0.05, qvalue = 1)
P_ADJUST    <- "BH"   # the one multiple-testing method of the project
TOP_TERMS   <- list(dotplot = 8, updown = 8, per_division = 6)

## Three ORA backgrounds (AUDIT: the matrisome query makes generic ECM terms
## significant by construction).
##   genomeBG    -- all DE-tested genes
##   matrisomeBG -- the measured matrisome; matrisome-wide enrichment cancels
##   divisionBG  -- the measured genes of the query's OWN division; removes the
##                  subset artefact that leaves structural terms significant
##                  under matrisomeBG
ORA_BACKGROUNDS <- c("genomeBG", "matrisomeBG", "divisionBG")

## ---- scoring / disease duration ------------------------------------------------------
## Eight per-sample scores; the first four are the main-text methods.
SCORE_METHODS <- c("Eigengene_PC1", "singscore_whole", "singscore_up", "singscore_down",
                   "ssGSEA", "ssGSEA_up", "ssGSEA_down", "deltaZ")
MAIN_METHODS  <- SCORE_METHODS[1:4]
SUBTYPE_KEEP  <- c("ALS-Glia-cord", "ALS-Ox-cord")   # demographic Cox subtype arm

ML_LEARNERS   <- c("Lasso", "Ridge", "Enet", "RSF", "CoxBoost", "plsRcox", "SuperPC")
CV_REPS       <- 3          # within-region repeated k-fold CV (D sec.6)
CV_K          <- 5
CONSENSUS_MIN_C <- 0.55     # learners with CV C >= this enter the consensus risk
STAB_B        <- 100        # stability-selection bootstraps
STAB_THRESH   <- 0.7
EVAL_TIMES    <- c(18, 36, 54)   # months, time-dependent AUC landmarks
CV_BOOT       <- 200        # bootstrap reps for held-out C-index CIs
## Accelerated failure time models (stage 3 sec.9.3), fitted next to every score Cox.
## Weibull is both PH and AFT (its TR maps onto the Cox HR); log-normal and log-logistic
## do not assume proportional hazards. AIC picks the best fit per model.
AFT_DISTS     <- c("weibull", "lognormal", "loglogistic")
PH_ALPHA      <- 0.05       # cox.zph p below this = proportional-hazards assumption flagged

SEED          <- 42

## Genes with per-gene Cox p < 0.05 and HR > 1 in all four cohort x region
## analyses. Pre-specified here; stage 7 re-derives it and warns on mismatch.
## 2026-09-30: re-derived after the C9 + onset + rounding fixes (142-gene signature);
## CTSH and CTSS no longer reach p < 0.05 in all four tables (was 8 genes with them).
SHARED_PANEL <- c("PLAU", "HTRA4", "CTSB", "CTSL", "CTSZ", "HPSE")

## ---- TF activity (stage 5) --------------------------------------------------
TF_ULM_FDR <- 0.1    # ULM differential activity: which TFs enter the gated ORA
TF_ORA_FDR <- 0.05   # gated regulon ORA hit threshold (user decision 2026-10-03; was 0.1)
## TFs for the Cox forest = UNION of the TFs hit (ULM FDR < 0.1 AND gated ORA FDR < 0.05) in
## ALL FOUR datasets (2 cohorts x 2 regions) for the matrisome_DEG query (IRF8, NFATC2, SMAD4,
## SPI1) OR the all_DEG_perRegion query (IRF8, RUNX1, SPI1). 142-gene results, 2026-10-03.
## (At gated ORA FDR < 0.1 it was 8 TFs: + HOXD3, IRF1, NFAT5.)
TF_CANDIDATES <- c("IRF8", "NFATC2", "RUNX1", "SMAD4", "SPI1")   # all hits
## RUNX1 dropped by user decision 2026-11-09 from the Cox forest AND the mouse TF panel
## (the mouse arm reads TF_FOREST); it stays in TF_NETWORK.
TF_FOREST  <- setdiff(TF_CANDIDATES, "RUNX1")
## Regulon-network panel. Discovery's list (E sec.1.6) is used for both cohorts;
## the old validation copy had drifted to c("HOXD3","IRF1","IRF8","NFATC2",
## "NFAT5","SPI1","KLF5").
## + the TF_FOREST TFs (2026-11-03, review E04): the manuscript Fig. 4E NFATC2 network was
## not in this list, so the current code could not regenerate it.
TF_NETWORK <- union(c("RFXAP", "RFXANK", "RFX5", "IRF8", "IRF1", "SPI1", "KLF5"), TF_CANDIDATES)

## AUDIT C1 -- feature standardisation in the cross-cohort ranking (stage 7).
##   "test_self"   old behaviour; reproduces the published ranking
##   "train"       training centre/scale applied to the (other-platform) test set
##   "per_dataset" every dataset z-scored within itself, train and test alike
## See R/survival.R for the reasoning. Stage 7 always reports all three.
CV_SCALING       <- "per_dataset"
CV_SCALING_MODES <- c("test_self", "train", "per_dataset")

## ---- helpers -----------------------------------------------------------------
cohort_cfg <- function(id) {
  if (!id %in% names(COHORTS))
    stop("Unknown cohort '", id, "'. Known: ", paste(names(COHORTS), collapse = ", "))
  COHORTS[[id]]
}

## Every output path funnels through here, so results can never land in the
## wrong cohort's directory and a sensitivity run cannot overwrite the primary.
out_dir <- function(cohort, stage, create = TRUE) {
  p <- file.path(DIR_RESULTS, cohort, RESULT_TAG, stage)
  if (create) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

config_report <- function() {
  cat("---- configuration ----\n")
  cat(sprintf("  result tag      : %s\n", RESULT_TAG))
  cat(sprintf("  DE filter       : >=%d counts in >=%.0f%% of samples\n",
              FILTER_DE$min_count, 100 * FILTER_DE$min_frac))
  cat(sprintf("  scoring filter  : >=%d counts in >=%.0f%% of samples\n",
              FILTER_SCORING$min_count, 100 * FILTER_SCORING$min_frac))
  cat(sprintf("  thresholds      : padj < %.2f, |log2FC| > %.2f\n", PADJ_CUT, LFC_CUT))
  cat(sprintf("  lfcShrink       : %s%s\n", SHRINK_LFC,
              if (SHRINK_LFC) paste0(" (", SHRINK_TYPE, ")") else " (unshrunken MLE)"))
  cat(sprintf("  extra covariates: %s\n",
              if (length(EXTRA_COVARS)) paste(EXTRA_COVARS, collapse = ", ") else "(none)"))
  cat(sprintf("  CV scaling      : %s (stage 7 also reports %s)\n", CV_SCALING,
              paste(setdiff(CV_SCALING_MODES, CV_SCALING), collapse = ", ")))
  cat(sprintf("  signature from  : %s\n", SIGNATURE_FROM))
  cat(sprintf("  seed            : %d\n", SEED))
}

## ---- cross-cohort (stages 6-7) ---------------------------------------------------
PNN_CSV            <- "../2.ALS_mice/input/PNN_4panels.csv"   # perineuronal-net gene list
ECM_MIN_SIG_COLS   <- 2      # "reproducible" ECM gene = DEG in >= this many of 4 columns
REPL_BASEMEAN_GRID <- c(0, 10, 50, 100, 500)
