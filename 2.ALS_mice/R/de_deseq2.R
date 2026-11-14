## R/de_deseq2.R
## DESeq2 wrapper.
##
## Improvements vs. the original notebooks:
##   - design formula is configurable (handles ~ Group, ~ Batch + Group, ~ Sex + Group)
##   - rlog vs vst is configurable (keep rlog default; switch to vst on large datasets)
##   - we no longer call results() AND lfcShrink() redundantly — lfcShrink() with
##     coef= is enough (#9 in the review)
##   - returns a list rather than abusing global state
##   - reference-level safety: warns if requested reference isn't present
##   - filter parameters (min_count, min_samples) are explicit, not hard-coded

run_deseq2 <- function(exprSet,
                       sample_anno,
                       design          = "~ Group",
                       contrast        = NULL,        # c("Group", "TREATMENT", "REF")
                       reference_level = NULL,        # e.g. "WT"
                       min_count       = 10,
                       min_samples     = 3,
                       transform       = c("rlog", "vst"),
                       blind_transform = TRUE,
                       batch_col       = NULL) {      # ComBat correction on this column

  transform <- match.arg(transform)
  stopifnot(is.character(design), length(design) == 1)

  ## ---- alignment -----------------------------------------------------------
  if (!all(colnames(exprSet) %in% rownames(sample_anno))) {
    stop("Samples in exprSet are missing from sample_anno: ",
         paste(setdiff(colnames(exprSet), rownames(sample_anno)), collapse = ", "))
  }
  sample_anno <- sample_anno[colnames(exprSet), , drop = FALSE]

  ## ---- counts must be integers --------------------------------------------
  if (!is.matrix(exprSet)) exprSet <- as.matrix(exprSet)
  if (!is.integer(exprSet[1, 1])) storage.mode(exprSet) <- "integer"

  ## ---- build dds -----------------------------------------------------------
  log_step(sprintf("Building DESeqDataSet (design = %s)", design))
  dds <- DESeqDataSetFromMatrix(countData = exprSet,
                                colData   = sample_anno,
                                design    = as.formula(design))

  ## reference level
  if (!is.null(reference_level)) {
    if (!reference_level %in% levels(dds$Group)) {
      stop(sprintf("reference_level '%s' not found in Group levels: %s",
                   reference_level, paste(levels(dds$Group), collapse = ", ")))
    }
    dds$Group <- relevel(dds$Group, ref = reference_level)
  }

  ## low-count filter
  keep <- rowSums(counts(dds) >= min_count) >= min_samples
  log_step(sprintf("Filtering: keeping %d / %d genes with >=%d counts in >=%d samples",
                   sum(keep), length(keep), min_count, min_samples))
  dds  <- dds[keep, ]

  ## ---- run DESeq -----------------------------------------------------------
  log_step("Running DESeq()")
  dds <- DESeq(dds)

  ## ---- contrast & shrinkage ------------------------------------------------
  if (is.null(contrast)) {
    stop("contrast is required. Provide e.g. c('Group','TREATMENT','REF').")
  }
  coef_name <- sprintf("%s_%s_vs_%s", contrast[1], contrast[2], contrast[3])
  log_step(sprintf("Shrinking LFC for coef = %s", coef_name))

  ## (#9) lfcShrink with coef= is sufficient — no need to call results() first.
  ## If apeglm fails (e.g. coef not in resultsNames), fall back to ashr.
  res <- tryCatch(
    lfcShrink(dds, coef = coef_name, type = "apeglm"),
    error = function(e) {
      log_step(sprintf("apeglm failed (%s); falling back to ashr.", conditionMessage(e)))
      lfcShrink(dds, contrast = contrast, type = "ashr")
    }
  )

  ## ---- DE table ------------------------------------------------------------
  resOrdered  <- res[order(res$padj), ]
  DEG_DEseq2  <- na.omit(as.data.frame(resOrdered))

  ## ---- transformation for visualisation -----------------------------------
  log_step(sprintf("Applying %s transformation", transform))
  if (transform == "rlog") {
    rld         <- rlog(dds, blind = blind_transform)
  } else {
    rld         <- vst(dds,  blind = blind_transform)
  }
  rlog_counts <- as.data.frame(assay(rld))

  ## ---- optional ComBat batch correction (visualisation only) --------------
  combat_transformed_data <- NULL
  if (!is.null(batch_col)) {
    if (!batch_col %in% colnames(sample_anno)) {
      stop(sprintf("batch_col '%s' not in sample_anno columns.", batch_col))
    }
    log_step(sprintf("Running ComBat on batch = %s (for visualisation only)", batch_col))
    combat_transformed_data <- sva::ComBat(
      dat   = as.matrix(rlog_counts),
      batch = sample_anno[[batch_col]],
      mod   = model.matrix(~ Group, data = colData(rld))
    )
  }

  list(
    dds                     = dds,
    res                     = res,
    rld                     = rld,
    rlog_counts             = rlog_counts,
    DEG_DEseq2              = DEG_DEseq2,
    combat_transformed_data = combat_transformed_data,
    transform               = transform,
    contrast                = contrast,
    coef_name               = coef_name
  )
}
