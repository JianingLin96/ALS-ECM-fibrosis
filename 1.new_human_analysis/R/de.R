# =============================================================================
# R/de.R -- differential expression, defined once and run identically for
# both cohorts.
#
# Ported from B.GSE153960_DEG_analysis_20260716.Rmd section 5 and the matching
# validation code, with these changes:
#   - design terms come from config, not from an if() inside the chunk
#   - constant terms are dropped with an explicit message rather than erroring
#   - samples missing any model term are dropped WITH A COUNT (AUDIT Q3)
#   - lfcShrink is available and configurable (AUDIT M1); the GSEA ranking
#     always uses the UNSHRUNKEN Wald statistic, which is the correct pairing
#   - the contrast is stated explicitly and the factor level order asserted,
#     so the direction cannot silently invert
# =============================================================================

# -----------------------------------------------------------------------------
# run_de() -- one region of one cohort
# -----------------------------------------------------------------------------
run_de <- function(counts, clinical, covars, cohort_id, region,
                   filter = FILTER_DE, shrink = SHRINK_LFC,
                   extra_covars = EXTRA_COVARS, verbose = TRUE) {

  n_start <- ncol(counts)
  cd <- clinical

  ## ---- model terms ---------------------------------------------------------
  terms_all <- unique(c(covars, extra_covars))
  miss <- setdiff(terms_all, names(cd))
  if (length(miss))
    stop("Design term(s) absent from the clinical table: ", paste(miss, collapse = ", "))

  ## complete cases across every model term (counted, not silent)
  ok <- stats::complete.cases(cd[, c(terms_all, "Group"), drop = FALSE])
  if (any(!ok)) {
    if (verbose)
      cat(sprintf("  dropped %d sample(s) with missing values in model terms (%s)\n",
                  sum(!ok), paste(terms_all, collapse = ", ")))
    ledger_add(cohort_id, region, "complete cases on model terms",
               nrow(cd), sum(ok), paste(terms_all, collapse = "+"))
    cd <- cd[ok, , drop = FALSE]
  }

  ## Group must be a factor with Control FIRST, so that
  ## contrast = c("Group","ALS","Control") is ALS-vs-Control and cannot invert.
  ctrl_lab <- if ("Control" %in% cd$Group) "Control" else "CTL"
  cd$Group <- factor(cd$Group, levels = c(ctrl_lab, setdiff(unique(cd$Group), ctrl_lab)))
  stopifnot(levels(cd$Group)[1] == ctrl_lab, nlevels(cd$Group) == 2)
  case_lab <- levels(cd$Group)[2]

  for (v in terms_all)
    if (is.character(cd[[v]])) cd[[v]] <- factor(cd[[v]])
  for (v in terms_all)
    if (is.factor(cd[[v]]))    cd[[v]] <- droplevels(cd[[v]])

  ## drop terms that are constant in this subset (would make the design singular)
  keep_term <- vapply(terms_all, function(v) {
    x <- cd[[v]]
    if (is.factor(x)) nlevels(x) > 1 else length(unique(x[is.finite(x)])) > 1
  }, logical(1))
  if (any(!keep_term) && verbose)
    cat(sprintf("  dropped constant design term(s): %s\n",
                paste(terms_all[!keep_term], collapse = ", ")))
  rhs <- terms_all[keep_term]
  ## numeric covariates (age, RIN, PMI) centred and scaled, as DESeq2 recommends for
  ## convergence; this does not change the Group coefficient
  for (v in rhs) if (is.numeric(cd[[v]])) cd[[v]] <- as.numeric(scale(cd[[v]]))

  ## ---- counts --------------------------------------------------------------
  cnt <- counts[, cd$Sample, drop = FALSE]
  stopifnot(identical(colnames(cnt), cd$Sample))

  n_gene0  <- nrow(cnt)
  min_samp <- max(3, floor(filter$min_frac * ncol(cnt)))
  keep_g   <- rowSums(cnt >= filter$min_count) >= min_samp
  cnt      <- cnt[keep_g, , drop = FALSE]
  if (verbose)
    cat(sprintf("  low-count filter: %d/%d genes kept (>=%d counts in >=%d samples)\n",
                nrow(cnt), n_gene0, filter$min_count, min_samp))

  if (sum(cd$Group == case_lab) < 3 || sum(cd$Group == ctrl_lab) < 3)
    stop("Fewer than 3 samples in a group for ", cohort_id, "/", region)

  ## ---- fit -----------------------------------------------------------------
  fml <- stats::as.formula(paste("~", paste(c(rhs, "Group"), collapse = " + ")))
  if (verbose)
    cat(sprintf("  design %s | n = %d (%d %s / %d %s)\n", deparse(fml), ncol(cnt),
                sum(cd$Group == case_lab), case_lab,
                sum(cd$Group == ctrl_lab), ctrl_lab))

  dds <- DESeq2::DESeqDataSetFromMatrix(cnt, colData = cd, design = fml)
  dds <- DESeq2::DESeq(dds, quiet = !verbose)

  coef_nm <- paste0("Group_", case_lab, "_vs_", ctrl_lab)
  res_raw <- DESeq2::results(dds, contrast = c("Group", case_lab, ctrl_lab), alpha = DESEQ_ALPHA)

  ## Reported effect sizes: shrunken if requested. The Wald statistic used to
  ## rank genes for GSEA is ALWAYS taken from the unshrunken fit - shrinkage is
  ## for interpreting magnitudes, not for ranking.
  res_use <- res_raw
  if (shrink) {
    if (!have[["apeglm"]] && SHRINK_TYPE == "apeglm") {
      warning("apeglm not installed - reporting unshrunken log2FC.", call. = FALSE)
    } else if (!coef_nm %in% DESeq2::resultsNames(dds)) {
      warning("Coefficient '", coef_nm, "' not found; available: ",
              paste(DESeq2::resultsNames(dds), collapse = ", "),
              ". Reporting unshrunken log2FC.", call. = FALSE)
    } else {
      res_use <- DESeq2::lfcShrink(dds, coef = coef_nm, type = SHRINK_TYPE, quiet = TRUE)
      if (verbose) cat(sprintf("  log2FC shrunken (%s)\n", SHRINK_TYPE))
    }
  }

  res_df <- as.data.frame(res_use) |>
    tibble::rownames_to_column("symbol")
  res_df$stat_unshrunk <- as.data.frame(res_raw)$stat[match(res_df$symbol, rownames(res_raw))]
  if (!"stat" %in% names(res_df)) res_df$stat <- res_df$stat_unshrunk   # lfcShrink drops it
  res_df$cohort <- cohort_id; res_df$region <- region
  res_df <- res_df[order(res_df$padj, na.last = TRUE), ]

  ledger_add(cohort_id, region, "DE input", n_start, ncol(cnt), "see steps above")

  list(dds = dds, res = res_df, design = deparse(fml),
       n_case = sum(cd$Group == case_lab), n_ctrl = sum(cd$Group == ctrl_lab),
       case = case_lab, control = ctrl_lab, clinical = cd)
}

# -----------------------------------------------------------------------------
# sig_genes() -- significance calls, one definition used everywhere
# -----------------------------------------------------------------------------
sig_genes <- function(res, padj_cut = PADJ_CUT, lfc_cut = LFC_CUT, direction = c("both", "up", "down")) {
  direction <- match.arg(direction)
  keep <- !is.na(res$padj) & res$padj < padj_cut & abs(res$log2FoldChange) > lfc_cut
  if (direction == "up")   keep <- keep & res$log2FoldChange > 0
  if (direction == "down") keep <- keep & res$log2FoldChange < 0
  unique(stats::na.omit(res$symbol[keep]))
}

# -----------------------------------------------------------------------------
# ranked_list() -- GSEA input, always from the UNSHRUNKEN Wald statistic
# -----------------------------------------------------------------------------
ranked_list <- function(res) {
  d <- res[is.finite(res$stat_unshrunk) & !is.na(res$symbol) & nzchar(res$symbol), ]
  d <- d[!duplicated(d$symbol), ]
  sort(stats::setNames(d$stat_unshrunk, d$symbol), decreasing = TRUE)
}

# -----------------------------------------------------------------------------
# concordant_degs() -- genes significant and SAME-DIRECTION in both regions
#
# This defines the signature. The expression filter is applied here so that the
# exported list IS the analysis signature and nothing is dropped silently
# downstream (this was already true in the old B section 6C and is preserved).
# -----------------------------------------------------------------------------
concordant_degs <- function(res_by_region, counts_pooled, restrict_to = NULL,
                            filter = NULL, verbose = TRUE) {
  stopifnot(length(res_by_region) == 2)
  rn <- names(res_by_region)

  ## filter = NULL (the default since 2026-10-01): no second expression filter -- the
  ## DESeq2 filter already applied the project's single rule, so overlap == signature.
  if (is.null(filter)) {
    expressed <- rownames(counts_pooled)
  } else {
    min_samp <- max(3, floor(filter$min_frac * ncol(counts_pooled)))
    expressed <- rownames(counts_pooled)[
      rowSums(counts_pooled >= filter$min_count) >= min_samp]
    if (verbose)
      cat(sprintf("Extra expression filter: %d/%d genes (>=%d counts in >=%d pooled samples)\n",
                  length(expressed), nrow(counts_pooled), filter$min_count, min_samp))
  }

  pick <- function(r, dir) {
    g <- sig_genes(r, direction = dir)
    if (!is.null(restrict_to)) g <- intersect(g, restrict_to)
    g
  }
  raw_up   <- Reduce(intersect, lapply(res_by_region, pick, dir = "up"))
  raw_down <- Reduce(intersect, lapply(res_by_region, pick, dir = "down"))
  up    <- intersect(raw_up,   expressed)
  down  <- intersect(raw_down, expressed)

  dropped <- setdiff(c(raw_up, raw_down), c(up, down))
  if (verbose) {
    cat(sprintf("Concordant %s n %s: %d before expression filter (%d up, %d down); %d after (%d up, %d down)\n",
                rn[1], rn[2], length(raw_up) + length(raw_down), length(raw_up), length(raw_down),
                length(up) + length(down), length(up), length(down)))
    cat(sprintf("Dropped as low-expression (%d): %s\n", length(dropped),
                if (length(dropped)) paste(sort(dropped), collapse = ", ") else "(none)"))
  }

  ## per-gene effect sizes, so the signature table carries magnitude not just a
  ## direction label (AUDIT: effect-size reporting)
  lfc <- lapply(rn, function(r) {
    d <- res_by_region[[r]][, c("symbol", "log2FoldChange", "padj")]
    names(d) <- c("Gene", paste0(r, "_log2FC"), paste0(r, "_padj")); d
  })
  tab <- data.frame(Gene = c(up, down),
                    Direction = rep(c("Up", "Down"), c(length(up), length(down))),
                    stringsAsFactors = FALSE)
  for (d in lfc) tab <- dplyr::left_join(tab, d, by = "Gene")
  fc_cols <- grep("_log2FC$", names(tab), value = TRUE)
  tab$mean_log2FC <- rowMeans(tab[, fc_cols, drop = FALSE], na.rm = TRUE)
  tab <- tab[order(tab$Direction, -abs(tab$mean_log2FC)), ]

  list(table = tab, up = up, down = down,
       raw_up = raw_up, raw_down = raw_down, dropped_lowexpr = dropped)
}

# =============================================================================
# Stage-1 descriptive helpers, ported from B (discovery) and validation-1 sec.2.
# =============================================================================

# -----------------------------------------------------------------------------
# clinical_table1() -- Table 1 per region (B sec.2.1 / val-1 sec.1.7)
#
# Discovery's OnsetSite coding wins (grepl Limb/Bulbar, anything else -> NA);
# the validation copy passed the raw column through. Variables that are absent
# or entirely NA in a region are dropped with a message rather than erroring.
#
# split_controls = TRUE (2026-10-02): the pooled controls are shown per source
# cohort -- columns ALS | Control (GSE153960) | Control (GSE272626) |
# Control (pooled) | p | test. The p-value stays ALS vs ALL pooled controls (the
# comparison the DE model makes); the per-cohort control columns are descriptive.
# -----------------------------------------------------------------------------
## Table 1 onset site, 3 levels (user spec 2026-10-02), from the RAW onset text:
##   Bulbar = bulbar incl. axial + bulbar; Limb = limb incl. axial + limb;
##   Others = bulbar + limb, axial only, generalised, anything else;
##   Unknown = unknown / empty / missing -- kept as its own level so every ALS sample
##   that entered the DE analysis is counted and the percentages sum to 100%.
##   Analyses keep the 2-level Onset_site.
onset3 <- function(raw) {
  r <- trimws(as.character(raw))
  b <- grepl("\\bbulbar\\b", r, ignore.case = TRUE); l <- grepl("\\blimb\\b", r, ignore.case = TRUE)
  out <- ifelse(b & l, "Others", ifelse(b, "Bulbar", ifelse(l, "Limb", "Others")))
  out[is.na(r) | r == "" | grepl("^(unknown|n/?a|not available)$", r, ignore.case = TRUE)] <- "Unknown"
  factor(out, levels = c("Bulbar", "Limb", "Others", "Unknown"))
}
## manuscript row labels for the tableone output
TABLE1_LABELS <- c(n = "n", Sex = "Sex (%)", OnsetSite = "OnsetSite (%)",
                   Age.at.Symptom.Onset = "Age at onset (years, mean (SD))",
                   Age.at.Death = "Age at death (years, mean (SD))", RIN = "RIN (mean (SD))",
                   Disease.Duration.in.Months = "Disease duration (months, median [IQR])",
                   PMI = "PMI (hours, median [IQR])", PatientSubtype = "Molecular subtype (%)")

clinical_table1 <- function(cl, vars = TABLE1_VARS, factors = TABLE1_FACTORS,
                            nonnorm = TABLE1_NONNORM, split_controls = TRUE) {
  num <- function(x) suppressWarnings(as.numeric(x))
  d <- data.frame(
    GSE_series                 = cl$GSE_series,
    Group                      = cl$Group,
    Sex                        = factor(c(F = "Female", M = "Male")[as.character(cl$Sex)], levels = c("Female", "Male")),
    ## ALS only (controls have no onset); raw text if the export carries it (0.1 since
    ## 2026-10-02), else the 2-level analysis coding
    OnsetSite                  = factor(ifelse(cl$Group == "ALS",
                                        as.character(onset3(if (!is.null(cl$Onset_detail)) cl$Onset_detail else cl$Onset_site)),
                                        NA_character_), levels = levels(onset3(character(0)))),   # same 4 rows in every table
    Age.at.Symptom.Onset       = num(cl$disease_onset),
    Age.at.Death               = num(cl$age_at_death),
    RIN                        = num(cl$RIN),
    Disease.Duration.in.Months = num(cl$disease_duration),
    PMI                        = num(cl$PMI),
    PatientSubtype             = cl$PatientSubtype,
    stringsAsFactors = FALSE)
  avail <- vars[vars %in% names(d) & vapply(vars, function(v)
    v %in% names(d) && any(!is.na(d[[v]])), logical(1))]
  if (length(setdiff(vars, avail)))
    message("Table 1: dropped (absent / all NA): ", paste(setdiff(vars, avail), collapse = ", "))
  ## variables that are already factors (Sex, OnsetSite) are NOT passed as factorVars:
  ## tableone re-factors those and would drop empty levels (e.g. "Others" = 0)
  fvars <- setdiff(intersect(factors, avail), names(d)[vapply(d, is.factor, logical(1))])
  pr <- function(t, ...) print(t, nonnormal = intersect(nonnorm, avail), showAllLevels = TRUE,
                               quote = FALSE, noSpaces = TRUE, printToggle = FALSE, ...)
  ## ALS vs all (pooled) controls -- the p-value column
  t2 <- pr(tableone::CreateTableOne(vars = avail, strata = "Group", data = d,
                                    factorVars = fvars))
  ctl_lab <- setdiff(unique(d$Group), "ALS")
  if (!split_controls || length(unique(d$GSE_series[d$Group %in% ctl_lab])) < 2) return(relabel_table1(t2))

  ## descriptive columns: ALS + controls split by source cohort
  d$Column <- ifelse(d$Group == "ALS", "ALS", sprintf("Control (%s)", d$GSE_series))
  d$Column <- factor(d$Column, levels = c("ALS", sort(unique(d$Column[d$Column != "ALS"]))))
  t3 <- pr(tableone::CreateTableOne(vars = avail, strata = "Column", data = d,
                                    factorVars = fvars, test = FALSE))
  stopifnot(identical(rownames(t3), rownames(t2)), identical(t3[, "level"], t2[, "level"]))
  out <- cbind(t3, `Control (pooled)` = t2[, ctl_lab[1]], p = t2[, "p"], test = t2[, "test"])

  ## ALS-only variables: controls have no value -> "-" instead of "0 (NaN)" / "NaN (NA)",
  ## no p-value, and the controls' "Not applicable" subtype row is dropped
  als_only <- intersect(c("OnsetSite", "Age.at.Symptom.Onset", "Disease.Duration.in.Months", "PatientSubtype"), avail)
  var_of <- cumsum(rownames(out) != "")                       # row -> variable block
  blk_var <- sub(" \\(.*$", "", rownames(out)[rownames(out) != ""])
  row_var <- blk_var[var_of]
  ctl_cols <- grep("^Control", colnames(out))
  hit <- row_var %in% als_only
  out[hit, ctl_cols] <- "-"
  out[hit, c("p", "test")] <- ""
  drop <- hit & out[, "level"] == "Not applicable"
  relabel_table1(out[!drop, , drop = FALSE])
}

## "Age.at.Symptom.Onset (mean (SD))" -> "Age at onset (years, mean (SD))", etc.
relabel_table1 <- function(t) {
  rn <- rownames(t); v <- sub(" \\(.*$", "", rn)
  hit <- rn != "" & v %in% names(TABLE1_LABELS)
  rn[hit] <- TABLE1_LABELS[v[hit]]
  rownames(t) <- rn
  t
}

# -----------------------------------------------------------------------------
# deg_concordance() -- Cervical vs Lumbar log2FC agreement (B sec.5B)
#
# DRIFT RESOLVED: discovery counted "significant in both regions" by padj only,
# validation by padj AND |log2FC| (the project-wide DEG definition). Both are
# now reported: `n_sig_both` / `pct_concordant_dir` use the project definition
# (sig_genes()); the `_padjonly` columns reproduce the old discovery numbers.
# -----------------------------------------------------------------------------
deg_concordance <- function(res_by_region, matri_genes, padj_cut = PADJ_CUT, lfc_cut = LFC_CUT) {
  rn <- names(res_by_region); stopifnot(length(rn) == 2)
  tag <- function(r, t) {
    o <- r[, c("symbol", "log2FoldChange", "padj")]
    names(o) <- c("symbol", paste0("LFC_", t), paste0("padj_", t)); o
  }
  merged <- Reduce(function(a, b) dplyr::full_join(a, b, by = "symbol"),
                   Map(tag, res_by_region, rn))
  xa <- paste0("LFC_", rn[1]); xb <- paste0("LFC_", rn[2])
  pa <- paste0("padj_", rn[1]); pb <- paste0("padj_", rn[2])
  ok_all <- !is.na(merged[[xa]]) & !is.na(merged[[xb]])
  sig1 <- function(p, l) !is.na(p) & p < padj_cut & abs(l) > lfc_cut
  sig_flag <- sig1(merged[[pa]], merged[[xa]]) | sig1(merged[[pb]], merged[[xb]])
  is_matri <- merged$symbol %in% matri_genes

  one <- function(df, label) {
    d  <- df[!is.na(df[[xa]]) & !is.na(df[[xb]]), , drop = FALSE]
    db <- df[sig1(df[[pa]], df[[xa]]) & sig1(df[[pb]], df[[xb]]), , drop = FALSE]
    dp <- df[!is.na(df[[pa]]) & df[[pa]] < padj_cut & !is.na(df[[pb]]) & df[[pb]] < padj_cut, , drop = FALSE]
    pct <- function(z) if (nrow(z)) round(100 * sum(sign(z[[xa]]) == sign(z[[xb]])) / nrow(z), 1) else NA
    data.frame(Set = label, Pair = paste(rn, collapse = " vs "), n_genes = nrow(d),
               Spearman = if (nrow(d) > 2) stats::cor(d[[xa]], d[[xb]], method = "spearman") else NA,
               Pearson  = if (nrow(d) > 2) stats::cor(d[[xa]], d[[xb]], method = "pearson")  else NA,
               n_sig_both = nrow(db), pct_concordant_dir = pct(db),
               n_sig_both_padjonly = nrow(dp), pct_concordant_dir_padjonly = pct(dp))
  }
  sets <- list(all_genes       = list("All genes",             ok_all),
               sig_genes       = list("All significant genes", ok_all & sig_flag),
               matrisome_genes = list("All matrisome genes",   ok_all & is_matri))
  tabs <- lapply(sets, function(s) one(merged[s[[2]], , drop = FALSE], s[[1]]))
  list(merged = merged, summary = do.call(rbind, tabs),
       subsets = lapply(sets, function(s) merged[s[[2]], , drop = FALSE]),
       xa = xa, xb = xb)
}

# -----------------------------------------------------------------------------
# matrisome_region_degs() -- per-region matrisome DEG tables (B sec.6C)
# -----------------------------------------------------------------------------
matrisome_region_degs <- function(res, matri_genes, region, lfc_cut = LFC_CUT, padj_cut = PADJ_CUT) {
  d <- res[res$symbol %in% matri_genes & !is.na(res$padj) & res$padj < padj_cut &
             abs(res$log2FoldChange) > lfc_cut, , drop = FALSE]
  d <- d[!duplicated(d$symbol), , drop = FALSE]
  data.frame(Region = region, Gene = d$symbol, log2FoldChange = d$log2FoldChange,
             padj = d$padj, Direction = ifelse(d$log2FoldChange > 0, "Up", "Down"),
             stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# overlap_lfc_sweep() -- overlap size at several |log2FC| thresholds (B sec.6C)
# -----------------------------------------------------------------------------
overlap_lfc_sweep <- function(res_by_region, matri_genes, thresholds = LFC_SWEEP) {
  rn <- names(res_by_region)
  per <- lapply(thresholds, function(thr) {
    t <- lapply(rn, function(r) matrisome_region_degs(res_by_region[[r]], matri_genes, r, lfc_cut = thr))
    ou <- intersect(t[[1]]$Gene[t[[1]]$Direction == "Up"],   t[[2]]$Gene[t[[2]]$Direction == "Up"])
    od <- intersect(t[[1]]$Gene[t[[1]]$Direction == "Down"], t[[2]]$Gene[t[[2]]$Direction == "Down"])
    list(summary = data.frame(log2FC_threshold = thr, Cervical_n = nrow(t[[1]]), Lumbar_n = nrow(t[[2]]),
                              Overlap_Up = length(ou), Overlap_Down = length(od),
                              Overlap_total = length(ou) + length(od)),
         genes = rbind(if (length(ou)) data.frame(log2FC_threshold = thr, Direction = "Up",   Gene = ou),
                       if (length(od)) data.frame(log2FC_threshold = thr, Direction = "Down", Gene = od)))
  })
  list(summary = do.call(rbind, lapply(per, `[[`, "summary")),
       genes   = do.call(rbind, lapply(per, `[[`, "genes")))
}

# -----------------------------------------------------------------------------
# pc_covariate_assoc() -- do the main axes of sample variation track RNA quality,
# age or PMI (AUDIT Q5 / S1)? PCA on the top-`ntop` variable genes of a blind VST;
# each PC regressed on each covariate alone (R2, p), plus the covariate's partial
# p with `adjust` (Group + platform) in the model: does it explain the PC beyond
# disease status and sequencing batch? `var_explained` = sum over PCs of (PC variance
# share x R2): the share of the top-gene variance the covariate accounts for through
# the first `npc` PCs.
# -----------------------------------------------------------------------------
pc_covariate_assoc <- function(vsd_mat, clinical, vars, npc = 10, ntop = 500,
                               adjust = c("Group", "platform")) {
  v  <- apply(vsd_mat, 1, stats::var)
  X  <- t(vsd_mat[order(v, decreasing = TRUE)[seq_len(min(ntop, nrow(vsd_mat)))], ])
  pc <- stats::prcomp(X, center = TRUE, scale. = FALSE)
  npc <- min(npc, ncol(pc$x)); share <- (pc$sdev^2 / sum(pc$sdev^2))[seq_len(npc)]
  cl <- clinical[match(rownames(pc$x), clinical$Sample), , drop = FALSE]
  rows <- list()
  for (vn in vars) {
    x <- cl[[vn]]; if (is.character(x)) x <- factor(x)
    ok <- !is.na(x); if (sum(ok) < 10 || length(unique(x[ok])) < 2) next
    for (k in seq_len(npc)) {
      y <- pc$x[ok, k]; f <- stats::lm(y ~ x[ok]); a <- stats::anova(f)
      base <- setdiff(adjust, vn)
      base <- base[vapply(base, function(b) length(unique(cl[[b]][ok])) > 1, logical(1))]
      pp <- if (length(base)) tryCatch({
        B <- data.frame(lapply(cl[ok, base, drop = FALSE], factor)); B$.y <- y
        f0 <- stats::lm(.y ~ ., data = B); B$.x <- x[ok]; f1 <- stats::lm(.y ~ ., data = B)
        stats::anova(f0, f1)[2, "Pr(>F)"] }, error = function(e) NA_real_) else NA_real_
      rows[[length(rows) + 1]] <- data.frame(covariate = vn, PC = k, PC_var_pct = 100 * share[k],
                                             n = sum(ok), R2 = summary(f)$r.squared, p = a[1, "Pr(>F)"],
                                             p_partial = pp)
    }
  }
  d <- do.call(rbind, rows)
  d$var_explained_pct <- d$PC_var_pct * d$R2
  list(table = d,
       summary = stats::aggregate(cbind(var_explained_pct) ~ covariate, d, sum),
       pcs = pc$x[, seq_len(npc), drop = FALSE], share = share)
}
