# =============================================================================
# R/scoring.R -- signature scoring and the ALS-vs-control (distinguishing) / phenotype statistics.
#
# Ported from C.GSE153960signature_analysis.Rmd sec.1-6 (discovery) and
# 1.validation_GSE272626.Rmd sec.1-6. Where the two copies differed, the
# discovery version is used (user decision 2026-09-28); each case is noted.
# =============================================================================

# -----------------------------------------------------------------------------
# build_clinical() -- pooled cervical+lumbar clinical table (C sec.1.2)
#
# DRIFT RESOLVED: discovery maps onset site with
#   Limb / "Axial and Limb" -> Limb, Bulbar -> Bulbar, anything else -> NA;
# validation passed the raw column through. Discovery's coding is used.
# -----------------------------------------------------------------------------
build_clinical <- function(dat) {
  cl <- do.call(rbind, lapply(dat, `[[`, "clinical"))
  num <- function(x) suppressWarnings(as.numeric(x))
  out <- data.frame(
    Sample           = cl$Sample,
    Subject          = cl$Subject,
    Sex              = as.character(cl$Sex),
    platform         = as.character(cl$platform),
    GSE_series       = as.character(cl$GSE_series),
    Region           = cl$Region,
    Group            = dplyr::case_when(cl$Group == "ALS" ~ "ALS",
                                        cl$Group %in% c("Control", "CTL") ~ "CTL",
                                        TRUE ~ NA_character_),
    disease_onset    = num(cl$disease_onset),
    disease_duration = num(cl$disease_duration),
    age_at_death     = num(cl$age_at_death),
    RIN              = num(cl$RIN),
    PMI              = num(cl$PMI),
    OnsetDetail      = cl$Onset_site,
    PatientSubtype   = cl$PatientSubtype,
    stringsAsFactors = FALSE)
  out$Onset_site <- dplyr::case_when(
    out$OnsetDetail %in% c("Limb", "Axial and Limb") ~ "Limb",
    out$OnsetDetail == "Bulbar"                      ~ "Bulbar",
    TRUE                                             ~ NA_character_)
  out$OnsetSite <- out$Onset_site
  out <- out[!is.na(out$Group) & !is.na(out$platform), , drop = FALSE]
  rownames(out) <- out$Sample
  out
}

# -----------------------------------------------------------------------------
# clinical_completeness() -- effective n for the disease-duration analyses (C sec.1.3b)
# -----------------------------------------------------------------------------
clinical_completeness <- function(clinical) {
  als <- clinical[clinical$Group == "ALS", ]
  has_dur <- !is.na(als$disease_duration) & als$disease_duration > 0
  has_ons <- !is.na(als$disease_onset)
  do.call(rbind, lapply(split(seq_len(nrow(als)), als$Region), function(i)
    data.frame(Region = als$Region[i[1]], n_ALS = length(i),
               has_duration = sum(has_dur[i]), missing_duration = sum(!has_dur[i]),
               has_onset = sum(has_ons[i]), missing_onset = sum(!has_ons[i]),
               has_both = sum(has_dur[i] & has_ons[i]),
               missing_either = sum(!(has_dur[i] & has_ons[i])))))
}

# -----------------------------------------------------------------------------
# normalise_vst_limma() -- blind VST + limma batch removal (C sec.2)
#
# VST is blind (design ~ 1). limma::removeBatchEffect removes platform AND Sex
# once, preserving the ALS/CTL contrast (design = ~ Group). The limma matrix is
# for the adjusted-descriptive ALS-vs-control / phenotype analyses; the Cox models
# run on the UNcorrected VST with covariates in-formula (README sec.2).
# -----------------------------------------------------------------------------
normalise_vst_limma <- function(counts, clinical, filter = FILTER_SCORING) {
  stopifnot(identical(colnames(counts), clinical$Sample))
  keep <- rowSums(counts >= filter$min_count) >= max(3, floor(filter$min_frac * ncol(counts)))
  counts_f <- counts[keep, , drop = FALSE]
  cat(sprintf("Kept %d / %d genes after the scoring-grade filter\n", nrow(counts_f), nrow(counts)))
  dds <- DESeq2::DESeqDataSetFromMatrix(
    counts_f,
    colData = data.frame(row.names = clinical$Sample, Group = factor(clinical$Group),
                         Sex = factor(clinical$Sex), platform = factor(clinical$platform)),
    design = ~ 1)
  vsd <- DESeq2::vst(dds, blind = TRUE)
  vst_mat <- SummarizedExperiment::assay(vsd)
  design_keep <- stats::model.matrix(~ Group, data = as.data.frame(SummarizedExperiment::colData(vsd)))
  limma_mat <- limma::removeBatchEffect(vst_mat, batch = factor(clinical$platform),
                                        batch2 = factor(clinical$Sex), design = design_keep)
  list(vst = vst_mat, limma = limma_mat, counts_f = counts_f)
}

# -----------------------------------------------------------------------------
# build_signatures() -- the three signatures + up/down arms (C sec.3)
#
# `sig` is the discovery signature table (load_signature()). Genes absent from
# this cohort's scoring-grade matrix are dropped AND REPORTED (validation sec.3
# behaviour; a no-op in discovery, where the signature was built on the same
# filter).
# -----------------------------------------------------------------------------
build_signatures <- function(sig, expr_genes) {
  ann <- data.frame(gene = as.character(sig$Gene), direction = tolower(sig$Direction),
                    division = sig$Matrisome_Division, stringsAsFactors = FALSE)
  ann <- ann[!duplicated(ann$gene), ]
  dropped <- setdiff(ann$gene, expr_genes)
  cat(sprintf("Signature genes present in this cohort's scoring matrix: %d / %d%s\n",
              nrow(ann) - length(dropped), nrow(ann),
              if (length(dropped)) paste0("; dropped: ", paste(sort(dropped), collapse = ", ")) else ""))
  ann <- ann[ann$gene %in% expr_genes, ]
  list(
    annotated  = ann,
    dropped    = dropped,
    signatures = list(all_genes  = ann$gene,
                      core_genes = ann$gene[ann$division %in% "Core matrisome"],
                      asso_genes = ann$gene[ann$division %in% "Matrisome-associated"]),
    up   = ann$gene[ann$direction == "up"],
    down = ann$gene[ann$direction == "down"])
}

# -----------------------------------------------------------------------------
# Scoring methods (C sec.4). All return long data.frames:
#   Sample, signature, score, method
# -----------------------------------------------------------------------------
score_ssgsea <- function(expr, gene_sets, label) {
  gs <- gene_sets[vapply(gene_sets, length, integer(1)) >= 2]
  if (!length(gs)) return(NULL)
  m <- GSVA::gsva(GSVA::ssgseaParam(exprData = expr, geneSets = gs, minSize = 2,
                                    maxSize = 5000, normalize = TRUE), verbose = FALSE)
  d <- as.data.frame(t(m)); d$Sample <- rownames(d)
  d <- tidyr::pivot_longer(d, -Sample, names_to = "signature", values_to = "score")
  d$method <- label
  as.data.frame(d)
}

## PC1 of prcomp(scale(t(expr))), sign-flipped so high = up-genes high.
compute_pc1 <- function(genes, expr_mat, up_set) {
  if (length(genes) < 2) return(list(pc1 = NULL, var_explained = NULL))
  sub <- t(expr_mat[genes, , drop = FALSE])
  pca <- stats::prcomp(sub, scale. = TRUE, center = TRUE)
  n_rep <- min(3, ncol(pca$x))
  ve  <- summary(pca)$importance["Proportion of Variance", seq_len(n_rep)]
  pc1 <- pca$x[, 1]
  up_in <- intersect(genes, up_set)
  if (length(up_in) >= 1) {
    ref <- colMeans(expr_mat[up_in, , drop = FALSE])
    if (stats::cor(pc1, ref, use = "complete.obs") < 0) pc1 <- -pc1
  }
  list(pc1 = stats::setNames(pc1, rownames(sub)), var_explained = ve)
}

score_eigengene <- function(expr, S) {
  pcs <- lapply(S$signatures, compute_pc1, expr_mat = expr, up_set = S$up)
  ve <- do.call(rbind, lapply(names(pcs), function(s) if (!is.null(pcs[[s]]$var_explained))
    data.frame(signature = s, PC = names(pcs[[s]]$var_explained),
               VarExplained = unname(pcs[[s]]$var_explained))))
  long <- do.call(rbind, lapply(names(pcs), function(s) if (!is.null(pcs[[s]]$pc1))
    data.frame(Sample = names(pcs[[s]]$pc1), signature = s,
               score = as.numeric(pcs[[s]]$pc1), method = "Eigengene_PC1")))
  rownames(long) <- NULL
  list(long = long, var_explained = ve)
}

## mean z(up) - mean z(down). Discovery version (returns NULL without up-genes;
## NA z from constant genes skipped via na.rm). Validation zero-filled NA z,
## which is identical unless a gene is constant (none survive the filter).
score_deltaz <- function(expr, S) {
  z <- t(scale(t(expr)))
  do.call(rbind, lapply(names(S$signatures), function(s) {
    g <- S$signatures[[s]]; ups <- intersect(g, S$up); dns <- intersect(g, S$down)
    if (length(ups) < 1) return(NULL)
    um <- colMeans(z[ups, , drop = FALSE], na.rm = TRUE)
    dm <- if (length(dns) >= 1) colMeans(z[dns, , drop = FALSE], na.rm = TRUE) else 0
    data.frame(Sample = names(um), signature = s, score = as.numeric(um - dm), method = "deltaZ")
  }))
}

## Directional singscore: Total (whole), Up and Down arms.
score_singscore <- function(expr, S) {
  rk <- singscore::rankGenes(expr)
  tbl <- do.call(rbind, lapply(names(S$signatures), function(s) {
    g <- S$signatures[[s]]; ups <- intersect(g, S$up); dns <- intersect(g, S$down)
    if (length(ups) < 1) return(NULL)
    sc <- singscore::simpleScore(rk, upSet = ups, downSet = if (length(dns) >= 1) dns else NULL)
    data.frame(Sample = rownames(sc), signature = s, UpScore = sc$UpScore,
               DownScore = if ("DownScore" %in% names(sc)) sc$DownScore else NA_real_,
               TotalScore = sc$TotalScore)
  }))
  long <- rbind(
    data.frame(Sample = tbl$Sample, signature = tbl$signature, score = tbl$TotalScore, method = "singscore_whole"),
    data.frame(Sample = tbl$Sample, signature = tbl$signature, score = tbl$UpScore,    method = "singscore_up"),
    data.frame(Sample = tbl$Sample, signature = tbl$signature, score = tbl$DownScore,  method = "singscore_down"))
  list(long = long, table = tbl)
}

## All eight methods on one matrix.
score_all <- function(expr, S) {
  up_sets   <- lapply(S$signatures, intersect, S$up)
  down_sets <- lapply(S$signatures, intersect, S$down)
  eg <- score_eigengene(expr, S); ss <- score_singscore(expr, S)
  long <- dplyr::bind_rows(score_ssgsea(expr, S$signatures, "ssGSEA"),
                           score_ssgsea(expr, up_sets,   "ssGSEA_up"),
                           score_ssgsea(expr, down_sets, "ssGSEA_down"),
                           eg$long, score_deltaz(expr, S), ss$long)
  list(long = long, var_explained = eg$var_explained, singscore = ss$table)
}

# -----------------------------------------------------------------------------
# analyze_diagnostic() -- ALS vs CTL for one region x signature x method
# (C sec.5; identical in both old copies). AUC with DeLong CI + Cliff's delta.
# -----------------------------------------------------------------------------
analyze_diagnostic <- function(df, region_name, signature_name, method_name) {
  d <- df[df$Region == region_name & df$signature == signature_name & df$method == method_name &
            df$Group %in% c("ALS", "CTL") & !is.na(df$score), , drop = FALSE]
  if (length(unique(d$Group)) < 2 || nrow(d) < 6) return(NULL)
  w   <- stats::wilcox.test(score ~ Group, data = d)
  roc <- pROC::roc(response = d$Group, predictor = d$score, levels = c("CTL", "ALS"),
                   direction = "auto", quiet = TRUE)
  ci  <- tryCatch(as.numeric(pROC::ci.auc(roc, method = "delong")), error = function(e) rep(NA_real_, 3))
  auc_v <- as.numeric(pROC::auc(roc))
  list(region = region_name, signature = signature_name, method = method_name,
       n_ALS = sum(d$Group == "ALS"), n_CTL = sum(d$Group == "CTL"),
       wilcox_p = w$p.value, AUC = auc_v, AUC_CIlow = ci[1], AUC_CIhigh = ci[3],
       cliffs_delta = 2 * auc_v - 1, roc = roc)
}

results_to_df <- function(lst, drop = "roc") {
  out <- do.call(rbind, lapply(lst, function(r) if (!is.null(r))
    as.data.frame(r[setdiff(names(r), drop)], stringsAsFactors = FALSE)))
  rownames(out) <- NULL
  out
}

# -----------------------------------------------------------------------------
# phenotype_cor() -- Pearson r of score vs a phenotype, per region x sig x method
# -----------------------------------------------------------------------------
phenotype_cor <- function(df, var) {
  d <- df[!is.na(df[[var]]) & !is.na(df$score) & !is.na(df$Region), , drop = FALSE]
  g <- split(d, list(d$Region, d$signature, d$method), drop = TRUE)
  out <- do.call(rbind, lapply(g, function(x) data.frame(
    Region = x$Region[1], signature = x$signature[1], method = x$method[1], n = nrow(x),
    pearson_r = stats::cor(x$score, x[[var]], use = "complete.obs"),
    pearson_p = stats::cor.test(x$score, x[[var]])$p.value)))
  out <- out[order(out$Region, out$signature, out$method), ]
  rownames(out) <- NULL
  out
}

# -----------------------------------------------------------------------------
# duration_roc() -- long vs short disease duration at the region median (C sec.6.3;
# discovery-only in the old layout, now run for every cohort).
# Split: duration > median -> Long (ties go to Short), as in C.
# -----------------------------------------------------------------------------
duration_roc <- function(df, regions, sig_names, methods) {
  d0 <- df[df$Group == "ALS" & !is.na(df$disease_duration) & df$disease_duration > 0, ]
  med <- tapply(d0$disease_duration[!duplicated(paste(d0$Region, d0$Sample))],
                d0$Region[!duplicated(paste(d0$Region, d0$Sample))], stats::median)
  d0 <- d0[!is.na(d0$score), ]
  d0$dur_group <- factor(ifelse(d0$disease_duration > med[d0$Region], "Long", "Short"),
                         levels = c("Short", "Long"))
  res <- list()
  for (rg in regions) for (sg in sig_names) for (m in methods) {
    d <- d0[d0$Region == rg & d0$signature == sg & d0$method == m, ]
    if (nrow(d) < 6 || length(unique(d$dur_group)) < 2) next
    roc <- pROC::roc(response = d$dur_group, predictor = d$score, levels = c("Short", "Long"),
                     direction = "auto", quiet = TRUE)
    ci  <- tryCatch(as.numeric(pROC::ci.auc(roc, method = "delong")), error = function(e) rep(NA_real_, 3))
    a   <- as.numeric(pROC::auc(roc))
    res[[paste(rg, sg, m, sep = "__")]] <- list(
      region = rg, signature = sg, method = m, n = nrow(d),
      n_short = sum(d$dur_group == "Short"), n_long = sum(d$dur_group == "Long"),
      AUC = a, AUC_CIlow = ci[1], AUC_CIhigh = ci[3], cliffs_delta = 2 * a - 1, roc = roc)
  }
  res
}

# -----------------------------------------------------------------------------
# roc_overlay() -- one ROC figure, curves = signatures (C sec.5.1 / 6.3)
# -----------------------------------------------------------------------------
roc_overlay <- function(res, rg, m, sig_names, title) {
  rocs <- list()
  for (sg in sig_names) {
    r <- res[[paste(rg, sg, m, sep = "__")]]
    if (!is.null(r)) rocs[[sprintf("%s (AUC=%.2f)", sg, r$AUC)]] <- r$roc
  }
  if (!length(rocs)) return(NULL)
  ## old C-notebook look (2026-10-03): larger legend text, compact legend keys with no extra
  ## spacing between rows (ggplot2 >= 3.5 adds spacing by default, which spread the legend)
  pROC::ggroc(rocs, size = 0.9) + coord_equal() +
    geom_abline(slope = 1, intercept = 1, linetype = "dashed", colour = "grey60") +
    labs(title = title, colour = "Signature") +
    theme_minimal(base_size = 11) +
    theme(legend.position   = "bottom",
          legend.title      = element_text(size = 12),
          legend.text       = element_text(size = 12),
          legend.key.height = unit(0.4, "cm"),
          legend.key.width  = unit(0.6, "cm"),
          legend.key.spacing.y = unit(2, "pt"),
          legend.margin     = margin(0, 0, 0, 0),
          plot.title        = element_text(size = 12, hjust = 0.5, face = "bold"),
          plot.margin       = margin(5, 5, 5, 5)) +
    guides(colour = guide_legend(ncol = 1))
}

## 2 x 4 panel of ALS-vs-control ROC overlays: rows = regions (cervical top, lumbar bottom),
## columns = the four main-text scoring methods. One file per cohort.
roc_combined <- function(res, regions, sig_names, methods = c("Eigengene_PC1", "singscore_whole", "singscore_up", "singscore_down"),
                         labels = c(Eigengene_PC1 = "Eigengene", singscore_whole = "singscore",
                                    singscore_up = "singscore-up", singscore_down = "singscore-down")) {
  ps <- list()
  for (rg in regions) for (m in methods) {
    p <- roc_overlay(res, rg, m, sig_names, sprintf("%s — %s", rg, labels[[m]] %||% m))
    ps[[paste(rg, m)]] <- if (is.null(p)) patchwork::plot_spacer() else p
  }
  patchwork::wrap_plots(ps, nrow = length(regions), byrow = TRUE)
}

# -----------------------------------------------------------------------------
# get_normalised() -- the one VST / limma matrix per cohort, shared by stages
# 3-5 through a single cache in the stage-3 directory (the old D and E reused
# C's normalized_data.Rdata the same way, by path).
# -----------------------------------------------------------------------------
get_normalised <- function(cohort, clinical, counts) {
  cached(file.path(out_dir(cohort, "signature"), "normalized_data.Rdata"),
         key  = list(samples = clinical$Sample, filter = FILTER_SCORING,
                     platform = clinical$platform, sex = clinical$Sex, group = clinical$Group),
         expr = normalise_vst_limma(counts, clinical))
}

# -----------------------------------------------------------------------------
# add_fdr() -- BH FDR of a p-value column within each level of `by` (the region):
# the family is the signature x method grid of one region (24 tests), the same
# family as the LRT FDR. Added 2026-11-01 (user: BH wherever a family of tests exists).
# -----------------------------------------------------------------------------
add_fdr <- function(df, p, out, by = "region", method = P_ADJUST) {
  if (is.null(df) || !nrow(df) || !p %in% names(df)) return(df)
  g <- interaction(df[by], drop = TRUE)
  df[[out]] <- stats::ave(df[[p]], g, FUN = function(x) stats::p.adjust(x, method))
  df
}
