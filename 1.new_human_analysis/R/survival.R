# =============================================================================
# R/survival.R -- KM, Cox / AFT helpers, the seven survival learners, CV, stability
# selection and the leakage-free cross-cohort ranking.
#
# Ported from C sec.7-9 (score KM/Cox, demographic Cox), D sec.5-7 (per-gene
# Cox, learners, CV, stability, consensus, shared panel) and val-2 sec.5, 7b,
# 7c. The model freezing / frozen transfer (D sec.9, val-2 sec.6-7a) is NOT
# ported (user decision 2026-09-28): the leakage-free two-way cross-cohort
# ranking over all four datasets replaces it.
#
# Interpretation (unchanged from the old notebooks): expression is postmortem
# and every donor is an event, so all of this is a cross-sectional association
# with disease duration, not prospective prognosis.
# =============================================================================

## Orientation-safe C-index (D sec.6): larger risk = shorter disease duration, fixed
## orientation, so a failed transfer can score < 0.5.
cidx <- function(tm, ev, risk) {
  if (all(is.na(risk)) || length(unique(risk[!is.na(risk)])) < 2) return(NA_real_)
  cc <- tryCatch(survival::concordance(survival::Surv(tm, ev) ~ risk, reverse = TRUE),
                 error = function(e) NULL)
  if (is.null(cc)) NA_real_ else as.numeric(cc$concordance)
}

## Percentile bootstrap CI for cidx (val-2 sec.7b).
cidx_boot <- function(tm, ev, risk, B = CV_BOOT) {
  if (all(is.na(risk)) || length(unique(risk[!is.na(risk)])) < 2) return(c(NA, NA, NA))
  pt <- cidx(tm, ev, risk); n <- length(tm)
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE)
    if (length(unique(risk[i])) < 2) NA_real_ else cidx(tm[i], ev[i], risk[i]) })
  c(pt, unname(stats::quantile(bs, c(.025, .975), na.rm = TRUE)))
}

## Onset site coding used by every Cox in the project (README sec.8.2).
onset_factor <- function(x) factor(ifelse(x %in% c("Limb", "Bulbar"), as.character(x), NA),
                                   levels = c("Limb", "Bulbar"))

# -----------------------------------------------------------------------------
# km_plot() -- the ONE Kaplan-Meier figure (median split + number-at-risk).
#
# DRIFT RESOLVED (C5): D's km_risk_plot(n_breaks = 6), C's plot_km_manual and
# val-2's copy (no n_breaks) are replaced by this single function. `labels`
# names the two groups ("Low score"/"High score" for signature scores,
# "Low risk"/"High risk" for model risk).
# -----------------------------------------------------------------------------
km_plot <- function(tt, ev, marker, title_txt, labels = c("Low risk", "High risk"),
                    base_size = 11, n_breaks = 6, subtitle = NULL) {
  grp <- factor(ifelse(marker >= stats::median(marker, na.rm = TRUE), labels[2], labels[1]),
                levels = labels)
  n_per <- table(grp)
  fit <- survival::survfit(survival::Surv(tt, ev) ~ grp)
  mt  <- summary(fit)$table; rn <- rownames(mt)
  fmt <- function(x) if (!length(x) || is.na(x)) "NR" else sprintf("%.0f", x)
  med <- vapply(labels, function(l) fmt(mt[grep(l, rn, fixed = TRUE)[1], "median"]), character(1))
  plr <- 1 - stats::pchisq(survival::survdiff(survival::Surv(tt, ev) ~ grp)$chisq, df = 1)
  sdf <- broom::tidy(fit)
  sdf$grp <- factor(sub("^grp=", "", sdf$strata), levels = labels)
  xmax <- max(tt, na.rm = TRUE); tp <- pretty(c(0, xmax), n = n_breaks); tp <- tp[tp >= 0 & tp <= xmax]
  nrisk <- do.call(rbind, lapply(labels, function(g)
    data.frame(time = tp, grp = g, n = vapply(tp, function(t) sum(tt >= t & grp == g), integer(1)))))
  nrisk$grp <- factor(nrisk$grp, levels = labels)
  cols <- stats::setNames(c("#377EB8", "#E41A1C"), labels)
  p_top <- ggplot(sdf, aes(time, estimate, colour = grp, fill = grp)) +
    geom_step(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA) +
    scale_colour_manual(values = cols, breaks = labels,
                        labels = sprintf("%s (n=%d, median %s mo)", labels, as.integer(n_per[labels]), med)) +
    scale_fill_manual(values = cols, guide = "none") +
    annotate("text", x = xmax * 0.98, y = 0.95, hjust = 1, size = 3.3, label = sprintf("log-rank p = %.3g", plr)) +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1)) + scale_x_continuous(breaks = tp) +
    labs(title = title_txt, subtitle = subtitle, y = "Proportion with duration > t", x = NULL, colour = NULL) +
    theme_bw(base_size = base_size) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.78),
          legend.justification = c(1, 1),
          legend.background = element_rect(fill = "white", colour = NA),
          plot.title = element_text(face = "bold"), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), plot.margin = margin(5, 5, 0, 5))
  p_bot <- ggplot(nrisk, aes(time, grp, label = n, colour = grp)) +
    geom_text(size = base_size * 0.32, fontface = "bold") +
    scale_colour_manual(values = cols, guide = "none") + scale_y_discrete(limits = rev(labels)) +
    scale_x_continuous(breaks = tp, limits = c(0, xmax)) +
    labs(title = "Number at risk", x = "Disease duration (months)", y = NULL) +
    theme_bw(base_size = base_size) +
    theme(plot.title = element_text(size = base_size * 0.85, face = "bold", hjust = 0),
          panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(face = "bold"), plot.margin = margin(0, 5, 5, 5))
  out <- patchwork::wrap_plots(p_top, p_bot, ncol = 1, heights = c(4, 1.3))
  attr(out, "logrank_p") <- plr
  out
}

# -----------------------------------------------------------------------------
# km_plot_classic() -- the old C-notebook KM look (user preference 2026-10-03),
# used by the signature analysis (stage 3). Same inputs and return value as
# km_plot(), so it can replace it anywhere:
#   bold title + "n = .. ALS patients" subtitle, legend "Low/High score (n=..)",
#   a monospace box with log-rank p and both medians, and a compact
#   number-at-risk table with coloured Low / High row labels.
# -----------------------------------------------------------------------------
km_plot_classic <- function(tt, ev, marker, title_txt, labels = c("Low score", "High score"),
                            base_size = 12, n_breaks = 6, subtitle = NULL) {
  short <- sub(" .*$", "", labels)                               # "Low", "High"
  grp <- factor(ifelse(marker >= stats::median(marker, na.rm = TRUE), short[2], short[1]), levels = short)
  n_per <- table(grp)
  fit <- survival::survfit(survival::Surv(tt, ev) ~ grp)
  mt  <- summary(fit)$table; rn <- rownames(mt)
  med <- vapply(short, function(l) { v <- mt[grep(paste0("=", l, "$"), rn)[1], "median"]
                                     if (is.na(v)) "NA" else sprintf("%.0f", v) }, character(1))
  plr <- 1 - stats::pchisq(survival::survdiff(survival::Surv(tt, ev) ~ grp)$chisq, df = 1)
  sdf <- broom::tidy(fit); sdf$grp <- factor(sub("^grp=", "", sdf$strata), levels = short)
  xmax <- max(tt, na.rm = TRUE); tp <- pretty(c(0, xmax), n = n_breaks); tp <- tp[tp >= 0 & tp <= xmax]
  nrisk <- do.call(rbind, lapply(short, function(g)
    data.frame(time = tp, grp = g, n = vapply(tp, function(t) sum(tt >= t & grp == g), integer(1)))))
  nrisk$grp <- factor(nrisk$grp, levels = short)
  cols <- stats::setNames(c("#377EB8", "#E41A1C"), short)
  ann <- sprintf("Log-rank p = %.3g\n%-4s (n=%d) : median = %s mo\n%-4s (n=%d) : median = %s mo",
                 plr, short[1], n_per[[short[1]]], med[[1]], short[2], n_per[[short[2]]], med[[2]])
  p_top <- ggplot(sdf, aes(time, estimate, colour = grp, fill = grp)) +
    geom_step(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA) +
    scale_colour_manual(values = cols, breaks = short,
                        labels = sprintf("%s (n=%d)", labels, as.integer(n_per[short]))) +
    scale_fill_manual(values = cols, guide = "none") +
    annotate("text", x = xmax * 0.98, y = 0.40, label = ann, hjust = 1, vjust = 1,
             size = base_size * 0.27, lineheight = 1.0, family = "mono") +
    labs(title = title_txt, subtitle = subtitle %||% sprintf("n = %d ALS patients", length(tt)),
         y = "Proportion with duration > t", colour = NULL) +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1)) +
    scale_x_continuous(breaks = tp, expand = expansion(mult = c(0.01, 0.02))) +
    theme_bw(base_size = base_size) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.55),
          legend.justification = c(1, 0.5), legend.background = element_rect(fill = "white", colour = NA),
          plot.title = element_text(face = "bold"), plot.title.position = "plot",
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(5, 5, 0, 5))
  p_bot <- ggplot(nrisk, aes(time, grp, label = n, colour = grp)) +
    geom_text(size = base_size * 0.30, fontface = "bold") +
    scale_colour_manual(values = cols, guide = "none") +
    scale_y_discrete(limits = rev(short)) +
    scale_x_continuous(breaks = tp, expand = expansion(mult = c(0.08, 0.02))) +
    coord_cartesian(xlim = c(0, xmax)) +
    labs(title = "Number at risk", x = "Disease duration (months)", y = NULL) +
    theme_bw(base_size = base_size) +
    theme(plot.title = element_text(size = base_size * 0.85, face = "bold", hjust = 0, margin = margin(4, 0, 2, 0)),
          panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(colour = rev(unname(cols)), face = "bold"),
          plot.margin = margin(0, 5, 5, 5))
  out <- patchwork::wrap_plots(p_top, p_bot, ncol = 1, heights = c(4, 1))
  attr(out, "logrank_p") <- plr
  out
}

## time-dependent ROC at landmark months; returns NULL on failure.
time_roc <- function(tm, ev, marker, times = EVAL_TIMES) {
  et <- times[times < max(tm)]
  tryCatch(timeROC::timeROC(T = tm, delta = ev, marker = marker, cause = 1, times = et, iid = FALSE),
           error = function(e) NULL)
}
time_roc_plot <- function(roc, title) {
  et <- roc$times[roc$times > 0]
  j0 <- which(roc$times > 0)
  df <- do.call(rbind, lapply(seq_along(j0), function(j) data.frame(
    FP = roc$FP[, j0[j]], TP = roc$TP[, j0[j]], lab = sprintf("%g mo (AUC=%.2f)", et[j], roc$AUC[j0[j]]))))
  ggplot(df, aes(FP, TP, colour = lab)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_line(linewidth = 0.9) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = title, x = "1 - specificity (FPR)", y = "Sensitivity (TPR)", colour = "Landmark") +
    theme_bw(base_size = 11) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.02),
          legend.justification = c(1, 0), legend.background = element_rect(fill = "white", colour = NA))
}

# -----------------------------------------------------------------------------
# KM summary for every region x signature x method (C sec.7)
# -----------------------------------------------------------------------------
km_scores <- function(scores_long, regions, sig_names, methods) {
  res <- list()
  for (rg in regions) for (sg in sig_names) for (m in methods) {
    d <- scores_long[scores_long$Region == rg & scores_long$signature == sg & scores_long$method == m &
                       scores_long$Group == "ALS" & !is.na(scores_long$disease_duration) &
                       !is.na(scores_long$score) & scores_long$disease_duration > 0, ]
    if (nrow(d) < 6) next
    d$score_group <- factor(ifelse(d$score >= stats::median(d$score), "High", "Low"), levels = c("Low", "High"))
    diff <- survival::survdiff(survival::Surv(disease_duration, rep(1, nrow(d))) ~ score_group, data = d)
    res[[paste(rg, sg, m, sep = "__")]] <- list(
      region = rg, signature = sg, method = m, n = nrow(d),
      median_low_duration  = stats::median(d$disease_duration[d$score_group == "Low"]),
      median_high_duration = stats::median(d$disease_duration[d$score_group == "High"]),
      logrank_p = 1 - stats::pchisq(diff$chisq, df = 1), data = d)
  }
  res
}

# -----------------------------------------------------------------------------
# cox_scores() -- score Cox per region x signature x method (C sec.8.1).
# Score per 1 SD; covariates age-at-onset + Sex (+ onset site, + platform when
# each varies). Identical rule in both cohorts; in GSE272626 ALS platform is
# constant and drops out, exactly as before.
# -----------------------------------------------------------------------------
## The patients and model terms of one score model -- shared by cox_scores() and
## aft_scores() so the Cox and AFT fits are always on the same data.
score_surv_set <- function(scores_vst, rg, sg, m) {
  d <- scores_vst[scores_vst$Region == rg & scores_vst$signature == sg & scores_vst$method == m &
                    scores_vst$Group == "ALS" & !is.na(scores_vst$disease_duration) &
                    !is.na(scores_vst$disease_onset) & !is.na(scores_vst$Sex) &
                    scores_vst$Onset_site %in% c("Limb", "Bulbar") & !is.na(scores_vst$score) &
                    scores_vst$disease_duration > 0, ]
  if (nrow(d) < 10) return(NULL)
  if (stats::sd(d$score, na.rm = TRUE) > 0) d$score <- as.numeric(scale(d$score))
  d$Onset_site <- factor(d$Onset_site, levels = c("Limb", "Bulbar"))
  d$platform <- factor(d$platform); d$event <- 1L
  use_os <- length(unique(d$Onset_site)) >= 2
  use_pf <- length(unique(d$platform)) >= 2
  list(d = d, use_os = use_os, use_pf = use_pf,
       rhs = c("score", "disease_onset", "Sex", if (use_os) "Onset_site", if (use_pf) "platform"))
}

## Proportional-hazards check (Schoenfeld residuals, survival::cox.zph, KM time scale):
## p of one term and of the global test. cox.zph names rows by variable ("Sex"), coxph
## names coefficients by level ("SexM"), so a coefficient is matched to its variable.
ph_test <- function(fit, term = NULL) {
  z <- tryCatch(survival::cox.zph(fit, transform = "km"), error = function(e) NULL)
  if (is.null(z)) return(c(term = NA_real_, global = NA_real_))
  tb <- z$table; rn <- setdiff(rownames(tb), "GLOBAL")
  hit <- if (is.null(term)) character(0) else rn[startsWith(term, rn)]
  c(term = if (length(hit)) tb[hit[which.max(nchar(hit))], "p"] else NA_real_,
    global = tb["GLOBAL", "p"])
}

cox_scores <- function(scores_vst, regions, sig_names, methods) {
  out <- list()
  for (rg in regions) for (sg in sig_names) for (m in methods) {
    s <- score_surv_set(scores_vst, rg, sg, m); if (is.null(s)) next
    d <- s$d; rhs <- s$rhs; use_os <- s$use_os; use_pf <- s$use_pf
    fit <- tryCatch(survival::coxph(stats::as.formula(paste("survival::Surv(disease_duration, event) ~",
                                                            paste(rhs, collapse = " + "))), data = d),
                    error = function(e) NULL)
    if (is.null(fit)) next
    ## added value over the clinical baseline: the same model without the score, fitted on
    ## the same patients -> likelihood-ratio test (1 df) and the gain in C-index
    rhs0 <- setdiff(rhs, "score")
    fit0 <- tryCatch(survival::coxph(stats::as.formula(paste("survival::Surv(disease_duration, event) ~",
                                                             paste(rhs0, collapse = " + "))), data = d),
                     error = function(e) NULL)
    lrt  <- if (is.null(fit0)) c(NA_real_, NA_real_) else {
      ch <- 2 * (fit$loglik[2] - fit0$loglik[2]); c(ch, stats::pchisq(ch, df = 1, lower.tail = FALSE)) }
    C0 <- if (is.null(fit0)) NA_real_ else unname(fit0$concordance["concordance"])
    ph <- ph_test(fit, "score")
    s <- summary(fit); sr <- s$coefficients["score", , drop = FALSE]
    out[[paste(rg, sg, m, sep = "__")]] <- data.frame(
      region = rg, signature = sg, method = m, n = nrow(d),
      score_HR = sr[1, "exp(coef)"],
      score_CIlow  = exp(sr[1, "coef"] - 1.96 * sr[1, "se(coef)"]),
      score_CIhigh = exp(sr[1, "coef"] + 1.96 * sr[1, "se(coef)"]),
      score_z = sr[1, "z"], score_p = sr[1, "Pr(>|z|)"],
      C_index = s$concordance[1], C_index_se = s$concordance[2],
      C_index_CIlow  = max(0, s$concordance[1] - 1.96 * s$concordance[2]),
      C_index_CIhigh = min(1, s$concordance[1] + 1.96 * s$concordance[2]),
      C_index_clinical = C0, delta_C_index = s$concordance[1] - C0,
      LRT_chisq = lrt[1], LRT_p = lrt[2],
      PH_score_p = ph[["term"]], PH_global_p = ph[["global"]],
      Onset_site_in_model = use_os, platform_in_model = use_pf)
  }
  r <- do.call(rbind, out); rownames(r) <- NULL
  r[order(r$region, r$score_p), ]
}

# -----------------------------------------------------------------------------
# aft_scores() -- accelerated failure time models (survival::survreg) on exactly the
# patients and covariates of cox_scores(). Effect = time ratio (TR) per 1 SD of the
# score: TR < 1 = higher score, shorter disease duration (the AFT counterpart of
# HR > 1). One fit per distribution in `dists`; AIC compares them. Every donor is an
# event, so the log-normal AFT is ordinary least squares on log(duration).
# -----------------------------------------------------------------------------
aft_scores <- function(scores_vst, regions, sig_names, methods, dists = AFT_DISTS) {
  out <- list()
  for (rg in regions) for (sg in sig_names) for (m in methods) {
    s <- score_surv_set(scores_vst, rg, sg, m); if (is.null(s)) next
    fml <- stats::as.formula(paste("survival::Surv(disease_duration, event) ~", paste(s$rhs, collapse = " + ")))
    for (dist in dists) {
      fit <- tryCatch(survival::survreg(fml, data = s$d, dist = dist), error = function(e) NULL)
      if (is.null(fit)) next
      tb <- summary(fit)$table
      if (!"score" %in% rownames(tb)) next
      b <- tb["score", "Value"]; se <- tb["score", "Std. Error"]
      out[[paste(rg, sg, m, dist, sep = "__")]] <- data.frame(
        region = rg, signature = sg, method = m, dist = dist, n = nrow(s$d),
        TR = exp(b), TR_CIlow = exp(b - 1.96 * se), TR_CIhigh = exp(b + 1.96 * se),
        TR_p = tb["score", "p"], scale = fit$scale, AIC = stats::AIC(fit),
        Onset_site_in_model = s$use_os, platform_in_model = s$use_pf)
    }
  }
  r <- do.call(rbind, out); rownames(r) <- NULL
  ## best distribution per model = lowest AIC
  r$best_AIC <- r$AIC == stats::ave(r$AIC, r$region, r$signature, r$method, FUN = min)
  r[order(r$region, r$signature, r$method, r$AIC), ]
}

# -----------------------------------------------------------------------------
# demographic_cox() -- Sex / age at onset / onset site, uni + multivariate
# (C sec.9.1), plus the molecular-subtype arm wherever PatientSubtype exists
# (val-1 sec.9.1).
#
# DRIFT RESOLVED: discovery restricts the cohort to Limb/Bulbar onset;
# validation did not. Discovery wins for the main arm. The subtype arm keeps
# validation's rule (subtype in SUBTYPE_KEEP) on top of the same base set.
# -----------------------------------------------------------------------------
run_cox1 <- function(formula, data, term) {
  fit <- tryCatch(survival::coxph(formula, data = data, model = TRUE), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  if (!term %in% rownames(s$coefficients)) return(NULL)
  sr <- s$coefficients[term, , drop = FALSE]
  ph <- ph_test(fit, term)
  data.frame(n = fit$n, HR = sr[1, "exp(coef)"],
             CIlow = exp(sr[1, "coef"] - 1.96 * sr[1, "se(coef)"]),
             CIhigh = exp(sr[1, "coef"] + 1.96 * sr[1, "se(coef)"]),
             z = sr[1, "z"], p = sr[1, "Pr(>|z|)"],
             C_index = s$concordance[1], C_index_se = s$concordance[2],
             C_index_CIlow = max(0, s$concordance[1] - 1.96 * s$concordance[2]),
             C_index_CIhigh = min(1, s$concordance[1] + 1.96 * s$concordance[2]),
             PH_term_p = ph[["term"]], PH_global_p = ph[["global"]])
}

demo_base_set <- function(clinical, rg) {
  clinical[clinical$Region == rg & clinical$Group == "ALS" & !is.na(clinical$disease_duration) &
             clinical$disease_duration > 0 & !is.na(clinical$disease_onset) & !is.na(clinical$Sex) &
             clinical$Onset_site %in% c("Limb", "Bulbar"), , drop = FALSE]
}

demographic_cox <- function(clinical, regions, subtype_keep = SUBTYPE_KEEP) {
  rows <- list(); add <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
  S <- function(d) survival::Surv(d$disease_duration, rep(1, nrow(d)))
  for (rg in regions) {
    d <- demo_base_set(clinical, rg); if (nrow(d) < 10) next
    d$Sex <- factor(d$Sex); d$Onset_site <- factor(d$Onset_site, levels = c("Limb", "Bulbar"))
    sex_t <- paste0("Sex", levels(d$Sex)[2]); sex_lab <- sprintf("Sex (%s vs %s)", levels(d$Sex)[2], levels(d$Sex)[1])
    two_os <- length(unique(stats::na.omit(d$Onset_site))) >= 2
    y <- S(d)
    r <- run_cox1(y ~ Sex, d, sex_t);                 if (!is.null(r)) add(region = rg, predictor = sex_lab, model = "univariate", r)
    r <- run_cox1(y ~ disease_onset, d, "disease_onset"); if (!is.null(r)) add(region = rg, predictor = "Age at onset (per year)", model = "univariate", r)
    if (two_os) { r <- run_cox1(y ~ Onset_site, d, "Onset_siteBulbar")
      if (!is.null(r)) add(region = rg, predictor = "Onset site (Bulbar vs Limb)", model = "univariate", r) }
    ## multivariate = the clinical baseline of the signature Cox (cox_scores): the three
    ## clinical terms together + platform where it varies (discovery); same patients.
    two_pf <- length(unique(stats::na.omit(d$platform))) >= 2
    fml <- stats::as.formula(paste("y ~", paste(c("Sex", "disease_onset", if (two_os) "Onset_site",
                                                   if (two_pf) "platform"), collapse = " + ")))
    r <- run_cox1(fml, d, sex_t);           if (!is.null(r)) add(region = rg, predictor = sex_lab, model = "multivariate", r)
    r <- run_cox1(fml, d, "disease_onset"); if (!is.null(r)) add(region = rg, predictor = "Age at onset (per year)", model = "multivariate", r)
    if (two_os) { r <- run_cox1(fml, d, "Onset_siteBulbar")
      if (!is.null(r)) add(region = rg, predictor = "Onset site (Bulbar vs Limb)", model = "multivariate", r) }

    ## subtype arm (only where the cohort carries PatientSubtype)
    ds <- d[d$PatientSubtype %in% subtype_keep, , drop = FALSE]
    if (nrow(ds) >= 10 && length(unique(ds$PatientSubtype)) >= 2) {
      ds$PatientSubtype <- factor(ds$PatientSubtype, levels = subtype_keep)
      st <- paste0("PatientSubtype", subtype_keep[2]); lab <- sprintf("Subtype (%s vs %s)", subtype_keep[2], subtype_keep[1])
      ys <- S(ds)
      r <- run_cox1(ys ~ PatientSubtype, ds, st); if (!is.null(r)) add(region = rg, predictor = lab, model = "univariate", r)
      fs <- stats::as.formula(paste("ys ~", paste(c("PatientSubtype", "Sex", "disease_onset",
                                                    if (length(unique(ds$Onset_site)) >= 2) "Onset_site"), collapse = " + ")))
      r <- run_cox1(fs, ds, st); if (!is.null(r)) add(region = rg, predictor = lab, model = "multivariate", r)
    }
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# forest_plot() -- one HR forest for score / demographic / per-gene tables
# -----------------------------------------------------------------------------
forest_plot <- function(df, hr, lo, hi, p, label, colour = "region", facet = NULL,
                        title = NULL, subtitle = NULL, xlab = "Hazard ratio (95% CI, log scale)") {
  df$.hr <- df[[hr]]; df$.lo <- df[[lo]]; df$.hi <- df[[hi]]; df$.p <- df[[p]]
  df$.lab <- factor(df[[label]], levels = rev(unique(df[[label]])))
  df$.txt <- sprintf("%.2f (%.2f-%.2f), p=%.3g%s", df$.hr, df$.lo, df$.hi, df$.p,
                     ifelse(df$.p < 0.001, " ***", ifelse(df$.p < 0.01, " **", ifelse(df$.p < 0.05, " *", ""))))
  xmax <- min(stats::quantile(df$.hi, 0.95, na.rm = TRUE) * 1.05, max(df$.hi, na.rm = TRUE))
  xmin <- max(stats::quantile(df$.lo, 0.05, na.rm = TRUE) * 0.95, min(df$.lo, na.rm = TRUE))
  g <- ggplot(df, aes(.hr, .lab, colour = .data[[colour]])) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = .lo, xmax = .hi), width = 0.25, linewidth = 0.8, orientation = "y") +
    geom_point(size = 3) +
    geom_text(aes(x = xmax * 1.05, label = .txt), hjust = 0, size = 2.8, colour = "black") +
    scale_x_log10(limits = c(xmin * 0.85, xmax * 2.5)) +
    scale_colour_manual(values = PAL_REGION) +
    labs(title = title, subtitle = subtitle, x = xlab, y = NULL, colour = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold"), axis.text.y = element_text(size = 9))
  if (!is.null(facet)) g <- g + facet_wrap(stats::as.formula(paste("~", facet)), ncol = 2, scales = "free_y")
  g
}

# -----------------------------------------------------------------------------
# Per-region ALS disease-duration cohorts on the signature genes (D sec.4)
# -----------------------------------------------------------------------------
make_surv_cohort <- function(clinical, vst_mat, genes, reg) {
  cl <- clinical[clinical$Group == "ALS" & clinical$Region == reg & !is.na(clinical$disease_duration) &
                   clinical$disease_duration > 0 & clinical$Sample %in% colnames(vst_mat), , drop = FALSE]
  cl <- cl[order(match(cl$Sample, colnames(vst_mat))), , drop = FALSE]
  if (nrow(cl) < 10) return(NULL)
  X <- t(vst_mat[genes, cl$Sample, drop = FALSE])
  list(clin = cl, X = X, time = cl$disease_duration, event = rep(1L, nrow(cl)))
}

## Single-gene multivariable Cox (D sec.5 / val-2 sec.5; identical rule).
per_gene_cox <- function(coh) {
  cl <- coh$clin; X <- coh$X
  d0 <- data.frame(time = coh$time, event = coh$event,
                   age_onset = suppressWarnings(as.numeric(cl$disease_onset)),
                   onset_site = onset_factor(cl$Onset_site), sex = factor(cl$Sex),
                   platform = factor(cl$platform))
  rc <- character(0)
  if (sum(!is.na(d0$age_onset)) > 3 && stats::sd(d0$age_onset, na.rm = TRUE) > 0) rc <- c(rc, "age_onset")
  if (nlevels(droplevels(d0$onset_site)) >= 2) rc <- c(rc, "onset_site")
  if (nlevels(droplevels(d0$sex)) >= 2)        rc <- c(rc, "sex")
  if (nlevels(droplevels(d0$platform)) >= 2)   rc <- c(rc, "platform")
  fml <- stats::as.formula(paste("survival::Surv(time, event) ~ g",
                                 if (length(rc)) paste("+", paste(rc, collapse = " + ")) else ""))
  do.call(rbind, lapply(colnames(X), function(g) {
    d <- data.frame(g = as.numeric(scale(X[, g])), d0)
    fit <- tryCatch(survival::coxph(fml, data = d, model = TRUE), error = function(e) NULL)   # model frame kept for cox.zph
    if (is.null(fit) || !("g" %in% rownames(summary(fit)$coefficients))) return(NULL)
    s <- summary(fit); ci <- s$conf.int["g", ]; cf <- s$coefficients["g", ]
    ph <- ph_test(fit, "g")
    data.frame(gene = g, n = fit$n, HR = ci[["exp(coef)"]], HR_low = ci[["lower .95"]],
               HR_high = ci[["upper .95"]], p = cf[["Pr(>|z|)"]],
               PH_gene_p = ph[["term"]], PH_global_p = ph[["global"]],
               covariates = paste(rc, collapse = "+"), stringsAsFactors = FALSE)
  }))
}

# -----------------------------------------------------------------------------
# The seven learners (D sec.6; val-2 fit_fun/risk_fun were copies).
# fit(X_std, time, event) -> model ; risk(model, X_std) -> numeric (higher = worse)
# -----------------------------------------------------------------------------
make_learners <- function(which = ML_LEARNERS) {
  glm <- function(a) list(
    fit  = function(X, tm, ev) glmnet::cv.glmnet(X, survival::Surv(tm, ev), family = "cox", alpha = a, nfolds = 10),
    risk = function(m, Xn) as.numeric(stats::predict(m, newx = Xn, s = "lambda.min", type = "link")))
  L <- list(Lasso = glm(1), Ridge = glm(0), Enet = glm(0.5))
  if (have[["randomForestSRC"]]) L$RSF <- list(
    fit = function(X, tm, ev) {
      df <- as.data.frame(X); colnames(df) <- paste0("g", seq_len(ncol(X)))
      df$rsf_time <- as.numeric(tm); df$rsf_status <- as.integer(ev)
      randomForestSRC::rfsrc(Surv(rsf_time, rsf_status) ~ ., data = df, ntree = 500) },
    risk = function(m, Xn) {
      nd <- as.data.frame(Xn); colnames(nd) <- paste0("g", seq_len(ncol(Xn)))
      nd$rsf_time <- 1; nd$rsf_status <- 1L
      as.numeric(randomForestSRC::predict.rfsrc(m, newdata = nd)$predicted) })
  if (have[["CoxBoost"]]) L$CoxBoost <- list(
    fit  = function(X, tm, ev) CoxBoost::CoxBoost(time = tm, status = ev, x = as.matrix(X), stepno = 100),
    risk = function(m, Xn) as.numeric(stats::predict(m, newdata = as.matrix(Xn), type = "lp")))
  if (have[["plsRcox"]]) L$plsRcox <- list(
    fit  = function(X, tm, ev) plsRcox::plsRcox(Xplan = as.data.frame(X), time = tm, event = ev, nt = 2),
    risk = function(m, Xn) as.numeric(stats::predict(m, newdata = as.data.frame(Xn), type = "lp")))
  if (have[["superpc"]]) L$SuperPC <- list(
    fit  = function(X, tm, ev) {
      dat <- list(x = t(X), y = tm, censoring.status = ev, featurenames = colnames(X))
      list(tr = superpc::superpc.train(dat, type = "survival"), dat = dat) },
    risk = function(m, Xn) {
      nd <- list(x = t(Xn), y = rep(1, nrow(Xn)), censoring.status = rep(1, nrow(Xn)), featurenames = colnames(Xn))
      as.numeric(superpc::superpc.predict(m$tr, m$dat, nd, threshold = 1.0, n.components = 1)$v.pred[, 1]) })
  L[intersect(which, names(L))]
}

std_fit <- function(X) { ctr <- colMeans(X); scl <- apply(X, 2, stats::sd); scl[scl == 0] <- 1
  list(ctr = ctr, scl = scl) }

## Repeated k-fold CV C-index within one dataset (D sec.6). Genes are
## standardised on the TRAINING fold and that transform applied to the test
## fold -- correct, and unchanged from D.
##
## Returns list(cindex, oof, status):
##   cindex -- one row per learner x repeat that completed (as before);
##   oof    -- per learner, an n x reps matrix of OUT-OF-FOLD risks (each sample
##             scored by the model that never saw it); stage 4 builds its KM /
##             time-ROC from these, not from in-sample refits;
##   status -- one row per learner x repeat: "ok", or why the repeat was lost.
##             A failure used to drop the repeat silently; now it is reported.
##             "constant risk in a fold" (e.g. Lasso selecting no gene) is NOT a
##             failure: a null model is a legitimate, uninformative prediction.
cv_cindex <- function(coh, learners, reps = CV_REPS, k = CV_K, seed = SEED) {
  set.seed(seed); n <- nrow(coh$X); tm <- coh$time; ev <- coh$event
  out <- list(); st <- list()
  oof <- lapply(stats::setNames(names(learners), names(learners)), function(nm)
    matrix(NA_real_, n, reps, dimnames = list(rownames(coh$X), paste0("rep", seq_len(reps)))))
  for (r in seq_len(reps)) {
    folds <- sample(rep(seq_len(k), length.out = n))
    for (nm in names(learners)) {
      pred <- rep(NA_real_, n); why <- "ok"; n_null <- 0L
      for (fo in seq_len(k)) {
        tr <- folds != fo; te <- folds == fo
        if (sum(ev[tr]) < 3 || sum(te) < 2) { why <- sprintf("fold %d too small", fo); break }
        s <- std_fit(coh$X[tr, , drop = FALSE])
        Xtr <- scale(coh$X[tr, , drop = FALSE], s$ctr, s$scl); Xte <- scale(coh$X[te, , drop = FALSE], s$ctr, s$scl)
        m <- tryCatch(learners[[nm]]$fit(Xtr, tm[tr], ev[tr]), error = function(e) conditionMessage(e))
        if (is.character(m)) { why <- sprintf("fit error, fold %d: %s", fo, m); break }
        p <- tryCatch(learners[[nm]]$risk(m, Xte), error = function(e) conditionMessage(e))
        if (is.character(p)) { why <- sprintf("predict error, fold %d: %s", fo, p); break }
        if (length(p) != sum(te) || any(!is.finite(p))) { why <- sprintf("non-finite risk, fold %d", fo); break }
        if (length(unique(p)) < 2) n_null <- n_null + 1L
        pred[te] <- p
      }
      st[[length(st) + 1]] <- data.frame(learner = nm, rep = r, status = why, null_folds = n_null)
      if (why != "ok") { cat(sprintf("  [CV] %s rep %d LOST: %s\n", nm, r, why)); next }
      oof[[nm]][, r] <- pred
      out[[length(out) + 1]] <- data.frame(learner = nm, rep = r, cindex = cidx(tm, ev, pred))
    }
  }
  list(cindex = if (length(out)) do.call(rbind, out) else NULL, oof = oof, status = do.call(rbind, st))
}

## Cross-validated (out-of-fold) consensus risk: each learner's OOF risk is
## z-scored within a repeat, averaged over its completed repeats, then the
## learners in `keep` are averaged. Every sample's value comes from models that
## did not see that sample.
oof_consensus <- function(oof, keep) {
  per_learner <- sapply(keep, function(nm) {
    z <- apply(oof[[nm]], 2, function(v) if (all(is.na(v)) || stats::sd(v) == 0) NA_real_ * v else as.numeric(scale(v)))
    rowMeans(z, na.rm = TRUE)
  })
  per_learner <- per_learner[, colSums(is.finite(per_learner)) > 0, drop = FALSE]
  rowMeans(per_learner)
}

## Bootstrap Lasso stability selection (D sec.6.2).
stability_select <- function(X, tm, ev, B = STAB_B) {
  n <- nrow(X); genes <- colnames(X)
  sel <- matrix(0L, B, length(genes)); coefm <- matrix(NA_real_, B, length(genes))
  for (b in seq_len(B)) {
    idx <- sample(n, replace = TRUE)
    if (sum(ev[idx]) < 3 || length(unique(tm[idx])) < 3) next
    s <- std_fit(X[idx, , drop = FALSE]); Xb <- scale(X[idx, , drop = FALSE], s$ctr, s$scl)
    fit <- tryCatch(glmnet::cv.glmnet(Xb, survival::Surv(tm[idx], ev[idx]), family = "cox", alpha = 1, nfolds = 5),
                    error = function(e) NULL)
    if (is.null(fit)) next
    co <- as.numeric(stats::coef(fit, s = "lambda.min")); nz <- which(co != 0)
    sel[b, nz] <- 1L; coefm[b, nz] <- co[nz]
  }
  mc <- colMeans(coefm, na.rm = TRUE); mc[is.nan(mc)] <- 0
  out <- data.frame(gene = genes, sel_freq = colMeans(sel), mean_coef = mc, stringsAsFactors = FALSE)
  out[order(-out$sel_freq), ]
}

## Equal-weight mean-z panel score (D / val-2 sec.7.0).
panel_score <- function(vst_mat, panel, samples) rowMeans(scale(t(vst_mat[panel, samples, drop = FALSE])))

# -----------------------------------------------------------------------------
# Cross-cohort two-way ranking (val-2 sec.7b), AUDIT C1.
#
# CV_SCALING (config) controls how features are standardised:
#   "test_self"   -- OLD behaviour: train on the pooled training datasets scaled
#                    jointly; each test dataset re-standardised on itself.
#                    Reproduces the published crosscohort_cindex_ranking.csv.
#   "train"       -- the audit's originally proposed fix: the training centre/scale applied to the test
#                    data. Textbook within one cohort, but the test cohort is a
#                    different platform: its raw-VST offsets pass straight into
#                    the features (matters for RSF / any non-linear learner).
#   "per_dataset" -- every dataset, training AND test, z-scored within itself;
#                    training sets are then pooled. Train and test get the same
#                    transform (the C1 inconsistency is gone) and per-platform
#                    offsets cancel. No model is ever carried from one cohort
#                    to the other outside this two-way split.
# -----------------------------------------------------------------------------
scale_self <- function(X) { Z <- scale(X); Z[!is.finite(Z)] <- 0; Z }

prepare_train <- function(datasets, keys, mode) {
  Xs <- lapply(datasets[keys], `[[`, "X")
  X  <- if (mode == "per_dataset") do.call(rbind, lapply(Xs, scale_self)) else do.call(rbind, Xs)
  tm <- unlist(lapply(datasets[keys], `[[`, "time"), use.names = FALSE)
  ev <- unlist(lapply(datasets[keys], `[[`, "event"), use.names = FALSE)
  s  <- if (mode == "per_dataset") list(ctr = rep(0, ncol(X)), scl = rep(1, ncol(X))) else std_fit(X)
  list(X = scale(X, s$ctr, s$scl), time = tm, event = ev, ctr = s$ctr, scl = s$scl)
}
prepare_test <- function(d, tr, mode) {
  if (mode == "train") { Z <- scale(d$X, tr$ctr, tr$scl); Z[!is.finite(Z)] <- 0; Z } else scale_self(d$X)
}

crosscohort_rank <- function(datasets, learners, mode = CV_SCALING, B = CV_BOOT, seed = SEED) {
  keys  <- names(datasets)
  coh_of <- sub("_.*$", "", keys)
  folds <- lapply(unique(coh_of), function(c) list(train = keys[coh_of == c], test = keys[coh_of != c]))
  set.seed(seed); rows <- list(); risks <- list()
  for (nm in names(learners)) for (f in folds) {
    tr <- prepare_train(datasets, f$train, mode)
    m  <- tryCatch(learners[[nm]]$fit(tr$X, tr$time, tr$event), error = function(e) conditionMessage(e))
    for (k in f$test) {
      d <- datasets[[k]]; Xk <- prepare_test(d, tr, mode)
      p <- if (is.character(m)) m else tryCatch(learners[[nm]]$risk(m, Xk), error = function(e) conditionMessage(e))
      why <- if (is.character(p)) paste("error:", p) else if (length(p) != nrow(Xk) || any(!is.finite(p))) "non-finite risk" else
        if (length(unique(p)) < 2) "constant risk (no gene selected)" else "ok"
      if (why != "ok") cat(sprintf("  [cross-cohort] %s -> %s: %s\n", nm, k, why))
      ci <- if (why == "ok") cidx_boot(d$time, d$event, p, B = B) else c(NA, NA, NA)
      if (why == "ok") risks[[paste(nm, k, sep = "|")]] <- as.numeric(p)
      rows[[length(rows) + 1]] <- data.frame(learner = nm, dataset = k, trained_on = paste(f$train, collapse = "+"),
                                             C = ci[1], lo = ci[2], hi = ci[3], status = why, scaling = mode)
    }
  }
  long <- do.call(rbind, rows)
  agg <- do.call(rbind, lapply(split(long, long$learner), function(x) data.frame(
    learner = x$learner[1], mean_C = mean(x$C, na.rm = TRUE), sd_C = stats::sd(x$C, na.rm = TRUE),
    min_C = min(x$C, na.rm = TRUE))))
  agg$n_datasets <- vapply(agg$learner, function(l) sum(is.finite(long$C[long$learner == l])), integer(1))
  agg <- agg[order(-agg$mean_C), ]; rownames(agg) <- NULL
  ## `risks` = held-out risk per learner|dataset from the model trained on the
  ## OTHER cohort -- used for the KM / time-ROC figures (no refit anywhere).
  list(long = long, agg = agg, risks = risks)
}

## Most interpretable learner within 1 SD of the top mean (val-2 sec.7b).
parsimonious_pick <- function(agg, order = c("Lasso", "Enet", "Ridge", "CoxBoost", "plsRcox", "SuperPC", "RSF")) {
  within <- agg$learner[agg$mean_C >= (agg$mean_C[1] - agg$sd_C[1])]
  order[order %in% within][1]
}
