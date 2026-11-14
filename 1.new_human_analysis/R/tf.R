# =============================================================================
# R/tf.R -- CollecTRI TF activity (ULM), regulon ORA with the focused/gated
# correction, TF activity -> duration Cox, PROGENy, regulon networks.
#
# Ported from E.GSE153960_TF_analysis.Rmd and 1.validation_GSE272626.Rmd
# sec.10 (the two were line-for-line copies apart from paths and the network
# TF list / layout, where discovery wins).
#
# CollecTRI and PROGENy are fetched through OmnipathR (a live resource, like
# KEGG): results depend on the resource version on the knit date.
# =============================================================================

# -----------------------------------------------------------------------------
# tf_prep_region() -- per-region blind VST, UNCORRECTED (E sec.1.2)
#
# Filter kept exactly as in E / val-1: >= 10 counts in >= 10% of the region's
# samples WITHOUT the floor()/max(3) of the DE filter (so it is marginally
# stricter than FILTER_DE; identical in both cohorts). No removeBatchEffect:
# sex / platform are adjusted once, in-model.
# -----------------------------------------------------------------------------
tf_prep_region <- function(counts, clinical, region) {
  cl <- clinical[clinical$Region == region & !is.na(clinical$platform) & !is.na(clinical$Sex), , drop = FALSE]
  cnt <- as.matrix(counts[, cl$Sample, drop = FALSE])
  dds <- DESeq2::DESeqDataSetFromMatrix(round(cnt), colData = data.frame(row.names = cl$Sample, g = factor(cl$Group)),
                                        design = ~ 1)
  dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 0.1 * ncol(dds), ]
  vst <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))
  vst <- vst[!is.na(rownames(vst)) & !duplicated(rownames(vst)), , drop = FALSE]
  di <- data.frame(disease = ifelse(cl$Group == "CTL", "Control", "ALS"),
                   disease_onset = cl$disease_onset, disease_duration = cl$disease_duration,
                   sex = factor(cl$Sex), platform = factor(cl$platform),
                   onset_site = cl$Onset_site, row.names = cl$Sample, stringsAsFactors = FALSE)
  list(expr_vst = vst, disease_info = di)
}

## Covariate-adjusted limma contrast of a feature x sample activity matrix.
activity_contrast <- function(A, di) {
  di <- di[colnames(A), , drop = FALSE]
  di$disease <- factor(di$disease, levels = c("Control", "ALS"))
  if (length(unique(di$disease)) < 2) return(NULL)
  rhs <- c("disease", if (length(unique(as.character(di$sex))) > 1) "sex",
           if (length(unique(as.character(di$platform))) > 1) "platform")
  design <- stats::model.matrix(stats::as.formula(paste("~", paste(rhs, collapse = " + "))), data = di)
  tt <- limma::topTable(limma::eBayes(limma::lmFit(A, design)), coef = "diseaseALS", number = Inf, sort.by = "none")
  data.frame(feature = rownames(tt), delta = tt$logFC, t = tt$t, p = tt$P.Value, FDR = tt$adj.P.Val,
             covariates = paste(rhs[-1], collapse = "+"))
}

acts_to_matrix <- function(act, stat) {
  a <- act[act$statistic == stat, c("source", "condition", "score")]
  w <- tidyr::pivot_wider(a, names_from = condition, values_from = score)
  m <- as.matrix(w[, -1]); rownames(m) <- w$source; m
}

run_ulm_region <- function(rd, net) {
  act <- decoupleR::run_ulm(mat = rd$expr_vst, net = net, .source = "source", .target = "target",
                            .mor = "mor", minsize = 5)
  acts_to_matrix(act, "ulm")
}

## Hypergeometric regulon ORA of one query set (E sec.1.3).
run_regulon_ora <- function(query, label, net, universe = unique(net$target)) {
  qin <- intersect(unique(query), universe)
  if (length(qin) < 3) { message(sprintf("ORA(%s): only %d query genes in the regulon universe - skipped", label, length(qin))); return(NULL) }
  memb <- matrix(0, nrow = length(universe), ncol = 1, dimnames = list(universe, label)); memb[qin, 1] <- 1
  o <- tryCatch(decoupleR::run_ora(mat = memb, net = net, .source = "source", .target = "target",
                                   n_up = length(qin), n_bottom = 0, n_background = length(universe), minsize = 5),
                error = function(e) { message("run_ora failed (", label, "): ", e$message); NULL })
  if (is.null(o)) return(NULL)
  o <- as.data.frame(o[o$statistic == "ora", ])
  o$query <- label; o$FDR <- stats::p.adjust(o$p_value, "BH")
  o[order(o$p_value), ]
}

## Focused / gated correction: ORA restricted to each region's ULM-significant
## TFs, BH recomputed within that set. A SELECTION HEURISTIC, not controlled FDR.
gate_ora <- function(ora_obj, qname, ulm_diff, ulm_fdr = TF_ULM_FDR) {
  if (is.null(ora_obj) || !nrow(ora_obj)) return(NULL)
  sig <- ulm_diff[ulm_diff$FDR < ulm_fdr, c("region", "TF")]
  do.call(rbind, lapply(unique(ulm_diff$region), function(r) {
    tbl <- if ("region" %in% names(ora_obj)) ora_obj[ora_obj$region == r, , drop = FALSE] else ora_obj
    g <- tbl[tbl$source %in% sig$TF[sig$region == r], , drop = FALSE]
    if (!nrow(g)) return(NULL)
    ## FDR_allTF = BH over every tested TF (controlled FDR, the value to report);
    ## FDR_gated = BH within the ULM-selected TFs (selection heuristic, used for the hits)
    data.frame(region = r, ORA_query = qname, TF = g$source, p_value = g$p_value,
               FDR_allTF = g$FDR, FDR_gated = stats::p.adjust(g$p_value, "BH"), stringsAsFactors = FALSE)
  }))
}

## TF activity (z within region) -> duration: Spearman + adjusted Cox (E sec.1.4).
## Onset site now uses the project coding (build_clinical: "Axial and Limb" ->
## Limb); E used the raw column. No sample in either cohort has that value, so
## no number changes.
tf_surv_one <- function(A, di, tf, reg) {
  if (!(tf %in% rownames(A))) return(NULL)
  als <- rownames(di)[di$disease == "ALS" & !is.na(di$disease_duration) & di$disease_duration > 0]
  als <- intersect(als, colnames(A)); if (length(als) < 5) return(NULL)
  d <- data.frame(activity_z = as.numeric(scale(as.numeric(A[tf, als]))),
                  duration = di[als, "disease_duration"], age_onset = di[als, "disease_onset"],
                  onset_site = onset_factor(di[als, "onset_site"]), sex = factor(di[als, "sex"]),
                  platform = factor(di[als, "platform"]), event = 1L)
  d <- d[is.finite(d$activity_z) & !is.na(d$duration), , drop = FALSE]
  if (nrow(d) < 5) return(NULL)
  ct <- suppressWarnings(stats::cor.test(d$activity_z, d$duration, method = "spearman"))
  rhs <- c("activity_z", if (sum(!is.na(d$age_onset)) > 3 && stats::sd(d$age_onset, na.rm = TRUE) > 0) "age_onset",
           if (nlevels(droplevels(d$onset_site)) >= 2) "onset_site", if (nlevels(droplevels(d$sex)) >= 2) "sex",
           if (nlevels(droplevels(d$platform)) >= 2) "platform")
  fit <- tryCatch(survival::coxph(stats::as.formula(paste("survival::Surv(duration, event) ~", paste(rhs, collapse = " + "))),
                                  data = d, model = TRUE), error = function(e) NULL)   # model frame kept for cox.zph
  hr <- lo <- hi <- cp <- NA_real_; n_cox <- NA_integer_
  ## proportional-hazards check, same as the score / per-gene Cox (ph_test, R/survival.R; added 2026-11-10)
  ph <- if (!is.null(fit)) ph_test(fit, "activity_z") else c(term = NA_real_, global = NA_real_)
  if (!is.null(fit) && "activity_z" %in% rownames(summary(fit)$coefficients)) {
    s <- summary(fit); hr <- s$conf.int["activity_z", 1]; lo <- s$conf.int["activity_z", 3]
    hi <- s$conf.int["activity_z", 4]; cp <- s$coefficients["activity_z", "Pr(>|z|)"]
    n_cox <- fit$n
  }
  ## coxph drops patients with a missing covariate (age at onset, onset site other than
  ## Limb/Bulbar), so the Cox n is fit$n, not the Spearman n (review E02, 2026-11-03)
  data.frame(TF = tf, region = reg, n_cor = nrow(d), n_cox = n_cox, n_excluded_covariates = nrow(d) - n_cox,
             cor_rho = unname(ct$estimate), cor_p = ct$p.value,
             cox_HR = hr, cox_HR_low = lo, cox_HR_high = hi, cox_p = cp,
             PH_activity_p = unname(ph["term"]), PH_global_p = unname(ph["global"]),
             cox_covars = paste(setdiff(rhs, "activity_z"), collapse = "+"), stringsAsFactors = FALSE)
}

## TF -> signature-target star network (E sec.1.6).
build_tf_net <- function(tf, net, universe, max_targets = 60) {
  edges <- net[net$source == tf & toupper(net$target) %in% universe, , drop = FALSE]
  edges <- data.frame(from = edges$source, to = toupper(edges$target),
                      sign = ifelse(edges$mor >= 0, "activation", "repression"))
  edges <- edges[!duplicated(edges[, c("from", "to")]), ]
  n_total <- nrow(edges)
  if (!n_total) return(ggplot() + theme_void() + labs(title = sprintf("%s: no signature targets", tf)))
  if (n_total > max_targets) edges <- edges[seq_len(max_targets), ]
  nodes <- data.frame(name = c(tf, setdiff(unique(edges$to), tf)))
  nodes$type <- ifelse(nodes$name == tf, "TF", "target")
  g <- tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = TRUE)
  ggraph::ggraph(g, layout = "star") +
    ggraph::geom_edge_link(aes(edge_colour = sign), alpha = 0.7, arrow = grid::arrow(length = unit(1.5, "mm")),
                           end_cap = ggraph::circle(2, "mm")) +
    ggraph::geom_node_point(aes(colour = type, size = type)) +
    ggraph::geom_node_text(aes(label = name), size = 2.6, vjust = -0.9, check_overlap = TRUE) +
    ggraph::scale_edge_colour_manual(values = c(activation = "firebrick", repression = "steelblue"), name = "Regulation") +
    scale_colour_manual(values = c(TF = "black", target = "grey55"), guide = "none") +
    scale_size_manual(values = c(TF = 5, target = 2.5), guide = "none") +
    labs(title = sprintf("%s  (%d signature targets)", tf, n_total)) +
    theme_void(base_size = 10) + theme(plot.title = element_text(hjust = 0.5))
}
