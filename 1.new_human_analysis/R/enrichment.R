# =============================================================================
# R/enrichment.R -- GSEA (GO / KEGG / matrisome) and signature ORA.
#
# Ported from B.GSE153960_DEG_analysis sec.5.E, 6, 6B, 6D, 6D.1, 6D.2 and the
# validation copy (val-1 sec.2.5-2.6), which was a subset of the same code.
#
# Behavioural change (N): every permutation-based call (gseGO, gseKEGG, GSEA)
# is now preceded by set.seed(SEED). The old notebooks seeded once at the top,
# so their GSEA p-values depended on how many RNG draws had happened before --
# which in turn depended on which caches existed. Seeding per call makes the
# result independent of chunk order and caching. NES/p-values therefore differ
# from the old tables within permutation noise; gene sets and leading edges do
# not.
# =============================================================================

# -----------------------------------------------------------------------------
# simplify_go_all() -- GOSemSim redundancy reduction for an ont = "ALL" object
# (identical in both old copies). Splits by ONTOLOGY, simplify()s each, keeps
# the retained IDs. Fallback-safe.
# -----------------------------------------------------------------------------
simplify_go_all <- function(x, cutoff = GO_SIMPLIFY$cutoff, measure = GO_SIMPLIFY$measure,
                            keytype = "SYMBOL") {
  if (is.null(x)) return(x)
  res <- tryCatch(as.data.frame(x), error = function(e) NULL)
  if (is.null(res) || !"ONTOLOGY" %in% colnames(res) || nrow(res) == 0) return(x)
  sl   <- methods::slotNames(x)
  onts <- intersect(c("BP", "CC", "MF"), unique(res$ONTOLOGY))
  keep <- character(0)
  for (o in onts) {
    xo <- x
    xo@result <- res[res$ONTOLOGY == o, , drop = FALSE]
    if ("setType"  %in% sl) xo@setType  <- o
    if ("ontology" %in% sl) xo@ontology <- o
    sd <- tryCatch(GOSemSim::godata(org.Hs.eg.db::org.Hs.eg.db, ont = o, keytype = keytype),
                   error = function(e) NULL)
    xs <- tryCatch(clusterProfiler::simplify(xo, cutoff = cutoff, by = "p.adjust",
                                             select_fun = min, measure = measure, semData = sd),
                   error = function(e) { message("simplify(", o, "): ", e$message); xo })
    keep <- c(keep, as.data.frame(xs)$ID)
  }
  n0 <- nrow(res); x@result <- res[res$ID %in% keep, , drop = FALSE]
  message(sprintf("simplify_go_all: %d -> %d GO terms (cutoff=%.2f)", n0, nrow(x@result), cutoff))
  x
}

# -----------------------------------------------------------------------------
# Ranked lists. Symbol-ranked comes from de.R::ranked_list() (unshrunken Wald
# stat); the Entrez version is needed by gseKEGG.
# -----------------------------------------------------------------------------
build_entrez_ranked <- function(res) {
  d <- res[is.finite(res$stat_unshrunk) & !is.na(res$symbol) & res$symbol != "", ]
  if (nrow(d) < 2) return(numeric(0))
  m <- tryCatch(suppressWarnings(clusterProfiler::bitr(unique(d$symbol), "SYMBOL", "ENTREZID",
                                                       org.Hs.eg.db::org.Hs.eg.db)),
                error = function(e) NULL)
  if (is.null(m) || !nrow(m)) return(numeric(0))
  d <- dplyr::inner_join(d, m, by = c("symbol" = "SYMBOL"))
  v <- stats::setNames(d$stat_unshrunk, d$ENTREZID)
  sort(v[!duplicated(names(v))], decreasing = TRUE)
}

run_gse_go <- function(rk) {
  if (length(rk) < 10) return(NULL)
  set.seed(SEED)
  tryCatch(clusterProfiler::gseGO(rk, ont = "ALL", OrgDb = org.Hs.eg.db::org.Hs.eg.db,
                                  keyType = "SYMBOL", minGSSize = GSEA_PARAMS$minGSSize,
                                  maxGSSize = GSEA_PARAMS$maxGSSize,
                                  pvalueCutoff = GSEA_PARAMS$pvalueCutoff, pAdjustMethod = P_ADJUST,
                                  verbose = FALSE),
           error = function(e) { message("gseGO failed: ", e$message); NULL })
}

run_gse_kegg <- function(rk_entrez) {
  if (length(rk_entrez) < 10) return(NULL)
  set.seed(SEED)
  tryCatch({
    k <- clusterProfiler::gseKEGG(rk_entrez, organism = "hsa", keyType = "kegg",
                                  minGSSize = GSEA_PARAMS$minGSSize, maxGSSize = GSEA_PARAMS$maxGSSize,
                                  pvalueCutoff = GSEA_PARAMS$pvalueCutoff, pAdjustMethod = P_ADJUST,
                                  verbose = FALSE)
    DOSE::setReadable(k, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID")
  }, error = function(e) { message("gseKEGG failed: ", e$message); NULL })
}

run_matri_gsea <- function(t2g, rk) {
  t2g <- t2g[t2g$gene %in% names(rk), , drop = FALSE]
  if (nrow(t2g) < 5) return(NULL)
  set.seed(SEED)
  tryCatch(clusterProfiler::GSEA(rk, TERM2GENE = t2g, minGSSize = 5, maxGSSize = 5000,
                                 pvalueCutoff = 1, pAdjustMethod = P_ADJUST, verbose = FALSE),
           error = function(e) { message("matrisome GSEA failed: ", e$message); NULL })
}

## The three matrisome sets, each run SEPARATELY (as in both old notebooks) so
## each set's p-value is not adjusted against the others.
matrisome_sets <- function(matri) {
  list(Whole      = unique(matri$Gene_Symbol),
       Core       = unique(matri$Gene_Symbol[matri$Matrisome_Division == "Core matrisome"]),
       Associated = unique(matri$Gene_Symbol[matri$Matrisome_Division == "Matrisome-associated"]))
}

gsea_row <- function(obj, subset_label, region) {
  d <- if (is.null(obj)) data.frame() else as.data.frame(obj)
  if (!nrow(d)) return(data.frame(Region = region, Subset = subset_label,
                                  NES = NA_real_, pvalue = NA_real_, p.adjust = NA_real_))
  data.frame(Region = region, Subset = subset_label, NES = d$NES[1],
             pvalue = d$pvalue[1], p.adjust = d$p.adjust[1])
}

## ECM layer term selection for the gseaplot (discovery rule wins: prefer terms
## with BH p.adjust < 0.05, top 6 by p.adjust; validation took top 6 regardless).
## Selected on BH since 2026-11-01 (was Storey qvalue).
ecm_terms_for_plot <- function(go_df, pattern = ECM_TERM_PATTERN, q_thresh = 0.05, n = 6) {
  m <- go_df[stringr::str_detect(go_df$Description, pattern), , drop = FALSE]
  if (!nrow(m)) return(m)
  sel <- m[order(m$p.adjust), , drop = FALSE]
  sig <- sel[!is.na(sel$p.adjust) & sel$p.adjust < q_thresh, , drop = FALSE]
  if (nrow(sig)) sel <- sig
  utils::head(sel, n)
}

# -----------------------------------------------------------------------------
# ORA (B sec.6D / 6D.1)
# -----------------------------------------------------------------------------
to_entrez <- function(syms) {
  m <- tryCatch(suppressWarnings(clusterProfiler::bitr(unique(syms), "SYMBOL", "ENTREZID",
                                                       org.Hs.eg.db::org.Hs.eg.db)),
                error = function(e) NULL)
  if (is.null(m)) character(0) else m$ENTREZID
}

run_ora <- function(syms, uni_entrez, kegg = TRUE) {
  ez <- to_entrez(syms)
  if (length(ez) < 3) return(list(GO = NULL, KEGG = NULL))
  uni <- if (length(uni_entrez)) uni_entrez else NULL
  go <- tryCatch(clusterProfiler::enrichGO(ez, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID",
                                           ont = "ALL", universe = uni,
                                           pvalueCutoff = ORA_CUT$pvalue, qvalueCutoff = ORA_CUT$qvalue,
                                           pAdjustMethod = P_ADJUST, readable = TRUE),
                 error = function(e) NULL)
  kg <- if (!kegg) NULL else tryCatch({
    k <- clusterProfiler::enrichKEGG(ez, organism = "hsa", universe = uni, pvalueCutoff = ORA_CUT$pvalue,
                                     qvalueCutoff = ORA_CUT$qvalue, pAdjustMethod = P_ADJUST)
    DOSE::setReadable(k, org.Hs.eg.db::org.Hs.eg.db, "ENTREZID")
  }, error = function(e) NULL)
  list(GO = go, KEGG = kg)
}

bg_label <- function(bg) switch(bg,
  genomeBG    = "all DE-tested genes",
  matrisomeBG = "measured matrisome",
  divisionBG  = "measured genes of the same matrisome division",
  bg)

# -----------------------------------------------------------------------------
# Diverging up/down barplot (B sec.6D). Up block on top, strongest first;
# ggplot's discrete y axis runs bottom -> top so the level vector is reversed.
# -----------------------------------------------------------------------------
updown_bar_data <- function(objs, top_n) {
  parts <- list()
  for (dr in c("up", "down")) {
    obj <- objs[[dr]]; if (is.null(obj)) next
    d <- as.data.frame(obj); if (!nrow(d)) next
    d <- utils::head(d[order(d$p.adjust), , drop = FALSE], top_n)
    parts[[length(parts) + 1]] <- data.frame(Description = as.character(d$Description),
                                             p.adjust = d$p.adjust, Count = d$Count,
                                             direction = dr, stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, parts)
  if (is.null(d) || !nrow(d)) return(NULL)
  d$direction <- factor(d$direction, levels = c("up", "down"))
  d$signed <- ifelse(d$direction == "up", 1, -1) * -log10(d$p.adjust)
  d <- d[order(-abs(d$signed)), ]
  d <- d[!duplicated(d$Description), ]
  up <- d[d$direction == "up", , drop = FALSE];   up <- up[order(up$signed, decreasing = TRUE), ]
  dn <- d[d$direction == "down", , drop = FALSE]; dn <- dn[order(dn$signed, decreasing = FALSE), ]
  lev <- rev(c(as.character(up$Description), as.character(dn$Description)))
  d$Description <- factor(d$Description, levels = lev)
  d <- d[order(d$Description), ]
  attr(d, "lev") <- lev
  d
}

diverging_bar <- function(d, fill_col, pal_low, pal_high, labels, title, subtitle, wrap = 22,
                          xpad = 1.15) {
  lev <- attr(d, "lev") %||% levels(d$Description)
  groups <- levels(factor(d[[fill_col]]))
  p <- ggplot()
  for (i in seq_along(groups)) {
    if (i > 1) p <- p + ggnewscale::new_scale_fill()
    p <- p + geom_col(data = d[d[[fill_col]] == groups[i], , drop = FALSE],
                      aes(signed, Description, fill = abs(signed)), width = 0.75) +
      scale_fill_gradient(low = pal_low[i], high = pal_high[i], name = labels[i])
  }
  xr_up   <- max(c(0, d$signed[d$signed > 0]), na.rm = TRUE)
  xr_down <- max(c(0, -d$signed[d$signed < 0]), na.rm = TRUE)
  xmin_side <- 0.15 * max(xr_up, xr_down)   # keeps room for the count labels on a short side
  p + geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.6) +
    geom_text(data = d, aes(signed, Description, label = Count,
                            hjust = ifelse(signed > 0, -0.35, 1.35)),
              size = 3, inherit.aes = FALSE) +
    scale_x_continuous(limits = c(-max(xr_down, xmin_side) * xpad, max(xr_up, xmin_side) * xpad),
                       labels = function(x) sprintf("%.0f", abs(x))) +
    scale_y_discrete(limits = lev, labels = function(x) stringr::str_wrap(sub("\\.\\d+$", "", x), wrap)) +
    labs(title = title, subtitle = subtitle,
         x = "<- DOWN-regulated   |   -log10(adjusted p)   |   UP-regulated ->", y = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(size = 12, lineheight = 0.85), legend.key.height = unit(0.45, "cm"))
}

## B sec.6D.1 combined: up/down x division, strongest terms at the outer ends.
division_bar_data <- function(ora_div, divs, top_n) {
  parts <- list()
  for (dr in c("Up", "Down")) for (dv in divs) {
    obj <- ora_div[[paste(dr, dv, sep = "|")]]; if (is.null(obj)) next
    d <- as.data.frame(obj); if (!nrow(d)) next
    d <- utils::head(d[order(d$p.adjust), , drop = FALSE], top_n)
    parts[[length(parts) + 1]] <- data.frame(Description = as.character(d$Description),
                                             p.adjust = d$p.adjust, Count = d$Count,
                                             division = dv, direction = dr, stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, parts)
  if (is.null(d) || !nrow(d)) return(NULL)
  d$division  <- factor(d$division, levels = divs)
  d$direction <- factor(d$direction, levels = c("Up", "Down"))
  d$signed <- ifelse(d$direction == "Up", 1, -1) * -log10(d$p.adjust)
  d <- d[order(-abs(d$signed)), ]
  d <- d[!duplicated(paste(d$Description, d$division)), ]
  d$Description <- make.unique(as.character(d$Description))
  dn <- d[d$direction == "Down", , drop = FALSE]; dn <- dn[order(abs(dn$signed), decreasing = TRUE), ]
  up <- d[d$direction == "Up", , drop = FALSE];   up <- up[order(abs(up$signed), decreasing = FALSE), ]
  lev <- c(as.character(dn$Description), as.character(up$Description))
  d$Description <- factor(d$Description, levels = lev)
  d <- d[order(d$Description), ]
  attr(d, "lev") <- lev
  d
}

## Flatten one enrichResult with provenance columns (B sec.6D.2).
tidy_ora <- function(obj, section, database, background, direction, division, simplified) {
  if (is.null(obj)) return(NULL)
  d <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  want <- c("ID", "Description", "ONTOLOGY", "GeneRatio", "BgRatio",
            "pvalue", "p.adjust", "qvalue", "Count", "geneID")
  for (w in want) if (!w %in% names(d)) d[[w]] <- NA
  data.frame(section = section, database = database, background = background,
             direction = unname(direction), division = division, simplified = simplified,
             d[, want, drop = FALSE], row.names = NULL, stringsAsFactors = FALSE)
}

## Fold enrichment for an ORA table (README "known gap": ORA reported only the
## GeneRatio/BgRatio strings). FE = (k/n) / (K/N).
add_fold_enrichment <- function(d) {
  if (is.null(d) || !nrow(d) || !all(c("GeneRatio", "BgRatio") %in% names(d))) return(d)
  fr <- function(x) vapply(strsplit(as.character(x), "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]), 1)
  d$FoldEnrichment <- fr(d$GeneRatio) / fr(d$BgRatio)
  d
}
