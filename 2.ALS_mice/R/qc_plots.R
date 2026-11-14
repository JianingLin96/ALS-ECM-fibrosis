## R/qc_plots.R
## All QC visualisations for transformed expression data.
##
## INPUT CONTRACT
##   expr_mat:    numeric matrix or data.frame, genes x samples (already
##                normalised: rlog/vst output for RNA-seq, normalised expression
##                for microarray).
##   sample_anno: data.frame with rownames matching colnames(expr_mat). Must
##                contain a `Group` column.
##   ann_colors:  optional named list for pheatmap annotation colours.
##   plots_dir:   where .tiff files go (created upstream).
##
## All functions return the plot/object so the Rmd can also display it inline.

## ---------------------------------------------------------------------------
## Pre-flight check: make sure the inputs line up
## ---------------------------------------------------------------------------
qc_check_inputs <- function(expr_mat, sample_anno) {
  if (!all(colnames(expr_mat) %in% rownames(sample_anno))) {
    stop("Sample IDs in expr_mat and sample_anno don't match. ",
         "Missing in sample_anno: ",
         paste(setdiff(colnames(expr_mat), rownames(sample_anno)), collapse = ", "))
  }
  if (!"Group" %in% colnames(sample_anno)) {
    stop("sample_anno must have a `Group` column.")
  }
  sample_anno[colnames(expr_mat), , drop = FALSE]
}

## ---------------------------------------------------------------------------
## 1. Boxplot of expression per sample
## ---------------------------------------------------------------------------
qc_boxplot <- function(expr_mat, sample_anno, plots_dir,
                       filename = "boxplot.tiff") {
  sample_anno <- qc_check_inputs(expr_mat, sample_anno)
  tiff(file.path(plots_dir, filename), width = 1600, height = 1000, res = 150)
  boxplot(as.matrix(expr_mat),
          outline = FALSE, notch = FALSE, las = 2,
          col = as.factor(sample_anno$Group))
  dev.off()
  invisible(NULL)
}

## ---------------------------------------------------------------------------
## 2. Sample-to-sample distance heatmap
## ---------------------------------------------------------------------------
qc_sample_distance_heatmap <- function(expr_mat, sample_anno, plots_dir,
                                       ann_colors = NULL,
                                       filename   = "sample_distance_heatmap.tiff") {
  sample_anno  <- qc_check_inputs(expr_mat, sample_anno)
  sampleDists  <- dist(t(as.matrix(expr_mat)))
  sampleDistMx <- as.matrix(sampleDists)
  cols <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

  p <- pheatmap::pheatmap(
    sampleDistMx,
    fontsize                  = 7,
    clustering_distance_rows  = sampleDists,
    clustering_distance_cols  = sampleDists,
    angle_col                 = 45,
    col                       = cols,
    annotation_col            = sample_anno,
    annotation_colors         = ann_colors,
    filename                  = file.path(plots_dir, filename),
    silent                    = TRUE
  )
  list(plot = p, dist = sampleDists)
}

## ---------------------------------------------------------------------------
## 3. Sample-correlation heatmap with numbers
## ---------------------------------------------------------------------------
qc_correlation_heatmap <- function(expr_mat, sample_anno, plots_dir,
                                   ann_colors = NULL,
                                   filename   = "correlation_heatmap.tiff") {
  sample_anno <- qc_check_inputs(expr_mat, sample_anno)
  cor_mat <- cor(as.matrix(expr_mat), method = "pearson")

  pheatmap::pheatmap(
    cor_mat,
    fontsize          = 7,
    angle_col         = 45,
    color             = colorRampPalette(c("blue", "white", "red"))(100),
    annotation_col    = sample_anno,
    annotation_colors = ann_colors,
    display_numbers   = TRUE,
    number_format     = "%.2f",
    filename          = file.path(plots_dir, filename),
    silent            = TRUE
  )
}

## ---------------------------------------------------------------------------
## 4. Hierarchical clustering dendrogram
## ---------------------------------------------------------------------------
qc_hclust <- function(sample_dist, plots_dir, filename = "hclust.tiff") {
  tiff(file.path(plots_dir, filename), width = 1600, height = 800, res = 150)
  plot(hclust(sample_dist), main = "Sample clustering")
  dev.off()
  invisible(NULL)
}

## ---------------------------------------------------------------------------
## 5. PCA — colour by Group (and optionally another column)
## ---------------------------------------------------------------------------
qc_pca <- function(expr_mat, sample_anno, plots_dir,
                   color_by = "Group",
                   filename = NULL) {
  sample_anno <- qc_check_inputs(expr_mat, sample_anno)
  if (!color_by %in% colnames(sample_anno)) {
    stop(sprintf("Column `%s` not found in sample_anno.", color_by))
  }
  if (is.null(filename)) filename <- sprintf("PCA_%s.tiff", color_by)

  mat_t <- t(as.matrix(expr_mat))
  mat_t <- mat_t[, apply(mat_t, 2, var) != 0]   # drop zero-variance genes

  pca <- prcomp(mat_t, scale. = TRUE)
  df  <- as.data.frame(pca$x[, 1:2])
  colnames(df) <- c("PC1", "PC2")
  df$Group <- sample_anno[[color_by]]

  group_means <- df %>%
    group_by(Group) %>%
    summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

  var_pct <- round(100 * summary(pca)$importance[2, 1:2], 1)

  p <- ggplot(df, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 4) +
    geom_point(data = group_means, aes(x = PC1, y = PC2, color = Group),
               shape = 4, size = 2, stroke = 2) +
    labs(title = sprintf("PCA — coloured by %s", color_by),
         x = sprintf("PC1 (%.1f%%)", var_pct[1]),
         y = sprintf("PC2 (%.1f%%)", var_pct[2]),
         color = color_by) +
    theme_minimal() +
    theme(panel.grid  = element_blank(),
          axis.line   = element_line(color = "black"))

  ggsave(file.path(plots_dir, filename), p, width = 7, height = 6, dpi = 150)
  list(plot = p, df = df, pca = pca)
}

## ---------------------------------------------------------------------------
## 6. UMAP
## ---------------------------------------------------------------------------
qc_umap <- function(expr_mat, sample_anno, plots_dir,
                    n_neighbors = NULL,
                    color_by    = "Group",
                    filename    = "UMAP.tiff") {
  sample_anno <- qc_check_inputs(expr_mat, sample_anno)

  ## umap default is 15; for very small datasets pick something sensible
  if (is.null(n_neighbors)) {
    n_neighbors <- min(15, max(2, ncol(expr_mat) - 1))
  }

  umap_in  <- as.data.frame(t(as.matrix(expr_mat)))
  umap_out <- umap::umap(umap_in, method = "naive", n_neighbors = n_neighbors)

  df <- data.frame(X = umap_out$layout[, 1],
                   Y = umap_out$layout[, 2],
                   label = rownames(umap_out$layout),
                   group = sample_anno[[color_by]])

  p <- ggplot(df, aes(x = X, y = Y, colour = group)) +
    geom_point(size = 4) +
    theme_minimal() +
    theme(panel.grid   = element_blank(),
          panel.border = element_blank(),
          axis.line    = element_line(color = "black", linewidth = 0.5),
          legend.title = element_blank()) +
    xlab(NULL) + ylab(NULL) +
    ggtitle(sprintf("UMAP — coloured by %s", color_by))

  ggsave(file.path(plots_dir, filename), p, width = 7, height = 6, dpi = 150)
  p
}

## ---------------------------------------------------------------------------
## 7. Top-500 most-variable-gene heatmap (MAD-based)
## ---------------------------------------------------------------------------
qc_top500_heatmap <- function(expr_mat, sample_anno, plots_dir,
                              n_top    = 500,
                              filename = "top500_MAD_heatmap.tiff") {
  sample_anno <- qc_check_inputs(expr_mat, sample_anno)
  mat <- as.matrix(expr_mat)
  top <- mat[names(sort(apply(mat, 1, mad), decreasing = TRUE))[seq_len(min(n_top, nrow(mat)))], ]
  M <- as.data.frame(cor(top))

  pheatmap::pheatmap(
    M,
    show_rownames  = TRUE,
    angle_col      = 45,
    fontsize       = 7,
    annotation_col = sample_anno,
    filename       = file.path(plots_dir, filename),
    silent         = TRUE
  )
}

## ---------------------------------------------------------------------------
## 8. PCA origin-check: do covariates (e.g. Sex + tissue origin) jointly drive
##    global expression?
##
##   Runs on the freshly-extracted RAW counts (VST-normalised internally, blind),
##   then formally tests whether the supplied `factors` — together, including
##   their interaction — explain a significant share of the multivariate
##   expression variance.
##
##   Significance test:
##     - PERMANOVA (vegan::adonis2, Euclidean distance, 999 permutations) if the
##       `vegan` package is available — the standard test for "does grouping
##       structure explain expression?".
##     - Otherwise falls back to a MANOVA (Pillai's trace) on the leading PCs,
##       which needs no extra packages.
##
##   INPUT
##     counts:      raw integer count matrix, genes x samples (e.g. exprSet).
##     sample_anno: data.frame, rownames = sample IDs, containing `factors`.
##     factors:     covariates to test jointly (default Sex + tissue origin).
##
##   Returns (invisibly NULL if a required column is missing):
##     list(plot, pca, var_pct, test_used, test_table)
## ---------------------------------------------------------------------------
qc_pca_origin_check <- function(counts, sample_anno, plots_dir,
                                factors  = c("Sex", "Tissue"),
                                n_pcs    = 10,
                                filename = "PCA_origin_check.tiff") {

  ## --- align & validate ----------------------------------------------------
  if (!all(colnames(counts) %in% rownames(sample_anno))) {
    stop("Samples in counts are missing from sample_anno: ",
         paste(setdiff(colnames(counts), rownames(sample_anno)), collapse = ", "))
  }
  sample_anno <- sample_anno[colnames(counts), , drop = FALSE]

  miss <- setdiff(factors, colnames(sample_anno))
  if (length(miss)) {
    log_step(sprintf("PCA origin-check skipped — missing column(s): %s",
                     paste(miss, collapse = ", ")))
    return(invisible(NULL))
  }
  ## keep only factors that actually vary (>1 level) — nothing to test otherwise
  factors <- factors[vapply(factors,
                            function(f) length(unique(sample_anno[[f]])) > 1,
                            logical(1))]
  if (length(factors) < 1) {
    log_step("PCA origin-check skipped — no requested factor has >1 level.")
    return(invisible(NULL))
  }

  ## --- VST-normalise the raw counts (blind) --------------------------------
  ## PCA on raw counts is dominated by library size, so we stabilise variance
  ## first. design = ~ 1 keeps the transform blind to the experimental groups.
  cnt <- as.matrix(counts)
  storage.mode(cnt) <- "integer"
  dds_tmp <- DESeq2::DESeqDataSetFromMatrix(countData = cnt,
                                            colData   = sample_anno,
                                            design    = ~ 1)
  keep    <- rowSums(DESeq2::counts(dds_tmp) >= 10) >= 2
  dds_tmp <- dds_tmp[keep, ]
  vsd     <- DESeq2::vst(dds_tmp, blind = TRUE)
  vmat    <- SummarizedExperiment::assay(vsd)

  ## --- PCA -----------------------------------------------------------------
  mat_t   <- t(vmat)
  mat_t   <- mat_t[, apply(mat_t, 2, var) != 0]   # drop zero-variance genes
  pca     <- prcomp(mat_t, scale. = TRUE)
  var_pct <- round(100 * summary(pca)$importance[2, ], 1)

  df <- as.data.frame(pca$x[, 1:2])
  colnames(df) <- c("PC1", "PC2")
  for (f in factors) df[[f]] <- factor(sample_anno[[f]])

  ## --- plot: colour by 1st factor, shape by 2nd (if present) ---------------
  col_f <- factors[1]
  if (length(factors) >= 2) {
    shp_f    <- factors[2]
    aes_args <- aes(x = PC1, y = PC2,
                    colour = .data[[col_f]], shape = .data[[shp_f]])
  } else {
    aes_args <- aes(x = PC1, y = PC2, colour = .data[[col_f]])
  }
  p <- ggplot(df, aes_args) +
    geom_point(size = 4, alpha = 0.85) +
    labs(title = sprintf("PCA of extracted counts — %s",
                         paste(factors, collapse = " × ")),
         x = sprintf("PC1 (%.1f%%)", var_pct[1]),
         y = sprintf("PC2 (%.1f%%)", var_pct[2])) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          axis.line  = element_line(color = "black"))
  ggsave(file.path(plots_dir, filename), p, width = 7, height = 6, dpi = 150)

  ## --- joint significance test (includes the interaction = "together") -----
  rhs <- paste(factors, collapse = " * ")

  if (requireNamespace("vegan", quietly = TRUE)) {
    test_used <- "PERMANOVA (vegan::adonis2, Euclidean, 999 perms)"
    d  <- dist(mat_t)                              # sample x sample Euclidean
    fm <- as.formula(paste("d ~", rhs))
    set.seed(1)
    ad <- vegan::adonis2(fm, data = sample_anno, permutations = 999, by = "terms")
    test_tab <- cbind(Term = rownames(ad), as.data.frame(ad))
  } else {
    np <- min(n_pcs, ncol(pca$x), nrow(mat_t) - 1L)
    test_used <- sprintf("MANOVA on first %d PCs (Pillai) — install 'vegan' for PERMANOVA", np)
    Y  <- as.matrix(pca$x[, seq_len(np), drop = FALSE])
    fm <- as.formula(paste("Y ~", rhs))
    fit <- manova(fm, data = sample_anno)
    sm  <- summary(fit, test = "Pillai")$stats
    test_tab <- cbind(Term = rownames(sm), as.data.frame(sm))
  }

  log_step(sprintf("PCA origin-check (%s | factors: %s)",
                   test_used, paste(factors, collapse = ", ")))
  print(test_tab)

  list(plot = p, pca = pca, var_pct = var_pct,
       test_used = test_used, test_table = test_tab)
}

## ---------------------------------------------------------------------------
## Convenience: run the whole QC suite in one call
## ---------------------------------------------------------------------------
run_qc_suite <- function(expr_mat, sample_anno, plots_dir,
                         ann_colors = NULL,
                         pca_color_by = "Group",
                         extra_pca_by = NULL,
                         umap_n_neighbors = NULL) {

  log_step(sprintf("Running QC suite (%d samples, %d features)",
                   ncol(expr_mat), nrow(expr_mat)))

  qc_boxplot(expr_mat, sample_anno, plots_dir)
  sd_res <- qc_sample_distance_heatmap(expr_mat, sample_anno, plots_dir, ann_colors)
  qc_correlation_heatmap(expr_mat, sample_anno, plots_dir, ann_colors)
  qc_hclust(sd_res$dist, plots_dir)
  pca_main <- qc_pca(expr_mat, sample_anno, plots_dir, color_by = pca_color_by)

  ## Run extra PCA(s) by other columns (e.g. Sex, Batch, Tissue)
  if (!is.null(extra_pca_by)) {
    for (col in extra_pca_by) {
      if (col %in% colnames(sample_anno)) {
        qc_pca(expr_mat, sample_anno, plots_dir, color_by = col)
      }
    }
  }

  qc_umap(expr_mat, sample_anno, plots_dir,
          n_neighbors = umap_n_neighbors, color_by = pca_color_by)
  qc_top500_heatmap(expr_mat, sample_anno, plots_dir)

  invisible(list(pca = pca_main$df, sample_dist = sd_res$dist))
}
