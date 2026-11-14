## R/volcano.R
## Volcano plot. Works with both DESeq2 (log2FoldChange / padj) and limma
## (logFC / adj.P.Val) outputs by accepting the column names as args.
##
## Thresholds: per your point #4, default is |log2FC| > 0 and padj < 0.05.
## You can tighten these per-dataset via the YAML config.

make_volcano <- function(deg_df,
                         plots_dir,
                         lfc_col      = "log2FoldChange",
                         pval_col     = "padj",
                         lfc_cutoff   = 0,
                         padj_cutoff  = 0.05,
                         title_prefix = "",
                         filename     = "volcano.tiff") {

  required <- c(lfc_col, pval_col)
  missing  <- setdiff(required, colnames(deg_df))
  if (length(missing)) {
    stop("Volcano plot: DEG data frame is missing column(s): ",
         paste(missing, collapse = ", "))
  }

  DEG <- deg_df
  DEG$change <- factor(
    ifelse(DEG[[pval_col]] < padj_cutoff & abs(DEG[[lfc_col]]) > lfc_cutoff,
           ifelse(DEG[[lfc_col]] > 0, "UP", "DOWN"),
           "NOT"),
    levels = c("DOWN", "NOT", "UP")
  )

  ## colour vector that matches the levels present (handles datasets with no UP or no DOWN)
  color_map <- c(DOWN = "blue", NOT = "black", UP = "red")
  used_levels <- levels(droplevels(DEG$change))
  used_colors <- color_map[used_levels]

  n_up   <- sum(DEG$change == "UP")
  n_down <- sum(DEG$change == "DOWN")

  ## (#4) Title now correctly reflects the actual thresholds used.
  this_title <- sprintf("%s\n|log2FC| > %g, %s < %g\nUP: %d   DOWN: %d",
                        title_prefix, lfc_cutoff, pval_col, padj_cutoff, n_up, n_down)

  p <- ggplot(DEG, aes(x = .data[[lfc_col]],
                       y = -log10(.data[[pval_col]]),
                       color = change)) +
    geom_point(alpha = 0.4, size = 1.75) +
    theme_bw(base_size = 14) +
    xlab("Log2 fold change") +
    ylab(sprintf("-log10(%s)", pval_col)) +
    ggtitle(this_title) +
    theme(plot.title = element_text(size = 12, hjust = 0.5)) +
    scale_colour_manual(values = used_colors)

  ggsave(file.path(plots_dir, filename), p, width = 7, height = 7, dpi = 150)
  list(plot = p, deg = DEG, n_up = n_up, n_down = n_down)
}
