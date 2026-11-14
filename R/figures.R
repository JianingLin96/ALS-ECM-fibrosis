# =============================================================================
# R/figures.R -- shared figure helpers
#
# Exists because of AUDIT.md R3: bare ggsave() can fail silently on a Windows
# file lock (the target .tiff open in an image viewer) while the surrounding
# chunk carries on. That left stale figures on disk next to freshly written
# CSVs at least three times in this project, and cost several debugging rounds
# each time. Every figure in the project should go through save_fig().
# =============================================================================

# -----------------------------------------------------------------------------
# save_fig() -- write a figure and PROVE it was written
#
# On success prints the file's modification time, so the console is the
# evidence of what is on disk. On failure warns loudly and says the file is
# stale, instead of failing quietly.
# -----------------------------------------------------------------------------
save_fig <- function(p, fp, width, height, dpi = 300, quiet = FALSE) {
  dir.create(dirname(fp), recursive = TRUE, showWarnings = FALSE)
  ## (the old handler did `attr(ok, "msg") <<- ...` before `ok` existed, so a
  ## failed ggsave crashed the render instead of warning -- fixed 2026-09-28)
  err <- NULL
  ok <- tryCatch({
    ggplot2::ggsave(fp, p, width = width, height = height, dpi = dpi,
                    limitsize = FALSE)
    TRUE
  }, error = function(e) { err <<- conditionMessage(e); FALSE })

  if (ok) {
    if (!quiet)
      cat(sprintf("   saved %s  (%.0fx%.0f in, mtime %s)\n", basename(fp),
                  width, height,
                  format(file.info(fp)$mtime, "%Y-%m-%d %H:%M:%S")))
  } else {
    warning("FIGURE NOT SAVED (stale file left on disk): ", basename(fp),
            " -- ", err, call. = FALSE)
    cat(sprintf("   !! NOT SAVED: %s -- the file on disk is STALE (%s)\n", basename(fp), err))
  }
  invisible(ok)
}

# -----------------------------------------------------------------------------
# axis_report() -- read the y-axis order back out of a BUILT ggplot
#
# Ground truth for "which block is on top": asks the assembled plot what its
# discrete y scale is, rather than inferring it from the factor levels. The
# scale's limits run BOTTOM -> TOP, so element 1 is the bottom row.
# -----------------------------------------------------------------------------
axis_report <- function(p, d, tag, label_col = "Description", group_col = "direction") {
  lim <- tryCatch(ggplot2::layer_scales(p)$y$get_limits(), error = function(e) NULL)
  if (is.null(lim) || !length(lim)) {
    cat(sprintf("   %s: could not read y scale\n", tag)); return(invisible(NULL))
  }
  grp_of <- function(x) {
    i <- match(x, as.character(d[[label_col]]))
    if (is.na(i)) "?" else as.character(d[[group_col]][i])
  }
  cat(sprintf("   %s rendered y-axis: BOTTOM = '%s' (%s)  ->  TOP = '%s' (%s)\n",
              tag, lim[1], grp_of(lim[1]),
              lim[length(lim)], grp_of(lim[length(lim)])))
  invisible(lim)
}

# -----------------------------------------------------------------------------
# Shared palettes, so discovery and validation figures are directly comparable
# -----------------------------------------------------------------------------
PAL_DIRECTION <- c(Up = "#a50f15", Down = "#08519c", up = "#a50f15", down = "#08519c")
PAL_GROUP     <- c(ALS = "#a50f15", Control = "#4575b4", CTL = "#4575b4")
PAL_DIVISION  <- c("Core matrisome" = "#08519c", "Matrisome-associated" = "#a50f15")
PAL_REGION    <- c(cervical = "#1f78b4", lumbar = "#33a02c", Cervical = "#1f78b4", Lumbar = "#33a02c")
GRAD_UP       <- c(low = "#fcbba1", high = "#a50f15")
GRAD_DOWN     <- c(low = "#c6dbef", high = "#08519c")
