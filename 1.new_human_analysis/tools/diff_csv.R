# =============================================================================
# tools/diff_csv.R -- old-vs-new verification of every stage output (see VERIFICATION.md).
#
# diff_csv(old, new, key) compares two tables row-by-key:
#   - rows only in old / only in new
#   - columns only in old / only in new
#   - for every shared numeric column, the max |old - new| over shared keys
#   - for every shared character column, the number of mismatching values
# Returns a one-row-per-column data.frame and prints a verdict line.
#
# Use from R:   source("tools/diff_csv.R"); diff_csv("old.csv", "new.csv", "symbol")
# Or batch:     Rscript tools/diff_csv.R pairs.csv   (columns: old,new,key[,label])
# =============================================================================

diff_csv <- function(old, new, key, label = basename(new), tol = 0,
                     rename_new = NULL, cols = NULL, verbose = TRUE) {
  rd <- function(x) if (is.data.frame(x)) x else
    utils::read.csv(x, stringsAsFactors = FALSE, check.names = FALSE)
  a <- rd(old); b <- rd(new)
  if (!is.null(rename_new))
    for (k in names(rename_new)) names(b)[names(b) == k] <- rename_new[[k]]
  kk <- function(d) do.call(paste, c(d[key], sep = "|"))
  if (!all(key %in% names(a)) || !all(key %in% names(b)))
    stop(label, ": key column(s) missing: ", paste(key, collapse = ","))
  ka <- kk(a); kb <- kk(b)
  if (anyDuplicated(ka) || anyDuplicated(kb))
    warning(label, ": duplicated keys (old ", sum(duplicated(ka)),
            ", new ", sum(duplicated(kb)), ")", call. = FALSE)
  shared <- intersect(ka, kb)
  ia <- match(shared, ka); ib <- match(shared, kb)
  common_cols <- setdiff(intersect(names(a), names(b)), key)
  if (!is.null(cols)) common_cols <- intersect(common_cols, cols)

  res <- do.call(rbind, lapply(common_cols, function(cn) {
    x <- a[[cn]][ia]; y <- b[[cn]][ib]
    if (is.numeric(x) && is.numeric(y)) {
      both_na <- is.na(x) & is.na(y)
      na_mis  <- xor(is.na(x), is.na(y))
      d <- abs(x - y); d[both_na] <- 0
      data.frame(column = cn, type = "num",
                 max_abs_diff = if (all(is.na(d))) NA else max(d, na.rm = TRUE),
                 n_diff = sum(d > tol, na.rm = TRUE) + sum(na_mis),
                 na_mismatch = sum(na_mis), stringsAsFactors = FALSE)
    } else {
      x <- as.character(x); y <- as.character(y)
      x[is.na(x)] <- "<NA>"; y[is.na(y)] <- "<NA>"
      data.frame(column = cn, type = "chr", max_abs_diff = NA,
                 n_diff = sum(x != y), na_mismatch = NA, stringsAsFactors = FALSE)
    }
  }))
  only_old <- setdiff(ka, kb); only_new <- setdiff(kb, ka)
  clean <- !length(only_old) && !length(only_new) && all(res$n_diff == 0)
  if (verbose) {
    cat(sprintf("\n[%s] %s  rows old=%d new=%d shared=%d | only-old=%d only-new=%d\n",
                if (clean) "IDENTICAL" else "DIFF", label, nrow(a), nrow(b),
                length(shared), length(only_old), length(only_new)))
    if (length(only_old)) cat("   only in old:", head(only_old, 10), if (length(only_old) > 10) "...", "\n")
    if (length(only_new)) cat("   only in new:", head(only_new, 10), if (length(only_new) > 10) "...", "\n")
    co <- setdiff(names(a), names(b)); cn <- setdiff(names(b), names(a))
    if (length(co)) cat("   cols only in old:", co, "\n")
    if (length(cn)) cat("   cols only in new:", cn, "\n")
    bad <- res[res$n_diff > 0, , drop = FALSE]
    if (nrow(bad)) print(bad, row.names = FALSE)
  }
  attr(res, "clean") <- clean
  attr(res, "only_old") <- only_old; attr(res, "only_new") <- only_new
  invisible(res)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a)) {
    p <- utils::read.csv(a[1], stringsAsFactors = FALSE)
    for (i in seq_len(nrow(p)))
      diff_csv(p$old[i], p$new[i], strsplit(p$key[i], ";")[[1]],
               label = if ("label" %in% names(p)) p$label[i] else basename(p$new[i]))
  }
}
