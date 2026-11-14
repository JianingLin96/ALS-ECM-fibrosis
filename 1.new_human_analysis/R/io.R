# =============================================================================
# R/io.R -- loading cohorts, caching, and the sample-accounting ledger.
#
# Two jobs beyond plumbing:
#
#  1. Sample alignment is ASSERTED, never assumed. The old pipeline did this
#     correctly in most places (AUDIT C2, a genuine strength) and it is
#     centralised here so it cannot be forgotten in a new stage.
#
#  2. AUDIT Q3: the old pipeline dropped samples at six separate points and
#     never reconciled them end to end. `ledger_*()` accumulates a CONSORT-style
#     record that each stage adds to and 1_de.Rmd prints.
# =============================================================================

# -----------------------------------------------------------------------------
# load_cohort() -- pre-filtered exports from 1.0_human_integration
#
# Those .Rdata files hold counts_cervical / clinical_cervical / counts_lumbar /
# clinical_lumbar. No filtering is repeated here; 1.0 is the single source of
# truth for which samples exist.
# -----------------------------------------------------------------------------
load_cohort <- function(cohort_id, region = NULL) {
  cfg <- cohort_cfg(cohort_id)
  if (!file.exists(cfg$rdata))
    stop("Cohort export not found: ", cfg$rdata,
         "\nRun 1.0_human_integration/0.1_GSE153960_272626integration.Rmd first.")
  e <- new.env(parent = emptyenv())
  load(cfg$rdata, envir = e)
  need <- c("counts_cervical", "clinical_cervical", "counts_lumbar", "clinical_lumbar")
  miss <- setdiff(need, ls(e))
  if (length(miss))
    stop("'", basename(cfg$rdata), "' is missing: ", paste(miss, collapse = ", "))

  mk <- function(cnt, cl) {
    cl  <- as.data.frame(cl, stringsAsFactors = FALSE)
    cnt <- as.matrix(cnt)
    ## align, then assert -- the alignment is the assertion's whole point
    cl  <- cl[match(colnames(cnt), cl$Sample), , drop = FALSE]
    stopifnot(identical(colnames(cnt), cl$Sample))
    if (!all(cnt == floor(cnt), na.rm = TRUE))          # AUDIT M3
      stop("Non-integer counts in ", cohort_id,
           " -- storage.mode(<-'integer') would truncate silently.")
    storage.mode(cnt) <- "integer"
    rownames(cl) <- cl$Sample
    list(counts = cnt, clinical = cl)
  }

  out <- list(Cervical = mk(e$counts_cervical, e$clinical_cervical),
              Lumbar   = mk(e$counts_lumbar,   e$clinical_lumbar))

  ## donor-exclusion sensitivity (config EXCLUDE_SUBJECTS; results go to their own RESULT_TAG)
  excl <- get0("EXCLUDE_SUBJECTS", ifnotfound = character(0))
  if (length(excl)) for (rg in names(out)) {
    drop <- out[[rg]]$clinical$Subject %in% excl
    if (any(drop)) {
      cat(sprintf("EXCLUDE_SUBJECTS: %s %s drops %d sample(s): %s\n", cohort_id, rg, sum(drop),
                  paste(out[[rg]]$clinical$Sample[drop], collapse = ", ")))
      out[[rg]] <- list(counts = out[[rg]]$counts[, !drop, drop = FALSE],
                        clinical = out[[rg]]$clinical[!drop, , drop = FALSE])
    }
  }

  ## Optional molecular-subtype annotation (lookup by Subject, never a filter).
  ## Every cohort gets the column so downstream code is identical; it is NA
  ## where no subtype table is declared in config.
  sub_map <- NULL
  if (!is.null(cfg$subtype_csv)) {
    ext <- utils::read.csv(cfg$subtype_csv, header = FALSE, stringsAsFactors = FALSE,
                           fileEncoding = "UTF-8-BOM")
    colnames(ext) <- ext[2, ]; ext <- ext[-(1:2), ]    # row 1 is a title line
    sub_map <- stats::setNames(ext$PatientSubtype, ext[[1]])
  }
  for (rg in names(out)) {
    cl <- out[[rg]]$clinical
    cl$PatientSubtype <- if (is.null(sub_map)) NA_character_ else unname(sub_map[cl$Subject])
    out[[rg]]$clinical <- cl
  }
  if (!is.null(region)) {
    region <- match.arg(region, names(out))
    return(out[[region]])
  }
  out
}

# -----------------------------------------------------------------------------
# Stage hand-offs. Each stage writes <stage>_stage.rds into its own output
# directory; later stages read it through here, so a missing upstream stage is
# an immediate, explicit error instead of a stale hand-copied file.
# -----------------------------------------------------------------------------
load_stage <- function(cohort, stage) {
  fp <- file.path(out_dir(cohort, stage, create = FALSE), paste0(stage, "_stage.rds"))
  if (!file.exists(fp))
    stop("Upstream stage output missing: ", fp,
         "\nRender stage '", stage, "' for ", cohort, " first (render_all.R).")
  readRDS(fp)
}

## The ANALYSIS signature: always the discovery cohort's concordant matrisome
## set (config SIGNATURE_FROM), whichever cohort is being analysed.
load_signature <- function() {
  s <- load_stage(SIGNATURE_FROM, "de")$signature
  stopifnot(all(c("Gene", "Direction", "Matrisome_Division") %in% names(s)))
  s
}

# -----------------------------------------------------------------------------
# design_report() -- the cross-tabs that make confounding visible
#
# AUDIT S3: the old pipeline printed region x disease and GSE_series x disease
# but never platform x disease, which is the table showing that one platform
# stratum contains only controls.
# -----------------------------------------------------------------------------
design_report <- function(clinical, cohort_id, region) {
  cat(sprintf("\n==== %s / %s : n = %d ====\n", cohort_id, region, nrow(clinical)))
  cat("\nGroup:\n");  print(table(clinical$Group, useNA = "ifany"))
  for (v in c("platform", "GSE_series", "Sex")) {
    if (!v %in% names(clinical)) next
    tb <- table(clinical[[v]], clinical$Group, useNA = "ifany")
    cat(sprintf("\n%s x Group:\n", v)); print(tb)
    ## flag strata informative for only one group
    if (ncol(tb) > 1) {
      bad <- rownames(tb)[rowSums(tb > 0) < ncol(tb)]
      if (length(bad))
        cat(sprintf("  NOTE: level(s) %s contain only one group - partially confounded with disease.\n",
                    paste(bad, collapse = ", ")))
    }
  }
  ## confounder balance, whether or not they are in the model (AUDIT S1)
  for (v in c("age_at_death", "RIN", "PMI")) {
    if (!v %in% names(clinical)) next
    a <- clinical[[v]][clinical$Group == "ALS"]
    b <- clinical[[v]][clinical$Group != "ALS"]
    a <- a[is.finite(a)]; b <- b[is.finite(b)]
    if (length(a) < 3 || length(b) < 3) next
    p <- suppressWarnings(wilcox.test(a, b)$p.value)
    cat(sprintf("\n%-13s ALS %6.2f (n=%d)  Control %6.2f (n=%d)  wilcox p = %.3f%s",
                v, mean(a), length(a), mean(b), length(b), p,
                if (p < 0.05) "  <- IMBALANCED\n" else "\n"))
  }
  invisible(NULL)
}

# -----------------------------------------------------------------------------
# Sample-accounting ledger (AUDIT Q3)
# -----------------------------------------------------------------------------
.ledger <- new.env(parent = emptyenv())
ledger_reset <- function() assign("rows", list(), envir = .ledger)
ledger_add   <- function(cohort, region, step, n_in, n_out, reason = "") {
  r <- get0("rows", envir = .ledger, ifnotfound = list())
  r[[length(r) + 1]] <- data.frame(cohort = cohort, region = region, step = step,
                                   n_in = n_in, n_out = n_out,
                                   n_removed = n_in - n_out, reason = reason,
                                   row.names = NULL, stringsAsFactors = FALSE)
  assign("rows", r, envir = .ledger); invisible(NULL)
}
ledger_table <- function() {
  r <- get0("rows", envir = .ledger, ifnotfound = list())
  if (!length(r)) return(NULL)
  do.call(rbind, r)
}

# -----------------------------------------------------------------------------
# Caching. `key` must encode every input that changes the result, so a changed
# setting forces a re-run instead of silently reusing a stale object.
# -----------------------------------------------------------------------------
##
## Usage -- the "skip if the result already exists" line for every slow step:
##   res <- cached(file.path(OUT, "x.Rdata"), key = list(<inputs + settings>), expr = <slow code>)
## - file exists AND its stored key matches -> loaded, the slow code is NOT run
## - file missing, or inputs/settings changed -> recomputed and saved
## - FORCE_RERUN = TRUE in config (or delete the .Rdata) -> always recomputed
## The decision is printed into the knitted HTML, so a report always says whether a
## result was computed in that run or loaded from disk (and when it was made).
cached <- function(path, key, expr, verbose = TRUE) {
  force_rerun <- isTRUE(get0("FORCE_RERUN", envir = globalenv(), ifnotfound = FALSE)) ||
                 isTRUE(get0("FORCE_RERUN", ifnotfound = FALSE))
  if (file.exists(path) && !force_rerun) {
    e <- new.env(parent = emptyenv()); load(path, envir = e)
    if (identical(e$.key, key)) {
      if (verbose) cat(sprintf("[cache] LOADED %s (computed %s) -- step skipped\n", basename(path),
                               format(file.info(path)$mtime, "%Y-%m-%d %H:%M")))
      return(e$.value)
    }
    if (verbose) cat(sprintf("[cache] STALE %s (inputs or settings changed) -- recomputing\n", basename(path)))
  } else if (verbose) {
    cat(sprintf("[cache] %s %s -- computing\n", if (force_rerun) "FORCE_RERUN," else "no", basename(path)))
  }
  .value <- force(expr)
  .key   <- key
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  save(.value, .key, file = path)
  if (verbose) cat(sprintf("[cache] SAVED %s\n", basename(path)))
  .value
}

# -----------------------------------------------------------------------------
# Stage inputs. Every template starts with check_inputs(), which prints a table of
# the files the stage reads and stops with an explicit message naming the stage to
# run if one is missing -- so any stage can be started without re-running the
# whole pipeline, as long as its inputs exist.
# -----------------------------------------------------------------------------
stage_file <- function(cohort, stage) {
  file.path(out_dir(cohort, stage, create = FALSE), paste0(stage, "_stage.rds"))
}
STAGE_OF <- c(de = "1_de.Rmd", enrichment = "2_enrichment.Rmd", signature = "3_signature.Rmd",
              prognostic = "4.1_prognostic.Rmd", tf = "5_tf.Rmd")

check_inputs <- function(paths, optional = character(0)) {
  df <- data.frame(input = names(paths), file = unname(paths),
                   status = ifelse(file.exists(paths), "found",
                                   ifelse(names(paths) %in% optional, "absent (optional)", "MISSING")),
                   modified = ifelse(file.exists(paths),
                                     format(file.info(paths)$mtime, "%Y-%m-%d %H:%M"), ""),
                   stringsAsFactors = FALSE)
  print(df, row.names = FALSE)
  miss <- df$status == "MISSING"
  if (any(miss)) {
    hint <- vapply(df$file[miss], function(f) {
      st <- sub("_stage\\.rds$", "", basename(f))
      if (st %in% names(STAGE_OF)) sprintf("render %s for %s", STAGE_OF[[st]],
                                            basename(dirname(dirname(dirname(f)))))
      else "see 1.0_human_integration / README"
    }, character(1))
    stop("Missing input(s):\n", paste(sprintf("  %s -> %s", df$file[miss], hint), collapse = "\n"),
         call. = FALSE)
  }
  invisible(df)
}

# -----------------------------------------------------------------------------
# write_csv_safe() -- a locked file (open in Excel) must not abort a render
# -----------------------------------------------------------------------------
write_csv_safe <- function(x, path, quiet = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({ write.csv(x, path, row.names = FALSE); TRUE },
                 error = function(e) FALSE)
  if (!ok)
    warning("Could not write ", basename(path),
            " - is it open in another program? Continuing.", call. = FALSE)
  else if (!quiet) cat(sprintf("   wrote %s (%d rows)\n", basename(path), nrow(x)))
  invisible(ok)
}
