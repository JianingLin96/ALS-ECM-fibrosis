## render_all.R
## ONE notebook, two modes (1.analysis_template_combined.Rmd):
##   1. per dataset  - one render per YAML in configs/ (DESeq2 for RNA-seq, limma +
##                     time-course / TF for GSE18597); each ends by saving
##                     results/<GSE>/<GSE>_results_bundle.rds
##   2. integrated   - one render with params = list(integrated = TRUE): the ECM family
##                     dotplots, human+mouse comparison and GO/matrisome GSEA dotplot,
##                     built from the four bundles -> results_integrated/
##
## Per-dataset skip: a dataset is skipped when BOTH its report HTML and its bundle exist.
## Slow steps inside a render are cached anyway (checkpoints in results/<GSE>/).
## Set FORCE <- TRUE (or env RENDER_FORCE=1) to re-render every dataset.
##
## Usage (from 2.ALS_mice/):  source("render_all.R")

library(rmarkdown)
library(yaml)

TEMPLATE <- "1.analysis_template_combined.Rmd"
FORCE    <- identical(Sys.getenv("RENDER_FORCE"), "1")   # or set FORCE <- TRUE here

configs <- list.files("configs", pattern = "\\.yml$", full.names = TRUE)
ds_ids  <- vapply(configs, function(p) yaml::read_yaml(p)$gse_id, character(1))
bundle_of <- function(g) file.path("results", g, sprintf("%s_results_bundle.rds", g))

## Every report renders in a FRESH R process (callr), not in the calling session.
## Rendering inside an interactive session (source() from RStudio) let the session's
## objects, attached packages and clusterProfiler's per-session KEGG cache leak into
## the knit: on 2026-09-30 all four datasets failed in gseKEGG with "missing values in
## row names" from RStudio while the identical render succeeded in a clean process.
render_clean <- function(input, ...) {
  args <- list(input = normalizePath(input), ...)
  wd   <- getwd()
  pandoc <- Sys.getenv("RSTUDIO_PANDOC")   # RStudio's pandoc, handed to the child process
  callr::r(function(args, wd, pandoc) {
             setwd(wd)
             if (nzchar(pandoc)) Sys.setenv(RSTUDIO_PANDOC = pandoc)
             do.call(rmarkdown::render, c(args, list(envir = new.env())))
           },
           args = list(args = args, wd = wd, pandoc = pandoc), show = TRUE, spinner = FALSE)
}

## ---- 1. per-dataset renders ---------------------------------------------------
for (i in seq_along(configs)) {
  cfg_path <- configs[i]; gse <- ds_ids[i]
  out_dir  <- file.path("results", gse)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_html <- file.path(out_dir, sprintf("%s_report.html", gse))

  if (!FORCE && file.exists(out_html) && file.exists(bundle_of(gse))) {
    message(sprintf("\n========== Skipping %s (report + bundle exist) ==========", gse))
    next
  }
  message(sprintf("\n========== Rendering %s ==========\n", gse))
  tryCatch(
    render_clean(TEMPLATE,
                      params      = list(config = cfg_path, integrated = FALSE),
                      output_file = normalizePath(out_html, mustWork = FALSE),
                      quiet = FALSE),
    error = function(e) message(sprintf("FAILED for %s: %s", gse, conditionMessage(e))))
}
message("\n========== All datasets done ==========")

## ---- 2. integrated cross-dataset render ---------------------------------------
if (all(file.exists(vapply(ds_ids, bundle_of, "")))) {
  message("\n========== Rendering integrated ECM / GSEA section ==========\n")
  dir.create("results_integrated", showWarnings = FALSE)
  tryCatch(
    render_clean(TEMPLATE,
                      params      = list(integrated = TRUE, datasets = paste(ds_ids, collapse = ",")),
                      output_file = normalizePath(file.path("results_integrated", "ECM_family_integrated_report.html"),
                                                  mustWork = FALSE),
                      quiet = FALSE),
    error = function(e) message(sprintf("FAILED integrated section: %s", conditionMessage(e))))
} else {
  message("Skipping the integrated section - missing bundle(s): ",
          paste(ds_ids[!file.exists(vapply(ds_ids, bundle_of, ""))], collapse = ", "))
}
