# =============================================================================
# render_all.R -- the dependency-ordered driver for the human arm.
#
# AUDIT R2: outputs used to move between stages by hand-copying files, with no
# enforced order and no integrity check, so a stale copy could silently produce
# wrong results. This script is the fix: run it and the whole arm regenerates in
# the right order, into per-cohort directories, with an md5 manifest at the end.
#
# Usage, from the 1.new_human_analysis directory:
#   Rscript render_all.R              # everything
#   Rscript render_all.R 1 2          # only stages 1 and 2
#   Rscript render_all.R 4            # 4.1 (both cohorts) then 4.2
#   Rscript render_all.R 4.2          # only the cross-cohort ML
#   Rscript render_all.R --cohort GSE153960
#
# one stage, one cohort:
# rmarkdown::render("3_signature.Rmd", params = list(cohort = "GSE272626"))
#
# everything, in the right order, both cohorts:
# source("render_all.R")
#
# Each stage x cohort renders to its own HTML, so a failure in one cohort does
# not hide the other's output.
# =============================================================================

suppressPackageStartupMessages({ library(rmarkdown); library(tools) })
source("R/config.R")

args      <- commandArgs(trailingOnly = TRUE)
sel_cohort <- if ("--cohort" %in% args) args[which(args == "--cohort") + 1] else names(COHORTS)
sel_stage  <- args[!grepl("^--", args) & !args %in% names(COHORTS) & !args %in% sel_cohort]

# -----------------------------------------------------------------------------
# Stage table, run top to bottom. `per_cohort = FALSE` means the stage runs ONCE,
# after every cohort has finished the stages above it. 4.2 (cross-cohort ML)
# reads both cohorts' 4.1 outputs, so it sits directly after 4.1 (renamed from
# 4_prognostic / 7_crosscohort_ml on 2026-10-03).
# -----------------------------------------------------------------------------
STAGES <- data.frame(
  n         = c("1", "2", "3", "4.1", "4.2", "5", "6"),
  file      = c("1_de.Rmd", "2_enrichment.Rmd", "3_signature.Rmd",
                "4.1_prognostic.Rmd", "4.2_crosscohort_ml.Rmd", "5_tf.Rmd", "6_concordance.Rmd"),
  per_cohort = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE)

## "4" selects 4.1 and 4.2; "4.2" selects only that one
if (length(sel_stage)) STAGES <- STAGES[STAGES$n %in% sel_stage | sub("\\..*$", "", STAGES$n) %in% sel_stage, ]

dir.create("logs", showWarnings = FALSE)
started <- Sys.time(); failures <- character(0)

render_one <- function(rmd, cohort = NULL) {
  tag <- if (is.null(cohort)) tools::file_path_sans_ext(rmd)
         else paste0(tools::file_path_sans_ext(rmd), "__", cohort)
  cat(sprintf("\n=== %s ===\n", tag))
  if (!file.exists(rmd)) {
    cat("  SKIPPED - not yet ported to this folder.\n")
    return("skipped")
  }
  ok <- tryCatch({
    rmarkdown::render(
      rmd,
      params      = if (is.null(cohort)) NULL else list(cohort = cohort),
      output_file = paste0(tag, ".html"),
      output_dir  = "logs",
      envir       = new.env(parent = globalenv()),   # no leakage between runs
      quiet       = FALSE)
    TRUE
  }, error = function(e) { cat("  FAILED: ", conditionMessage(e), "\n"); FALSE })
  if (!ok) failures <<- c(failures, tag)
  if (ok) "ok" else "failed"
}

status <- list()
for (i in seq_len(nrow(STAGES))) {
  s <- STAGES[i, ]
  if (s$per_cohort) {
    for (ch in sel_cohort) status[[paste0(s$file, "|", ch)]] <- render_one(s$file, ch)
  } else {
    ## cross-cohort stages need every cohort's per-cohort stages to have run
    if (length(sel_cohort) < length(COHORTS)) {
      cat(sprintf("\n=== %s ===\n  SKIPPED - needs all cohorts (--cohort was restricted).\n", s$file))
      next
    }
    status[[s$file]] <- render_one(s$file)
  }
}

# -----------------------------------------------------------------------------
# md5 manifest: the integrity check that replaces trusting a hand-copied file.
# Diff it between runs to see exactly which outputs changed.
# -----------------------------------------------------------------------------
files <- list.files(DIR_RESULTS, pattern = "\\.(csv|rds|Rdata)$",
                    recursive = TRUE, full.names = TRUE)
if (length(files)) {
  man <- data.frame(file = files,
                    md5  = unname(tools::md5sum(files)),
                    size = file.info(files)$size,
                    mtime = format(file.info(files)$mtime, "%Y-%m-%d %H:%M:%S"),
                    row.names = NULL, stringsAsFactors = FALSE)
  write.csv(man, file.path(DIR_RESULTS, "manifest.csv"), row.names = FALSE)
  cat(sprintf("\nManifest: %d output files -> %s\n", nrow(man),
              file.path(DIR_RESULTS, "manifest.csv")))
}

cat("\n================ summary ================\n")
for (k in names(status)) cat(sprintf("  %-40s %s\n", k, status[[k]]))
cat(sprintf("\nelapsed: %.1f min\n", as.numeric(difftime(Sys.time(), started, units = "mins"))))
if (length(failures)) {
  cat("FAILED:", paste(failures, collapse = ", "), "\n")
  quit(status = 1)
}
