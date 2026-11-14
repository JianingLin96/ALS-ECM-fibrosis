# =============================================================================
# R/packages.R -- one place for library() calls and a version report.
#
# AUDIT R4/R5: sessionInfo() records what was used but does not let anyone
# reinstall it, and annotation versions were never stated in Methods. The
# report below prints the versions that actually matter for reproducibility
# (DESeq2, clusterProfiler, org.Hs.eg.db, GO.db) so they land in every knitted
# HTML rather than having to be dug out of sessionInfo.
#
# KEGG is a live web API: enrichKEGG results depend on the date you knit. The
# report prints the run date for that reason -- record it in Methods.
# =============================================================================

suppressPackageStartupMessages({
  ## core
  library(DESeq2); library(dplyr); library(ggplot2); library(tidyr)
  library(tibble); library(stringr)
  ## annotation / enrichment
  library(org.Hs.eg.db); library(clusterProfiler); library(AnnotationDbi)
  ## survival
  library(survival)
  ## ggpubr must be ATTACHED, not just namespaced: with ggplot2 >= 4,
  ## stat_compare_means() evaluates after_stat(create_p_label(...)) on the
  ## search path and fails with "Problem while mapping stat to aesthetics".
  library(ggpubr)
})

## Optional; absence is reported, not fatal. Stages that need one guard on have[].
.optional <- c("survminer", "timeROC", "glmnet", "randomForestSRC", "CoxBoost",
               "plsRcox", "superpc", "singscore", "GSVA", "GSEABase",
               "ggnewscale", "patchwork", "pROC", "ggVennDiagram", "enrichplot",
               "DOSE", "GOSemSim", "apeglm", "babelgene")
have <- vapply(.optional, requireNamespace, logical(1), quietly = TRUE)

pkg_report <- function() {
  core <- c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "GO.db", "survival",
            "dplyr", "ggplot2")
  cat("---- package versions ----\n")
  for (p in core) {
    v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "NOT INSTALLED")
    cat(sprintf("  %-18s %s\n", p, v))
  }
  if (any(!have))
    cat("  optional MISSING  :", paste(names(have)[!have], collapse = ", "), "\n")
  cat(sprintf("  R                  %s\n", getRversion()))
  cat(sprintf("  run date           %s   <- KEGG is a live API; record this in Methods\n",
              format(Sys.Date())))
}
