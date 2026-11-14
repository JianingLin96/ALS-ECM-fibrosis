## R/packages.R
## Centralized package loader.
## - Suppresses startup chatter so reports stay readable.
## - Removes duplicates from your old notebooks (tidyverse was loaded 3x; lookup
##   was loaded but never used).
## - Lets you optionally skip organism-specific annotation packages when not needed.

load_packages <- function(organism = c("mouse", "human", "both"),
                          run_tf_activity = FALSE,
                          run_wgcna       = FALSE) {

  organism <- match.arg(organism)

  core_pkgs <- c(
    "sva",          # ComBat
    "GEOquery",     # getGEO
    "FactoMineR", "factoextra",
    "tidyverse",    # loads dplyr, ggplot2, stringr, tidyr, readr...
    "pheatmap",
    "edgeR",
    "RColorBrewer",
    "readxl",
    "limma",
    "DESeq2",
    "apeglm",       # lfcShrink type="apeglm"
    "data.table",   # fread
    "umap",
    "clusterProfiler",
    "enrichplot",
    "ggpubr",
    "rstatix",
    "patchwork",
    "tibble"
  )

  ## Annotation databases — only load what you need
  if (organism %in% c("mouse", "both")) core_pkgs <- c(core_pkgs, "org.Mm.eg.db")
  if (organism %in% c("human", "both")) core_pkgs <- c(core_pkgs, "org.Hs.eg.db")

  ## Optional: only loaded for datasets that need them
  if (run_tf_activity) core_pkgs <- c(core_pkgs, "decoupleR", "OmnipathR")
  if (run_wgcna)       core_pkgs <- c(core_pkgs, "WGCNA")

  ## Suppress noisy startup messages
  suppressPackageStartupMessages({
    invisible(lapply(core_pkgs, library, character.only = TRUE))
  })

  ## Global options previously scattered across notebooks
  Sys.setenv("VROOM_CONNECTION_SIZE" = 131072 * 2)
  options(stringsAsFactors = FALSE)

  invisible(core_pkgs)
}
