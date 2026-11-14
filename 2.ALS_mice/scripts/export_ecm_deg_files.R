## scripts/export_ecm_deg_files.R
## Generates *_allECMgenes_MATRIXterm.csv for each dataset from the existing
## *_DE_results.Rdata checkpoints — no need to re-render anything.
##
## Run from the geo-rnaseq-analysis project root:
##   source("scripts/export_ecm_deg_files.R")
##
## Output: one file per dataset in results/<GSE>/<GSE>_allECMgenes_MATRIXterm.csv

## ─────────────────────────────────────────────────────────────────────────────
## Configuration: which dataset is which
## ─────────────────────────────────────────────────────────────────────────────
datasets <- list(
  GSE18597  = list(
    organism      = "mouse",
    matrisome     = "reference/Mm_Matrisome_Masterlist.csv",
    deg_obj       = "nrDEG",           # limma DE table is called nrDEG
    suffix        = "_D126"            # to match your integrated notebook's expected name
  ),
  GSE112629 = list(
    organism      = "mouse",
    matrisome     = "reference/Mm_Matrisome_Masterlist.csv",
    deg_obj       = "DEG_DEseq2",
    suffix        = ""
  ),
  GSE135539 = list(
    organism      = "mouse",
    matrisome     = "reference/Mm_Matrisome_Masterlist.csv",
    deg_obj       = "DEG_DEseq2",
    suffix        = ""
  ),
  GSE289729 = list(
    organism      = "mouse",
    matrisome     = "reference/Mm_Matrisome_Masterlist.csv",
    deg_obj       = "DEG_DEseq2",
    suffix        = ""
  )
  ## (GSE272626 removed: the human cohorts are analysed in 1.new_human_analysis,
  ##  and there are no GSE272626 results in this folder.)
)

## ─────────────────────────────────────────────────────────────────────────────
## Process each dataset
## ─────────────────────────────────────────────────────────────────────────────
for (gse_id in names(datasets)) {
  cfg <- datasets[[gse_id]]
  message(sprintf("\n=== %s ===", gse_id))

  ## 1. Load DE results
  rdata_path <- file.path("results", gse_id, sprintf("%s_DE_results.Rdata", gse_id))
  if (!file.exists(rdata_path)) {
    message(sprintf("  Skipping — checkpoint not found: %s", rdata_path))
    next
  }
  env <- new.env()                          # isolated load to avoid clashes
  load(rdata_path, envir = env)
  ## The current template saves the unified table as `DEG`; older checkpoints used
  ## DEG_DEseq2 / nrDEG. Looking only for the old names made this script skip
  ## every dataset once the template changed.
  obj <- intersect(c("DEG", cfg$deg_obj), ls(env))[1]
  if (is.na(obj)) {
    message(sprintf("  Skipping — neither 'DEG' nor '%s' in %s", cfg$deg_obj, rdata_path))
    next
  }
  deg <- get(obj, envir = env)
  message(sprintf("  Loaded DE table: %d genes", nrow(deg)))

  ## 2. Load Matrisome reference
  if (!file.exists(cfg$matrisome)) {
    message(sprintf("  Skipping — Matrisome file not found: %s", cfg$matrisome))
    next
  }
  mat <- read.csv(cfg$matrisome, header = TRUE, sep = ",", stringsAsFactors = FALSE)
  if (!"Gene.Symbol" %in% colnames(mat)) {
    message("  Skipping — Matrisome file has no 'Gene.Symbol' column")
    next
  }
  matrisome_genes <- unique(mat$Gene.Symbol)
  message(sprintf("  Matrisome reference: %d genes (%s)", length(matrisome_genes), cfg$organism))

  ## 3. Subset DE table to Matrisome genes
  ## Symbols are case-sensitive in both DE table and Matrisome file —
  ## both are mouse Title-case for the four mouse datasets, both UPPERCASE
  ## for GSE272626, so direct intersect works.
  ecm_deg <- deg[rownames(deg) %in% matrisome_genes, , drop = FALSE]
  message(sprintf("  ECM DEGs found: %d / %d", nrow(ecm_deg), length(matrisome_genes)))

  ## 4. Save with the filename the integrated notebook expects
  out_name <- sprintf("%s%s_allECMgenes_MATRIXterm.csv", gse_id, cfg$suffix)
  out_path <- file.path("results", gse_id, out_name)
  write.csv(ecm_deg, out_path, row.names = TRUE)
  message(sprintf("  Wrote: %s", out_path))
}

message("\n=== Done ===")
message("Next step: copy these CSVs into integrated_analysis/input/ECM_DEG/")
message("  cp results/GSE*/G*_allECMgenes_MATRIXterm.csv ../integrated_analysis/input/ECM_DEG/")
