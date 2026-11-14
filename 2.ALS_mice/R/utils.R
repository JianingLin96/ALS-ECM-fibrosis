## R/utils.R
## Small helpers used across the pipeline.

## ---------------------------------------------------------------------------
## Null-default operator (defined in base R 4.4+; provide for older R)
## ---------------------------------------------------------------------------
if (!exists("%||%", envir = baseenv())) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

## ---------------------------------------------------------------------------
## Organism mapping
## ---------------------------------------------------------------------------
## Avoids hard-coding "mmu"/"hsa" and "org.Mm.eg.db"/"org.Hs.eg.db" in every
## downstream chunk.
get_org_info <- function(organism = c("mouse", "human")) {
  organism <- match.arg(organism)
  if (organism == "mouse") {
    list(kegg = "mmu", orgdb = "org.Mm.eg.db",
         matrisome_default = "reference/Mm_Matrisome_Masterlist.csv")
  } else {
    list(kegg = "hsa", orgdb = "org.Hs.eg.db",
         matrisome_default = "reference/Hs_Matrisome_Masterlist_Naba_et_al_2012.csv")
  }
}

## ---------------------------------------------------------------------------
## Per-dataset output directories
## ---------------------------------------------------------------------------
make_output_dirs <- function(gse_id, base_dir = "results") {
  out_dir   <- file.path(base_dir, gse_id)
  plots_dir <- file.path(out_dir, "plots")
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  list(out = out_dir, plots = plots_dir)
}

## ---------------------------------------------------------------------------
## Gene-ID conversion (handles symbol / Ensembl / Entrez inputs)
## ---------------------------------------------------------------------------
## Returns a data.frame with ORIGINAL, SYMBOL, ENTREZID columns.
## Drops rows that fail to map and de-duplicates by symbol.
##
## - Detects Ensembl by the "ENSMUSG" / "ENSG" prefix
## - Detects Entrez by all-numeric
## - Otherwise treats as SYMBOL
detect_id_type <- function(ids) {
  ids <- as.character(ids)
  sample_ids <- head(ids[!is.na(ids) & ids != ""], 50)
  if (length(sample_ids) == 0) return("SYMBOL")

  if (mean(grepl("^ENS[A-Z]*G\\d+", sample_ids)) > 0.5) return("ENSEMBL")
  if (mean(grepl("^\\d+$",          sample_ids)) > 0.5) return("ENTREZID")
  "SYMBOL"
}

convert_gene_ids <- function(ids,
                             orgdb = "org.Mm.eg.db",
                             from  = NULL,
                             to    = c("SYMBOL", "ENTREZID")) {
  library(clusterProfiler)
  library(orgdb, character.only = TRUE)

  if (is.null(from)) from <- detect_id_type(ids)

  ## If input is already the type we want, short-circuit one of the conversions
  ## but still need both SYMBOL + ENTREZID for downstream tools
  to <- setdiff(unique(c(from, to)), from)

  conv <- suppressWarnings(
    bitr(ids, fromType = from, toType = to,
         OrgDb = get(orgdb), drop = TRUE)
  )

  ## Ensure SYMBOL and ENTREZID columns exist even when from == one of them
  if (!"SYMBOL"   %in% colnames(conv)) conv$SYMBOL   <- conv[[from]]
  if (!"ENTREZID" %in% colnames(conv)) conv$ENTREZID <- conv[[from]]

  conv <- conv[!duplicated(conv$SYMBOL) & !duplicated(conv$ENTREZID), ]
  conv
}

## ---------------------------------------------------------------------------
## Logger — prefix messages with [GSEXXX] for legibility in long renders
## ---------------------------------------------------------------------------
log_step <- function(msg, gse_id = NULL) {
  prefix <- if (!is.null(gse_id)) sprintf("[%s] ", gse_id) else ""
  message(prefix, msg)
}

## ---------------------------------------------------------------------------
## Human -> mouse gene-symbol orthology (review point 6)
## ---------------------------------------------------------------------------
## Uses a real ortholog table (babelgene, bundled offline) instead of naive
## capitalisation, so non-1:1 orthologs and renamed genes map correctly. Returns
## a vector ALIGNED to the input (one best-supported mouse ortholog per human
## symbol); genes with no ortholog (or if babelgene is unavailable) fall back to
## Title-case so nothing is silently dropped.
human_to_mouse <- function(genes) {
  genes <- as.character(genes)
  naive <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
  if (!requireNamespace("babelgene", quietly = TRUE))
    try(install.packages("babelgene", repos = "https://cloud.r-project.org"), silent = TRUE)
  map <- NULL
  if (requireNamespace("babelgene", quietly = TRUE)) {
    q   <- unique(genes[!is.na(genes) & genes != ""])
    ort <- tryCatch(babelgene::orthologs(genes = q, species = "mouse", human = TRUE),
                    error = function(e) NULL)
    if (!is.null(ort) && nrow(ort) > 0) {
      ort <- ort[order(-ort$support_n), ]                 # keep best-supported ortholog
      ort <- ort[!duplicated(ort$human_symbol), ]
      map <- stats::setNames(ort$symbol, ort$human_symbol)
    }
  }
  out <- if (!is.null(map)) unname(map[genes]) else rep(NA_character_, length(genes))
  na  <- is.na(out); if (any(na)) out[na] <- naive(genes[na])   # fallback
  if (is.null(map)) message("babelgene unavailable — Title-case human->mouse fallback (review point 6).")
  ## Title-case symbols are NOT ortholog-supported: report them (attribute + message)
  ## so they are not described as confirmed orthologs (review, 2026-11-03)
  fb <- unique(genes[na & !is.na(genes) & genes != ""])
  if (!is.null(map) && length(fb))
    message(sprintf("human_to_mouse: %d of %d genes have no babelgene ortholog - Title-case fallback (not ortholog-supported)%s",
                    length(fb), length(unique(genes)), if (length(fb) <= 20) paste0(": ", paste(fb, collapse = ", ")) else ""))
  attr(out, "fallback") <- fb
  out
}

## ---------------------------------------------------------------------------
## Mouse -> human gene-symbol orthology (the reverse of human_to_mouse)
## ---------------------------------------------------------------------------
## Used wherever mouse DE results are placed on the same axis as human ones.
## Matching on toupper(symbol) -- what the cross-species sections did before --
## misses genes with renamed orthologs and pairs some genes with the WRONG
## ortholog (e.g. mouse Cxcl2 is NOT the ortholog of human CXCL2; human CXCL2's
## ortholog is mouse Cxcl1). Here each mouse symbol gets its best-supported
## human ortholog; unmapped symbols fall back to toupper() so nothing is dropped
## silently. Returns a vector aligned to the input.
mouse_to_human <- function(genes) {
  genes <- as.character(genes)
  out <- rep(NA_character_, length(genes))
  if (requireNamespace("babelgene", quietly = TRUE)) {
    q   <- unique(genes[!is.na(genes) & genes != ""])
    ort <- tryCatch(babelgene::orthologs(genes = q, species = "mouse", human = FALSE),
                    error = function(e) NULL)
    if (!is.null(ort) && nrow(ort)) {
      ort <- ort[order(-ort$support_n), ]                 # best-supported human ortholog
      ort <- ort[!duplicated(ort$symbol), ]
      out <- unname(stats::setNames(ort$human_symbol, ort$symbol)[genes])
    }
  } else message("babelgene unavailable -- toupper() mouse->human fallback.")
  na <- is.na(out); out[na] <- toupper(genes[na])
  out
}
