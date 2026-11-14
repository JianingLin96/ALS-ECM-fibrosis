## R/gsea.R
## Pathway / gene-set analysis.

## ---------------------------------------------------------------------------
## prepare_gene_list
## ---------------------------------------------------------------------------
## Returns a list with:
##   geneList_symbol:  named (SYMBOL  -> log2FC) — for Matrisome GSEA
##   geneList_entrez:  named (ENTREZID -> log2FC) — for gseKEGG / gseGO
##   mapping:          full SYMBOL/ENTREZID conversion table
prepare_gene_list <- function(deg_df,
                              lfc_col = "log2FoldChange",
                              orgdb   = "org.Mm.eg.db",
                              id_type = NULL) {
  ids <- rownames(deg_df)
  if (is.null(id_type)) id_type <- detect_id_type(ids)
  log_step(sprintf("Detected gene-ID type: %s", id_type))

  if (id_type == "ENSEMBL") {
    ids <- sub("\\.\\d+$", "", ids)
    rownames(deg_df) <- ids
  }

  mapping <- convert_gene_ids(ids, orgdb = orgdb, from = id_type)

  if (id_type == "SYMBOL") {
    deg_df$SYMBOL <- rownames(deg_df)
    merged <- merge(deg_df, mapping, by = "SYMBOL", all.x = FALSE)
  } else if (id_type == "ENTREZID") {
    deg_df$ENTREZID <- rownames(deg_df)
    merged <- merge(deg_df, mapping, by = "ENTREZID", all.x = FALSE)
  } else {
    deg_df$ENSEMBL <- rownames(deg_df)
    merged <- merge(deg_df, mapping, by = "ENSEMBL", all.x = FALSE)
  }

  log_step(sprintf("Rows after merge: %d", nrow(merged)))

  if (nrow(merged) == 0) {
    stop("prepare_gene_list: merge produced 0 rows. ",
         "Check that rownames(deg_df) match id_type = ", id_type)
  }

  ## Build symbol-named list
  geneList_symbol <- setNames(merged[[lfc_col]], merged$SYMBOL)
  geneList_symbol <- geneList_symbol[
    !is.na(names(geneList_symbol)) & names(geneList_symbol) != "" &
    !is.na(geneList_symbol)
  ]
  geneList_symbol <- sort(geneList_symbol, decreasing = TRUE)
  geneList_symbol <- geneList_symbol[!duplicated(names(geneList_symbol))]

  ## Build entrez-named list
  geneList_entrez <- setNames(merged[[lfc_col]], merged$ENTREZID)
  geneList_entrez <- geneList_entrez[
    !is.na(names(geneList_entrez)) & names(geneList_entrez) != "" &
    !is.na(geneList_entrez)
  ]
  geneList_entrez <- sort(geneList_entrez, decreasing = TRUE)
  geneList_entrez <- geneList_entrez[!duplicated(names(geneList_entrez))]

  log_step(sprintf("Gene list built: %d symbols, %d entrez IDs",
                   length(geneList_symbol), length(geneList_entrez)))

  list(geneList_symbol = geneList_symbol,
       geneList_entrez = geneList_entrez,
       mapping         = mapping)
}

## ---------------------------------------------------------------------------
## KEGG + GO GSEA
## ---------------------------------------------------------------------------
run_kegg_go <- function(geneList_entrez,
                        organism     = c("mouse", "human"),
                        pvalueCutoff = 0.25,
                        go_ontology  = "ALL") {

  organism <- match.arg(organism)
  org      <- get_org_info(organism)

  log_step("Running gseKEGG()")
  kegg_entrez <- gseKEGG(geneList     = geneList_entrez,
                         organism     = org$kegg,
                         pvalueCutoff = pvalueCutoff)
  kegg_readable <- DOSE::setReadable(kegg_entrez,
                                     OrgDb   = org$orgdb,
                                     keyType = "ENTREZID")

  log_step("Running gseGO()")
  go_entrez <- gseGO(geneList     = geneList_entrez,
                     ont          = go_ontology,
                     OrgDb        = org$orgdb,
                     keyType      = "ENTREZID",
                     pvalueCutoff = pvalueCutoff)
  go_readable <- DOSE::setReadable(go_entrez,
                                   OrgDb   = org$orgdb,
                                   keyType = "ENTREZID")

  list(
    KEGG_entrez = kegg_entrez,
    GO_entrez   = go_entrez,
    KEGG_table  = kegg_readable@result,
    GO_table    = go_readable@result
  )
}

## ---------------------------------------------------------------------------
## Matrisome GSEA (custom gene set)
## ---------------------------------------------------------------------------
## Runs THREE analyses from a single call:
##   1. Full matrisome       — all genes as one gene set ("Matrisome_Full")
##   2. Core matrisome       — "Core matrisome" division only
##   3. Matrisome-associated — "Matrisome-associated" division only
##
## The matrisome CSV must have:
##   gene_col     — gene symbols  (default "Gene.Symbol")
##   division_col — category column with values matching core_label / assoc_label
##
## Optional CSV export:
##   Pass out_dir and gse_id to write per-subset result tables automatically.
##   Three files will be saved:
##     <gse_id>_matrisome_GSEA.csv            (full — mirrors the existing output)
##     <gse_id>_matrisome_GSEA_core.csv
##     <gse_id>_matrisome_GSEA_associated.csv
##
## Returns a named list:
##   gsea_full  — gseaResult object (full)
##   gsea_core  — gseaResult object (core only)
##   gsea_assoc — gseaResult object (associated only)
##   gsea_sep   — gseaResult object with both sub-sets together (for overlay plot)
##   overlap_full / overlap_core / overlap_assoc — character vectors
##   set_name   — the full set label
##   gsea_res   — alias for gsea_full (backward compatibility)
## ---------------------------------------------------------------------------
run_matrisome_gsea <- function(geneList_symbol,
                               matrisome_file,
                               gene_col     = "Gene Symbol",
                               division_col = "Matrisome Division",
                               core_label   = "Core matrisome",
                               assoc_label  = "Matrisome-associated",
                               set_name     = "Matrisome_Full",
                               out_dir      = NULL,
                               gse_id       = NULL) {

  if (!file.exists(matrisome_file)) {
    stop("Matrisome file not found: ", matrisome_file)
  }
  matrix_term <- read.csv(matrisome_file, header = TRUE, sep = ",",
                           check.names = FALSE)

  ## Accept column names with spaces or dots interchangeably
  .resolve_col <- function(wanted, df) {
    if (wanted %in% colnames(df)) return(wanted)
    alt <- gsub(" ", ".", wanted)
    if (alt %in% colnames(df)) return(alt)
    alt2 <- gsub("\\.", " ", wanted)
    if (alt2 %in% colnames(df)) return(alt2)
    stop(sprintf("Column '%s' not found. Available: %s",
                 wanted, paste(colnames(df), collapse = ", ")))
  }
  gene_col     <- .resolve_col(gene_col,     matrix_term)
  division_col <- .resolve_col(division_col, matrix_term)

  ## ── build overlap sets ───────────────────────────────────────────────────
  all_genes   <- matrix_term[[gene_col]]
  core_genes  <- matrix_term[[gene_col]][matrix_term[[division_col]] == core_label]
  assoc_genes <- matrix_term[[gene_col]][matrix_term[[division_col]] == assoc_label]

  overlap_full  <- intersect(all_genes,   names(geneList_symbol))
  overlap_core  <- intersect(core_genes,  names(geneList_symbol))
  overlap_assoc <- intersect(assoc_genes, names(geneList_symbol))

  log_step(sprintf(
    "Matrisome overlap — Full: %d/%d  |  Core: %d/%d  |  Associated: %d/%d",
    length(overlap_full),  length(all_genes),
    length(overlap_core),  length(core_genes),
    length(overlap_assoc), length(assoc_genes)
  ))

  if (length(overlap_full) == 0) {
    log_step(sprintf("  DEG symbols (first 10): %s",
                     paste(head(names(geneList_symbol), 10), collapse = ", ")))
    log_step(sprintf("  Matrisome symbols (first 10): %s",
                     paste(head(all_genes, 10), collapse = ", ")))
    stop("No overlap between DEG list and Matrisome gene set. ",
         "Check that both use the same gene-symbol convention.")
  }

  ## ── internal helper: run one GSEA safely ─────────────────────────────────
  .run_gsea <- function(term2gene, label) {
    if (nrow(term2gene) == 0) {
      log_step(sprintf("Matrisome GSEA [%s]: empty gene set — skipping", label))
      return(NULL)
    }
    tryCatch(
      GSEA(
        geneList     = geneList_symbol,
        TERM2GENE    = term2gene,
        pvalueCutoff = 1,
        minGSSize    = 1,
        maxGSSize    = 2000,
        verbose      = FALSE
      ),
      error = function(e) {
        log_step(sprintf("Matrisome GSEA [%s] failed: %s", label, e$message))
        NULL
      }
    )
  }

  ## ── 1. Full ──────────────────────────────────────────────────────────────
  gsea_full <- .run_gsea(
    data.frame(term = set_name, gene = overlap_full),
    "Full"
  )

  ## ── 2. Core only ─────────────────────────────────────────────────────────
  gsea_core <- .run_gsea(
    data.frame(term = "Core_Matrisome", gene = overlap_core),
    "Core"
  )

  ## ── 3. Associated only ───────────────────────────────────────────────────
  gsea_assoc <- .run_gsea(
    data.frame(term = "Matrisome_Associated", gene = overlap_assoc),
    "Associated"
  )

  ## ── 4. Both sub-sets together (for overlay gseaplot2) ────────────────────
  gsea_sep <- .run_gsea(
    rbind(
      data.frame(term = "Core_Matrisome",      gene = overlap_core),
      data.frame(term = "Matrisome_Associated", gene = overlap_assoc)
    ),
    "Separated"
  )

  ## ── optional CSV export ───────────────────────────────────────────────────
  if (!is.null(out_dir) && !is.null(gse_id)) {
    .write_result <- function(gsea_obj, suffix) {
      if (!is.null(gsea_obj) && nrow(gsea_obj@result) > 0) {
        write.csv(
          gsea_obj@result,
          file.path(out_dir, sprintf("%s_matrisome_GSEA%s.csv", gse_id, suffix)),
          row.names = FALSE
        )
      }
    }
    .write_result(gsea_full,  "")           # <gse_id>_matrisome_GSEA.csv
    .write_result(gsea_core,  "_core")      # <gse_id>_matrisome_GSEA_core.csv
    .write_result(gsea_assoc, "_associated") # <gse_id>_matrisome_GSEA_associated.csv
    log_step("Matrisome GSEA CSV tables saved.", gse_id)
  }

  list(
    gsea_full     = gsea_full,
    gsea_core     = gsea_core,
    gsea_assoc    = gsea_assoc,
    gsea_sep      = gsea_sep,
    overlap_full  = overlap_full,
    overlap_core  = overlap_core,
    overlap_assoc = overlap_assoc,
    set_name      = set_name,
    gsea_res      = gsea_full   # backward-compatibility alias
  )
}

## ---------------------------------------------------------------------------
## Pretty visualisations for the KEGG/GO results
## ---------------------------------------------------------------------------
gsea_visualisations <- function(GO_obj,
                                go_table,
                                plots_dir,
                                gse_id,
                                contrast_label,
                                term_filter   = "extracellular matrix",
                                qvalue_thresh = 0.01) {

  matched <- go_table %>%
    dplyr::filter(stringr::str_detect(Description, term_filter))

  if (nrow(matched) == 0) {
    log_step(sprintf("No GO terms matched '%s'.", term_filter))
    return(invisible(NULL))
  }

  ## BH p.adjust since 2026-11-01 (was the Storey qvalue); the config key keeps its old name
  filtered_ID <- matched[matched$p.adjust < qvalue_thresh, ]
  if (nrow(filtered_ID) == 0) {
    log_step(sprintf("No '%s' terms passed BH p.adjust < %g.", term_filter, qvalue_thresh))
    return(invisible(NULL))
  }

  log_step(sprintf("Plotting %d GO terms matching '%s'",
                   nrow(filtered_ID), term_filter))

  combined <- enrichplot::gseaplot2(
    GO_obj,
    geneSetID    = filtered_ID$ID,
    title        = sprintf("GSEA %s %s", gse_id, contrast_label),
    base_size    = 8,
    rel_heights  = c(5, 1, 1),
    ES_geom      = "line",
    pvalue_table = TRUE
  )
  ggsave(file.path(plots_dir, "gsea_matrix_combined.tiff"),
         combined, width = 14, height = 6, dpi = 150)

  ridge <- enrichplot::ridgeplot(
    GO_obj,
    showCategory = 15,
    fill         = "p.adjust",
    label_format = 40,
    orderBy      = "p.adjust",
    decreasing   = FALSE
  )
  ggsave(file.path(plots_dir, "ridgeplot.tiff"),
         ridge, width = 8, height = 8, dpi = 150)

  list(combined = combined, ridge = ridge, filtered_ID = filtered_ID)
}

## ---------------------------------------------------------------------------
## Matrisome plot wrapper
## ---------------------------------------------------------------------------
## Produces four plots:
##   matrisome_gsea_full.tiff        — full gene set
##   matrisome_gsea_core.tiff        — Core matrisome only
##   matrisome_gsea_associated.tiff  — Matrisome-associated only
##   matrisome_gsea_separated.tiff   — Core + Associated overlay
## ---------------------------------------------------------------------------
plot_matrisome_gsea <- function(matrisome_obj, plots_dir, gse_id, contrast_label) {

  ## internal helper: plot one gseaResult if it has a result row for the ID
  .safe_plot <- function(gsea_obj, gene_set_id, file_name, title_str,
                         color = "black") {
    if (is.null(gsea_obj) || nrow(gsea_obj@result) == 0) {
      log_step(sprintf("Matrisome GSEA [%s]: no result — skipping plot", gene_set_id))
      return(invisible(NULL))
    }
    if (!gene_set_id %in% gsea_obj@result$ID) {
      log_step(sprintf("Matrisome GSEA: ID '%s' not in result — skipping", gene_set_id))
      return(invisible(NULL))
    }
    NES <- gsea_obj@result$NES[gsea_obj@result$ID == gene_set_id]
    p <- enrichplot::gseaplot2(
      gsea_obj,
      geneSetID    = gene_set_id,
      pvalue_table = TRUE,
      color        = color,
      title        = sprintf("%s (NES=%.2f)", title_str, NES)
    )
    ggsave(file.path(plots_dir, file_name), p, width = 6, height = 6, dpi = 150)
    p
  }

  ## ── 1. Full ──────────────────────────────────────────────────────────────
  .safe_plot(
    matrisome_obj$gsea_full,
    matrisome_obj$set_name,
    "matrisome_gsea_full.tiff",
    sprintf("%s %s Full Matrisome GSEA", gse_id, contrast_label),
    color = "black"
  )

  ## ── 2. Core only ─────────────────────────────────────────────────────────
  .safe_plot(
    matrisome_obj$gsea_core,
    "Core_Matrisome",
    "matrisome_gsea_core.tiff",
    sprintf("%s %s Core Matrisome GSEA", gse_id, contrast_label),
    color = "#E64B35"
  )

  ## ── 3. Associated only ───────────────────────────────────────────────────
  .safe_plot(
    matrisome_obj$gsea_assoc,
    "Matrisome_Associated",
    "matrisome_gsea_associated.tiff",
    sprintf("%s %s Matrisome-Associated GSEA", gse_id, contrast_label),
    color = "#4DBBD5"
  )

  ## ── 4. Overlay: core + associated on one plot ────────────────────────────
  sep_obj <- matrisome_obj$gsea_sep
  if (!is.null(sep_obj) && nrow(sep_obj@result) > 0) {
    sep_ids <- sep_obj@result$ID
    ## colour by set NAME: the result rows are sorted by p-value, so indexing the
    ## palette by position made Core red in one dataset and blue in another.
    sep_pal <- c(Core_Matrisome = "#E64B35", Matrisome_Associated = "#4DBBD5")
    p_sep <- enrichplot::gseaplot2(
      sep_obj,
      geneSetID    = sep_ids,
      pvalue_table = TRUE,
      color        = unname(sep_pal[sep_ids]),
      title        = sprintf("%s %s Core vs Matrisome-Associated GSEA",
                             gse_id, contrast_label)
    )
    ggsave(file.path(plots_dir, "matrisome_gsea_separated.tiff"),
           p_sep, width = 8, height = 6, dpi = 150)
  } else {
    log_step("Matrisome GSEA [Separated]: no results — skipping overlay plot")
  }

  invisible(NULL)
}
