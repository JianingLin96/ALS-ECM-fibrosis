## sample_parsers/GSE135539.R
## Parser for GSE135539 (mouse SOD1 G37R, RNA-seq with batch effect).

parse_GSE135539 <- function(raw_data_dir = "data") {

  gset       <- getGEO("GSE135539")
  gse_data   <- gset[[1]]
  sample_info <- pData(gse_data)
  sample_info1 <- sample_info[, c(1:2, 43:47)]

  ## tidy the annotation columns
  sample_anno <- sample_info1[, 4:7]
  colnames(sample_anno) <- gsub(":ch1", "", colnames(sample_anno))
  sample_anno$genotype  <- gsub("Wild Type", "WT",   sample_anno$genotype)
  sample_anno$genotype  <- gsub("SOD1 G37R", "SOD1", sample_anno$genotype)
  sample_anno$treatment <- gsub(" ", "_", sample_anno$treatment)
  sample_anno$tissue    <- sub(".*\\((.*)\\).*", "\\1", sample_anno$tissue)
  sample_anno$Group     <- paste(sample_anno$genotype,
                                 sample_anno$tissue,
                                 sample_anno$treatment, sep = "_")
  colnames(sample_anno) <- c("Genotype", "Batch", "Tissue", "Treatment", "Group")
  sample_anno$Batch <- gsub("Batch ", "", sample_anno$Batch)

  ## ---- counts -------------------------------------------------------------
  counts_file <- file.path(raw_data_dir, "GSE135539_gene_counts.csv.gz")
  if (!file.exists(counts_file)) {
    stop("Missing ", counts_file,
         ". Please download GSE135539_gene_counts.csv.gz from GEO into data/.")
  }
  exprSet <- read.csv(counts_file)
  rownames(exprSet) <- exprSet[, 1]
  exprSet <- exprSet[, -1]
  ## Identity mapping (review point 9): count columns are "Sample_N" and GEO titles
  ## start "Sample N:". Match on N instead of assuming both are in the same order
  ## (they are today -- verified 2026-09-28 -- but nothing enforced it).
  col_n   <- as.integer(sub("^Sample_", "", colnames(exprSet)))
  title_n <- as.integer(sub("^Sample ([0-9]+):.*$", "\\1", sample_info1$title))
  stopifnot(!anyNA(col_n), !anyNA(title_n), setequal(col_n, title_n), !anyDuplicated(title_n))
  colnames(exprSet) <- rownames(sample_info1)[match(col_n, title_n)]
  sample_anno <- sample_anno[colnames(exprSet), , drop = FALSE]

  list(
    exprSet     = exprSet,
    sample_anno = sample_anno,
    sample_info = sample_info1
  )
}
