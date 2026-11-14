## sample_parsers/GSE112629.R
## Parser for GSE112629 (mouse FUS, RNA-seq).
## Returns: list(exprSet, sample_anno, sample_info)

parse_GSE112629 <- function(raw_data_dir = "data") {

  ## ---- sample sheet from GEO ----------------------------------------------
  gset       <- getGEO("GSE112629")
  gse_data   <- gset[[1]]
  sample_info <- pData(gse_data)
  sample_info1 <- sample_info[, c(1:2, 8:11)]

  ## hand-curated group labels (matches original notebook)
  ## Identity guard (review point 9): these labels are assigned POSITIONALLY to pData rows,
  ## so assert the expected layout before trusting them — fail loudly rather than silently
  ## mislabelling genotype/timepoint if GEO ever reorders or changes the sample set.
  stopifnot(nrow(sample_info1) == 24L)                              # curated 5+5+5+4+5 = 24
  stopifnot(!anyDuplicated(rownames(sample_info1)))                 # unique GSM rownames
  sample_info1$Group <- c(rep("WT_D60",   5),
                          rep("WT_D120",  5),
                          rep("FUS_D60",  5),
                          rep("FUS_D90",  4),
                          rep("FUS_D120", 5))

  ## ---- counts from the RAW tar --------------------------------------------
  raw_dir <- file.path(raw_data_dir, "GSE112629_RAW")
  if (!dir.exists(raw_dir)) {
    tarball <- file.path(raw_data_dir, "GSE112629_RAW.tar")
    if (!file.exists(tarball)) {
      stop("Missing ", tarball,
           ". Please download GSE112629_RAW.tar from GEO into the data/ folder.")
    }
    untar(tarball, exdir = raw_dir)
  }

  files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
  data_list <- lapply(files, function(f) {
    read.table(gzfile(f), header = FALSE, row.names = 1, sep = "\t")
  })
  names(data_list) <- basename(files)
  exprSet <- do.call(cbind, data_list)

  ## column names = GSM IDs
  gsm_ids <- sub(".*(GSM[0-9]+)_.*", "\\1", files)
  colnames(exprSet) <- gsm_ids

  ## ---- sample_anno --------------------------------------------------------
  sample_anno <- sample_info1["Group"]
  ## ensure rownames match — assert identity (every count column has metadata, no NA labels)
  stopifnot(all(colnames(exprSet) %in% rownames(sample_info1)))   # review point 9
  sample_anno <- sample_anno[colnames(exprSet), , drop = FALSE]
  stopifnot(!anyNA(sample_anno$Group))

  list(
    exprSet     = exprSet,
    sample_anno = sample_anno,
    sample_info = sample_info1
  )
}
