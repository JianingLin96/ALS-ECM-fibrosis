## sample_parsers/GSE289729.R
## Parser for GSE289729 (mouse TG vs WT).

parse_GSE289729 <- function(raw_data_dir = "data") {

  gset       <- getGEO("GSE289729")
  gse_data   <- gset[[1]]
  sample_info  <- pData(gse_data)
  sample_info1 <- sample_info[, c(1:2, 37:38)]

  ## split title into ID and Group
  sample_info1 <- tidyr::separate(sample_info1,
                                  col = title, into = c("ID", "Group"),
                                  sep = "_")
  sample_anno <- sample_info1[, 1:2]
  rownames(sample_anno) <- sample_anno$ID
  sample_anno <- sample_anno["Group"]
  ## column names in the count matrix are prefixed with "X" by read.csv
  rownames(sample_anno) <- paste0("X", rownames(sample_anno))
  sample_anno$Group <- as.factor(sample_anno$Group)

  ## ---- counts -------------------------------------------------------------
  counts_file <- file.path(raw_data_dir, "GSE289729_20250210-counttable_GACFP.csv.gz")
  if (!file.exists(counts_file)) {
    stop("Missing ", counts_file,
         ". Please download GSE289729_20250210-counttable_GACFP.csv.gz from GEO.")
  }
  exprSet <- read.csv(counts_file)
  rownames(exprSet) <- exprSet[, 1]
  exprSet <- exprSet[, -1]

  ## hard-coded sample selection from the original notebook
  keep_samples <- c("X1227", "X1238", "X1239", "X1244", "X1252", "X1254",
                    "X1270", "X1300", "X1316", "X1339", "X1352", "X1391", "X1394")
  exprSet <- exprSet[, keep_samples]

  ## align sample_anno to the columns kept
  sample_anno <- sample_anno[colnames(exprSet), , drop = FALSE]

  list(
    exprSet     = exprSet,
    sample_anno = sample_anno,
    sample_info = sample_info1
  )
}
