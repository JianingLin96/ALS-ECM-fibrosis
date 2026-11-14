## sample_parsers/GSE18597.R
## Parser for GSE18597 (mouse SOD1, microarray — Affymetrix Mouse 430 2.0).
##
## Returns *normalised* expression with probes already collapsed to one row
## per gene symbol. The microarray template then plugs this straight into limma.

parse_GSE18597 <- function(raw_data_dir = "data") {

  gset    <- getGEO("GSE18597")
  exprSet <- exprs(gset[[1]])
  exprSet <- as.data.frame(exprSet)

  ## ---- group / genotype / timepoint annotations --------------------------
  group_list <- c(rep("WT_D28",   3), rep("WT_D42",   3), rep("WT_D56",   3),
                  rep("WT_D70",   3), rep("WT_D98",   3), rep("WT_D112",  3),
                  rep("WT_D126",  3),
                  rep("SOD1_D28", 3), rep("SOD1_D42", 3), rep("SOD1_D56", 3),
                  rep("SOD1_D70", 3), rep("SOD1_D98", 3), rep("SOD1_D112",3),
                  rep("SOD1_D126",3))
  group_list <- factor(group_list, levels = c(
    "WT_D28","WT_D42","WT_D56","WT_D70","WT_D98","WT_D112","WT_D126",
    "SOD1_D28","SOD1_D42","SOD1_D56","SOD1_D70","SOD1_D98","SOD1_D112","SOD1_D126"
  ))
  ## Identity guard (review point 9): group_list is assigned POSITIONALLY to the GEO sample
  ## order. Assert the sample count and cross-check genotype against GEO metadata, warning
  ## loudly on any mismatch rather than silently mislabelling genotype/timepoint.
  stopifnot(ncol(exprSet) == length(group_list))            # 42 arrays (14 groups x 3)
  .pd  <- Biobase::pData(gset[[1]])
  .chr <- grep("characteristic|title", names(.pd), ignore.case = TRUE)
  if (length(.chr)) {
    .txt      <- toupper(apply(.pd[, .chr, drop = FALSE], 1, paste, collapse = " "))
    .exp_geno <- ifelse(grepl("SOD1|MUTANT", .txt), "SOD1",
                        ifelse(grepl("\\bWT\\b|WILD", .txt), "WT", NA))
    .mis <- which(!is.na(.exp_geno) & .exp_geno != sub("_.*", "", as.character(group_list)))
    if (length(.mis))
      warning("GSE18597: positional genotype disagrees with GEO metadata for ", length(.mis),
              " sample(s) — verify sample ordering (review point 9).")
  }
  split_info     <- strsplit(as.character(group_list), "_")
  genotype_list  <- factor(sapply(split_info, `[`, 1), levels = c("WT", "SOD1"))
  timepoint_list <- factor(sapply(split_info, `[`, 2),
                           levels = c("D28","D42","D56","D70","D98","D112","D126"))

  ## ---- log2 + between-array normalisation --------------------------------
  log_step(sprintf("Max expression before log2: %.2f", max(exprSet)))
  exprSet <- log2(exprSet + 1)
  exprSet <- limma::normalizeBetweenArrays(exprSet)
  exprSet <- as.data.frame(exprSet)

  ## ---- probe-to-gene annotation (GPL1261) --------------------------------
  anno_file <- file.path(raw_data_dir, "GPL1261-56135.txt")
  if (!file.exists(anno_file)) {
    stop("Missing ", anno_file,
         ". Please download GPL1261-56135.txt (from GEO platform GPL1261).")
  }
  anno <- data.table::fread(anno_file, data.table = FALSE, sep = "\t")
  rownames(anno) <- anno[, 1]
  colnames(anno) <- anno[1, ]
  anno <- anno[, -1]
  anno <- anno[-1, ]
  anno1 <- anno[, c(1, 10)]
  anno1$symbol <- trimws(stringr::str_split(anno1$`Gene Symbol`,
                                            "///", simplify = TRUE)[, 1])

  ## ---- collapse multiple probes per gene (keep highest-mean probe) -------
  tmp     <- rownames(exprSet) %in% rownames(anno1)
  exprSet1 <- exprSet[tmp, ]

  ## The grouping vector must be aligned to exprSet1's ROWS. It used to be
  ## anno1[, 3] in GPL-file order, which only matched because the two orders
  ## agree except for 3 symbol-less AFFX control probes (verified 2026-09-28:
  ## identical output). Aligning explicitly keeps it correct if the GPL row
  ## order ever differs.
  sym1 <- anno1[match(rownames(exprSet1), rownames(anno1)), 3]
  MAX <- by(exprSet1, sym1, function(x) rownames(x)[which.max(rowMeans(x))])
  MAX <- as.character(MAX)
  exprSet1 <- exprSet1[rownames(exprSet1) %in% MAX, ]
  rownames(exprSet1) <- anno1[match(rownames(exprSet1), rownames(anno1)), 3]

  ## drop the empty/NA gene symbol row that always appears
  exprSet1 <- exprSet1[rownames(exprSet1) != "" & !is.na(rownames(exprSet1)), ]

  ## ---- final sample_anno -------------------------------------------------
  sample_anno <- data.frame(
    Genotype  = genotype_list,
    Timepoint = timepoint_list,
    Group     = group_list
  )
  rownames(sample_anno) <- colnames(exprSet1)

  list(
    exprSet        = exprSet1,
    exprSet_full   = exprSet,
    sample_anno    = sample_anno,
    group_list     = group_list,
    genotype_list  = genotype_list,
    timepoint_list = timepoint_list,
    anno1          = anno1
  )
}
