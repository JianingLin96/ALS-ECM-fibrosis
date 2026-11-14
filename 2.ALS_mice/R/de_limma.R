## R/de_limma.R
## limma wrapper for microarray data (used by GSE18597).
##
## Assumes exprSet is already normalised (log2 + normalizeBetweenArrays) and
## probe-to-gene collapsing has been done by the sample parser. This keeps
## the DE step uniform with run_deseq2() in shape.

run_limma <- function(exprSet,
                      group_list,
                      contrast_string) {
  stopifnot(length(group_list) == ncol(exprSet))

  log_step(sprintf("Building design matrix for %d samples, %d groups",
                   ncol(exprSet), length(levels(group_list))))

  design <- model.matrix(~ 0 + group_list)
  colnames(design) <- levels(group_list)
  rownames(design) <- colnames(exprSet)

  log_step(sprintf("Making contrast: %s", contrast_string))
  contrast.matrix <- makeContrasts(contrasts = contrast_string, levels = design)

  fit  <- lmFit(exprSet, design)
  fit1 <- contrasts.fit(fit, contrast.matrix)
  fit1 <- eBayes(fit1)

  tempOutput <- topTable(fit1, coef = 1, n = Inf)
  nrDEG <- na.omit(tempOutput)

  list(
    nrDEG           = nrDEG,
    design          = design,
    contrast.matrix = contrast.matrix,
    fit             = fit1,
    contrast        = contrast_string
  )
}
