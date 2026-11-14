# =============================================================================
# R/concordance.R -- cross-cohort replication helpers (old 3.cross_cohort_
# concordance.Rmd). Inputs now come from each cohort's stage outputs, not from
# hand-copied CSVs in 1.2/input/discovery_GSE153960/.
# =============================================================================

## Storey pi1 at lambda = 0.5 (val-3 sec.4.5).
pi1_est <- function(pv) {
  pv <- pv[is.finite(pv)]
  if (length(pv) < 20) return(NA_real_)
  max(0, 1 - min(1, mean(pv > 0.5) / 0.5))
}

## RRHO-style top-k overlap curves on the signed Wald statistic (val-3 sec.4.5).
rrho_curve <- function(a, b, region) {
  m <- merge(a[, c("symbol", "stat")], b[, c("symbol", "stat")], by = "symbol", suffixes = c("_a", "_b"))
  m <- m[is.finite(m$stat_a) & is.finite(m$stat_b), ]
  N <- nrow(m); if (N < 200) return(NULL)
  ks <- unique(pmin(N, round(seq(50, min(2000, floor(N / 2)), length.out = 12))))
  do.call(rbind, lapply(c("up", "down"), function(dir) {
    oa <- if (dir == "up") order(-m$stat_a) else order(m$stat_a)
    ob <- if (dir == "up") order(-m$stat_b) else order(m$stat_b)
    do.call(rbind, lapply(ks, function(k) {
      ov <- length(intersect(m$symbol[oa[seq_len(k)]], m$symbol[ob[seq_len(k)]]))
      data.frame(region = region, direction = dir, k = k, overlap = ov,
                 neglog10p = -log10(pmax(stats::phyper(ov - 1, k, N - k, k, lower.tail = FALSE), 1e-300)))
    }))
  }))
}

## Curated ECM families (val-3 sec.6; lists from 2.2integrated_analysis_supple).
ecm_families <- function(all_syms, pnn_csv = PNN_CSV) {
  col <- all_syms[grepl("^COL[0-9]+A[0-9]+$", all_syms)]
  cn  <- function(x) as.integer(sub("^COL([0-9]+)A.*$", "\\1", x)) * 100 + as.integer(sub("^.*A([0-9]+)$", "\\1", x))
  fam <- list(
    Collagens     = col[order(cn(col))],
    Glycoproteins = c("FN1", "LAMA1", "LAMA2", "LAMA3", "LAMA4", "LAMA5", "LAMB1", "LAMB2", "LAMB3",
                      "LAMC1", "LAMC2", "LAMC3", "ELN", "FBN1", "FBN2", "FBN3", "FBLN1", "FBLN2", "FBLN5",
                      "TNC", "TNR", "TNXB", "THBS1", "THBS2", "THBS3", "THBS4", "NID1", "NID2"),
    Proteoglycans = c("ACAN", "VCAN", "NCAN", "BCAN", "CSPG4", "CSPG5", "DCN", "BGN", "LUM", "FMOD",
                      "PRELP", "OGN", "ASPN", "OMD", "KERA", "HSPG2", "AGRN", "SDC1", "SDC2", "SDC3",
                      "SDC4", "GPC1", "GPC2", "GPC3", "GPC4", "GPC5", "GPC6", "SRGN"))
  if (file.exists(pnn_csv)) fam$PNN <- unique(toupper(utils::read.csv(pnn_csv, stringsAsFactors = FALSE)$Gene))
  fam
}
ECM_HIGHLIGHT <- c("ACAN", "VCAN", "NCAN", "BCAN", "HAPLN1", "HAPLN2", "HAPLN4", "TNR", "TNC", "MMP2",
                   "MMP9", "MMP14", "ADAMTS4", "ADAMTS5", "TIMP1", "SPP1", "SPARC", "AGRN", "COL1A1", "COL4A1")
