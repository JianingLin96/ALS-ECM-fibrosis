## R/sample_parsers.R
## Dispatcher: each dataset has its own parser file in sample_parsers/<gse_id>.R
## that defines a parse_<gse_id>() function returning a list with:
##   - exprSet:     raw counts matrix (genes x samples), rownames = gene IDs
##   - sample_anno: data.frame with rownames = sample IDs and AT LEAST a `Group`
##                  column; may also have Batch, Sex, Tissue, etc.
##   - (optional) sample_info_all, sample_anno_analysis for traceability

run_sample_parser <- function(gse_id, raw_data_dir = "data") {
  parser_file <- file.path("sample_parsers", paste0(gse_id, ".R"))
  if (!file.exists(parser_file)) {
    stop(sprintf("No parser found at %s. Create one for %s.", parser_file, gse_id))
  }
  source(parser_file, local = TRUE)
  parse_fn_name <- paste0("parse_", gse_id)
  if (!exists(parse_fn_name, inherits = FALSE)) {
    stop(sprintf("Parser file %s must define a function called %s().",
                 parser_file, parse_fn_name))
  }
  parse_fn <- get(parse_fn_name, inherits = FALSE)
  parse_fn(raw_data_dir = raw_data_dir)
}
