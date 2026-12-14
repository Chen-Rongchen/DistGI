## Frozen summary-table loaders and sanity checks (read-only)
## Expected working directory: paper/figures/
TBL <- normalizePath(file.path(getwd(), "../../results/tables"), mustWork = FALSE)
CACHE <- normalizePath(file.path(getwd(), "data_cache"), mustWork = FALSE)

read_tbl <- function(name, ...) {
  f <- file.path(TBL, name)
  if (!file.exists(f)) stop("Missing frozen table: ", name)
  read.delim(f, sep = "\t", check.names = FALSE, ...)
}

load_calibrated <- function() {
  norm_df <- function(df) {
    df$pair <- if ("pair_id" %in% names(df)) df$pair_id else df$construct
    df[, c("dataset", "pair", "program", "V_raw", "M", "q_BH", "q_BY")]
  }
  d <- rbind(
    norm_df(read_tbl("dispersion_calibrated_norman.tsv")),
    norm_df(read_tbl("dispersion_calibrated_wessels.tsv")),
    norm_df(read_tbl("replogle_calibrated_B199999.tsv"))
  )
  n <- table(d$dataset)
  stopifnot(n[["norman"]] == 6550, n[["wessels"]] == 7100, n[["replogle"]] == 1800)
  d
}

## q6_null_shared.tsv uses literal "null" in scheme; disable NA parsing
load_q6 <- function() read_tbl("q6_null_shared.tsv", na.strings = character(0))

check_discoveries <- function() {
  d <- load_calibrated()
  agg <- aggregate(cbind(BH = q_BH <= .05, BY = q_BY <= .05) ~ dataset, d, sum)
  stopifnot(agg$BH[agg$dataset == "norman"] == 591, agg$BY[agg$dataset == "norman"] == 268,
            agg$BH[agg$dataset == "replogle"] == 72, agg$BY[agg$dataset == "replogle"] == 7,
            agg$BH[agg$dataset == "wessels"] == 0)
  invisible(TRUE)
}

load_cache <- function(name) {
  f <- file.path(CACHE, name)
  if (!file.exists(f)) stop("Missing cache file: ", name, " (run scripts/00_extract_cache.py first)")
  read.delim(f, sep = "\t", check.names = FALSE)
}
