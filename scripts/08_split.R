## 08_split.R --------------------------------------------------------------
## One canonical stratified 5-fold split per cohort, keyed by sample barcode and
## reused by every downstream tutorial so results are comparable. Stratify on
## the categorical subtype where the cohort has one; otherwise on survival
## status; otherwise an unstratified fold assignment.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

filtered <- readRDS(step_file("07_merged"))

## deterministic stratified fold ids: within each stratum, shuffle then deal
## into k folds.
stratified_folds <- function(strata, k, seed) {
  set.seed(seed)
  fold <- integer(length(strata))
  strata <- as.character(strata)
  strata[is.na(strata)] <- "__NA__"
  for (lv in unique(strata)) {
    idx <- which(strata == lv)
    idx <- sample(idx)
    fold[idx] <- rep_len(seq_len(k), length(idx))
  }
  fold
}

splits <- list()
for (slug in names(filtered)) {
  f   <- filtered[[slug]]
  ids <- f$samples
  cli <- f$clinical[match(ids, f$clinical$sample_barcode), , drop = FALSE]

  if (sum(!is.na(cli$subtype)) >= length(ids) * 0.5) {
    strat <- cli$subtype; basis <- "subtype"
  } else if ("OS.event" %in% names(cli) && sum(!is.na(cli$OS.event)) >= length(ids) * 0.5) {
    strat <- cli$OS.event; basis <- "OS.event"
  } else {
    strat <- rep("all", length(ids)); basis <- "none"
  }

  fold <- stratified_folds(strat, N_FOLDS, SEED)
  splits[[slug]] <- data.frame(
    sample_barcode = ids,
    fold = fold,
    stringsAsFactors = FALSE
  )
  attr(splits[[slug]], "stratified_on") <- basis
  log_step(sprintf("%-12s %d-fold on %-9s  sizes %s", f$cohort, N_FOLDS, basis,
                   paste(tabulate(fold, N_FOLDS), collapse = "/")))
}

filtered_split <- Map(function(f, sp) { f$splits <- sp; f }, filtered, splits)
saveRDS(filtered_split, step_file("08_split"))
log_step("wrote ", step_file("08_split"))
