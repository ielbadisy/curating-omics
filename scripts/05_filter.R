## 05_filter.R -------------------------------------------------------------
## Feature QC and tier selection. First drop features that carry no signal
## (near-zero MAD) or are too incomplete. Then, per modality, keep the top
## features by median absolute deviation for each tier. miRNA has few features,
## so it usually passes through whole.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

aligned <- readRDS(step_file("04_aligned"))

qc_features <- function(m) {
  miss <- col_missing_frac(m)
  mad  <- matrixStats::colMads(m, na.rm = TRUE)
  keep <- which(miss <= MAX_FEATURE_MISSING & mad > MIN_MAD & is.finite(mad))
  list(idx = keep, dropped_missing = sum(miss > MAX_FEATURE_MISSING),
       dropped_flat = sum(mad <= MIN_MAD | !is.finite(mad)))
}

filtered <- list()
report <- list()
for (slug in names(aligned)) {
  a <- aligned[[slug]]
  per_tier <- setNames(vector("list", length(TIERS)), names(TIERS))
  for (m in a$modalities) {
    mat <- a$omics_cc[[m]]
    qc  <- qc_features(mat)
    mat_qc <- mat[, qc$idx, drop = FALSE]
    report[[length(report) + 1L]] <- data.frame(
      cohort = a$cohort, modality = m,
      n_in = ncol(mat), n_after_qc = ncol(mat_qc),
      dropped_missing = qc$dropped_missing, dropped_flat = qc$dropped_flat)
    for (tn in names(TIERS)) {
      idx <- mad_topk(mat_qc, TIERS[[tn]]$topk)
      per_tier[[tn]][[m]] <- mat_qc[, sort(idx), drop = FALSE]
    }
  }
  filtered[[slug]] <- list(
    cohort = a$cohort, slug = slug, task = a$task, scale = a$scale,
    modalities = a$modalities,
    samples = a$samples_complete,
    tiers = per_tier,
    mask = a$mask,
    clinical = a$clinical
  )
  log_step(sprintf("%-12s %s", a$cohort,
                   paste(sprintf("%s:%d", a$modalities,
                                 vapply(per_tier$teaching, ncol, integer(1))),
                         collapse = "  ")))
}

report <- do.call(rbind, report)
utils::write.csv(report, file.path(DIR_LOGS, "05_feature_qc.csv"), row.names = FALSE)
saveRDS(filtered, step_file("05_filtered"))
log_step("wrote ", step_file("05_filtered"))
