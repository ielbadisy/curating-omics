## 06_transform.R ----------------------------------------------------------
## MLOmics ships every modality already z-score normalised per feature, so
## there is no count-scale transform to apply here. This step verifies that
## scaling, records the per-feature location and spread, and leaves the
## matrices unchanged. Standardisation that must be leakage-free (recomputed on
## training folds only) is the modelling tutorials' job, not the dataset's; the
## split in 08_split.R makes that possible.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

filtered <- readRDS(step_file("05_filtered"))

report <- list()
for (slug in names(filtered)) {
  f <- filtered[[slug]]
  for (tn in names(f$tiers)) {
    for (m in names(f$tiers[[tn]])) {
      mat <- f$tiers[[tn]][[m]]
      mu <- matrixStats::colMeans2(mat, na.rm = TRUE)
      sdv <- matrixStats::colSds(mat, na.rm = TRUE)
      report[[length(report) + 1L]] <- data.frame(
        cohort = f$cohort, tier = tn, modality = m,
        n_features = ncol(mat),
        mean_of_feature_means = round(mean(mu), 4),
        mean_of_feature_sds   = round(mean(sdv), 4),
        looks_zscored = abs(mean(mu)) < 0.1 && abs(mean(sdv) - 1) < 0.25
      )
    }
  }
}
report <- if (length(report)) do.call(rbind, report) else
  data.frame(cohort = character(), tier = character(), modality = character(),
             n_features = integer(), mean_of_feature_means = numeric(),
             mean_of_feature_sds = numeric(), looks_zscored = logical())
utils::write.csv(report, file.path(DIR_LOGS, "06_scale_check.csv"), row.names = FALSE)

if (nrow(report) && any(!report$looks_zscored)) {
  warning("some modalities are not on a z-scored scale; inspect logs/06_scale_check.csv")
}

## pass through unchanged
saveRDS(filtered, step_file("06_transformed"))
log_step("scale check written; matrices unchanged -> ", step_file("06_transformed"))
