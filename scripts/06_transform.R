## 06_transform.R ----------------------------------------------------------
## Put every modality on a common per-feature z-score scale. MLOmics ships mRNA
## and miRNA already z-scored, but methylation and CNV for several cohorts
## (GBM, LGG, OV and their imputation variants) arrive as beta-like or
## segment-mean-like values. Distance-based and regularised learners in a
## benchmark need a uniform scale, so we standardise any modality that is not
## already z-scored and record what was done per (cohort, modality) in the
## transform report and the manifest.
##
## This is a fixed, cohort-wide transform, not a fitted preprocessing step.
## Leakage-free re-standardisation on training folds only is still the modelling
## tutorials' job; the split in 08_split.R makes that possible.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

filtered <- readRDS(step_file("05_filtered"))

is_zscored <- function(mu, sdv) abs(mean(mu)) < 0.1 && abs(mean(sdv) - 1) < 0.25

zscore_cols <- function(m) {
  mu  <- matrixStats::colMeans2(m, na.rm = TRUE)
  sdv <- matrixStats::colSds(m, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv < 1e-8] <- 1
  sweep(sweep(m, 2L, mu, "-"), 2L, sdv, "/")
}

report <- list()
for (slug in names(filtered)) {
  f <- filtered[[slug]]
  for (tn in names(f$tiers)) {
    for (m in names(f$tiers[[tn]])) {
      mat <- f$tiers[[tn]][[m]]
      mu  <- matrixStats::colMeans2(mat, na.rm = TRUE)
      sdv <- matrixStats::colSds(mat, na.rm = TRUE)
      already <- is_zscored(mu, sdv)
      if (!already) {
        mat <- zscore_cols(mat)
        f$tiers[[tn]][[m]] <- mat
        mu2  <- matrixStats::colMeans2(mat, na.rm = TRUE)
        sdv2 <- matrixStats::colSds(mat, na.rm = TRUE)
      } else {
        mu2 <- mu; sdv2 <- sdv
      }
      report[[length(report) + 1L]] <- data.frame(
        cohort = f$cohort, tier = tn, modality = m, n_features = ncol(mat),
        upstream_mean = round(mean(mu), 4), upstream_sd = round(mean(sdv), 4),
        transform = if (already) "none (already z-scored)" else "zscore per feature",
        out_mean = round(mean(mu2), 4), out_sd = round(mean(sdv2), 4)
      )
    }
  }
  filtered[[slug]] <- f
}

report <- if (length(report)) do.call(rbind, report) else data.frame()
utils::write.csv(report, file.path(DIR_LOGS, "06_transform_report.csv"), row.names = FALSE)

## carry the per-(cohort, modality) transform label forward for the manifest
transform_label <- character(0)
if (nrow(report)) {
  r1 <- report[report$tier == names(TIERS)[[1]], ]
  transform_label <- stats::setNames(r1$transform,
                                     paste(r1$cohort, r1$modality, sep = "|"))
}
attr(filtered, "transform_label") <- transform_label

n_fixed <- sum(report$transform != "none (already z-scored)")
saveRDS(filtered, step_file("06_transformed"))
log_step(sprintf("standardised %d of %d (cohort x tier x modality) blocks -> %s",
                 n_fixed, nrow(report), step_file("06_transformed")))
