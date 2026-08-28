## 07_merge.R --------------------------------------------------------------
## Concatenate the modalities of each cohort into one wide sample-by-feature
## matrix, per tier. Column names are prefixed so a feature's modality is always
## recoverable: mrna_<gene>, mirna_<id>, methy_<probe>, cnv_<gene>.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

filtered <- readRDS(step_file("06_transformed"))

merged <- list()
for (slug in names(filtered)) {
  f <- filtered[[slug]]
  per_tier <- setNames(vector("list", length(f$tiers)), names(f$tiers))
  for (tn in names(f$tiers)) {
    parts <- lapply(names(f$tiers[[tn]]), function(m) {
      mat <- f$tiers[[tn]][[m]]
      colnames(mat) <- paste0(m, "_", colnames(mat))
      mat
    })
    ids <- Reduce(intersect, lapply(parts, rownames))
    parts <- lapply(parts, function(mat) mat[ids, , drop = FALSE])
    per_tier[[tn]] <- do.call(cbind, parts)
  }
  merged[[slug]] <- per_tier
  log_step(sprintf("%-12s teaching %d x %d", f$cohort,
                   nrow(per_tier$teaching), ncol(per_tier$teaching)))
}

filtered_merged <- Map(function(f, mg) { f$merged <- mg; f }, filtered, merged)
saveRDS(filtered_merged, step_file("07_merged"))
log_step("wrote ", step_file("07_merged"))
