## 04_align.R --------------------------------------------------------------
## Reconcile the sample sets across modalities. The complete-case cohort (a
## sample present in every modality) is the default the tutorials use. We also
## keep the union and a per-sample presence mask so the imputation section has
## something to impute.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

cohorts  <- readRDS(step_file("02_omics"))
clinical <- readRDS(step_file("03_clinical"))

aligned <- list()
for (slug in names(cohorts)) {
  ci   <- cohorts[[slug]]
  mods <- names(ci$omics)

  ids_by_mod <- lapply(ci$omics, rownames)
  union_ids  <- Reduce(union, ids_by_mod)
  common_ids <- Reduce(intersect, ids_by_mod)
  common_ids <- common_ids[order(common_ids)]

  mask <- data.frame(sample_barcode = union_ids, stringsAsFactors = FALSE)
  for (m in mods) mask[[m]] <- union_ids %in% ids_by_mod[[m]]

  ## complete-case matrices, one row order for all modalities
  cc <- lapply(ci$omics, function(mat) mat[common_ids, , drop = FALSE])

  ## union matrices, NA-padded to union_ids (used by imputation cohorts)
  un <- lapply(ci$omics, function(mat) {
    out <- matrix(NA_real_, nrow = length(union_ids), ncol = ncol(mat),
                  dimnames = list(union_ids, colnames(mat)))
    out[rownames(mat), ] <- mat
    out
  })

  cli_cc <- clinical[[slug]][match(common_ids, clinical[[slug]]$sample_barcode), , drop = FALSE]
  rownames(cli_cc) <- NULL

  aligned[[slug]] <- list(
    cohort = ci$cohort, slug = slug, task = ci$task, scale = ci$scale,
    modalities = mods,
    samples_complete = common_ids,
    samples_union = union_ids,
    omics_cc = cc,
    omics_union = un,
    mask = mask,
    clinical = cli_cc
  )
  log_step(sprintf("%-12s union %d  complete-case %d  (%s)",
                   ci$cohort, length(union_ids), length(common_ids),
                   paste(mods, collapse = "/")))
}

saveRDS(aligned, step_file("04_aligned"))
log_step("wrote ", step_file("04_aligned"))
