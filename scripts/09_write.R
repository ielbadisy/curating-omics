## 09_write.R --------------------------------------------------------------
## Serialise every artifact as Parquet, for each tier, then write the manifest
## and an output checksum file. This is the only step that touches artifacts/.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

filtered <- readRDS(step_file("08_split"))

## per-(cohort, modality) transform label, from 06's report (attributes do not
## survive the Map() rebuilds in 07/08)
tlab <- character(0)
tr_csv <- file.path(DIR_LOGS, "06_transform_report.csv")
if (file.exists(tr_csv)) {
  tr <- utils::read.csv(tr_csv, stringsAsFactors = FALSE)
  tr <- tr[!duplicated(tr[c("cohort", "modality")]), ]
  tlab <- stats::setNames(tr$transform, paste(tr$cohort, tr$modality, sep = "|"))
}

manifest <- list()
add_row <- function(tier, cohort, kind, path, nrow, ncol) {
  manifest[[length(manifest) + 1L]] <<- data.frame(
    tier = tier, cohort = cohort, kind = kind,
    file = basename(path), n_rows = nrow, n_cols = ncol,
    transform = unname(tlab[paste(cohort, kind, sep = "|")]) %||% NA_character_,
    sha256 = sha256_file(path),
    mlomics_commit = MLOMICS_COMMIT,
    stringsAsFactors = FALSE
  )
}

for (tn in names(TIERS)) {
  out <- file.path(DIR_ART, tn)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  for (slug in names(filtered)) {
    f <- filtered[[slug]]

    for (m in names(f$tiers[[tn]])) {
      p <- file.path(out, sprintf("%s_%s.parquet", slug, m))
      mat <- f$tiers[[tn]][[m]]
      write_matrix_parquet(mat, p)
      add_row(tn, f$cohort, m, p, nrow(mat), ncol(mat))
    }

    p <- file.path(out, sprintf("%s_multiomics.parquet", slug))
    write_matrix_parquet(f$merged[[tn]], p)
    add_row(tn, f$cohort, "multiomics", p, nrow(f$merged[[tn]]), ncol(f$merged[[tn]]))

    p <- file.path(out, sprintf("%s_clinical.parquet", slug))
    cli <- f$clinical[match(f$samples, f$clinical$sample_barcode), , drop = FALSE]
    arrow::write_parquet(cli, p)
    add_row(tn, f$cohort, "clinical", p, nrow(cli), ncol(cli))

    p <- file.path(out, sprintf("%s_splits.parquet", slug))
    arrow::write_parquet(f$splits, p)
    add_row(tn, f$cohort, "splits", p, nrow(f$splits), ncol(f$splits))

    if (any(!as.matrix(f$mask[, f$modalities, drop = FALSE]))) {
      p <- file.path(out, sprintf("%s_missingness.parquet", slug))
      arrow::write_parquet(f$mask, p)
      add_row(tn, f$cohort, "missingness", p, nrow(f$mask), ncol(f$mask))
    }
  }
  log_step("tier '", tn, "' written to ", out)
}

manifest <- do.call(rbind, manifest)
for (tn in names(TIERS)) {
  arrow::write_parquet(manifest[manifest$tier == tn, ],
                       file.path(DIR_ART, tn, "manifest.parquet"))
}
utils::write.csv(manifest, file.path(PIPELINE_ROOT, "checksums_output.csv"), row.names = FALSE)

writeLines(capture.output(utils::sessionInfo()),
           file.path(DIR_LOGS, format(Sys.time(), "sessioninfo_%Y%m%d_%H%M%S.txt")))
log_step("done: ", nrow(manifest), " artifact files, checksums_output.csv written")
