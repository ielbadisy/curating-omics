## 10_anonymise.R --------------------------------------------------------------
## Neutral feature ids for the cohorts in SCRAMBLED_COHORTS (see 00_config.R): every
## <slug>_<modality>.parquet and <slug>_multiomics.parquet of those cohorts gets its
## feature columns renamed f00001.. in their existing order (multiomics keeps the
## modality prefix: mrna_f00001). The MLOmics names are kept in feature_map.parquet.
## Reads and rewrites artifacts/<tier>/ only; idempotent; updates the manifest and
## checksums_output.csv for the rewritten files.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

reg <- active_cohorts(); reg <- reg[reg$cohort %in% SCRAMBLED_COHORTS, ]
ck  <- utils::read.csv(file.path(PIPELINE_ROOT, "checksums_output.csv"), stringsAsFactors = FALSE)

for (tn in names(TIERS)) {
  dir <- file.path(DIR_ART, tn); mp <- file.path(dir, "manifest.parquet")
  man <- as.data.frame(arrow::read_parquet(mp))
  fm_path <- file.path(dir, "feature_map.parquet")
  fmap <- if (file.exists(fm_path)) as.data.frame(arrow::read_parquet(fm_path)) else NULL
  rewrite <- function(p, d) {
    arrow::write_parquet(d, p); h <- sha256_file(p)
    man$sha256[man$file == basename(p)] <<- h
    ck$sha256[ck$tier == tn & ck$file == basename(p)] <<- h
  }
  for (i in seq_len(nrow(reg))) {
    slug <- reg$slug[i]; ids <- list()
    for (m in MODALITIES) {
      p <- file.path(dir, sprintf("%s_%s.parquet", slug, m)); d <- arrow::read_parquet(p)
      old <- names(d)[-1]
      if (all(grepl("^f[0-9]{5}$", old))) next
      new <- sprintf("f%05d", seq_along(old)); ids[[m]] <- stats::setNames(new, old)
      names(d)[-1] <- new; rewrite(p, d)
      fmap <- rbind(fmap[!(fmap$cohort == reg$cohort[i] & fmap$modality == m), ],
                    data.frame(cohort = reg$cohort[i], modality = m, feature = new, mlomics_name = old))
    }
    if (!length(ids)) next
    p <- file.path(dir, sprintf("%s_multiomics.parquet", slug)); d <- arrow::read_parquet(p)
    for (m in names(ids)) {
      j <- which(startsWith(names(d), paste0(m, "_")))
      names(d)[j] <- paste0(m, "_", ids[[m]][substring(names(d)[j], nchar(m) + 2L)])
    }
    rewrite(p, d)
    log_step(sprintf("tier '%s': %-8s anonymised (%s)", tn, reg$cohort[i],
                     paste(names(ids), lengths(ids), sep = "=", collapse = " ")))
  }
  arrow::write_parquet(fmap, fm_path)
  row <- data.frame(tier = tn, cohort = "all", kind = "feature_map", file = basename(fm_path),
                    n_rows = nrow(fmap), n_cols = ncol(fmap), transform = NA_character_,
                    sha256 = sha256_file(fm_path), mlomics_commit = MLOMICS_COMMIT)
  arrow::write_parquet(rbind(man[man$kind != "feature_map", ], row), mp)
  ck <- rbind(ck[!(ck$tier == tn & ck$kind == "feature_map"), ], row)
}
utils::write.csv(ck, file.path(PIPELINE_ROOT, "checksums_output.csv"), row.names = FALSE)
