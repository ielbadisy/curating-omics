## 12_labels.R ------------------------------------------------------------------
## Names for the integer-coded labels: GS-* subtype codes (SUBTYPE_NAMES, 00_config.R)
## and Pan-cancer cancer-type codes (TCGA-CDR `type`, matched by patient; must be 1:1).
## Writes artifacts/<tier>/labels.parquet: cohort, code, name, n, verified, source.
## `verified` FALSE withholds the name (name = NA); NA means not checked.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

cdr <- as.data.frame(readxl::read_excel(file.path(DIR_RAW, TCGA_CDR_FILE), 1))
reg <- active_cohorts(); reg <- reg[reg$label != "none", ]
ck  <- utils::read.csv(file.path(PIPELINE_ROOT, "checksums_output.csv"), stringsAsFactors = FALSE)

for (tn in names(TIERS)) {
  dir <- file.path(DIR_ART, tn)
  lab <- do.call(rbind, lapply(seq_len(nrow(reg)), function(i) {
    cli <- as.data.frame(arrow::read_parquet(file.path(dir, paste0(reg$slug[i], "_clinical.parquet"))))
    tb  <- table(cli$subtype); code <- names(tb); k <- as.integer(sub(".*_", "", code))
    if (reg$label[i] == "cancer_type") {
      ty <- cdr$type[match(cli$patient_barcode, cdr$bcr_patient_barcode)]
      m <- tapply(ty, cli$subtype, function(t) unique(stats::na.omit(t)))
      stopifnot("cancer-type codes must map 1:1 to TCGA-CDR types" =
                  all(lengths(m) == 1L) && !anyDuplicated(unlist(m)))
      return(data.frame(cohort = reg$cohort[i], code = code, name = unlist(m[code]), n = as.integer(tb),
                        verified = TRUE, source = "TCGA-CDR type by patient barcode"))
    }
    v <- SUBTYPE_VERIFIED[[reg$cohort[i]]]; nm <- SUBTYPE_NAMES[[reg$cohort[i]]][k + 1L]
    data.frame(cohort = reg$cohort[i], code = code, name = if (isFALSE(v)) NA_character_ else nm,
               n = as.integer(tb), verified = v, source = "MLOmics GS-Subtype labels.xlsx")
  }))
  rownames(lab) <- NULL
  p <- file.path(dir, "labels.parquet"); arrow::write_parquet(lab, p)
  row <- data.frame(tier = tn, cohort = "all", kind = "labels", file = basename(p), n_rows = nrow(lab),
                    n_cols = ncol(lab), transform = NA_character_, sha256 = sha256_file(p),
                    mlomics_commit = MLOMICS_COMMIT)
  mp <- file.path(dir, "manifest.parquet"); man <- as.data.frame(arrow::read_parquet(mp))
  arrow::write_parquet(rbind(man[man$kind != "labels", ], row), mp)
  ck <- rbind(ck[!(ck$tier == tn & ck$kind == "labels"), ], row)
  log_step(sprintf("tier '%s': %d labels (%d named)", tn, nrow(lab), sum(!is.na(lab$name))))
}
utils::write.csv(ck, file.path(PIPELINE_ROOT, "checksums_output.csv"), row.names = FALSE)
