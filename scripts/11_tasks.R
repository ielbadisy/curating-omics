## 11_tasks.R ------------------------------------------------------------------
## Task registry: which cohort serves which ML task, with which outcome, on how
## many usable samples. Reads only the clinical/splits artifacts of 09 (not the
## data/processed cache), writes artifacts/<tier>/tasks.parquet and adds it to
## the manifest and checksums_output.csv. No data are copied: a task view is
## built on demand from the cohort artifacts by the downstream loader, which
## applies exactly the rules recorded here.
##
## Tasks and outcomes:
##   classification  subtype (GS-*) or cancer type (Pan-cancer); classes with
##                   fewer than MIN_CLASS_N samples dropped
##   regression      age at diagnosis (TCGA-CDR)
##   survival        PFI (primary) and OS; time > 0, at least MIN_EVENTS events
##   clustering      reference = subtype where labelled, else PFI (log-rank)
##   imputation      Imp-* cohorts; complete matrices, the MCAR mask is the
##                   benchmark's job (MLOmics masks at 0.3/0.5/0.7)
## Imp-* cohorts repeat the GS-* samples, so they serve imputation only.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

reg <- active_cohorts()

row <- function(r, task, outcome, y, n_events = NA_integer_, n_classes = NA_integer_)
  data.frame(cohort = r$cohort, slug = r$slug, task = task, outcome = outcome,
             n = sum(!is.na(y)), n_events = n_events, n_classes = n_classes,
             min_class_n = if (task == "classification") MIN_CLASS_N else NA_integer_,
             stringsAsFactors = FALSE)

task_rows <- function(r, tier) {
  cli <- as.data.frame(arrow::read_parquet(file.path(DIR_ART, tier, paste0(r$slug, "_clinical.parquet"))))
  n <- nrow(cli); ok <- function(y) sum(!is.na(y)) >= MIN_LABELLED * n
  if (r$task == "imputation") return(row(r, "imputation", NA_character_, cli$sample_barcode))
  out <- list()
  lab <- r$label != "none" && ok(cli$subtype)
  if (lab) {
    tb <- table(cli$subtype); y <- ifelse(cli$subtype %in% names(tb)[tb >= MIN_CLASS_N], cli$subtype, NA)
    out$cls <- row(r, "classification", if (r$label == "cancer_type") "cancer_type" else "subtype",
                   y, n_classes = sum(tb >= MIN_CLASS_N))
  }
  if (ok(cli$age)) out$reg <- row(r, "regression", "age", cli$age)
  for (e in ENDPOINTS) {
    t <- cli[[paste0(e, ".time")]]; d <- cli[[paste0(e, ".event")]]
    use <- !is.na(t) & !is.na(d) & t > 0
    if (sum(d[use]) >= MIN_EVENTS && ok(ifelse(use, t, NA)))
      out[[e]] <- row(r, "survival", e, ifelse(use, t, NA), n_events = as.integer(sum(d[use])))
  }
  out$clu <- row(r, "clustering", if (lab) "subtype" else "PFI", cli$sample_barcode,
                 n_classes = if (lab) out$cls$n_classes else NA_integer_)
  do.call(rbind, out)
}

new_rows <- list()
for (tn in names(TIERS)) {
  tasks <- do.call(rbind, lapply(split(reg, seq_len(nrow(reg))), task_rows, tier = tn))
  tasks$primary <- tasks$task != "survival" | tasks$outcome == "PFI"
  tasks$feature_names <- ifelse(tasks$cohort %in% SCRAMBLED_COHORTS, "anonymised", "mlomics")
  rownames(tasks) <- NULL
  p <- file.path(DIR_ART, tn, "tasks.parquet")
  arrow::write_parquet(tasks, p)
  new_rows[[tn]] <- data.frame(tier = tn, cohort = "all", kind = "tasks", file = basename(p),
                               n_rows = nrow(tasks), n_cols = ncol(tasks), transform = NA_character_,
                               sha256 = sha256_file(p), mlomics_commit = MLOMICS_COMMIT)
  mp <- file.path(DIR_ART, tn, "manifest.parquet")
  m <- as.data.frame(arrow::read_parquet(mp))
  arrow::write_parquet(rbind(m[m$kind != "tasks", ], new_rows[[tn]]), mp)
  log_step(sprintf("tier '%s': %d task rows (%s)", tn, nrow(tasks),
                   paste(names(table(tasks$task)), table(tasks$task), sep = "=", collapse = " ")))
}

ck <- file.path(PIPELINE_ROOT, "checksums_output.csv")
m <- utils::read.csv(ck, stringsAsFactors = FALSE)
utils::write.csv(rbind(m[m$kind != "tasks", ], do.call(rbind, new_rows)), ck, row.names = FALSE)
log_step("wrote tasks.parquet for ", length(TIERS), " tiers")
