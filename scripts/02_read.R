## 02_read.R ---------------------------------------------------------------
## Read every fetched CSV. Omics matrices come in feature-by-sample; we
## transpose to sample-by-feature, parse the TCGA barcodes, and keep only the
## sample types we want. Positional label vectors and keyed survival tables are
## read alongside and carried by sample barcode.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

input_dir <- file.path(DIR_RAW, "mlomics-input")
reg <- active_cohorts()

read_one_cohort <- function(co) {
  base  <- sub("^GS-", "", sub("^Imp-", "", co$cohort))
  scale <- {
    avail <- trimws(strsplit(co$scales, ",", fixed = TRUE)[[1L]])
    if (SCALE %in% avail) SCALE else avail[[1L]]
  }
  dir <- file.path(input_dir, co$group, scale)

  ## --- omics ---
  omics <- list()
  sample_ids_by_mod <- list()
  for (m in MODALITIES) {
    f <- file.path(dir, mlomics_filename(base, MODALITY_TOKEN[[m]], scale, co$task))
    if (!file.exists(f)) next
    mat <- t(read_omics_csv(f))                 # samples x features
    bc  <- parse_barcode(rownames(mat))
    rownames(mat) <- bc$sample_barcode
    keep <- bc$sample_type_code %in% KEEP_SAMPLE_TYPES
    omics[[m]] <- mat[keep, , drop = FALSE]
    sample_ids_by_mod[[m]] <- rownames(omics[[m]])
  }
  if (length(omics) == 0L) return(NULL)

  ## MLOmics guarantees shared sample ordering across modalities; check it
  ## rather than trust it, because 04_align relies on it for the label join.
  ref_ids <- sample_ids_by_mod[[1L]]
  shared_order <- all(vapply(sample_ids_by_mod,
                             function(x) identical(x, ref_ids), logical(1)))

  ## --- positional label ---
  label <- NULL
  lf <- file.path(dir, sprintf("%s_label_num.csv", base))
  if (co$label != "none" && file.exists(lf)) {
    lv <- utils::read.csv(lf)[[1L]]
    ## the label is aligned to the pre-filter column order of the omics
    ## matrices. Re-read one matrix header to recover that order, then subset
    ## to the samples we kept.
    hdr <- names(data.table::fread(
      file.path(dir, mlomics_filename(base, MODALITY_TOKEN[[names(omics)[1L]]], scale, co$task)),
      nrows = 0, header = TRUE))[-1L]
    full_bc <- parse_barcode(hdr)$sample_barcode
    if (length(lv) != length(full_bc)) {
      warning(co$cohort, ": label length ", length(lv),
              " != samples ", length(full_bc), "; label dropped")
    } else {
      names(lv) <- full_bc
      label <- lv[rownames(omics[[1L]])]
    }
  }

  ## --- keyed survival ---
  surv <- NULL
  sf <- file.path(dir, sprintf("survival_%s.csv", base))
  if (isTRUE(co$survival) && file.exists(sf)) {
    s <- utils::read.csv(sf)
    names(s) <- tolower(names(s))
    s$sample_barcode <- parse_barcode(s$sample_name)$sample_barcode
    surv <- data.frame(
      sample_barcode = s$sample_barcode,
      os_event_mlomics = as.integer(s$event_observed),
      os_time_mlomics  = as.numeric(s$survival_times),
      stringsAsFactors = FALSE
    )
  }

  list(
    cohort = co$cohort, slug = co$slug, task = co$task,
    label_kind = co$label, scale = scale,
    shared_order = shared_order,
    omics = omics, label = label, survival = surv,
    barcodes = parse_barcode(rownames(omics[[1L]]))
  )
}

cohorts <- list()
for (i in seq_len(nrow(reg))) {
  ci <- read_one_cohort(reg[i, ])
  if (is.null(ci)) { log_step("no omics for ", reg$cohort[i], "; skipped"); next }
  cohorts[[ci$slug]] <- ci
  log_step(sprintf("%-12s %d modalities, %d samples%s",
                   ci$cohort, length(ci$omics), nrow(ci$omics[[1L]]),
                   if (!ci$shared_order) "  [!] modality sample order differs" else ""))
}

saveRDS(cohorts, step_file("02_omics"))
log_step("wrote ", step_file("02_omics"))
