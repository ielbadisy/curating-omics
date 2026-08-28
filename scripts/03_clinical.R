## 03_clinical.R -------------------------------------------------------------
## Build one clinical table per cohort. Categorical target comes from the
## MLOmics positional label; survival, demographics, and stage come from
## TCGA-CDR, joined by patient barcode. Where MLOmics also ships a keyed
## survival table we keep it and prefer TCGA-CDR, falling back per row.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

cohorts <- readRDS(step_file("02_omics"))

## -- load TCGA-CDR -------------------------------------------------------------
cdr_path <- file.path(DIR_RAW, TCGA_CDR_FILE)
read_cdr <- function(p) {
  na_str <- c("", "NA", "[Not Available]", "[Not Applicable]", "#N/A",
              "[Unknown]", "[Discrepancy]", "[Not Evaluated]")
  if (requireNamespace("readxl", quietly = TRUE)) {
    ## read every column as text: the CDR sheet has columns readxl guesses as
    ## logical from leading blanks then trips over (e.g. residual_tumor "R0").
    ## We coerce the handful of numeric columns ourselves below.
    return(suppressMessages(as.data.frame(
      readxl::read_excel(p, sheet = 1, na = na_str, col_types = "text",
                         .name_repair = "unique_quiet"))))
  }
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    d <- openxlsx::read.xlsx(p, sheet = 1)
    d[] <- lapply(d, function(x) { x[x %in% na_str] <- NA; x })
    return(d)
  }
  stop("install readxl or openxlsx to read ", TCGA_CDR_FILE)
}
cdr <- read_cdr(cdr_path)
names(cdr) <- tolower(names(cdr))
cdr_keep <- c("bcr_patient_barcode", "type",
              "age_at_initial_pathologic_diagnosis", "gender",
              "ajcc_pathologic_tumor_stage", "histological_grade",
              "os", "os.time", "pfi", "pfi.time", "dss", "dss.time")
cdr <- cdr[, intersect(cdr_keep, names(cdr)), drop = FALSE]
names(cdr)[names(cdr) == "age_at_initial_pathologic_diagnosis"] <- "age"
names(cdr)[names(cdr) == "gender"] <- "sex"
names(cdr)[names(cdr) == "ajcc_pathologic_tumor_stage"] <- "stage"
names(cdr)[names(cdr) == "histological_grade"] <- "grade"
cdr$age <- suppressWarnings(as.numeric(cdr$age))
for (v in c("os", "os.time", "pfi", "pfi.time", "dss", "dss.time")) {
  if (v %in% names(cdr)) cdr[[v]] <- suppressWarnings(as.numeric(cdr[[v]]))
}
cdr$sex <- tolower(as.character(cdr$sex))

make_subtype <- function(ci) {
  if (is.null(ci$label)) return(rep(NA_character_, nrow(ci$omics[[1L]])))
  if (ci$label_kind == "cancer_type") {
    ## 32-class tumour of origin; keep the integer code as a factor level.
    return(paste0("type_", as.integer(ci$label)))
  }
  ## molecular subtype: integer code, semantic names need MLOmics
  ## "GS-Subtype labels.xlsx" cross-reference (recorded as a TODO).
  paste0("subtype_", as.integer(ci$label))
}

clinical <- list()
for (slug in names(cohorts)) {
  ci  <- cohorts[[slug]]
  bc  <- ci$barcodes
  cli <- data.frame(
    sample_barcode  = bc$sample_barcode,
    patient_barcode = bc$patient_barcode,
    cohort          = ci$cohort,
    subtype         = make_subtype(ci),
    stringsAsFactors = FALSE
  )
  cli <- merge(cli, cdr, by.x = "patient_barcode", by.y = "bcr_patient_barcode",
               all.x = TRUE, sort = FALSE)

  ## unified survival columns: OS.time / OS.event (days, 1 = death)
  cli$OS.time  <- cli$os.time
  cli$OS.event <- cli$os
  cli$PFI.time  <- if ("pfi.time" %in% names(cli)) cli$pfi.time else NA_real_
  cli$PFI.event <- if ("pfi" %in% names(cli)) cli$pfi else NA_real_

  ## fold in MLOmics keyed survival where TCGA-CDR is missing
  if (!is.null(ci$survival)) {
    cli <- merge(cli, ci$survival, by = "sample_barcode", all.x = TRUE, sort = FALSE)
    fill <- is.na(cli$OS.time) & !is.na(cli$os_time_mlomics)
    cli$OS.time[fill]  <- cli$os_time_mlomics[fill]
    cli$OS.event[fill] <- cli$os_event_mlomics[fill]
    cli$os_time_mlomics <- cli$os_event_mlomics <- NULL
  }

  ## restore the omics sample order
  cli <- cli[match(bc$sample_barcode, cli$sample_barcode), , drop = FALSE]
  rownames(cli) <- NULL
  keep_cols <- c("sample_barcode", "patient_barcode", "cohort", "subtype",
                 "OS.time", "OS.event", "PFI.time", "PFI.event",
                 "age", "sex", "stage", "grade")
  clinical[[slug]] <- cli[, intersect(keep_cols, names(cli)), drop = FALSE]

  n_os <- sum(!is.na(clinical[[slug]]$OS.time))
  n_st <- sum(!is.na(clinical[[slug]]$subtype))
  log_step(sprintf("%-12s subtype: %d/%d   OS: %d/%d",
                   ci$cohort, n_st, nrow(cli), n_os, nrow(cli)))
}

saveRDS(clinical, step_file("03_clinical"))
log_step("wrote ", step_file("03_clinical"))
