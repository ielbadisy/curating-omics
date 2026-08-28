## 01_fetch.R ----------------------------------------------------------------
## Download the pinned MLOmics inputs and the TCGA-CDR clinical table, then
## checksum the frozen set. Everything downstream reads only from
## data/raw/mlomics-input/ and data/raw/<TCGA_CDR_FILE>.

if (sys.nframe() == 0L) PIPELINE_ROOT <- normalizePath(getwd())
source(file.path(PIPELINE_ROOT, "scripts", "00_config.R"))
source(file.path(PIPELINE_ROOT, "scripts", "_helpers.R"))

input_dir <- file.path(DIR_RAW, "mlomics-input")
dir.create(input_dir, showWarnings = FALSE, recursive = TRUE)

## -- fast path: a Zenodo deposit of the exact input subset -------------------
if (nzchar(ZENODO_INPUT_URL)) {
  tarball <- file.path(DIR_RAW, basename(ZENODO_INPUT_URL))
  fetch_file(ZENODO_INPUT_URL, tarball)
  utils::untar(tarball, exdir = input_dir)
  log_step("restored MLOmics input from Zenodo: ", ZENODO_INPUT_URL)
} else {

  ## -- verify the commit is the one we pinned -------------------------------
  ref_json <- tryCatch(
    readLines(paste0("https://huggingface.co/api/datasets/AIBIC/MLOmics/refs"), warn = FALSE),
    error = function(e) NULL
  )
  if (!is.null(ref_json)) {
    head_sha <- sub('.*"targetCommit":"([0-9a-f]{40})".*', "\\1", paste(ref_json, collapse = ""))
    if (!identical(head_sha, MLOMICS_COMMIT)) {
      warning("MLOmics main is now ", head_sha, ", not the pinned ", MLOMICS_COMMIT,
              ". The build still uses the pinned commit via resolve URLs.")
    }
  }

  resolve_url <- function(group, scale, file) {
    paste(MLOMICS_REPO, "resolve", MLOMICS_COMMIT,
          "Main_Dataset", group, scale, file, sep = "/")
  }

  ## scale actually available for a cohort, honouring the SCALE preference
  pick_scale <- function(scales_csv) {
    avail <- trimws(strsplit(scales_csv, ",", fixed = TRUE)[[1L]])
    if (SCALE %in% avail) SCALE else avail[[1L]]
  }

  reg <- active_cohorts()
  fetched <- list()
  for (i in seq_len(nrow(reg))) {
    co <- reg[i, ]
    scale <- pick_scale(co$scales)
    dest_dir <- file.path(input_dir, co$group, scale)
    dir.create(dest_dir, showWarnings = FALSE, recursive = TRUE)

    ## the dataset basename in file names: GS-BRCA -> BRCA, Imp-LGG -> LGG,
    ## Pan-cancer -> Pan-cancer
    base <- sub("^GS-", "", sub("^Imp-", "", co$cohort))

    ## omics matrices, one per modality that exists
    for (m in MODALITIES) {
      fn <- mlomics_filename(base, MODALITY_TOKEN[[m]], scale, co$task)
      ok <- tryCatch({ fetch_file(resolve_url(co$group, scale, fn),
                                  file.path(dest_dir, fn)); TRUE },
                     error = function(e) FALSE)
      fetched[[length(fetched) + 1L]] <- data.frame(
        cohort = co$cohort, scale = scale, file = fn, kind = m, ok = ok)
      if (!ok) log_step("skip (absent upstream): ", co$cohort, " ", m)
    }

    ## positional categorical label
    if (co$label != "none") {
      fn <- sprintf("%s_label_num.csv", base)
      ok <- tryCatch({ fetch_file(resolve_url(co$group, scale, fn),
                                  file.path(dest_dir, fn)); TRUE },
                     error = function(e) FALSE)
      fetched[[length(fetched) + 1L]] <- data.frame(
        cohort = co$cohort, scale = scale, file = fn, kind = "label", ok = ok)
    }

    ## keyed survival table
    if (isTRUE(co$survival)) {
      fn <- sprintf("survival_%s.csv", base)
      ok <- tryCatch({ fetch_file(resolve_url(co$group, scale, fn),
                                  file.path(dest_dir, fn)); TRUE },
                     error = function(e) FALSE)
      fetched[[length(fetched) + 1L]] <- data.frame(
        cohort = co$cohort, scale = scale, file = fn, kind = "survival", ok = ok)
    }
    log_step("fetched ", co$cohort, " (", scale, ")")
  }
  fetched <- do.call(rbind, fetched)
  utils::write.csv(fetched, file.path(DIR_LOGS, "01_fetched_files.csv"), row.names = FALSE)
}

## -- TCGA-CDR --------------------------------------------------------------
cdr_path <- file.path(DIR_RAW, TCGA_CDR_FILE)
fetch_file(TCGA_CDR_URL, cdr_path)
cdr_sha <- sha256_file(cdr_path)
if (nzchar(TCGA_CDR_SHA256) && !identical(cdr_sha, TCGA_CDR_SHA256)) {
  stop("TCGA-CDR checksum mismatch: got ", cdr_sha, ", expected ", TCGA_CDR_SHA256)
}
if (!nzchar(TCGA_CDR_SHA256)) {
  log_step("record this in 00_config.R as TCGA_CDR_SHA256: ", cdr_sha)
}

## -- freeze the inputs ---------------------------------------------------------
ck <- sha256_tree(input_dir)
ck <- rbind(ck, data.frame(path = TCGA_CDR_FILE,
                           bytes = file.info(cdr_path)$size,
                           sha256 = cdr_sha))
ck$mlomics_commit <- MLOMICS_COMMIT
utils::write.csv(ck, file.path(PIPELINE_ROOT, "checksums_input.csv"), row.names = FALSE)
log_step("input frozen: ", nrow(ck), " files, checksums_input.csv written")
