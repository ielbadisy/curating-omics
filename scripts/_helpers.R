## _helpers.R ----------------------------------------------------------------
## Small utilities shared by the numbered scripts. Kept deliberately short and
## dependency-light so the tutorial stays readable: this is not a package.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

## Read one MLOmics omics CSV: rows are features, first column is the feature id
## with a blank header, remaining columns are samples. Returns a numeric matrix
## with feature ids as row names.
read_omics_csv <- function(path) {
  dt <- data.table::fread(path, header = TRUE, showProgress = FALSE)
  feature_id <- as.character(dt[[1L]])
  m <- as.matrix(dt[, -1L])
  storage.mode(m) <- "double"
  rownames(m) <- feature_id
  m
}

## MLOmics writes barcodes with dots ("TCGA.CS.4938.01"). TCGA and TCGA-CDR use
## dashes. Convert, then split into the pieces we need.
mlomics_to_barcode <- function(x) gsub(".", "-", x, fixed = TRUE)

parse_barcode <- function(x) {
  bc <- mlomics_to_barcode(x)
  parts <- strsplit(bc, "-", fixed = TRUE)
  patient <- vapply(parts, function(p) paste(p[1:3], collapse = "-"), character(1))
  stype   <- vapply(parts,
                    function(p) if (length(p) >= 4L) substr(p[[4L]], 1L, 2L) else NA_character_,
                    character(1))
  data.frame(
    sample_barcode   = bc,
    patient_barcode  = patient,
    sample_type_code = stype,
    stringsAsFactors = FALSE
  )
}

## Column indices of the top-k features by median absolute deviation.
## m is samples x features.
mad_topk <- function(m, k) {
  v <- matrixStats::colMads(m, na.rm = TRUE)
  keep <- which(v > 0)
  keep[order(v[keep], decreasing = TRUE)][seq_len(min(k, length(keep)))]
}

## Fraction of missing values per column (feature).
col_missing_frac <- function(m) matrixStats::colMeans2(is.na(m))

## SHA-256 of a file. Uses the system tool on Linux and macOS; falls back to
## digest if present.
sha256_file <- function(path) {
  for (cmd in c("sha256sum", "shasum")) {
    bin <- Sys.which(cmd)
    if (nzchar(bin)) {
      args <- if (cmd == "shasum") c("-a", "256", path) else path
      out <- tryCatch(system2(bin, shQuote(args), stdout = TRUE, stderr = FALSE),
                      error = function(e) NULL)
      if (length(out)) return(sub("\\s.*$", "", out[[1L]]))
    }
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  stop("no sha256 backend: install digest or provide sha256sum/shasum")
}

## Checksum every file under a directory, recursively.
sha256_tree <- function(dir) {
  files <- list.files(dir, recursive = TRUE, full.names = TRUE)
  data.frame(
    path   = sub(paste0("^", normalizePath(dir), .Platform$file.sep), "", normalizePath(files)),
    bytes  = file.info(files)$size,
    sha256 = vapply(files, sha256_file, character(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

## Download a URL to a destination unless it is already there. curl handles the
## GDC and Zenodo redirects that download.file sometimes drops.
fetch_file <- function(url, dest, overwrite = FALSE) {
  if (file.exists(dest) && !overwrite) return(invisible(dest))
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  curl::curl_download(url, dest, mode = "wb", quiet = FALSE)
  invisible(dest)
}

## MLOmics omics file name for a (dataset, modality) at a given feature scale.
## The scale suffix differs by folder:
##   Original -> <BASE>_<Token>.csv
##   Top      -> <BASE>_<Token>_top.csv       (but imputation Top carries no suffix)
##   Aligned  -> <BASE>_<Token>_aligned.csv
## Label and survival files are scale-independent (<BASE>_label_num.csv,
## survival_<BASE>.csv).
mlomics_filename <- function(base, token, scale, task = NA_character_) {
  suffix <- switch(scale, Original = "", Top = "_top", Aligned = "_aligned", "")
  if (identical(task, "imputation")) suffix <- ""
  sprintf("%s_%s%s.csv", base, token, suffix)
}

## Write a samples x features matrix as Parquet with an explicit key column, so
## the row identity survives the round trip.
write_matrix_parquet <- function(m, path) {
  df <- data.frame(sample_barcode = rownames(m), m, check.names = FALSE)
  arrow::write_parquet(df, path)
  invisible(path)
}

log_step <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
