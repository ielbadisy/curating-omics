#!/usr/bin/env Rscript
## run_all.R -----------------------------------------------------------------
## Reproducible end-to-end build. Run from the repository root:
##   Rscript run_all.R
## Each step reads data/processed/<prev>.rds and writes data/processed/<this>.rds;
## only 09 writes to artifacts/. The build is resumable: delete the .rds files
## from the step you want to rerun onward.

PIPELINE_ROOT <- normalizePath(getwd())
stopifnot(dir.exists(file.path(PIPELINE_ROOT, "scripts")))

steps <- sprintf("%02d_%s", 1:12,
                 c("fetch", "read", "clinical", "align", "filter",
                   "transform", "merge", "split", "write", "anonymise", "tasks", "labels"))

t0 <- Sys.time()
for (s in steps) {
  message("\n===== ", s, " =====")
  source(file.path(PIPELINE_ROOT, "scripts", paste0(s, ".R")), echo = FALSE)
}
message("\nAll steps done in ",
        round(difftime(Sys.time(), t0, units = "mins"), 1), " min.")
message("Artifacts:   ", file.path(PIPELINE_ROOT, "artifacts"))
message("Checksums:   checksums_input.csv, checksums_output.csv")
