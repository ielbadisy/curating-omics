# Dependencies

R >= 4.2, and the following CRAN packages:

| Package | Used for |
|---|---|
| `data.table` | fast reading of the wide feature-by-sample CSVs |
| `matrixStats` | column MAD, means, SDs, missingness on large matrices |
| `arrow` | writing Parquet artifacts |
| `readxl` *(or `openxlsx`)* | reading the TCGA-CDR `.xlsx` |
| `curl` | downloads that follow the GDC and Zenodo redirects |
| `digest` *(optional)* | SHA-256 fallback where `sha256sum` is unavailable |

Install:

```r
install.packages(c("data.table", "matrixStats", "arrow", "readxl", "curl"))
```

## Pinning

This repo does not vendor an `renv.lock`; the reproducibility contract is the
pinned upstream data (`MLOMICS_COMMIT`, `TCGA_CDR_SHA256` in
`scripts/00_config.R`) plus `checksums_input.csv` and `checksums_output.csv`
written by the build. If you need bit-identical package versions, run
`renv::init()` after the first successful build and commit the lockfile.
