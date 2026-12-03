# curating-omics

A step-by-step tutorial that turns raw multi-omics cancer data into a curated,
machine-learning-ready tabular dataset. The twelve numbered scripts in `scripts/`
are both the lesson and the canonical build: run them end to end and they
produce the artifacts that the `omicscurated` data package ships.

## The written tutorial

`tutorial/` is a Quarto book (one chapter per script, with the reasoning behind
each step) that renders to HTML with a PDF download and to a standalone PDF:

```bash
cd tutorial && quarto render          # -> tutorial/_book/index.html + .pdf
```

It needs `quarto`, a LaTeX engine (`tinytex::install_tinytex()` if you have
none), and `arrow`. The results chapter reads snapshot copies of a real build
from `tutorial/_snapshots/`; refresh those after re-running the pipeline.

## Scope

Everything MLOmics distributes, curated uniformly:

- **4 omics modalities**: mRNA expression, miRNA expression, DNA methylation,
  copy-number variation.
- **20 datasets** (`scripts/00_config.R`, `COHORT_REGISTRY`):
  - subtype classification (6): Pan-cancer, GS-BRCA, GS-COAD, GS-GBM, GS-LGG, GS-OV
  - subtype clustering (9): ACC, KIRP, KIRC, LIHC, LUAD, LUSC, PRAD, THCA, THYM
  - omics imputation (5): Imp-BRCA, Imp-COAD, Imp-GBM, Imp-LGG, Imp-OV

Not every dataset ships every modality or every label; the pipeline fetches what
exists and records what it skipped in `logs/01_fetched_files.csv`. Restrict a
run with `COHORTS_INCLUDE` or `INCLUDE_PANCANCER` in the config without editing
the registry.

## What it builds

Per dataset, harmonised to a common sample space and written as Parquet:

| Artifact | Shape | Content |
|---|---|---|
| `<slug>_<modality>.parquet` | samples x features | one omics matrix, `sample_barcode` key column |
| `<slug>_clinical.parquet` | samples x variables | subtype, `OS.time`/`OS.event`, `PFI.time`/`PFI.event`, age, sex, stage, grade |
| `<slug>_multiomics.parquet` | samples x features | the modalities merged, columns prefixed `mrna_` / `mirna_` / `methy_` / `cnv_` |
| `<slug>_splits.parquet` | samples x 2 | one canonical stratified 5-fold assignment reused by every downstream tutorial |
| `<slug>_missingness.parquet` | samples x modalities | per-sample modality presence mask (written when the union exceeds the complete-case set) |
| `manifest.parquet` | one row per file | dimensions, SHA-256, source commit |

Two feature tiers:

- `artifacts/teaching/` - top 2000 features per modality by median absolute
  deviation. Small enough to ship inside an R package and to run a full
  benchmark on a laptop.
- `artifacts/standard/` - the fetched scale in full (MLOmics `Top`: 5000
  features per modality, 200 for miRNA; ANOVA-selected upstream). Deposited on
  Zenodo with a DOI; not committed here.

Set `SCALE <- "Original"` in the config to start from the full unfiltered
feature set instead (about 1.5-2 GB of download).

## Source data

All molecular and label data come from **MLOmics** (Cancer Multi-Omics
Benchmark), Hugging Face dataset `AIBIC/MLOmics`, CC-BY-4.0, pinned to commit
`4bfee25b...` in `scripts/00_config.R`. Survival, demographics, and stage come
from the **TCGA-CDR** pan-cancer clinical resource (Liu et al. 2018, Cell
173:400-416), joined by patient barcode. `01_fetch.R` warns if MLOmics `main`
has moved and always builds from the pinned commit; a TCGA-CDR checksum
mismatch aborts the build once `TCGA_CDR_SHA256` is filled.

## Run it

```bash
cd project-curating-omics
Rscript run_all.R
```

Needs R (>= 4.2) with `data.table`, `matrixStats`, `arrow`, `readxl` (or
`openxlsx`), `curl`. See `DEPENDENCIES.md`. First run downloads the pinned
MLOmics subset into `data/raw/` and caches it (roughly 300-500 MB at the `Top`
scale with Pan-cancer included); later runs are offline. The build is resumable:
delete `data/processed/<step>.rds` to rerun from that step onward.

Scripts assume the working directory is the repository root. Each sources
`scripts/00_config.R` and `scripts/_helpers.R`, reads `data/processed/<prev>.rds`,
and writes `data/processed/<this>.rds`; only `09_write.R` touches `artifacts/`.

## The twelve steps

| Script | Job |
|---|---|
| `01_fetch.R` | download the pinned MLOmics registry subset and TCGA-CDR, verify the commit, checksum the frozen inputs |
| `02_read.R` | read feature-by-sample CSVs, transpose to samples-by-features, parse TCGA barcodes, keep primary tumour samples, attach the positional label and keyed survival |
| `03_clinical.R` | build the clinical table: MLOmics subtype label joined to TCGA-CDR survival, age, sex, stage, grade |
| `04_align.R` | reconcile the sample sets across modalities into a complete-case cohort; keep the union plus a per-sample presence mask |
| `05_filter.R` | drop near-constant and high-missing features, then select the top features per modality for each tier |
| `06_transform.R` | verify the upstream per-feature z-scoring and record location/spread; leave matrices unchanged (leakage-free re-standardisation is the modelling tutorials' job) |
| `07_merge.R` | concatenate the modalities into one wide matrix with modality prefixes |
| `08_split.R` | assign a fixed-seed stratified 5-fold split on subtype, or on survival status where subtype is absent |
| `09_write.R` | write every artifact as Parquet for both tiers, then the manifest and `checksums_output.csv` |
| `10_anonymise.R` | replace the feature names of the cohorts whose MLOmics names are scrambled (GS/Imp-GBM, -LGG, -OV) by neutral ids `f00001...`; the MLOmics names go to `feature_map.parquet` |
| `11_tasks.R` | write `tasks.parquet`: which cohort serves classification, regression (age), survival (PFI, OS), clustering or imputation, with usable n, events and classes |

## Downstream

`omicscurated` (data package) wraps this build in `data-raw/build.R` and ships
the `teaching` tier as lazy data. It never re-curates: if a filter or transform
needs to change, it changes here, in a numbered script.
