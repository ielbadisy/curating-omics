## 00_config.R -----------------------------------------------------------------
## Shared configuration for the curation pipeline. Every script sources this
## first. No analysis happens here, only pinned versions, the cohort/modality
## registry, thresholds, and paths.

## -- pinned upstream sources -------------------------------------------------

## MLOmics: Cancer Multi-Omics Benchmark, Hugging Face dataset AIBIC/MLOmics.
## License CC-BY-4.0. Paper: Scientific Data 2025, s41597-025-05235-x.
## 8,314 samples, 32 cancer types, 4 omics modalities, 20 benchmark datasets.
MLOMICS_REPO   <- "https://huggingface.co/datasets/AIBIC/MLOmics"
MLOMICS_COMMIT <- "4bfee25b63781c5cce1acaf64f8cbf3d51f02b12"  # data unchanged upstream since 2026-07-21, verified 2026-08-28

## Once the frozen input subset is deposited on Zenodo, put the record URL here
## and 01_fetch.R will prefer it over Hugging Face.
ZENODO_INPUT_URL <- ""  # e.g. "https://zenodo.org/records/XXXXXXX/files/mlomics-input.tar.gz"

## TCGA-CDR: Liu et al. 2018, Cell 173(2):400-416, "An Integrated TCGA
## Pan-Cancer Clinical Data Resource". Supplemental Table S1. Covers every TCGA
## study, so one download serves all cohorts. Verify the checksum on first run
## and freeze it by filling TCGA_CDR_SHA256.
TCGA_CDR_URL    <- "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
TCGA_CDR_FILE   <- "TCGA-CDR-SupplementalTableS1.xlsx"
TCGA_CDR_SHA256 <- "ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a"  # verified 2026-08-28

## -- modalities ------------------------------------------------------------

## All four omics MLOmics distributes. Key = our short name, value = the token
## MLOmics uses in file names ("<DATASET>_<token>.csv").
MODALITY_TOKEN <- c(mrna = "mRNA", mirna = "miRNA", methy = "Methy", cnv = "CNV")
MODALITIES     <- names(MODALITY_TOKEN)

## -- cohort registry -----------------------------------------------------------

## Every MLOmics dataset. `group` is the folder under Main_Dataset/. `task` picks
## how the clinical table is built. `label` names the kind of categorical target
## the dataset ships (positional, one value per omics column, shared order):
##   subtype     -> molecular subtype, <DATASET>_label_num.csv
##   cancer_type -> 32-class tumour of origin, Pan-cancer_label_num.csv
##   none        -> no MLOmics label file; clinical target falls back to stage
## `survival` is TRUE when the dataset ships survival_<DATASET>.csv (keyed by
## sample). Where it is FALSE, survival still comes from TCGA-CDR by patient.
## `scales` lists the feature scales available on disk.
COHORT_REGISTRY <- rbind(
  data.frame(cohort = "Pan-cancer", group = "Classification_datasets/Pan-cancer", task = "classification", label = "cancer_type", survival = FALSE, scales = "Original"),
  data.frame(cohort = "GS-BRCA",    group = "Classification_datasets/GS-BRCA",    task = "classification", label = "subtype",     survival = FALSE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "GS-COAD",    group = "Classification_datasets/GS-COAD",    task = "classification", label = "subtype",     survival = FALSE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "GS-GBM",     group = "Classification_datasets/GS-GBM",     task = "classification", label = "subtype",     survival = FALSE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "GS-LGG",     group = "Classification_datasets/GS-LGG",     task = "classification", label = "subtype",     survival = FALSE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "GS-OV",      group = "Classification_datasets/GS-OV",      task = "classification", label = "subtype",     survival = FALSE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "ACC",  group = "Clustering_datasets/ACC",  task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "KIRP", group = "Clustering_datasets/KIRP", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "KIRC", group = "Clustering_datasets/KIRC", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "LIHC", group = "Clustering_datasets/LIHC", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "LUAD", group = "Clustering_datasets/LUAD", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "LUSC", group = "Clustering_datasets/LUSC", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "PRAD", group = "Clustering_datasets/PRAD", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "THCA", group = "Clustering_datasets/THCA", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  data.frame(cohort = "THYM", group = "Clustering_datasets/THYM", task = "clustering", label = "none", survival = TRUE, scales = "Original,Top,Aligned"),
  ## imputation folders ship the four matrices with induced missingness only:
  ## no label file, no survival file.
  data.frame(cohort = "Imp-BRCA", group = "Imputation_datasets/Imp-BRCA", task = "imputation", label = "none", survival = FALSE, scales = "Top"),
  data.frame(cohort = "Imp-COAD", group = "Imputation_datasets/Imp-COAD", task = "imputation", label = "none", survival = FALSE, scales = "Top"),
  data.frame(cohort = "Imp-GBM",  group = "Imputation_datasets/Imp-GBM",  task = "imputation", label = "none", survival = FALSE, scales = "Top"),
  data.frame(cohort = "Imp-LGG",  group = "Imputation_datasets/Imp-LGG",  task = "imputation", label = "none", survival = FALSE, scales = "Top"),
  data.frame(cohort = "Imp-OV",   group = "Imputation_datasets/Imp-OV",   task = "imputation", label = "none", survival = FALSE, scales = "Top"),
  stringsAsFactors = FALSE
)

## Short slug used in output file names: lower-case, no "gs-"/"imp-" dropped so
## the three imputation-vs-classification pairs stay distinct.
COHORT_REGISTRY$slug <- tolower(gsub("[^A-Za-z0-9]", "", COHORT_REGISTRY$cohort))

## The knobs below are only set if the calling session has not set them first,
## so a run can be scoped from outside with e.g.
##   COHORTS_INCLUDE <- "GS-LGG"; source("run_all.R")
## Each numbered script re-sources this file; the guards keep those overrides.

## Restrict a run without editing the registry (character vector of `cohort`
## values, or NULL for all). Handy while developing; leave NULL for the real
## build.
if (!exists("COHORTS_INCLUDE")) COHORTS_INCLUDE <- NULL

## Pan-cancer is 8,314 samples and dominates download size (hundreds of MB even
## at a reduced scale, and it ships Original only). Set FALSE to skip it.
if (!exists("INCLUDE_PANCANCER")) INCLUDE_PANCANCER <- TRUE

## -- feature scale and tiers -------------------------------------------------

## Which MLOmics scale to fetch as the working input:
##   "Top"      -> ANOVA-selected upstream (mRNA/Methy/CNV 5000, miRNA 200).
##                 Laptop-sized; the default.
##   "Original" -> full unfiltered feature set (about 1.5-2 GB of download).
## Pan-cancer and the imputation datasets only exist at one scale; 01_fetch.R
## falls back to whatever they ship. Guarded so a run can be scoped from outside.
if (!exists("SCALE")) SCALE <- "Top"

## Feature tiers written by 09_write.R. topk is applied per modality by median
## absolute deviation, after the QC cut in 05_filter.R. miRNA has few features,
## so min(topk, p) always applies.
TIERS <- list(
  teaching = list(topk = 2000L),   # small enough to ship inside an R package
  standard = list(topk = 5000L)    # the full fetched scale, effectively no cut
)

MIN_MAD             <- 1e-8   # drop features whose MAD is at or below this
MAX_FEATURE_MISSING <- 0.20   # drop features missing in more than 20% of samples

## -- sample selection ------------------------------------------------------

## TCGA sample type codes to keep. "01" primary solid tumour, "03" primary blood
## derived (leukaemia), "06" metastatic. MLOmics is already tumour-only; this is
## a guard, not a filter that should remove much.
KEEP_SAMPLE_TYPES <- c("01", "03")

## -- split -----------------------------------------------------------------

N_FOLDS <- 5L
SEED    <- 20260828L

## -- feature-name audit (10_anonymise.R) -------------------------------------------

## Cohorts whose MLOmics feature names do not belong to their values, in all four
## modalities (audit 2026-12-03, paper-01 R/audit_feature_names.R): known co-expression
## modules and miRNA clusters are uncorrelated, genomic neighbours share no CNV or
## methylation signal, sex is separated perfectly by autosomal-named genes while XIST
## is not. Values and sample alignment are intact, so the features are kept under
## neutral ids; the MLOmics names go to feature_map.parquet. Imp-* repeat the GS data.
SCRAMBLED_COHORTS <- c("GS-GBM", "GS-LGG", "GS-OV", "Imp-GBM", "Imp-LGG", "Imp-OV")

## -- label names (12_labels.R) --------------------------------------------------

## MLOmics codes subtypes 0..k per GS cohort; names from MLOmics "GS-Subtype labels.xlsx"
## (GitHub chenzRG/Cancer-Multi-Omics-Benchmark). Verified against biology on 2026-12-03:
## BRCA (ESR1 high in LumA/LumB, low in Her2/Basal), GBM (G-CIMP best survival). LGG is
## NOT verified: the sheet's IDHmut-codel (2) has the worst survival, the IDH-wildtype
## profile, so its names are withheld. COAD code 3 (n = 4) has no name in the sheet.
## OV is unchecked (its features are scrambled, see SCRAMBLED_COHORTS).
SUBTYPE_NAMES <- list(
  "GS-BRCA" = c("LumA", "Her2", "LumB", "Normal", "Basal"),
  "GS-COAD" = c("GI.CIN", "GI.MSI", "GI.GS"),
  "GS-GBM"  = c("Classical", "Proneural", "Mesenchymal", "G-CIMP", "Neural"),
  "GS-LGG"  = c("IDHmut-non-codel", "IDHwt", "IDHmut-codel"),
  "GS-OV"   = c("immunoreactive", "differentiated", "proliferative", "mesenchymal"))
SUBTYPE_VERIFIED <- c("GS-BRCA" = TRUE, "GS-COAD" = NA, "GS-GBM" = TRUE, "GS-LGG" = FALSE, "GS-OV" = NA)

## -- task views (11_tasks.R) ----------------------------------------------------

## A class smaller than 2 x N_FOLDS cannot reach every fold; it is dropped from
## the classification view. A survival endpoint needs MIN_EVENTS events to be
## offered. PFI is the primary endpoint: TCGA-CDR's notes sheet prefers PFI over
## OS "given the relatively short follow-up time"; OS stays available.
MIN_CLASS_N <- 2L * N_FOLDS
MIN_EVENTS  <- 20L
ENDPOINTS   <- c("PFI", "OS")
MIN_LABELLED <- 0.5   # share of samples with a non-missing outcome for a task to be offered

## -- paths ---------------------------------------------------------------------

if (!exists("PIPELINE_ROOT")) PIPELINE_ROOT <- normalizePath(getwd())
DIR_RAW   <- file.path(PIPELINE_ROOT, "data", "raw")
DIR_PROC  <- file.path(PIPELINE_ROOT, "data", "processed")
DIR_ART   <- file.path(PIPELINE_ROOT, "artifacts")
DIR_LOGS  <- file.path(PIPELINE_ROOT, "logs")
for (d in c(DIR_RAW, DIR_PROC, DIR_ART, DIR_LOGS,
            file.path(DIR_ART, names(TIERS)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

## The subset of the registry this run will process.
active_cohorts <- function() {
  reg <- COHORT_REGISTRY
  if (!INCLUDE_PANCANCER)          reg <- reg[reg$cohort != "Pan-cancer", ]
  if (!is.null(COHORTS_INCLUDE))   reg <- reg[reg$cohort %in% COHORTS_INCLUDE, ]
  reg
}

## Intermediate file passed from one step to the next.
step_file <- function(name) file.path(DIR_PROC, paste0(name, ".rds"))
