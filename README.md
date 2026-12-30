# Fish oil use, depression, and risk of incident psoriasis

R code for *Fish oil use, depression, and risk of incident psoriasis: a prospective cohort study in the UK Biobank*.

## How to run

Open `fish-oil-psoriasis.Rproj` in RStudio and place the [required files](data/README_data.md) in `data/raw/`. Install the analysis packages once.

```r
install.packages(c("dplyr", "stringr", "survival", "lubridate", "tableone",
                   "broom", "ggplot2", "MASS", "mice", "tibble"))
```

Run the full analysis from the repository root.

```r
source("run_pipeline.R")
```

For interactive analysis, run scripts 00–05 in order in the same R session. Then open the relevant analysis script and run it section by section.

## Analysis scripts

| Script | Analysis |
|---|---|
| 00_setup.R | Packages, output directories and adjustment sets |
| 01_follow_up.R | Incident psoriasis and follow-up time |
| 02_baseline_depression.R | Depression, antidepressant use and recent symptoms (S1) |
| 03_covariates.R | Demographic, lifestyle, clinical and genetic covariates |
| 04_food_frequency.R | Dietary intake and diet quality score |
| 05_analysis_dataset.R | Cohort linkage, inflammation score and fatty acids |
| 06_baseline_and_cox.R | Baseline characteristics, incidence, Cox models, interactions and centre clustering (1, 2, S3) |
| 07_fish_intake.R | Adjustment and stratification by fish intake (S4) |
| 08_cross_sectional.R | Logistic, ordinal and linear regression (S5–S7) |
| 09_mediation.R | Mediation on the log-hazard scale (3, 4, S10) |
| 10_multiple_imputation.R | Multiple imputation and pooled models (S2) |
| 11_absolute_risk.R | Mediation at 5 and 10 years (S8, S9, S11) |

Tables and plots are written to `results/tables/` and `results/figures/`. The full run records package versions in `results/sessionInfo.txt`. The lockfile records the test environment. For dependency tracking, install the targets package and run `targets::tar_make()` from the repository root.

## Data availability

UK Biobank participant data are available to approved researchers through UK Biobank. This repository contains analysis code and documentation only.
