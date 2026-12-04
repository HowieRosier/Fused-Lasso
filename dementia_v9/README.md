# Dementia change points on All of Us v9

The dementia study on the All of Us Controlled Tier v9 data (C2025Q4R6): the cohort, further biomarkers and the
biomarker screen. The change-point method itself (scripts 07, 08, 10, 13, its settings and how it works) is in
[`../change_points/`](../change_points/). This folder holds code only; participant-level data stay in the Workbench.

## Scripts in this folder

| Script | Purpose |
|---|---|
| `dementia_cp_02_v9_cohort.R` | Builds the cohort from the OMOP tables and writes two files: the wide file (ages 30-79) and the analysis set (ages 45-79) |
| `dementia_cp_11_extra_labs.R` | Adds 19 further biomarkers (heart rate, glucose, eGFR, blood count, liver panel and others) to the cohort files; the cohort itself is not rebuilt |
| `dementia_cp_12_panel.R` | Screen of the further biomarkers: each added to the five original ones on its own, and joint panels (uses the functions of `dementia_cp_07_tune.R`) |

## How to run

Copy these three scripts and the five scripts of [`../change_points/`](../change_points/) to the home folder of an R
app in the Workbench. The cohort scripts find the dataset and the billing project from the workspace.

```r
source("~/dementia_cp_02_v9_cohort.R")       # cohort files in ~/dementia_v9/
source("~/dementia_cp_11_extra_labs.R")      # adds the further biomarkers

# five original biomarkers
ADJUST <- c("sex_at_birth", "anti", "imp_bmi", "imp_ldlc", "imp_hdl", "imp_trig")
source("~/dementia_cp_08_compare.R"); source("~/dementia_cp_10_cox.R")

# six biomarkers (five + heart rate)
PB <- c("sbp", "bmi", "ldlc", "hdl", "trig", "hr")
BIOMARKERS <- PB; ADJUST <- c("sex_at_birth", "anti", paste0("imp_", PB[-1])); BIN_MIN_EVENTS <- 40; BIC_STRICT <- 2.5; RUN_ORIGINAL <- FALSE
source("~/dementia_cp_08_compare.R")
BIOMARKERS <- PB; source("~/dementia_cp_10_cox.R")
BIOMARKERS <- PB; ADJUST <- c("sex_at_birth", "anti", paste0("imp_", PB[-1])); BIN_MIN_EVENTS <- 40; SEARCH <- "ft"; BIC_C <- 2.5; NULL_SIMS <- 200; N_BOOT <- 0; PRINT_PERAGE <- TRUE
source("~/dementia_cp_07_tune.R")

source("~/dementia_cp_12_panel.R")           # screen and joint panels (about 2 h on 4 cores)
source("~/dementia_cp_13_sensitivity.R")     # settings grid (about 1 h on 4 cores)
```

Dementia is the default cohort of the change-point scripts (`COHORT` not set, or `COHORT <- "dementia"`). Its
penalty multiplier is 2.5, set once by rule 3 on the v9 estimates.

R packages: bigrquery, jsonlite and lubridate for the cohort scripts, and those of `../change_points/`.

## Notes

- Settings of the main analysis (age grouping, penalty multiplier, fine-tuning) and the rules of the screen were
  fixed before the corresponding results were seen; each script states its rules in the header.
- Follow the All of Us Data and Statistics Dissemination Policy when taking results out of the Workbench
  (no participant-level data; no counts of 1 to 20).
