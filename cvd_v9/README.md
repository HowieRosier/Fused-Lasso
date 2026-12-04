# CVD change points on All of Us v9

The CVD analysis uses the change-point scripts of the dementia analysis in [`../dementia_v9/`](../dementia_v9/),
run with `COHORT <- "cvd"`. This folder adds the CVD cohort. The outcome is the first acute myocardial infarction
(MI) or stroke after baseline, on the All of Us Controlled Tier v9 data (C2025Q4R6). The scripts run in R inside
the Researcher Workbench. This folder holds code only; participant-level data stay in the Workbench.

## Cohort (`cvd_cp_02_v9_cohort.R`)

- EHR participants with an outpatient visit. Index date = first SBP or serum creatinine after 2009 (index years
  2010-2018). Baseline t0 = index date + 1 year; follow-up starts at t0.
- New-onset design: a person is excluded if any record of an MI or a stroke of any type comes before t0. This
  includes old MI, stroke with bleeding, sequelae and 'history of' codes, in condition or observation records.
- Ages 30-79 at t0. Outcome = first acute MI or stroke code after t0; follow-up ends at that code or at the last
  outpatient visit.
- Labs: latest value in a window before t0. A missing value is filled with the median within race x sex at birth
  and flagged (`imp_<lab>`).
- Optional quick check, `PRIOR_CVD <- "broad"` (as in PREVENT, adults without known CVD): also excludes earlier
  coronary heart disease, coronary revascularization and heart failure, and writes a separate file
  (`cvd_v9_broad_analysis_<CDR>.csv`). The main analysis does not use it.

The header of the script lists every rule.

## Change points

The method is the one described in [`../dementia_v9/README.md`](../dementia_v9/README.md), line 3 (the fine-tuned
sparse group lasso) being the main method.

- Main biomarkers: SBP, BMI, LDL cholesterol, HDL cholesterol, triglycerides. Secondary biomarkers: SBP, BMI, HDL
  cholesterol, total cholesterol, creatinine. Per-age models adjust for sex at birth, antihypertensive and statin
  use, and the `imp_` flags.
- Penalty multiplier by rule 3: the smallest multiplier on the grid 1.5, 2, 2.5, 3, ... (and the midpoint below it)
  with which line 3 reports a change point in at most 5% of 500 data sets with no change. `dementia_cp_07_tune.R`
  computes it and keeps it in `~/cvd_v9/rule3_cache.csv`.
- Two tiers are reported: the main result (at most 5% false alarm) and a second tier (the same rule with at most 10%).
- Change points are reported as found; nearby change points are not merged.

## How to run

Copy `cvd_cp_02_v9_cohort.R` and the scripts of `../dementia_v9/` to the home folder of an R app in the Workbench.
The cohort script finds the dataset and the billing project from the workspace.

```r
## 1) cohort (about 2 min)
source("~/cvd_cp_02_v9_cohort.R")                     # ~/cvd_v9/cvd_v9_analysis_<CDR>.csv

## 2) main biomarkers: lines 1-3, Cox evaluation, then line 3 with its figure (about 20 min)
COHORT <- "cvd"; IN_CSV <- ""                         # COHORT and IN_CSV stay set for the R session
PB <- c("sbp", "bmi", "ldlc", "hdl", "trig")
ADJUST <- c("sex_at_birth", "anti", "statin", paste0("imp_", PB)); source("~/dementia_cp_08_compare.R")
source("~/dementia_cp_10_cox.R")
ADJUST <- c("sex_at_birth", "anti", "statin", paste0("imp_", PB)); SEARCH <- "ft"; NULL_SIMS <- 200; PRINT_PERAGE <- TRUE
source("~/dementia_cp_07_tune.R")

## 3) secondary biomarkers (about 15 min)
PS <- c("sbp", "bmi", "hdl", "tc", "crea")
BIOMARKERS <- PS; ADJUST <- c("sex_at_birth", "anti", "statin", paste0("imp_", PS)); source("~/dementia_cp_08_compare.R")
BIOMARKERS <- PS; source("~/dementia_cp_10_cox.R")

## 4) LDL check: no statin at baseline, measured LDL only (about 12 min)
d <- read.csv(sort(Sys.glob(path.expand("~/cvd_v9/cvd_v9_analysis_*.csv")), decreasing = TRUE)[1])
write.csv(d[d$statin == 0, ], path.expand("~/cvd_v9/sub_nostatin.csv"), row.names = FALSE); rm(d)
IN_CSV <- "~/cvd_v9/sub_nostatin.csv"; MEASURED_ONLY <- "ldlc"
ADJUST <- c("sex_at_birth", "anti", "imp_sbp", "imp_bmi", "imp_hdl", "imp_trig"); SEARCH <- "ft"; NULL_SIMS <- 200; PRINT_PERAGE <- TRUE
source("~/dementia_cp_07_tune.R")
IN_CSV <- ""

## 5) sensitivity of line 3 to its settings (about 2 h)
source("~/dementia_cp_13_sensitivity.R")

## optional quick check with the broad exclusion (about 15 min; line 3 only)
PRIOR_CVD <- "broad"; source("~/cvd_cp_02_v9_cohort.R")
IN_CSV <- "~/cvd_v9/cvd_v9_broad_analysis_C2025Q4R6.csv"
ADJUST <- c("sex_at_birth", "anti", "statin", paste0("imp_", PB)); SEARCH <- "ft"; NULL_SIMS <- 200; PRINT_PERAGE <- TRUE
source("~/dementia_cp_07_tune.R")
IN_CSV <- ""                                          # back to the main cohort file
```

Settings set in the console are cleared after each run of `dementia_cp_07_tune.R` (except `COHORT` and `IN_CSV`),
so they are set again before each call. `PRIOR_CVD` applies to one run of the cohort script only.

R packages: bigrquery, jsonlite, lubridate, dplyr, tidyr, purrr, tibble, broom, sparsegl, gglasso, flam, survival.

## Notes

- The study population is the same for every disease: people with no earlier record of the outcome disease. The
  broad exclusion is a quick check for CVD only, because each disease would need its own list of related conditions.
- The biomarkers, the adjustment set and the extraction rules were fixed before any CVD change point was seen.
- Follow the All of Us Data and Statistics Dissemination Policy when taking results out of the Workbench
  (no participant-level data; no counts of 1 to 20).
