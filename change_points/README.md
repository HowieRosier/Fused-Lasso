# Change points of biomarker effects with age

The change-point method, for any disease cohort on the All of Us Researcher Workbench: per-age effects of the
biomarkers, three lines that search them for ages at which an effect changes (line 3 is the main method, lines 1
and 2 are the baselines), a rule that sets the penalty, and a Cox evaluation of the change points. The scripts run
in R inside the Workbench. This folder holds code only; participant-level data stay in the Workbench.

The script names start with `dementia_cp_` because the method was first written for the dementia study; the
scripts serve every disease. The cohorts of the two studies so far are built in [`../dementia_v9/`](../dementia_v9/)
and [`../cvd_v9/`](../cvd_v9/).

## Scripts

| Script | Purpose |
|---|---|
| `cp_batch.R` | Many diseases in one run: 08 and 10 for every row of a disease table, and one summary table |
| `dementia_cp_08_compare.R` | Lines 1, 2 and 3 on the same per-age estimates, with the penalty set by rule 3 (main result and second tier) |
| `dementia_cp_10_cox.R` | Cox evaluation of each line's change points (run after 08 in the same R session) |
| `dementia_cp_07_tune.R` | One disease in detail: line 3, the per-age estimates and a figure, whether an effect varies with age, a jump or a gradual change. Also holds the functions that the other scripts use |
| `dementia_cp_13_sensitivity.R` | Line 3 under other settings, on grids fixed in advance: age grouping, penalty multiplier, fine-tuning |

Copy all five scripts to the home folder of an R app in the Workbench (08, 10 and 13 read functions from 07). Each
script starts with a settings card and a header that describes its rules, options and output. The scripts print
model-level results only (ages, coefficients, rates).

R packages: dplyr, tidyr, purrr, tibble, broom, sparsegl, gglasso, flam, survival (installed when missing).

## What the method does

1. **Per-age effects.** Participants are grouped by baseline age (one-year groups; neighbouring ages are merged
   until a group has at least 40 cases of the outcome). In each group a logistic model relates the outcome to the
   biomarkers jointly, each per SD, with adjustment. This gives an effect and a standard error per biomarker and
   age group.
2. **Change points.** Three lines search these effects for ages at which an effect jumps to a new level:
   - line 1: group lasso (the biomarkers change at shared ages), the change-point code of
     `../archive/dementia_paper_2026-05/step2_group_lasso.R`, unchanged;
   - line 2: fused lasso (each biomarker on its own), the change-point code of
     `../archive/dementia_paper_2026-05/step1_fused_lasso.R`, unchanged;
   - line 3: sparse group lasso, fine-tuned. The penalty is re-weighted step by step. At each stage the mixing
     weight and the penalty strength are chosen along the path by a BIC-type criterion,
     misfit + log(n) x (1.5 per change age + 1 per jump), scaled by a multiplier.
3. **Penalty multiplier (rule 3).** The smallest value on the grid 1.5, 2, 2.5, 3, ... (and the midpoint below the
   first passing value) at which line 3 reports a change point in at most 5% of 500 data sets simulated with no
   change. The scripts compute it from each cohort's own estimates; for dementia it was set once by the same rule,
   at 2.5. A second tier, the same rule with at most 10%, is reported after the main result. Change points are
   reported as found; nearby change points are not merged.
4. **Cox evaluation.** Each line's change points enter a Cox model in which a biomarker has its own effect between
   its change points; the model is compared with one whose effects are the same at every age.

## Settings: what may be changed

Settings are set in the R console before `source()`; the scripts themselves are not meant to be edited. Each script
starts with a settings card that sorts its settings into four groups:

1. **What to analyse**, chosen for each disease before looking at change points: the cohort file and its columns, the
   age range, `BIOMARKERS`, `ADJUST`, `COX_COVARIATES`.
2. **Method.** The main analysis uses fixed values: line 3 (`SEARCH <- "ft"`), the multiplier by rule 3 (dementia: 2.5),
   at least 40 cases per age group (`BIN_MIN_EVENTS`), the fine-tuning of line 3 (`FT_EPS0` 1, `FT_DECAY` 0.5,
   `FT_STAGES` 6) and no `MEASURED_ONLY`. With another value the run is a sensitivity or comparison run: the output
   prints "method settings: NOT those of the main analysis" with the change, and 07 records it in its log.
   `dementia_cp_13_sensitivity.R` runs the planned grids of these settings.
3. **Running**, with no effect on the change points: cores, number of simulated data sets, figures, output folders.
4. **Fixed**: everything else, including the weights, the criterion, rule 3 itself and the code of lines 1 and 2. A run
   that changes one of these settings stops, unless `ALLOW_FIXED <- TRUE` is set; the output then says that the method
   itself was changed.

A setting holds for one run and is cleared afterwards; `COHORT` and the cohort settings stay set for the R session.

## Running a disease cohort (`COHORT <- "custom"`)

The cohort can be one file per disease, or one file with several outcome columns. For each person the file needs:

| Column | Content |
|---|---|
| outcome | 1 = the disease after baseline, 0 = not. Empty = not analysed for this disease (for example, the disease was recorded before baseline). TRUE/FALSE also works |
| follow-up time | time from baseline to the outcome or to the end of follow-up |
| age | age at baseline |
| biomarkers | numeric, one column each (by default `sbp`, `bmi`, `ldlc`, `hdl`, `trig`) |
| adjustment columns | optional. A number column stays a number (rows with a missing value are left out); a text column becomes groups (missing = its own group; groups of fewer than 200 people are pooled). A column with one value only is not used |

A row is left out when its outcome is empty, its follow-up time is missing or not above 0, its age is outside
`AGE_MIN`-`AGE_MAX`, or a biomarker is missing. The scripts print how many rows each rule left out (a count of 1 to
20 is shown as `<=20`, and one more count is then hidden). No other row rule is applied, so the file should hold
the rows to analyse, with implausible values already removed: the dementia and CVD cohort scripts, for example, drop
LDL cholesterol of 400 mg/dL or more and triglycerides of 700 mg/dL or more when they build the cohort. Column names
used in the models must be plain names (letters, digits, `.` and `_`).

Settings that describe the file stay set for the R session: `COHORT <- "custom"`, `IN_CSV`, `OUTCOME`, and
optionally `TIME` (default `time2`), `AGE_COL` (`age`), `DISEASE` (a name used in the output), `AGE_MIN` (30),
`AGE_MAX` (79) and `OUT_DIR` (logs, tables and the rule-3 cache; default: the folder of `IN_CSV`). Settings of one
run: `BIOMARKERS` and `ADJUST` (07, 08, 13), and `COX_COVARIATES` (10; default: the `ADJUST` of the 08 run on the
same file and outcome).

The method is the same for every disease. The penalty multiplier is set by rule 3 on the disease's own per-age
estimates (main result at most 5% false alarm, second tier at most 10%); the age groups (at least 40 cases each) and
the fine-tuning settings are those of the main analysis.

### One disease

```r
COHORT <- "custom"; IN_CSV <- "~/cohorts/asthma.csv"; OUTCOME <- "asthma"; DISEASE <- "asthma"
PB <- c("sbp", "bmi", "ldlc", "hdl", "trig")
BIOMARKERS <- PB; ADJUST <- c("sex_at_birth", "statin"); source("~/dementia_cp_08_compare.R")   # lines 1-3, both tiers
BIOMARKERS <- PB; source("~/dementia_cp_10_cox.R")                                                # Cox, same covariates
BIOMARKERS <- PB; ADJUST <- c("sex_at_birth", "statin"); PRINT_PERAGE <- TRUE
source("~/dementia_cp_07_tune.R")                       # line 3 (with rule 3, the default for custom cohorts) in detail, with a figure
```

### Many diseases

`cp_batch.R` runs 08 and 10 for every row of a disease table and writes one summary table.

```r
DISEASES <- "~/diseases.csv"; source("~/cp_batch.R")      # results in ~/cp_batch/
```

The disease table is a CSV file with one row per disease; an empty cell takes the default.

| Column | Content |
|---|---|
| `disease` | short name, also the name of its output folder (required) |
| `file` | cohort file (required; several diseases may share one file) |
| `outcome` | 0/1 outcome column (required) |
| `time`, `age` | follow-up time and age columns (default `time2` and `age`) |
| `age_min`, `age_max` | ages at baseline used (default 30 and 79) |
| `biomarkers`, `adjust`, `cox_covariates` | columns separated by `;` (default: the five biomarkers; no adjustment; Cox covariates = `adjust`) |

```
disease,file,outcome,time,age,age_min,age_max,biomarkers,adjust,cox_covariates
asthma,~/cohorts/all.csv,asthma,fu_asthma,age,,,,sex_at_birth;statin,
gout,~/cohorts/all.csv,gout,fu_gout,age,40,79,sbp;bmi;hdl,sex_at_birth,
```

Options:

- `OUT_ROOT`: results folder (default `~/cp_batch`), with one folder per disease (`run.log` with the console
  output, `summary_row.csv`, tables, rule-3 cache) and `cp_batch_summary.csv`.
- `ROWS`: rows of the table to run, for example `1:50`. Several sessions may share `OUT_ROOT` if each runs other
  rows. Results from other machines: copy their disease folders into one `OUT_ROOT` and run the script there once
  more; it skips the diseases that are done and rebuilds the summary.
- `MIN_CASES`: a disease with fewer cases is skipped (default 1000).
- `RERUN`: `FALSE` (default) skips diseases already done or skipped, so an interrupted run can be started again;
  diseases that stopped with an error always run again.
- `N_CORES`: cores for rule 3 (default: all cores of the machine).
- `BIN_MIN_EVENTS` and `BIC_STRICT`: a sensitivity run over all diseases, with another number of cases per age group
  (main analysis: 40) or a multiplier set by hand (main analysis: rule 3; with `BIC_STRICT` set, rule 3 is not run, so
  there are no false-alarm rates and no second tier). The column `method` of the summary names the change, and the run
  needs its own `OUT_ROOT`: the script stops if `OUT_ROOT` holds results of other settings. Other settings of the
  method cannot be changed in the batch; the script stops if one is set in the session.

`cp_batch_summary.csv` has one row per disease:

| Column | Content |
|---|---|
| `status` | `done`, `skipped` (too few cases) or `error` with the message |
| `method` | `main analysis`, or the settings of a sensitivity run |
| `n`, `cases` | people and cases analysed (1 to 20 shown as `<=20`) |
| `multiplier`, `false_alarm` | penalty multiplier of the main result (rule 3) and its false-alarm rate |
| `change_ages`, `change_points` | line 3, main result: the change ages, and the ages of each biomarker |
| `multiplier_2`, `false_alarm_2`, `change_ages_2`, `change_points_2` | the same for the second tier |
| `line1`, `line2` | change points of lines 1 and 2 |
| `cox_bic_change_line3`, `cox_p_line3` | Cox model with line 3's change points against effects that stay the same at every age: BIC change (below 0 = better) and likelihood-ratio p (optimistic, as the change points were found in the same data) |
| `cox_bic_change_2`, `cox_bic_change_line1`, `cox_bic_change_line2` | the same BIC change for the second tier and for lines 1 and 2 |
| `cox_covariates`, `minutes` | covariates of the Cox models; runtime |

At the end the script prints how many diseases would show a change point by chance if none had a real change (the
sum of the diseases' false-alarm rates); no correction across diseases is applied.

Runtime: about 15 minutes per disease on 4 cores, most of it for rule 3; 200 diseases take about two days on one
4-core machine, less with more cores or with `ROWS` split over several machines.

## Notes

- The settings of the main analysis (age grouping, penalty multiplier, fine-tuning) were fixed before the
  corresponding results were seen; each script states its rules in the header.
- Follow the All of Us Data and Statistics Dissemination Policy when taking results out of the Workbench
  (no participant-level data; no counts of 1 to 20).
