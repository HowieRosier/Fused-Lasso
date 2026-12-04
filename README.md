# Fused-Lasso: change points of biomarker effects with age

Ages at which the effect of a biomarker on disease risk changes, estimated on the All of Us Researcher Workbench
(Controlled Tier v9 data, C2025Q4R6). The code runs in R inside the Workbench; this repository holds code only.

## Start here

| To ... | Go to |
|---|---|
| run the method on other diseases, one at a time or many at once | [`change_points/`](change_points/): its README says what the cohort file needs, which settings may be changed, and how to run the batch script `cp_batch.R` |
| run the dementia study | [`dementia_v9/`](dementia_v9/) |
| run the CVD study (first MI or stroke) | [`cvd_v9/`](cvd_v9/) |
| look at earlier versions | [`archive/`](archive/) (not used by the current code) |

## Folders

| Folder | Content |
|---|---|
| `change_points/` | The method: five scripts used for every disease (line 3 and the two baselines, the penalty by rule 3, the Cox evaluation, sensitivity analyses, the batch script) |
| `dementia_v9/` | Dementia: cohort, further biomarkers, biomarker screen, and the run order of the dementia study |
| `cvd_v9/` | CVD: cohort and the run order of the CVD study |
| `archive/` | Earlier versions (April and May 2026) |

To run anything, copy the scripts to the home folder of an R app in the Workbench; the READMEs list which ones.
Results leave the Workbench only as model-level numbers, following the All of Us Data and Statistics Dissemination
Policy (no participant-level data; no counts of 1 to 20).
