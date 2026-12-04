# Earlier versions

Code of earlier stages, kept for the record. The current code does not use these files; use
[`../change_points/`](../change_points/), [`../dementia_v9/`](../dementia_v9/) and [`../cvd_v9/`](../cvd_v9/) instead.

| Folder | What it is |
|---|---|
| `cvd_2026-04/` | The first CVD change-point analysis (April 2026, on an earlier All of Us release, with polygenic risk scores). `00_prepare_data.R` merges the cohort with the risk scores and splits it 60/20/20. `step1_fused_lasso.R` (fused lasso per biomarker, `flam::flamCV`) and `step2_group_lasso.R` (change points shared by the biomarkers, `gglasso::cv.gglasso`) fit per-age logistic models, find the change points, cut age at them and fit a Cox model with a held-out C-index. `step3_sparse_group_lasso.R` and `fused_sgl.R` add the sparse group lasso. `cvd_2026-04/v2/` (April 9) and `cvd_2026-04/standard/` (April 28) hold two variants of steps 1 and 2. Inputs: `relax_prevent_cohort_time_prs.csv` and `prs_top100.tsv` (not in this repository) |
| `dementia_paper_2026-05/` | The dementia paper's three lines as first written (May 2026, earlier dementia cohort): `step1_fused_lasso.R`, `step2_group_lasso.R`, `step3_sparse_group_lasso.R`. Lines 1 and 2 of `../change_points/dementia_cp_08_compare.R` use their change-point code unchanged (copied into that script); its part A, for the dementia cohort, repeats the three lines as written |
