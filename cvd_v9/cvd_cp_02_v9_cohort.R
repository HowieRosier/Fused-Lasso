## =============================================================================
## cvd_cp_02_v9_cohort.R
## CVD change-point analysis -- cohort on the current All of Us data (v9, C2025Q4R6).
##
## Design (from Ziye's CVD cohort, the "relax cohort" of the manuscript notes, with the changes below):
##   EHR participants with an outpatient visit (9202); no record of an MI or a stroke of any type before 2010 (as for t0 below);
##   index date = first SBP / first serum creatinine after 2009, Ziye's rule: same calendar year -> the later date;
##     only one of the two -> that one; more than 365 days apart -> the earlier; otherwise the later; index year 2010-2018;
##   landmark t0 = index date + 1 year: the year around the index date gives the baseline values, follow-up starts at t0;
##   no record of an MI or a stroke of any type before t0 (person level: any MI / stroke code, old MI included, stroke with bleeding,
##     sequelae and late effects, 'history of' codes in condition or observation records), so events in the first year are not counted;
##     heart failure, angina and revascularization are not exclusions (only the outcome diseases, as in Ziye's definition);
##   labs = latest value in [index - 1 y, t0] for SBP and creatinine, [index - 3 y, t0] for BMI and lipids; several values
##     at that same time are averaged; a missing lab is filled with the median within race x sex at birth (imp_<lab> = 1);
##   eGFR from creatinine (CKD-EPI 2021, no race term), age at t0, sex at birth;
##   age 30-79 at t0; SBP 90-200, TC 130-320, HDL 20-100, BMI 18.5-<40 (Ziye's ranges), eGFR 15-140 (the PREVENT range),
##     LDL and TG above 0 and below 400 / 700 (the dementia cohort's upper limits);
##   CVD = first acute MI or stroke code below the roots after t0 (ischemic / unspecified stroke; codes of stroke with bleeding
##     that are not below the roots exclude a person when recorded before t0 but are not an outcome event; section 1 lists the
##     bleeding codes that are below the roots); time2 = years from t0 to that code, else to the last outpatient visit; time2 > 0;
##     covariates = any record on or before t0.
## Optional quick check (PRIOR_CVD <- "broad", like PREVENT: adults without known CVD): before t0 also any record of coronary heart
##   disease (standard condition codes named 'Ischemic heart disease', 'Coronary arteriosclerosis' or 'Angina pectoris' and every
##   code below them), of a coronary bypass / stent / angioplasty (status or history codes, by name) or of heart failure ('Heart
##   failure' and every code below it) excludes; never an outcome event. Written as cvd_v9_broad_analysis_<CDR>.csv, so the main
##   file stays as it is. The main analysis keeps PRIOR_CVD = "narrow" (only the outcome diseases).
## Changes from the original CVD cohort code:
##   1. MI and stroke include all descendant codes (concept_ancestor). Stroke roots: Ziye's 4310996, cerebral infarction
##      (443454) and cerebrovascular accident (381316). A root whose name is not an MI / stroke name is left out (section 1).
##      Codes of old, healed or silent MI and of sequelae count for the exclusion, not as new events;
##   2. "no MI or stroke before index" is checked per person (the old row-level filter kept a person with an earlier
##      event whenever a later record existed), and also uses stroke with bleeding, sequelae / late effects and 'history of'
##      codes (standard SNOMED concepts chosen by name, plus the codes below the bleeding-stroke names; family history,
##      traumatic bleeds, heat stroke and newborn conditions left out);
##   3. lab windows end at t0 (the old code took the latest value at any time after the window start);
##   4. the latest NON-missing value is used;
##   5. creatinine: standard LOINC / SNOMED serum, plasma or blood codes chosen by name (as dementia_cp_11_extra_labs.R),
##      mass and molar codes; values 0.2-20 are mg/dL, values 30-1770 are umol/L (divided by 88.4); records in mmol/L
##      and other values are not used; SBP, BMI and lipid codes as dementia_cp_02_v9_cohort.R;
##   6. TC and HDL need not come from the same day; each lab has its own latest value;
##   7. missing labs are filled (dementia design) rather than dropping the person; imp_<lab> marks them;
##   8. diabetes with descendants; smoking = a current or former smoking status; antihypertensives = ATC C02, C03,
##      C07, C08, C09; statins = ATC C10AA;
##   9. no genetic-data requirement; the follow-up visit rule is replaced by the landmark (follow-up must pass t0).
##
## Fixed before any CVD change point is seen (the analysis scripts use these):
##   main biomarkers      sbp, bmi, ldlc, hdl, trig   (the dementia paper's five)
##   secondary biomarkers sbp, bmi, hdl, tc, crea     (the five of Ziye's CVD manuscript)
##   per-age models adjust for sex at birth, antihypertensive and statin use, and the imp_ flags of the biomarkers.
##
## Participant-level files go only to this workspace's bucket; the console shows aggregates only, and
## participant counts of 1-20 never print, directly or by subtraction.
## =============================================================================

## Settings. Edit here, or set them in the console before source().
if (!exists("CDR"))  CDR  <- ""    # "" = the latest All of Us CDR attached (C2025Q4R6 here); or a full path
if (!exists("SAVE")) SAVE <- TRUE  # write the cohort file to the workspace bucket
if (!exists("IMPUTE")) IMPUTE <- "median"  # missing labs: "median" (main) or "mean" (sensitivity)
if (!exists("INVENTORY")) INVENTORY <- TRUE  # section 1: list the MI / stroke and creatinine codes in use (two extra scans)
INV_ON <- isTRUE(INVENTORY); rm(INVENTORY)   # applies to this run only
if (!exists("PRIOR_CVD")) PRIOR_CVD <- "narrow"  # earlier CVD that excludes: "narrow" (main) = MI or stroke; "broad" (quick check) = also CHD, revascularization, heart failure
if (!isTRUE(PRIOR_CVD %in% c("narrow", "broad"))) stop('PRIOR_CVD must be "narrow" or "broad".', call. = FALSE)
BROAD_ON <- identical(PRIOR_CVD, "broad"); rm(PRIOR_CVD)   # applies to this run only

t0_run <- Sys.time()
options(width = 160, scipen = 999, warn = 1)
for (p in c("jsonlite", "bigrquery", "dplyr", "lubridate")) {
  if (!requireNamespace(p, quietly = TRUE)) utils::install.packages(p, quiet = TRUE)
}
suppressPackageStartupMessages({ library(dplyr); library(lubridate) })

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
hdr <- function(s) cat("\n==================== ", s, " ====================\n", sep = "")
## AoU dissemination rule: no participant count of 1-20 may leave the Workbench, including counts that could be
## recovered by subtracting printed numbers. msk() hides 1-20; part_mask() also hides the next-smallest cell of a
## table whose total is printed; chain_mask() hides a step that differs from the last printed step by 1-20.
SMALL <- function(n) !is.na(n) & n >= 1 & n <= 20
msk <- function(n) vapply(suppressWarnings(as.numeric(n)), function(v)
  if (is.na(v)) "NA" else if (v >= 1 && v <= 20) "<=20" else format(round(v), big.mark = ",", trim = TRUE), character(1))
part_mask <- function(cells) {
  cells <- as.numeric(cells); cells[is.na(cells)] <- 0; hide <- SMALL(cells)
  while (any(hide) && (sum(hide) == 1 || SMALL(sum(cells[hide]))) && any(!hide & cells > 0)) {
    cand <- which(!hide & cells > 0); hide[cand[which.min(cells[cand])]] <- TRUE
  }
  ifelse(hide, ifelse(SMALL(cells), "<=20", "hidden"), msk(cells))
}
chain_mask <- function(n) {
  out <- character(length(n)); last <- NA
  for (k in seq_along(n)) {
    if (SMALL(n[k])) out[k] <- "<=20"
    else if (!is.na(last) && SMALL(abs(last - n[k]))) out[k] <- "~above (1-20)"
    else { out[k] <- msk(n[k]); last <- n[k] }
  }
  out
}
exact_shown <- function(x) !grepl("<=|1-20|hidden", x)
pct <- function(k, n, shown) if (exact_shown(shown) && n > 0) sprintf("(%4.1f%%)", 100 * k / n) else ""
sq <- function(x) gsub("'", "\\\\'", x)
sh <- function(cmd, args = character(), err = TRUE) {
  if (!nzchar(Sys.which(cmd))) return(structure(character(), status = 127L))
  tryCatch(suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = err)),
           error = function(e) structure(paste("ERROR:", conditionMessage(e)), status = 1L))
}
ok <- function(x) { s <- attr(x, "status"); is.null(s) || identical(as.integer(s), 0L) }

## ---- 0. workspace, data, billing ---------------------------------------------------
hdr("0. Setup")
cat("  script:             cvd_cp_02_v9_cohort.R, version 2.1 (2026-12-04: optional broad exclusion; the main cohort is as in version 2)\n")
ctx_file <- path.expand("~/.workbench/context.json")
ctx <- if (file.exists(ctx_file)) tryCatch(jsonlite::fromJSON(ctx_file, simplifyVector = FALSE), error = function(e) NULL)
BILLING <- Sys.getenv("GOOGLE_PROJECT")
if (!nzchar(BILLING)) BILLING <- as.character(ctx$workspace$googleProjectId %||% "")
if (!nzchar(BILLING)) BILLING <- Sys.getenv("GOOGLE_CLOUD_PROJECT")
if (!nzchar(BILLING)) { g <- sh("gcloud", c("config", "get-value", "project"), err = FALSE); g <- trimws(tail(g[nzchar(trimws(g))], 1)); if (ok(g) && length(g)) BILLING <- g }
if (!nzchar(BILLING)) stop("No billing project found (~/.workbench/context.json missing). Run this inside a Workbench 2.0 app.")

res <- list()
if (nzchar(Sys.which("wb"))) {
  res <- tryCatch(jsonlite::fromJSON(paste(sh("wb", c("resource", "list", "--format=json"), err = FALSE), collapse = "\n"),
                                     simplifyVector = FALSE), error = function(e) list())
  if (is.list(res) && !is.null(res$resources)) res <- res$resources
}
is_bq <- function(r) grepl("BQ_DATASET|BIG_?QUERY_DATASET", r$resourceType %||% "") && !is.null(r$projectId) && !is.null(r$datasetId)
BQ_PATHS <- vapply(Filter(is_bq, res), function(r) paste0(r$projectId, ".", r$datasetId), "")
resolve_res <- function(id) {
  for (flag in c("--id=", "--name=")) {
    p <- sh("wb", c("resource", "resolve", paste0(flag, id)), err = FALSE)
    p <- trimws(p[nzchar(trimws(p))])
    if (ok(p) && length(p)) return(tail(p, 1))
  }
  NA_character_
}
own <- function(r) { st <- toupper(as.character(r$stewardshipType %||% "")); !nzchar(st) || st == "CONTROLLED" }
BUCKETS <- unlist(lapply(Filter(function(r) grepl("GCS_BUCKET", r$resourceType %||% "") && own(r), res), function(r) {
  b <- if (!is.null(r$bucketName)) r$bucketName else resolve_res(as.character(r$id %||% r$name %||% ""))
  if (is.na(b) || !nzchar(b)) NULL else sub("/+$", "", if (startsWith(b, "gs://")) b else paste0("gs://", b))
}))
if (nzchar(Sys.getenv("WORKSPACE_BUCKET"))) BUCKETS <- unique(c(BUCKETS, sub("/+$", "", Sys.getenv("WORKSPACE_BUCKET"))))
BUCKETS <- BUCKETS[!grepl("^gs://(vwb|fc)-aou-datasets", BUCKETS)]

cat("  billing project:   ", BILLING, "\n")
cat("  attached datasets: ", if (length(BQ_PATHS)) paste(BQ_PATHS, collapse = ", ") else "<none found>", "\n")
cat("  buckets:           ", if (length(BUCKETS)) paste(BUCKETS, collapse = ", ") else "<none found>", "\n")
if (!nzchar(CDR)) {
  hit <- BQ_PATHS[grepl("\\.C[0-9]{4}Q[0-9]R[0-9]+$", BQ_PATHS)]
  hit <- hit[order(sub("^.*\\.", "", hit), decreasing = TRUE)]
  if (!length(hit)) stop("No All of Us CDR dataset (named like C2025Q4R6) is attached to this workspace.", call. = FALSE)
  CDR <- hit[1]
}
CDR_ID <- sub("^.*\\.", "", CDR)
PR <- strsplit(CDR, ".", fixed = TRUE)[[1]]
cat("  CDR used:          ", CDR, "\n")

tab_exists <- function(path, table) {
  pp <- strsplit(path, ".", fixed = TRUE)[[1]]
  tryCatch(isTRUE(bigrquery::bq_table_exists(bigrquery::bq_table(pp[1], pp[2], table))), error = function(e) FALSE)
}
HAS_CRIT <- tab_exists(CDR, "cb_criteria")
if (tab_exists(CDR, "cb_search_person")) {
  EHR_SQL <- sprintf("SELECT person_id FROM `%s.cb_search_person` WHERE has_ehr_data = 1", CDR)
  EHR_SRC <- "cb_search_person.has_ehr_data = 1 (as in the paper)"
} else {
  idx <- BQ_PATHS[startsWith(sub("^.*\\.", "", BQ_PATHS), paste0(CDR_ID, "_index"))]
  if (!length(idx)) {
    ds <- tryCatch(bigrquery::bq_project_datasets(PR[1]), error = function(e) list())
    nm <- vapply(ds, function(d) d$dataset %||% "", "")
    nm <- sort(nm[startsWith(nm, paste0(CDR_ID, "_index"))], decreasing = TRUE)
    if (length(nm)) idx <- paste0(PR[1], ".", nm[1])
  }
  if (length(idx) && tab_exists(idx[1], "T_ENT_person")) {
    EHR_SQL <- sprintf("SELECT id AS person_id FROM `%s.T_ENT_person` WHERE has_ehr_data = TRUE", idx[1])
    EHR_SRC <- paste0(idx[1], ".T_ENT_person.has_ehr_data")
  } else {
    EHR_SQL <- sprintf("SELECT person_id FROM `%s.person`", CDR)
    EHR_SRC <- "NONE: no has-EHR flag found, all persons kept"
  }
}
cat("  concept sets:       MI / stroke and diabetes with all descendants; SBP / BMI / lipids via ",
    if (HAS_CRIT) "cb_criteria paths (as dementia 02)" else "concept_ancestor", "; creatinine by name; drugs via ATC\n", sep = "")
cat("  has-EHR filter:    ", EHR_SRC, "\n")
cat("  missing labs:       race x sex-at-birth", IMPUTE, "\n")
cat("  earlier CVD that excludes:", if (BROAD_ON) "BROAD (quick check): MI, stroke, coronary heart disease, revascularization, heart failure" else
    "MI or stroke (main analysis)", "\n")

## ---- 1. concept sets ---------------------------------------------------------------
## diabetes, smoking and the SBP / BMI / lipid codes: exactly as dementia_cp_02_v9_cohort.R (see its notes)
CS <- list(
  diabetes   = list(d = "condition", ids = c(192279, 195771, 201254, 201820, 201826, 37016349, 37016354, 37017432, 37311673,
                                             376065, 376112, 376683, 376979, 378743, 4008576, 4024659, 4029423, 4034964, 4044391,
                                             4058243, 4082346, 4159742, 4174977, 4175440, 4193704, 4221495, 4226121, 42536605,
                                             4311629, 4311708, 435216, 43530656, 43530689, 43530690, 43531578, 442793, 443412,
                                             443727, 443730, 443731, 443732, 45757277, 45757363, 45757435)),
  sbp        = list(d = "measurement", ids = c(21490853, 21492239, 3004249, 3028737),
                    add = c(4152194, 3018586, 4232915, 3035856, 3009395, 4354252)),
  bmi        = list(d = "measurement", ids = c(3038553, 36304833), add = c(4245997, 44783982)),
  tc         = list(d = "measurement", ids = c(3027114, 3049873), add = c(4299360)),
  hdl        = list(d = "measurement", ids = c(3007070, 3013473, 3053286), add = c(4042059)),
  ldl        = list(d = "measurement", ids = c(3009966, 3028288, 3028437, 3035899, 3053341, 4012479), add = c(3035009)),
  trig       = list(d = "measurement", ids = c(3022192, 4032789), add = c(4017787, 3022038, 3027997, 3007943)),
  smoker     = list(d = "observation", ids = c(43054909))
)
## outcome: roots and all their descendants; a root is used only if its name in this CDR is an MI / stroke name
CVD_ROOTS <- list(mi = c(4329847), stroke = c(4310996, 443454, 381316))
ROOT_PAT  <- c(mi = "myocardial infarction", stroke = "stroke|cerebrovascular accident|cerebral infarction")
## codes in the sets that mark a past event: they exclude the person when recorded before t0 but are not a new event
EV_EXC <- "\\bold\\b|histor|healed|sequela|late effect|silent|asymptomatic|recovery phase|aftercare|follow-up|screening"
## other codes that record an earlier MI or stroke (not below the roots): stroke with bleeding, sequelae / late effects, 'history of'.
## Standard SNOMED concepts of the condition or observation domain chosen by name (PAST_INC, not PAST_EXC), plus the standard codes
## below the bleeding-stroke names (PAST_BLEED; not below 'intracranial hemorrhage', which also covers subdural bleeds), again not
## PAST_EXC. They exclude a person when recorded before t0 and are never a new event.
PAST_INC <- paste0("(cerebral|intracerebral|subarachnoid|intraventricular|intracranial|brain|brain ?stem|cerebellar|pontine|thalamic) ",
                   "(hemorrhage|haemorrhage)|ha?emorrhagic stroke|",
                   "(late effect|sequela|following).*(cerebrovascular|cerebral infarction|stroke|myocardial infarction|cerebral hemorrhage|subarachnoid hemorrhage)|",
                   "(cerebrovascular|stroke|cerebral infarction).*(late effect|sequela)|\\bpost[- ]?(stroke|myocardial infarction|cerebrovascular accident)|",
                   "(history of|h/o)\\b.*(myocardial infarction|stroke|cerebrovascular accident|cerebral infarction|cerebral hemorrhage|subarachnoid hemorrhage)")
PAST_BLEED <- paste0("(cerebral|intracerebral|subarachnoid|intraventricular|brain|brain ?stem|cerebellar|pontine|thalamic) (hemorrhage|haemorrhage)|",
                     "ha?emorrhagic stroke")
PAST_EXC <- paste0("family|\\bfh\\b|relative|mother|father|sibling|parent|\\btraum|\\binjur|newborn|neonat|fetal|fetus|perinatal|prematur|",
                   "infant|birth|heat ?stroke|sun ?stroke|screening|\\brisk|no history|never|negative|ruled out|excluded|suspected|fear|",
                   "denies|not present|absent")
## broad exclusion (PRIOR_CVD = "broad"): standard condition codes with exactly these names and every standard code below them, plus
## coronary revascularization status / history codes by name (standard SNOMED, condition or observation); never PAST_EXC names;
## they exclude a person when recorded before t0 and are never an outcome event
BROAD_ROOTS <- c("Ischemic heart disease", "Coronary arteriosclerosis", "Angina pectoris", "Heart failure")
BROAD_REVASC <- "coronary artery bypass|coronary angioplasty|coronary stent|coronary artery stent|percutaneous coronary|intracoronary stent"
BROAD_STATUS <- sprintf("(presence of|history of|status post|s/p|h/o)\\b.*(%1$s)|(%1$s).*(present|status|in situ)", BROAD_REVASC)
## similar names, only to list the largest codes the sets leave out (section 1)
CVD_BROAD <- paste0("myocardial infarction|infarction of heart|heart attack|stroke|cerebrovascular accident|cerebral infarction|",
                    "brain infarction|cerebral hemorrhage|intracerebral hemorrhage|cerebral embolism|cerebral thrombosis|",
                    "lacunar infarction|transient ischemic attack|subarachnoid hemorrhage|intracranial hemorrhage|",
                    "late effect of cerebrovascular|sequela of stroke|sequelae of cerebral")
## creatinine: as dementia_cp_11_extra_labs.R, plus the molar codes; the unit is read from the value
CREA <- list(inc = paste0("^creatinine \\[(mass|moles)/volume\\] in (serum or plasma|serum|plasma|blood|venous blood|arterial blood)|",
                          "^creatinine measurement, serum|^serum creatinine( level| measurement)?$"),
             exc = "dialysis|\\bpost\\b|\\bpre\\b|baseline|clearance|urine|ratio|fluid|dialysate|hour|percentile|--",
             lo = 0.2, hi = 20, lo2 = 30, hi2 = 1770, div2 = 88.4)
ATC_ANTI <- c("C02", "C03", "C07", "C08", "C09")
ATC_STATIN <- c("C10AA")
SMOKE_YES <- "current|former|ex-smoker|every day|some day|heavy|light|smoker|smokes|smoked|stopped smoking|quit smoking|tobacco user|^yes$"
SMOKE_NO  <- "never|non-smoker|nonsmoker|non smoker|unknown if ever|not a smoker|passive|second hand|secondhand|doesn.t|does not|don.t|not use"

cs_sql <- function(k) {
  ids <- paste(CS[[k]]$ids, collapse = ", "); dom <- CS[[k]]$d
  exact <- paste(c(CS[[k]]$ids, CS[[k]]$add), collapse = ", ")  # seed and added codes themselves (added codes are not expanded)
  if (dom == "observation") return(sprintf("SELECT id AS concept_id FROM UNNEST([%s]) AS id", exact))
  if (dom == "measurement" && HAS_CRIT) return(sprintf(paste0(
    "SELECT DISTINCT c.concept_id FROM `%1$s.cb_criteria` c JOIN (SELECT CAST(cr.id AS STRING) AS id ",
    "FROM `%1$s.cb_criteria` cr WHERE concept_id IN (%2$s) AND full_text LIKE '%%_rank1]%%') a ",
    "ON (c.path LIKE CONCAT('%%.', a.id, '.%%') OR c.path LIKE CONCAT('%%.', a.id) ",
    "OR c.path LIKE CONCAT(a.id, '.%%') OR c.path = a.id) WHERE is_standard = 1 AND is_selectable = 1 ",
    "UNION DISTINCT SELECT id FROM UNNEST([%3$s]) AS id"), CDR, ids, exact))
  sprintf(paste0("SELECT descendant_concept_id AS concept_id FROM `%1$s.concept_ancestor` WHERE ancestor_concept_id IN (%2$s) ",
                 "UNION DISTINCT SELECT id FROM UNNEST([%3$s]) AS id"), CDR, ids, exact)
}
atc_sql <- function(codes) sprintf(paste0("SELECT DISTINCT ca.descendant_concept_id AS concept_id FROM `%1$s.concept_ancestor` ca ",
                                          "JOIN `%1$s.concept` c ON ca.ancestor_concept_id = c.concept_id ",
                                          "WHERE c.vocabulary_id = 'ATC' AND c.concept_code IN (%2$s)"), CDR, paste0("'", codes, "'", collapse = ", "))
ANTI_SQL <- atc_sql(ATC_ANTI); STATIN_SQL <- atc_sql(ATC_STATIN)
CREA_SQL <- sprintf(paste0("SELECT concept_id FROM `%1$s.concept` WHERE domain_id = 'Measurement' AND standard_concept = 'S' ",
                           "AND vocabulary_id IN ('LOINC', 'SNOMED') AND REGEXP_CONTAINS(LOWER(concept_name), r'%2$s') ",
                           "AND NOT REGEXP_CONTAINS(LOWER(concept_name), r'%3$s')"), CDR, sq(CREA$inc), sq(CREA$exc))
tagged <- function(keys) paste(vapply(keys, function(k) sprintf("SELECT '%s' AS v, concept_id FROM (%s)", k, cs_sql(k)), ""),
                               collapse = "\nUNION ALL\n")

## bq_table_download() fetches results in pages; a page over the API's size limit comes back short and
## bigrquery then stops ("... rows were requested, but only ... received"). Small fixed pages avoid that.
dl <- function(tb, page_size) {
  args <- list(tb, bigint = "numeric", quiet = TRUE, page_size = page_size)
  if ("api" %in% names(formals(bigrquery::bq_table_download))) args$api <- "json"
  do.call(bigrquery::bq_table_download, args)
}
q <- function(sql, what, people = TRUE) {
  cat(sprintf("  %-46s", what))
  t1 <- Sys.time()
  out <- tryCatch({
    tb <- bigrquery::bq_project_query(BILLING, sql, quiet = TRUE)
    for (ps in c(5000, 1000)) {
      res <- tryCatch(dl(tb, ps), error = function(e) e)
      if (!inherits(res, "error") || !grepl("rows were requested", conditionMessage(res))) break
    }
    if (inherits(res, "error")) stop(conditionMessage(res), call. = FALSE)
    res
  }, error = function(e) { cat("FAILED\n"); stop(what, ": ", conditionMessage(e), call. = FALSE) })
  cat(sprintf("%s rows  (%.1f min)\n", if (people) msk(nrow(out)) else format(nrow(out), big.mark = ","),
              as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  as.data.frame(out)
}

hdr("1. Concept sets")
SEEDS <- unique(c(unlist(lapply(CS, function(x) c(x$ids, x$add))), unlist(CVD_ROOTS)))
NAMES <- q(sprintf("SELECT concept_id, concept_name, domain_id, vocabulary_id, standard_concept FROM `%s.concept` WHERE concept_id IN (%s)",
                   CDR, paste(SEEDS, collapse = ", ")), "seed concept names", people = FALSE)
cat("  outcome roots (a root is used only if its name here is an MI / stroke name)\n")
CVD_KEEP <- list()
for (g in names(CVD_ROOTS)) {
  ids <- CVD_ROOTS[[g]]; nm <- NAMES[match(ids, NAMES$concept_id), ]
  use <- !is.na(nm$concept_id) & grepl(ROOT_PAT[[g]], tolower(nm$concept_name %||% ""))
  CVD_KEEP[[g]] <- ids[use]
  for (i in seq_along(ids)) cat(sprintf("    %-7s %-9s %-50s %-10s %-7s %-3s %s\n", g, ids[i], substr(nm$concept_name[i] %||% "<not in this CDR>", 1, 50),
                                        nm$domain_id[i] %||% "", nm$vocabulary_id[i] %||% "", nm$standard_concept[i] %||% "",
                                        if (use[i]) "used" else if (is.na(nm$concept_id[i])) "LEFT OUT (not in this CDR)" else "LEFT OUT (name)"))
}
if (!length(CVD_KEEP$mi) || !length(CVD_KEEP$stroke))
  stop("No usable ", if (!length(CVD_KEEP$mi)) "MI" else "stroke", " root concept in this CDR (names listed above); check the ids in CVD_ROOTS.", call. = FALSE)
desc_sql <- function(ids) sprintf(paste0("SELECT descendant_concept_id AS concept_id FROM `%1$s.concept_ancestor` WHERE ancestor_concept_id IN (%2$s) ",
                                         "UNION DISTINCT SELECT id FROM UNNEST([%2$s]) AS id"), CDR, paste(ids, collapse = ", "))
PAST_NAME <- sprintf(paste0("SELECT concept_id, concept_name FROM `%1$s.concept` WHERE standard_concept = 'S' AND vocabulary_id = 'SNOMED' ",
                            "AND domain_id IN ('Condition', 'Observation') AND REGEXP_CONTAINS(LOWER(concept_name), r'%2$s') ",
                            "AND NOT REGEXP_CONTAINS(LOWER(concept_name), r'%3$s')"), CDR, sq(PAST_INC), sq(PAST_EXC))
PAST_SQL <- sprintf(paste0(
  "SELECT concept_id FROM (%1$s) UNION DISTINCT ",
  "SELECT c.concept_id FROM `%2$s.concept_ancestor` ca ",
  "JOIN (SELECT concept_id FROM (%1$s) WHERE REGEXP_CONTAINS(LOWER(concept_name), r'%3$s')) b ON ca.ancestor_concept_id = b.concept_id ",
  "JOIN `%2$s.concept` c ON c.concept_id = ca.descendant_concept_id ",
  "WHERE c.standard_concept = 'S' AND c.domain_id IN ('Condition', 'Observation') AND NOT REGEXP_CONTAINS(LOWER(c.concept_name), r'%4$s')"),
  PAST_NAME, CDR, sq(PAST_BLEED), sq(PAST_EXC))
ROOTS_IN <- paste0("'", sq(tolower(BROAD_ROOTS)), "'", collapse = ", ")
BROAD_SQL <- sprintf(paste0(
  "SELECT c.concept_id FROM `%1$s.concept_ancestor` ca ",
  "JOIN (SELECT concept_id FROM `%1$s.concept` WHERE standard_concept = 'S' AND domain_id = 'Condition' AND LOWER(concept_name) IN (%2$s)) b ",
  "ON ca.ancestor_concept_id = b.concept_id JOIN `%1$s.concept` c ON c.concept_id = ca.descendant_concept_id ",
  "WHERE c.standard_concept = 'S' AND c.domain_id IN ('Condition', 'Observation') AND NOT REGEXP_CONTAINS(LOWER(c.concept_name), r'%4$s') ",
  "UNION DISTINCT SELECT concept_id FROM `%1$s.concept` WHERE standard_concept = 'S' AND domain_id = 'Condition' AND LOWER(concept_name) IN (%2$s) ",
  "UNION DISTINCT SELECT concept_id FROM `%1$s.concept` WHERE standard_concept = 'S' AND vocabulary_id = 'SNOMED' AND domain_id IN ('Condition', 'Observation') ",
  "AND REGEXP_CONTAINS(LOWER(concept_name), r'%3$s') AND NOT REGEXP_CONTAINS(LOWER(concept_name), r'%4$s')"),
  CDR, ROOTS_IN, sq(BROAD_STATUS), sq(PAST_EXC))
## one row per code: grp = mi / stroke / past (a code below an MI or stroke root keeps that group), and broad with PRIOR_CVD
## "broad"; is_event = TRUE only for mi / stroke codes that are not of a past event (EV_EXC)
CVD_SQL <- sprintf(paste0(
  "SELECT s.concept_id, s.grp, s.grp IN ('mi', 'stroke') AND NOT REGEXP_CONTAINS(LOWER(IFNULL(c.concept_name, '')), r'%4$s') AS is_event FROM (",
  "SELECT concept_id, CASE MIN(r) WHEN 1 THEN 'mi' WHEN 2 THEN 'stroke' WHEN 3 THEN 'past' ELSE 'broad' END AS grp FROM (",
  "SELECT 1 AS r, concept_id FROM (%1$s) UNION ALL SELECT 2 AS r, concept_id FROM (%2$s) UNION ALL SELECT 3 AS r, concept_id FROM (%3$s)%6$s) ",
  "GROUP BY concept_id) s LEFT JOIN `%5$s.concept` c ON c.concept_id = s.concept_id"),
  desc_sql(CVD_KEEP$mi), desc_sql(CVD_KEEP$stroke), PAST_SQL, sq(EV_EXC), CDR,
  if (BROAD_ON) sprintf(" UNION ALL SELECT 4 AS r, concept_id FROM (%s)", BROAD_SQL) else "")

SIZES <- q(paste(c(vapply(names(CS), function(k) sprintf("SELECT '%s' AS v, COUNT(DISTINCT concept_id) AS n FROM (%s)", k, cs_sql(k)), ""),
                   sprintf("SELECT 'anti' AS v, COUNT(DISTINCT concept_id) AS n FROM (%s)", ANTI_SQL),
                   sprintf("SELECT 'statin' AS v, COUNT(DISTINCT concept_id) AS n FROM (%s)", STATIN_SQL),
                   sprintf("SELECT 'crea' AS v, COUNT(DISTINCT concept_id) AS n FROM (%s)", CREA_SQL),
                   sprintf("SELECT CONCAT(grp, IF(is_event, '_event', '_past')) AS v, COUNT(*) AS n FROM (%s) GROUP BY 1", CVD_SQL)),
                 collapse = "\nUNION ALL\n"), "expanded concept-set sizes", people = FALSE)
ATCN <- q(sprintf("SELECT concept_code, concept_name FROM `%s.concept` WHERE vocabulary_id = 'ATC' AND concept_code IN (%s)",
                  CDR, paste0("'", c(ATC_ANTI, ATC_STATIN), "'", collapse = ", ")), "ATC classes", people = FALSE)
nsz <- function(v) { x <- SIZES$n[SIZES$v == v]; if (length(x)) x[1] else 0 }
cat(sprintf("  %-11s %s root(s) -> %s code(s): %s new-event codes, %s past-event codes (count for the exclusion only)\n", "mi",
            length(CVD_KEEP$mi), nsz("mi_event") + nsz("mi_past"), nsz("mi_event"), nsz("mi_past")))
cat(sprintf("  %-11s %s root(s) -> %s code(s): %s new-event codes, %s past-event codes\n", "stroke",
            length(CVD_KEEP$stroke), nsz("stroke_event") + nsz("stroke_past"), nsz("stroke_event"), nsz("stroke_past")))
cat(sprintf("  %-11s past-event names: %s\n", "", EV_EXC))
cat(sprintf(paste0("  %-11s %s other code(s) that record an earlier MI or stroke (exclusion only), by name:\n              %s\n",
                   "              plus the codes below: %s\n              not: %s\n"), "past", nsz("past_past"), PAST_INC, PAST_BLEED, PAST_EXC))
if (BROAD_ON) {
  RN <- q(sprintf("SELECT LOWER(concept_name) AS nm, COUNT(*) AS n FROM `%s.concept` WHERE standard_concept = 'S' AND domain_id = 'Condition' AND LOWER(concept_name) IN (%s) GROUP BY 1",
                  CDR, ROOTS_IN), "broad roots by name", people = FALSE)
  kr <- RN$n[match(tolower(BROAD_ROOTS), RN$nm)]; kr[is.na(kr)] <- 0
  cat(sprintf(paste0("  %-11s %s code(s) of earlier coronary heart disease, revascularization or heart failure (PRIOR_CVD broad; exclusion only)\n",
                     "              standard condition codes named (found): %s, and every code below them\n",
                     "              plus revascularization status / history codes by name: %s\n"), "broad", nsz("broad_past"),
              paste(sprintf("%s (%d)", BROAD_ROOTS, kr), collapse = ", "), BROAD_STATUS))
  if (any(kr == 0)) cat("              NOTE: a root name above is not in this CDR (0); the codes below it are then not used\n")
}
for (k in names(CS)) {
  all_ids <- c(CS[[k]]$ids, CS[[k]]$add); n_add <- length(CS[[k]]$add)
  nm <- NAMES[match(all_ids, NAMES$concept_id), ]
  miss <- sum(is.na(nm$concept_id))
  cat(sprintf("  %-11s %2d seed(s)%s -> %s concept(s)%s\n", k, length(CS[[k]]$ids),
              if (n_add) sprintf(" + %d added", n_add) else "",
              SIZES$n[SIZES$v == k] %||% "?", if (miss) sprintf("  [%d id(s) not in this CDR]", miss) else ""))
  show <- if (k == "diabetes") head(nm, 3) else nm
  for (i in seq_len(nrow(show))) if (!is.na(show$concept_id[i]))
    cat(sprintf("    %s %-9s %-55s %-11s %s\n", if (all_ids[i] %in% CS[[k]]$add) "+" else " ", show$concept_id[i],
                substr(show$concept_name[i], 1, 55), show$domain_id[i], show$vocabulary_id[i]))
  if (k == "diabetes") cat(sprintf("      ... %d more\n", nrow(nm) - 3))
}
cat(sprintf("  %-11s %s code(s) by name; values %g-%g = mg/dL, %g-%g = umol/L (divided by %g); mmol/L records not used\n", "crea",
            nsz("crea"), CREA$lo, CREA$hi, CREA$lo2, CREA$hi2, CREA$div2))
cat(sprintf("  %-11s ATC %s -> %s drug concept(s)\n", "anti", paste(ATC_ANTI, collapse = ", "), nsz("anti")))
cat(sprintf("  %-11s ATC %s -> %s drug concept(s)\n", "statin", paste(ATC_STATIN, collapse = ", "), nsz("statin")))
for (i in seq_len(nrow(ATCN))) cat(sprintf("      %-9s %s\n", ATCN$concept_code[i], ATCN$concept_name[i]))

if (INV_ON) {
  SQL_CVD_INV <- sprintf("
WITH ehr AS (%1$s),
sel AS (%2$s),
cand AS (SELECT concept_id FROM `%3$s.concept` WHERE domain_id IN ('Condition', 'Observation') AND standard_concept = 'S'
           AND REGEXP_CONTAINS(LOWER(concept_name), r'%4$s')
         UNION DISTINCT SELECT concept_id FROM sel),
rec AS (SELECT co.condition_concept_id AS cid, co.person_id FROM `%3$s.condition_occurrence` co JOIN cand ON co.condition_concept_id = cand.concept_id
        UNION ALL
        SELECT o.observation_concept_id AS cid, o.person_id FROM `%3$s.observation` o JOIN cand ON o.observation_concept_id = cand.concept_id),
n AS (SELECT rec.cid, COUNT(DISTINCT rec.person_id) AS persons FROM rec JOIN ehr ON ehr.person_id = rec.person_id GROUP BY rec.cid)
SELECT n.cid AS concept_id, c.concept_name, c.vocabulary_id, c.domain_id, n.persons, sel.grp, sel.is_event
FROM n JOIN `%3$s.concept` c ON c.concept_id = n.cid LEFT JOIN sel ON sel.concept_id = n.cid", EHR_SQL, CVD_SQL, CDR, sq(CVD_BROAD))
  INV <- q(SQL_CVD_INV, "MI / stroke codes in use (EHR participants)", people = FALSE)
  INV <- INV[order(-INV$persons, INV$concept_id), , drop = FALSE]
  shw <- function(x, lab, top) {
    cat(sprintf("    %s\n", lab))
    if (!nrow(x)) { cat("      (none with records)\n"); return(invisible()) }
    for (i in seq_len(min(top, nrow(x)))) cat(sprintf("      %-9s %-62s %-8s %-5s %10s\n", x$concept_id[i], substr(x$concept_name[i], 1, 62),
                                                      substr(x$vocabulary_id[i], 1, 8), substr(x$domain_id[i], 1, 5), msk(x$persons[i])))
    if (nrow(x) > top) cat(sprintf("      ... and %d more code(s) with records, each with fewer people\n", nrow(x) - top))
  }
  cat("\n  MI / stroke codes with records: EHR participants with the code at any time (condition or observation records)\n")
  for (g in c("mi", "stroke")) {
    shw(INV[INV$grp %in% g & as.logical(INV$is_event) %in% TRUE, , drop = FALSE], sprintf("%s: new-event codes", g), 8)
    shw(INV[INV$grp %in% g & as.logical(INV$is_event) %in% FALSE, , drop = FALSE], sprintf("%s: past-event codes (exclusion only)", g), 4)
  }
  bl <- INV[INV$grp %in% "stroke" & as.logical(INV$is_event) %in% TRUE & grepl(PAST_BLEED, tolower(INV$concept_name)), , drop = FALSE]
  shw(bl, "stroke new-event codes with a bleeding name (below a stroke root, so they count as events)", 5)
  shw(INV[INV$grp %in% "past", , drop = FALSE], "other codes of an earlier MI or stroke (exclusion only)", 10)
  if (BROAD_ON) shw(INV[INV$grp %in% "broad", , drop = FALSE], "earlier coronary heart disease, revascularization or heart failure (broad; exclusion only)", 10)
  shw(INV[is.na(INV$grp), , drop = FALSE], "similar names NOT in the sets (not used)", 8)

  SQL_CREA_INV <- sprintf("
WITH ehr AS (%1$s),
sel AS (SELECT DISTINCT concept_id FROM (%2$s)),
cand AS (SELECT concept_id FROM `%3$s.concept` WHERE domain_id = 'Measurement' AND REGEXP_CONTAINS(LOWER(concept_name), r'creatinine')
         UNION DISTINCT SELECT concept_id FROM sel),
m AS (
  SELECT m.measurement_concept_id AS cid, m.person_id, m.value_as_number AS val, m.unit_concept_id AS u
  FROM `%3$s.measurement` m JOIN cand ON m.measurement_concept_id = cand.concept_id JOIN ehr ON ehr.person_id = m.person_id
  WHERE m.measurement_datetime >= TIMESTAMP('2007-01-01') AND m.measurement_datetime < TIMESTAMP('2020-01-01')),
agg AS (
  SELECT cid, COUNT(DISTINCT person_id) AS persons, APPROX_QUANTILES(val, 10)[OFFSET(1)] AS p10,
    APPROX_QUANTILES(val, 10)[OFFSET(5)] AS p50, APPROX_QUANTILES(val, 10)[OFFSET(9)] AS p90, AVG(IF(val IS NULL, 1.0, 0.0)) AS no_num,
    AVG(IF(val IS NULL, NULL, IF(val >= %4$s AND val <= %5$s, 1.0, 0.0))) AS mgdl,
    AVG(IF(val IS NULL, NULL, IF(val >= %6$s AND val <= %7$s, 1.0, 0.0))) AS umol,
    AVG(IF(COALESCE(u, 0) = 8753, 1.0, 0.0)) AS mmol
  FROM m GROUP BY cid),
un AS (SELECT cid, u, ROW_NUMBER() OVER (PARTITION BY cid ORDER BY COUNT(*) DESC, u) AS rk FROM m GROUP BY cid, u),
ag2 AS (SELECT agg.*, sel.concept_id IS NOT NULL AS used FROM agg LEFT JOIN sel ON sel.concept_id = agg.cid),
rk AS (SELECT ag2.*, ROW_NUMBER() OVER (PARTITION BY used ORDER BY persons DESC, cid) AS r_grp FROM ag2)
SELECT rk.cid AS concept_id, c.concept_name, c.vocabulary_id, rk.persons, rk.p10, rk.p50, rk.p90, rk.no_num, rk.mgdl, rk.umol, rk.mmol,
  rk.used, uc.concept_name AS unit
FROM rk JOIN `%3$s.concept` c ON c.concept_id = rk.cid
LEFT JOIN un ON un.cid = rk.cid AND un.rk = 1
LEFT JOIN `%3$s.concept` uc ON uc.concept_id = un.u
WHERE (rk.used AND rk.r_grp <= 8) OR (NOT rk.used AND rk.r_grp <= 4)", EHR_SQL, CREA_SQL, CDR, CREA$lo, CREA$hi, CREA$lo2, CREA$hi2)
  CINV <- q(SQL_CREA_INV, "creatinine codes in use (2007-2019)", people = FALSE)
  CINV <- CINV[order(!as.logical(CINV$used), -CINV$persons, CINV$concept_id), , drop = FALSE]
  g4 <- function(v) ifelse(is.na(v), "NA", formatC(v, format = "g", digits = 4))
  pc1 <- function(v) ifelse(is.na(v), "-", sprintf("%.1f%%", 100 * v))
  cat("\n  creatinine codes (EHR participants with a record in 2007-2019; 'used = -': largest similar codes left out)\n")
  cat(sprintf("      %-5s %-9s %-50s %-6s %9s %8s %8s %8s %7s %7s %7s %8s  %s\n", "used", "concept", "name", "vocab", "persons", "p10", "median",
              "p90", "mg/dL", "umol/L", "mmol/L", "no value", "most common unit"))
  for (i in seq_len(nrow(CINV))) cat(sprintf("      %-5s %-9s %-50s %-6s %9s %8s %8s %8s %7s %7s %7s %8s  %s\n",
                                            if (isTRUE(as.logical(CINV$used[i]))) "yes" else "-", CINV$concept_id[i], substr(CINV$concept_name[i], 1, 50),
                                            substr(CINV$vocabulary_id[i], 1, 6), msk(CINV$persons[i]), g4(CINV$p10[i]), g4(CINV$p50[i]), g4(CINV$p90[i]),
                                            pc1(CINV$mgdl[i]), pc1(CINV$umol[i]), pc1(CINV$mmol[i]), pc1(CINV$no_num[i]), substr(CINV$unit[i] %||% "NA", 1, 22)))
  cat("      mg/dL, umol/L: share of numeric values in the 0.2-20 and 30-1770 ranges; mmol/L: share of records in mmol/L (not used)\n")
}

SMOKE_VALS <- q(sprintf("
WITH ehr AS (%1$s)
SELECT IFNULL(c.concept_name, '<no value>') AS value_name, COUNT(DISTINCT o.person_id) AS n
FROM `%2$s.observation` o LEFT JOIN `%2$s.concept` c ON o.value_as_concept_id = c.concept_id
WHERE o.observation_concept_id IN (%3$s) AND o.person_id IN (SELECT person_id FROM ehr)
GROUP BY 1 ORDER BY 2 DESC LIMIT 30", EHR_SQL, CDR, paste(CS$smoker$ids, collapse = ", ")), "smoking-status answers", people = FALSE)
cat("  smoking-status answers (persons with the answer at any time; counted as smoker?)\n")
is_smoker <- function(x) { x <- tolower(x); grepl(SMOKE_YES, x) & !grepl(SMOKE_NO, x) }
for (i in seq_len(nrow(SMOKE_VALS)))
  cat(sprintf("      %-55s %10s   %s\n", substr(SMOKE_VALS$value_name[i], 1, 55), msk(SMOKE_VALS$n[i]),
              if (is_smoker(SMOKE_VALS$value_name[i])) "smoker" else "-"))

## ---- 2. extraction: one query per OMOP table -----------------------------------------
hdr("2. Extraction (BigQuery)")
LAB <- c("sbp", "bmi", "tc", "hdl", "ldl", "trig")
lab_out <- paste(vapply(c(LAB, "crea"), function(l) sprintf("MAX(IF(lab = '%1$s', val, NULL)) AS %1$s", l), ""), collapse = ",\n  ")
## 8753 = mmol/L: none of these labs is used in molar units here. Creatinine: the unit is read from the value.
## Index: the first record with a usable value. Window: [index - 1 y (SBP, creatinine) or 3 y (others), t0 = index + 1 y].
SQL_MEAS <- sprintf("
WITH ehr AS (%1$s),
lab_cs AS (SELECT DISTINCT lab, concept_id FROM (SELECT v AS lab, concept_id FROM (%2$s) UNION ALL SELECT 'crea' AS lab, concept_id FROM (%3$s))),
meas AS (
  SELECT lc.lab, m.person_id, m.measurement_datetime AS dt,
    CASE WHEN lc.lab != 'crea' THEN m.value_as_number
         WHEN m.value_as_number >= %4$s AND m.value_as_number <= %5$s THEN m.value_as_number
         WHEN m.value_as_number >= %6$s AND m.value_as_number <= %7$s THEN m.value_as_number / %8$s
         ELSE NULL END AS val
  FROM `%9$s.measurement` m JOIN lab_cs lc ON m.measurement_concept_id = lc.concept_id
  WHERE m.measurement_datetime >= TIMESTAMP('2006-12-01') AND COALESCE(m.unit_concept_id, 0) != 8753
    AND m.value_as_number IS NOT NULL AND m.person_id IN (SELECT person_id FROM ehr)),
e AS (
  SELECT *,
    MIN(IF(lab = 'sbp' AND val IS NOT NULL AND DATE(dt) > DATE '2009-12-31', dt, NULL)) OVER (PARTITION BY person_id) AS e_sbp,
    MIN(IF(lab = 'crea' AND val IS NOT NULL AND DATE(dt) > DATE '2009-12-31', dt, NULL)) OVER (PARTITION BY person_id) AS e_crea
  FROM meas),
ix AS (
  SELECT lab, person_id, dt, val,
    CASE
      WHEN s IS NOT NULL AND c IS NOT NULL AND EXTRACT(YEAR FROM s) = EXTRACT(YEAR FROM c) THEN GREATEST(s, c)
      WHEN s IS NULL OR c IS NULL THEN COALESCE(s, c)
      WHEN ABS(DATE_DIFF(s, c, DAY)) > 365 THEN LEAST(s, c)
      ELSE GREATEST(s, c)
    END AS index_date
  FROM (SELECT *, DATE(e_sbp) AS s, DATE(e_crea) AS c FROM e)),
w AS (SELECT lab, person_id, dt, val, index_date, DATE_ADD(index_date, INTERVAL 1 YEAR) AS t0 FROM ix WHERE index_date IS NOT NULL),
w1 AS (
  SELECT *, MAX(dt) OVER (PARTITION BY person_id, lab) AS last_dt
  FROM w WHERE val IS NOT NULL
    AND dt >= TIMESTAMP(DATE_SUB(index_date, INTERVAL IF(lab IN ('sbp', 'crea'), 1, 3) YEAR))
    AND dt <= TIMESTAMP(t0)),
lv AS (SELECT person_id, lab, ANY_VALUE(index_date) AS index_date, ANY_VALUE(t0) AS t0, AVG(val) AS val
       FROM w1 WHERE dt = last_dt GROUP BY person_id, lab)
SELECT person_id, ANY_VALUE(index_date) AS index_date, ANY_VALUE(t0) AS t0,
  %10$s
FROM lv GROUP BY person_id", EHR_SQL, tagged(LAB), CREA_SQL, CREA$lo, CREA$hi, CREA$lo2, CREA$hi2, CREA$div2, CDR, lab_out)

SQL_COND <- sprintf("
WITH ehr AS (%1$s), dm AS (SELECT DISTINCT concept_id FROM (%2$s)), cv AS (%3$s)
SELECT co.person_id,
  MIN(IF(cv.concept_id IS NOT NULL AND cv.grp != 'broad', co.condition_start_datetime, NULL)) AS cvd_any_first,
  MIN(IF(cv.grp = 'broad', co.condition_start_datetime, NULL)) AS broad_c_first,
  MIN(IF(cv.grp IN ('mi', 'stroke'), co.condition_start_datetime, NULL)) AS ms_any_first,
  MIN(IF(cv.grp = 'mi' AND cv.is_event, co.condition_start_datetime, NULL)) AS mi_first,
  MIN(IF(cv.grp = 'stroke' AND cv.is_event, co.condition_start_datetime, NULL)) AS stroke_first,
  MIN(IF(dm.concept_id IS NOT NULL, co.condition_start_datetime, NULL)) AS diabetes_first
FROM `%4$s.condition_occurrence` co
LEFT JOIN cv ON co.condition_concept_id = cv.concept_id
LEFT JOIN dm ON co.condition_concept_id = dm.concept_id
WHERE (cv.concept_id IS NOT NULL OR dm.concept_id IS NOT NULL) AND co.person_id IN (SELECT person_id FROM ehr)
GROUP BY co.person_id", EHR_SQL, cs_sql("diabetes"), CVD_SQL, CDR)

SQL_DRUG <- sprintf("
WITH ehr AS (%1$s),
cs AS (SELECT 'anti' AS v, concept_id FROM (%2$s) UNION ALL SELECT 'statin' AS v, concept_id FROM (%3$s))
SELECT de.person_id,
  MIN(IF(cs.v = 'anti', de.drug_exposure_start_datetime, NULL)) AS anti_first,
  MIN(IF(cs.v = 'statin', de.drug_exposure_start_datetime, NULL)) AS statin_first
FROM `%4$s.drug_exposure` de JOIN cs ON de.drug_concept_id = cs.concept_id
WHERE de.person_id IN (SELECT person_id FROM ehr)
GROUP BY de.person_id", EHR_SQL, ANTI_SQL, STATIN_SQL, CDR)

SQL_OBS <- sprintf("
WITH ehr AS (%1$s), hist AS (SELECT DISTINCT concept_id, grp FROM (%6$s))
SELECT o.person_id,
  MIN(IF(o.observation_concept_id IN (%5$s) AND REGEXP_CONTAINS(LOWER(IFNULL(c.concept_name, '')), r'%3$s')
         AND NOT REGEXP_CONTAINS(LOWER(IFNULL(c.concept_name, '')), r'%4$s'), o.observation_datetime, NULL)) AS smoker_first,
  MIN(IF(h.concept_id IS NOT NULL AND h.grp != 'broad', o.observation_datetime, NULL)) AS hist_first,
  MIN(IF(h.grp = 'broad', o.observation_datetime, NULL)) AS broad_o_first
FROM `%2$s.observation` o
LEFT JOIN `%2$s.concept` c ON o.value_as_concept_id = c.concept_id
LEFT JOIN hist h ON o.observation_concept_id = h.concept_id
WHERE (o.observation_concept_id IN (%5$s) OR h.concept_id IS NOT NULL) AND o.person_id IN (SELECT person_id FROM ehr)
GROUP BY o.person_id", EHR_SQL, CDR, SMOKE_YES, SMOKE_NO, paste(CS$smoker$ids, collapse = ", "), CVD_SQL)

SQL_VISIT <- sprintf("
WITH ehr AS (%1$s)
SELECT v.person_id, MAX(v.visit_start_datetime) AS visit_last
FROM `%2$s.visit_occurrence` v
WHERE v.visit_concept_id = 9202 AND v.person_id IN (SELECT person_id FROM ehr)
GROUP BY v.person_id", EHR_SQL, CDR)

SQL_PERSON <- sprintf("
WITH ehr AS (%1$s)
SELECT p.person_id, p.birth_datetime AS date_of_birth,
  g.concept_name AS gender, r.concept_name AS race, e.concept_name AS ethnicity, s.concept_name AS sex_at_birth
FROM `%2$s.person` p
LEFT JOIN `%2$s.concept` g ON p.gender_concept_id = g.concept_id
LEFT JOIN `%2$s.concept` r ON p.race_concept_id = r.concept_id
LEFT JOIN `%2$s.concept` e ON p.ethnicity_concept_id = e.concept_id
LEFT JOIN `%2$s.concept` s ON p.sex_at_birth_concept_id = s.concept_id
WHERE p.person_id IN (SELECT person_id FROM ehr)", EHR_SQL, CDR)

MEAS <- q(SQL_MEAS, "measurement (index date + 7 labs)")
CONDX <- q(SQL_COND, "condition_occurrence (MI, stroke, diabetes)")
DRUG <- q(SQL_DRUG, "drug_exposure (antihypertensives, statins)")
OBS <- q(SQL_OBS, "observation (smoking, MI / stroke history)")
VIS <- q(SQL_VISIT, "visit_occurrence (9202)")
PER <- q(SQL_PERSON, "person")
MEAS$index_date <- as.Date(MEAS$index_date); MEAS$t0 <- as.Date(MEAS$t0)

## ---- 3. cohort -----------------------------------------------------------------------
LABS_R <- c("sbp", "bmi", "tc", "hdl", "ldlc", "trig", "crea")
T2010 <- as.POSIXct("2010-01-01", tz = "UTC")
build <- function() {
  att <- list()
  note <- function(step, n) att[[length(att) + 1]] <<- data.frame(step = step, n = n)
  d <- data.frame(person_id = unique(VIS$person_id)) %>% left_join(CONDX, by = "person_id") %>% left_join(OBS, by = "person_id")
  d$prior_first <- pmin(d$cvd_any_first, d$hist_first, na.rm = TRUE)   # first record of an MI or a stroke of any kind
  d$narrow_first <- d$prior_first
  if (BROAD_ON) { d$broad_first <- pmin(as.POSIXct(d$broad_c_first), as.POSIXct(d$broad_o_first), na.rm = TRUE)
    d$prior_first <- pmin(d$prior_first, d$broad_first, na.rm = TRUE) }   # ... or of coronary heart disease, revascularization, heart failure
  LBL <- if (BROAD_ON) "MI, stroke, CHD or heart failure" else "MI or stroke"
  broad_only <- function(cut) if (!BROAD_ON) 0L else
    sum(!is.na(d$broad_first) & d$broad_first < cut & (is.na(d$narrow_first) | d$narrow_first >= cut))
  note("outpatient visit (9202), has EHR", nrow(d))
  # people removed only by the codes outside the MI / stroke roots (stroke with bleeding, sequelae, history), at both steps
  extra_only <- function(cut) sum(!is.na(d$narrow_first) & d$narrow_first < cut & (is.na(d$ms_any_first) | d$ms_any_first >= cut))
  ex <- extra_only(T2010); bx <- broad_only(T2010); n0 <- nrow(d)
  d <- d %>% filter(is.na(prior_first) | prior_first >= T2010); rm_all <- n0 - nrow(d)
  note(sprintf("- %s (any record) before 2010-01-01", LBL), nrow(d))
  d <- d %>% inner_join(MEAS, by = "person_id")
  note("index date (first SBP / creatinine after 2009)", nrow(d))
  d <- d %>% filter(year(index_date) >= 2010, year(index_date) <= 2018)
  note("index year 2010-2018", nrow(d))
  pre <- c(before_index = sum(!is.na(d$prior_first) & d$prior_first < as.POSIXct(d$index_date)),
           first_year = sum(!is.na(d$prior_first) & d$prior_first >= as.POSIXct(d$index_date) & d$prior_first < as.POSIXct(d$t0)))
  ex <- ex + extra_only(as.POSIXct(d$t0)); bx <- bx + broad_only(as.POSIXct(d$t0)); n0 <- nrow(d)
  d <- d %>% filter(is.na(prior_first) | prior_first >= as.POSIXct(t0)); rm_all <- rm_all + n0 - nrow(d)
  note(sprintf("- %s (any record) before t0 (index + 1 year)", LBL), nrow(d))
  d <- d %>% rename(ldlc = ldl) %>% left_join(PER, by = "person_id")
  for (l in LABS_R) d[[paste0("imp_", l)]] <- as.integer(is.na(d[[l]]))
  # missing labs <- median within race x sex at birth, or the mean of the values inside the ranges applied below
  OK_RANGE <- list(sbp = c(90, 200), tc = c(130, 320), hdl = c(20, 100), bmi = c(18.5, 40), ldlc = c(1e-9, 400), trig = c(1e-9, 700),
                   crea = c(CREA$lo, CREA$hi))
  fill <- function(x, lab) {
    if (!identical(IMPUTE, "mean")) return(median(x, na.rm = TRUE))
    r <- OK_RANGE[[lab]]; mean(x[!is.na(x) & x >= r[1] & x <= r[2]])
  }
  d <- d %>% group_by(race, sex_at_birth) %>%
    mutate(across(all_of(LABS_R), ~ ifelse(is.na(.x), fill(.x, cur_column()), .x), .names = "{.col}")) %>% ungroup()
  d <- d %>% mutate(age = as.numeric(difftime(as.POSIXct(t0), as_datetime(date_of_birth), units = "days")) / 365.25)
  # eGFR, CKD-EPI 2021 (Inker et al., NEJM 2021): creatinine in mg/dL, age at t0, sex at birth. Sex at birth not female
  # or male: the median of the eGFRs from measured creatinine (imp_egfr = 1), as dementia_cp_11_extra_labs.R
  fem <- d$sex_at_birth %in% "Female"; mal <- d$sex_at_birth %in% "Male"
  kap <- ifelse(fem, 0.7, 0.9); alp <- ifelse(fem, -0.241, -0.302); sr <- d$crea / kap
  eg <- 142 * pmin(sr, 1)^alp * pmax(sr, 1)^(-1.200) * 0.9938^d$age * ifelse(fem, 1.012, 1)
  eg[!(fem | mal)] <- NA
  d$imp_egfr <- as.integer(d$imp_crea == 1 | !(fem | mal))
  d$egfr <- ifelse(fem | mal, eg, stats::median(eg[d$imp_egfr == 0], na.rm = TRUE))
  d <- d %>% filter(age >= 30, age < 80, sbp >= 90, sbp <= 200, tc >= 130, tc <= 320, hdl >= 20, hdl <= 100, bmi >= 18.5, bmi < 40)
  note("age 30-79 at t0 + SBP/TC/HDL/BMI ranges", nrow(d))
  d <- d %>% filter(egfr >= 15, egfr <= 140, ldlc > 0, ldlc < 400, trig > 0, trig < 700)
  note("eGFR 15-140, LDL 0-400, TG 0-700 (exclusive)", nrow(d))
  d <- d %>% left_join(VIS, by = "person_id")
  d$cvd_first <- pmin(d$mi_first, d$stroke_first, na.rm = TRUE)
  d$CVD <- as.integer(!is.na(d$cvd_first))
  end <- as.Date(ifelse(d$CVD == 1, as.character(as.Date(d$cvd_first)), as.character(as.Date(d$visit_last))))
  d$time2 <- as.numeric(end - d$t0) / 365.25
  d <- d %>% filter(is.finite(time2), time2 > 0)
  note("follow-up after t0 (time2 > 0) = analysis set", nrow(d))
  # covariates: any record on or before t0 (midnight)
  d <- d %>% left_join(DRUG, by = "person_id")
  tx <- as.POSIXct(d$t0)
  first_le <- function(x) as.integer(!is.na(x) & x <= tx)
  d$smoker  <- first_le(d$smoker_first)
  d$anti    <- first_le(d$anti_first)
  d$statin  <- first_le(d$statin_first)
  d$diabete <- first_le(d$diabetes_first)
  # recoding, as in the dementia cohort
  d$ethnicity[d$ethnicity %in% c("PMI: Skip", "What Race Ethnicity: Race Ethnicity None Of These",
                                 "PMI: Prefer Not To Answer", "No matching concept")] <- "No information"
  d$race[d$race %in% c("American Indian or Alaska Native", "Native Hawaiian or Other Pacific Islander", "I prefer not to answer",
                       "None Indicated", "None of these", "PMI: Skip", "Middle Eastern or North African",
                       "More than one population")] <- "Others"
  d$gender[d$gender %in% c("Gender Identity: Additional Options", "Gender Identity: Non Binary", "I prefer not to answer",
                           "Gender Identity: Transgender", "Not man only, not woman only, prefer not to answer, or skipped",
                           "PMI: Skip", "No matching concept")] <- "Others"
  list(att = bind_rows(att), pre = pre, extra = ex, broad = bx, rm_all = rm_all, lbl = LBL, an = d)
}

## ---- 4. report ---------------------------------------------------------------------
R <- build()
hdr("3. Attrition and events")
a <- R$att; sn <- chain_mask(a$n)
aw <- max(56L, nchar(a$step))   # 56 as before; wider only when a step name is longer (PRIOR_CVD broad)
for (i in seq_len(nrow(a))) cat(sprintf("    %-*s %12s\n", aw, a$step[i], sn[i]))
pm <- part_mask(R$pre)
cat(sprintf("      (the step '- %s (any record) before t0' removes: first record before the index date %s; in the year after it %s)\n", R$lbl, pm[1], pm[2]))
# R$rm_all (removed at the two '- MI or stroke ...' steps) follows from the counts above, so the rest is masked with it
if (!BROAD_ON) {
  cat(sprintf("      (removed at the two '- MI or stroke' steps only by the codes outside the MI / stroke roots or by observation records: %s)\n",
              part_mask(c(R$extra, R$rm_all - R$extra))[1]))
} else {
  pb <- part_mask(c(R$extra, R$broad, R$rm_all - R$extra - R$broad))
  cat(sprintf("      (removed at the two steps only by the MI / stroke codes outside the roots or by observation records: %s;\n", pb[1]))
  cat(sprintf("       only by coronary heart disease, revascularization or heart failure records: %s)\n", pb[2]))
}

v <- R$an; N <- nrow(v); E <- sum(v$CVD); sN <- sn[length(sn)]
ty <- ifelse(is.na(v$mi_first), "stroke", ifelse(is.na(v$stroke_first), "MI",
             ifelse(as.Date(v$mi_first) < as.Date(v$stroke_first), "MI", ifelse(as.Date(v$mi_first) > as.Date(v$stroke_first), "stroke", "both"))))
te <- c(MI = sum(v$CVD == 1 & ty == "MI"), stroke = sum(v$CVD == 1 & ty == "stroke"), both = sum(v$CVD == 1 & ty == "both"))
sE <- part_mask(c(E, N - E))[1]
hdr("4. Analysis set")
cat(sprintf("    %-44s %15s\n", "participants", sN))
cat(sprintf("    %-44s %15s %s\n", "CVD events (first acute MI or stroke)", sE, if (exact_shown(sN)) pct(E, N, sE) else ""))
pt <- part_mask(te)
cat(sprintf("    %-44s %15s\n", "  first event: MI / stroke / both same day", paste(pt, collapse = " / ")))
qf <- stats::quantile(v$time2, c(0.25, 0.5, 0.75))
cat(sprintf("    %-44s %15s\n", "follow-up from t0, years: median (IQR)", sprintf("%.1f (%.1f-%.1f)", qf[2], qf[1], qf[3])))
cat(sprintf("    %-44s %15s\n", "person-years", format(round(sum(v$time2)), big.mark = ",")))
for (b in c("age", "sbp", "bmi", "ldlc", "hdl", "trig", "tc", "crea", "egfr"))
  cat(sprintf("    %-44s %15s\n", sprintf("%s mean (SD)", b), sprintf("%.2f (%.2f)", mean(v[[b]]), stats::sd(v[[b]]))))
for (k in c("smoker", "anti", "statin", "diabete")) {
  x1 <- sum(v[[k]] == 1); s1 <- part_mask(c(x1, N - x1))[1]
  cat(sprintf("    %-44s %15s %s\n", sprintf("%s = 1 (n)", k), s1, if (exact_shown(sN)) pct(x1, N, s1) else ""))
}
for (g in c("sex_at_birth", "gender", "race", "ethnicity")) {
  val <- ifelse(is.na(v[[g]]), "<missing>", as.character(v[[g]]))
  tb <- sort(table(val), decreasing = TRUE); pmg <- part_mask(as.numeric(tb))
  for (i in seq_along(tb)) cat(sprintf("    %-44s %15s %s\n", sprintf("%s: %s", g, substr(names(tb)[i], 1, 30)), pmg[i],
                                       if (exact_shown(sN)) pct(as.numeric(tb[i]), N, pmg[i]) else ""))
}
ag <- cut(v$age, c(30, 40, 50, 60, 70, 80), right = FALSE, labels = c("30-39", "40-49", "50-59", "60-69", "70-79"))
tn <- as.numeric(table(ag)); tev <- as.numeric(tapply(v$CVD, ag, sum)); tev[is.na(tev)] <- 0
pn <- part_mask(tn); pe <- part_mask(tev)
for (i in seq_along(tn)) cat(sprintf("    %-44s %15s   events %8s %s\n", sprintf("age at t0 %s: N", levels(ag)[i]), pn[i], pe[i],
                                     if (exact_shown(pn[i])) pct(tev[i], tn[i], pe[i]) else ""))
yy <- table(factor(year(v$index_date), levels = 2010:2018))
cat(sprintf("    %-44s %s\n", "index year 2010 ... 2018 (N)", paste(part_mask(as.numeric(yy)), collapse = " | ")))
cat("\n    labs in the analysis set: filled share, and 1st / 50th / 99th percentile after filling\n")
for (l in c(LABS_R, "egfr")) {
  k <- sum(v[[paste0("imp_", l)]] == 1); s <- part_mask(c(k, N - k))[1]
  qq <- stats::quantile(v[[l]], c(0.01, 0.5, 0.99))
  cat(sprintf("      %-5s filled %8s %s   p1 %7.2f   p50 %7.2f   p99 %7.2f\n", l, s,
              if (exact_shown(s) && exact_shown(sN)) sprintf("(%4.1f%%)", 100 * k / N) else "       ", qq[1], qq[2], qq[3]))
}

## ---- 5. save ------------------------------------------------------------------------
hdr("5. Save")
if (SAVE) {
  out_dir <- file.path(path.expand("~"), "cvd_v9"); dir.create(out_dir, showWarnings = FALSE)
  keep <- c("person_id", "CVD", "index_date", "t0", "age", "time2", "sbp", "bmi", "tc", "hdl", "ldlc", "trig", "crea", "egfr",
            paste0("imp_", c(LABS_R, "egfr")), "gender", "race", "ethnicity", "sex_at_birth", "date_of_birth",
            "smoker", "anti", "statin", "diabete", "mi_first", "stroke_first", "cvd_first", "visit_last")
  tag <- paste0("cvd_v9", if (BROAD_ON) "_broad" else "", if (identical(IMPUTE, "mean")) "_meanimp" else "")
  f_an  <- file.path(out_dir, sprintf("%s_analysis_%s.csv", tag, CDR_ID))
  f_def <- file.path(out_dir, sprintf("%s_definitions.txt", tag))
  out <- as.data.frame(R$an[, keep])
  for (k in names(out)) if (inherits(out[[k]], "POSIXct")) out[[k]] <- format(out[[k]], "%Y-%m-%d %H:%M:%S", tz = "UTC")
  utils::write.csv(out, f_an, row.names = FALSE)
  writeLines(c(
    paste0("CVD change-point analysis cohort, built ", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), " from ", CDR),
    paste0("analysis set: ", basename(f_an), " (ages 30-79 at t0 = index + 1 year; time2 > 0)"),
    "CVD = first acute MI or stroke code below the MI / stroke roots after t0 (ischemic or unspecified stroke); time2 = years from t0 to it,",
    "  else to the last outpatient visit",
    "excluded: any record of an MI or a stroke of any type before t0 (incl. stroke with bleeding, sequela / late-effect and history codes,",
    if (BROAD_ON) "  condition or observation records), and (PRIOR_CVD broad) any record of coronary heart disease, revascularization or heart failure" else
    "  condition or observation records); heart failure, angina and revascularization are not exclusions",
    sprintf("imp_<lab> = 1: lab missing in its window, filled with the race x sex-at-birth %s", IMPUTE),
    "Definitions: see the header of cvd_cp_02_v9_cohort.R"), f_def)
  if (length(BUCKETS)) {
    dest <- paste0(BUCKETS[1], "/cvd_v9/", CDR_ID, "/")
    for (f in c(f_an, f_def)) {
      r <- sh("gsutil", c("-q", "cp", shQuote(f), shQuote(dest)))
      cat(sprintf("  %s -> %s%s\n", basename(f), dest, if (ok(r)) "" else "   COPY FAILED, file is on this app's disk only"))
    }
  } else {
    cat("  no bucket found; files are only on this app's disk:", out_dir, "\n")
  }
}
cat(sprintf("\n  CDR %s | runtime %.1f min\n", CDR, as.numeric(difftime(Sys.time(), t0_run, units = "mins"))))
