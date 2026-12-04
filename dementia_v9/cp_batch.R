## =============================================================================
## cp_batch.R
## Change points for many diseases in one run. For every row of a disease table:
##   dementia_cp_08_compare.R  the three lines on the same per-age estimates: line 1 (group lasso), line 2 (fused lasso) and line 3
##                             (sparse group lasso, fine-tuned; the penalty multiplier set by rule 3, main result and second tier);
##   dementia_cp_10_cox.R      the Cox evaluation of each line's change points.
## Each disease runs with COHORT <- "custom" (see the header of dementia_cp_07_tune.R 8.3). The results of all diseases go into one
## summary table, which is saved after every disease.
##
## The disease table: a CSV file, one row per disease. An empty cell takes the default.
##   disease          short name, also the name of the disease's output folder (letters, digits, '-', '_')   required
##   file             cohort file of this disease; several diseases may share one file                     required
##   outcome          its 0/1 outcome column; a missing value = person not analysed for this disease        required
##   time             follow-up time column (default time2; rows with time above 0 are used)
##   age              age-at-baseline column (default age)
##   age_min, age_max ages at baseline used (default 30 and 79)
##   biomarkers       biomarker columns, separated by ';' (default sbp;bmi;ldlc;hdl;trig)
##   adjust           extra columns in every per-age model, separated by ';' (default none)
##   cox_covariates   covariates of the Cox models, separated by ';' (default: the adjust columns)
##
## Settings (set before source(); all but DISEASES are optional):
##   DISEASES   path of the disease table
##   OUT_ROOT   results folder (default ~/cp_batch): one subfolder per disease (run.log, summary_row.csv, rule-3 cache, tables)
##              and cp_batch_summary.csv, which is rebuilt from the summary_row.csv files after every disease
##   ROWS       rows of the table to run (default: all), e.g. ROWS <- 1:50 to split the work over sessions or machines. Sessions
##              may share OUT_ROOT if each runs other rows. Results from other machines: copy their disease folders into one
##              OUT_ROOT and source the script there once more; it skips the diseases that are done and rebuilds the summary
##   RERUN      TRUE also runs diseases that the summary already lists as done or skipped (default FALSE, so that an interrupted
##              run can simply be started again; diseases that stopped with an error are always run again)
##   MIN_CASES  a disease with fewer cases than this after the row rules is skipped (default 1000: room for up to about 25 age groups of
##              at least 40 cases; with far fewer cases there are too few age groups to place a change)
##   N_CORES    cores for rule 3 (default: all cores of the machine); used for every disease of the run
##   SCRIPTS    folder that holds dementia_cp_07_tune.R (8.3 or later), dementia_cp_08_compare.R (1.9) and dementia_cp_10_cox.R (1.5)
##              (default: the home folder)
## Run:  DISEASES <- "~/diseases.csv"; source("~/cp_batch.R")
## Runtime: rule 3 (500 simulated data sets per multiplier) takes most of it: about 15 minutes per disease on 4 cores.
## Output: model-level only (ages, rates, model statistics). Counts of 1-20 are never shown.
## =============================================================================

.b <- list(DISEASES = if (exists("DISEASES")) DISEASES else "", OUT_ROOT = if (exists("OUT_ROOT")) OUT_ROOT else "~/cp_batch",
           ROWS = if (exists("ROWS")) ROWS else NULL, RERUN = if (exists("RERUN")) isTRUE(RERUN) else FALSE,
           MIN_CASES = if (exists("MIN_CASES")) as.numeric(MIN_CASES) else 1000, SCRIPTS = if (exists("SCRIPTS")) SCRIPTS else "~",
           N_CORES = if (exists("N_CORES", envir = globalenv(), inherits = FALSE)) get("N_CORES", envir = globalenv()) else NULL)
suppressWarnings(rm(list = intersect(c("DISEASES", "OUT_ROOT", "ROWS", "RERUN", "MIN_CASES", "SCRIPTS"), ls(envir = globalenv())), envir = globalenv()))
if (length(.b$MIN_CASES) != 1 || !is.finite(.b$MIN_CASES) || .b$MIN_CASES < 0) stop("MIN_CASES must be one number (a count of cases).", call. = FALSE)
.b$t0 <- Sys.time(); options(width = 170)
.b$cnt <- function(n) if (is.na(n)) NA_character_ else if (n >= 1 && n <= 20) "<=20" else format(round(n), scientific = FALSE, trim = TRUE)
.b$fail <- function(...) stop(sprintf(...), call. = FALSE)

## ---- scripts and disease table ---------------------------------------------------------------------------------------------
.b$f07 <- path.expand(file.path(.b$SCRIPTS, "dementia_cp_07_tune.R")); .b$f08 <- path.expand(file.path(.b$SCRIPTS, "dementia_cp_08_compare.R"))
.b$f10 <- path.expand(file.path(.b$SCRIPTS, "dementia_cp_10_cox.R"))
invisible(lapply(c(.b$f07, .b$f08, .b$f10), function(f) if (!file.exists(f)) .b$fail("Script not found: %s (set SCRIPTS to the folder of the scripts).", f)))
.b$ver_ok <- function(f, pat) any(grepl(pat, readLines(f, warn = FALSE)))
if (!.b$ver_ok(.b$f07, 'SCRIPT_VERSION <- "(8\\.[3-9]|9|[1-9][0-9])')) .b$fail("dementia_cp_07_tune.R must be version 8.3 or later.")
if (!.b$ver_ok(.b$f08, "version (1\\.(9|[1-9][0-9])|[2-9]\\.)")) .b$fail("dementia_cp_08_compare.R must be version 1.9 or later.")
if (!.b$ver_ok(.b$f10, "version (1\\.([5-9]|[1-9][0-9])|[2-9]\\.)")) .b$fail("dementia_cp_10_cox.R must be version 1.5 or later.")
.b$E <- new.env(parent = globalenv())         # the row rules of 07, for the case count before the long steps
invisible(lapply(parse(.b$f07), function(e) if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) &&
                                                  as.character(e[[2]]) %in% c("cust_prep", ".TUNE_NAMES")) eval(e, .b$E)))
## settings of 07, 08 and 10 left in the session from earlier work would change the runs: they are removed before every disease
## (N_CORES only sets how many cores are used: the value set before the run is given to every disease, as 07 removes it after each run)
.b$CLEAR <- setdiff(unique(c(.b$E$.TUNE_NAMES, "BIC_STRICT", "MEASURED_ONLY", "BIN_MIN_EVENTS", "RUN_ORIGINAL", "RUN_SAME", "ORIGINAL_LINES",
                             "CP_SETS", "SHOW_ALL_HR", "COX_COVARIATES", "COHORT", "IN_CSV", "OUTCOME", "TIME", "AGE_COL", "DISEASE", "AGE_MIN",
                             "AGE_MAX", "OUT_DIR", "TUNE_FILE")), "N_CORES")

if (!nzchar(.b$DISEASES) || !file.exists(path.expand(.b$DISEASES))) .b$fail("Set DISEASES to the disease table (a CSV file); not found: '%s'.", .b$DISEASES)
.b$tab <- utils::read.csv(path.expand(.b$DISEASES), colClasses = "character", check.names = FALSE, na.strings = character(0),
                          fileEncoding = "UTF-8-BOM")   # also reads a table saved by Excel as 'CSV UTF-8'
names(.b$tab) <- tolower(trimws(names(.b$tab)))
.b$miss <- setdiff(c("disease", "file", "outcome"), names(.b$tab))
if (length(.b$miss)) .b$fail("The disease table has no column(s): %s", paste(.b$miss, collapse = ", "))
.b$unknown <- setdiff(names(.b$tab), c("disease", "file", "outcome", "time", "age", "age_min", "age_max", "biomarkers", "adjust", "cox_covariates"))
if (length(.b$unknown)) .b$fail("Unknown column(s) in the disease table: %s", paste(.b$unknown, collapse = ", "))
for (.v in c("time", "age", "age_min", "age_max", "biomarkers", "adjust", "cox_covariates")) if (!.v %in% names(.b$tab)) .b$tab[[.v]] <- ""; rm(.v)
.b$tab[] <- lapply(.b$tab, function(x) trimws(ifelse(is.na(x), "", x)))
.b$tab <- .b$tab[rowSums(.b$tab != "") > 0, , drop = FALSE]   # empty rows (e.g. at the end of a table saved by Excel) are dropped
if (any(!nzchar(.b$tab$disease)) || any(!grepl("^[A-Za-z0-9_-]+$", .b$tab$disease))) .b$fail("Every disease name must use only letters, digits, '-' and '_'.")
if (anyDuplicated(.b$tab$disease)) .b$fail("Disease names must be unique: %s", paste(unique(.b$tab$disease[duplicated(.b$tab$disease)]), collapse = ", "))
.b$rows <- if (is.null(.b$ROWS)) seq_len(nrow(.b$tab)) else sort(unique(intersect(as.integer(.b$ROWS), seq_len(nrow(.b$tab)))))
if (!length(.b$rows)) .b$fail("ROWS selects no row of the disease table.")

.b$root <- path.expand(.b$OUT_ROOT); dir.create(.b$root, showWarnings = FALSE, recursive = TRUE)
.b$sum_file <- file.path(.b$root, "cp_batch_summary.csv")
## every disease keeps its own summary row (<disease>/summary_row.csv); the summary file is rebuilt from these rows, so that sessions that
## share OUT_ROOT cannot overwrite each other's rows
.b$COLS <- c("disease", "status", "n", "cases", "ages", "biomarkers", "multiplier", "false_alarm", "change_ages", "change_points", "multiplier_2",
             "false_alarm_2", "change_ages_2", "change_points_2", "line1", "line2", "cox_bic_change_line3", "cox_p_line3", "cox_bic_change_2",
             "cox_bic_change_line1", "cox_bic_change_line2", "cox_covariates", "minutes")
.b$row_file <- function(d) file.path(.b$root, d, "summary_row.csv")
.b$read_row <- function(d) { f <- .b$row_file(d); if (!file.exists(f)) return(NULL)
  x <- tryCatch(utils::read.csv(f, colClasses = "character", check.names = FALSE, na.strings = ""), error = function(e) NULL)
  if (is.null(x) || nrow(x) != 1 || !all(c("disease", "status") %in% names(x)) || !identical(x$disease, d)) NULL else x }
.b$read_sum <- function() { rs <- Filter(Negate(is.null), lapply(.b$tab$disease, .b$read_row)); if (!length(rs)) return(NULL)
  cols <- unique(unlist(lapply(rs, names))); cols <- c(intersect(.b$COLS, cols), setdiff(cols, .b$COLS))
  do.call(rbind, lapply(rs, function(x) { for (v in setdiff(cols, names(x))) x[[v]] <- NA_character_; x[, cols, drop = FALSE] })) }
.b$write_sum <- function() { S <- .b$read_sum(); if (is.null(S)) return(invisible(NULL)); out <- S
  out[] <- lapply(out, function(x) utils::type.convert(x, as.is = TRUE, na.strings = ""))
  tmp <- sprintf("%s.%d.tmp", .b$sum_file, Sys.getpid()); utils::write.csv(out, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, .b$sum_file)) { file.copy(tmp, .b$sum_file, overwrite = TRUE); unlink(tmp) }
  invisible(S) }

## ---- helpers ----------------------------------------------------------------------------------------------------------------
.b$split <- function(x, default) { if (!nzchar(x)) return(default); v <- trimws(strsplit(x, ";", fixed = TRUE)[[1]]); v[nzchar(v)] }
.b$int <- function(x, default) { if (!nzchar(x)) return(default); if (!grepl("^[0-9]+$", x)) .b$fail("'%s' is not a whole age.", x); as.integer(x) }
.b$fmt <- function(per, bms) { if (is.null(per)) return(""); has <- vapply(per, length, integer(1)) > 0
  if (!any(has)) "none" else paste(sprintf("%s %s", bms[has], vapply(per[has], function(a) paste(sort(a), collapse = ","), "")), collapse = " | ") }
.b$ages <- function(per) { a <- sort(unique(unlist(per))); if (length(a)) paste(a, collapse = ";") else "none" }
.b$cox <- function(eff, prefix, col) { if (is.null(eff)) return(NA_real_); i <- which(startsWith(eff$line, prefix)); if (length(i)) eff[[col]][i[1]] else NA_real_ }
.b$set <- function(...) { a <- list(...); for (n in names(a)) assign(n, a[[n]], envir = globalenv()) }

## one disease; returns one row of the summary
.b$run_one <- function(r) {
  d <- r$disease; dir_d <- file.path(.b$root, d); dir.create(dir_d, showWarnings = FALSE, recursive = TRUE)
  bms <- .b$split(r$biomarkers, c("sbp", "bmi", "ldlc", "hdl", "trig")); adj <- .b$split(r$adjust, character(0)); cox <- .b$split(r$cox_covariates, adj)
  amin <- .b$int(r$age_min, 30L); amax <- .b$int(r$age_max, 79L)
  spec <- list(file = path.expand(r$file), out = r$outcome, time = if (nzchar(r$time)) r$time else "time2", age = if (nzchar(r$age)) r$age else "age",
               label = d, age_min = amin, age_max = amax, dir = dir_d)
  base <- data.frame(disease = d, status = "", n = NA_character_, cases = NA_character_, ages = sprintf("%d-%d", amin, amax),
                     biomarkers = paste(bms, collapse = ";"), stringsAsFactors = FALSE)
  if (!file.exists(spec$file)) { base$status <- sprintf("error: cohort file not found: %s", r$file); return(base) }
  if (amax - amin < 4) { base$status <- "error: age_max - age_min must be at least 4"; return(base) }
  ## the number of cases after the row rules of 07, before the long steps
  pre <- tryCatch(.b$E$cust_prep(utils::read.csv(spec$file, check.names = FALSE), spec, bms, unique(c(adj, cox))), error = function(e) e)
  if (inherits(pre, "error")) { base$status <- paste("error:", conditionMessage(pre)); return(base) }
  ncase <- sum(pre$d$Dementia); base$n <- .b$cnt(nrow(pre$d)); base$cases <- .b$cnt(ncase); rm(pre)
  if (ncase < .b$MIN_CASES) { base$status <- sprintf("skipped: fewer than %g cases", .b$MIN_CASES); return(base) }
  ## 08 then 10, with the console output in run.log
  log_f <- file.path(dir_d, "run.log"); con <- file(log_f, open = "wt"); sink(con); sink(con, type = "message")
  ok <- tryCatch({
    cat(sprintf("cp_batch.R: %s, started %s\n", d, format(Sys.time(), "%Y-%m-%d %H:%M")))
    suppressWarnings(rm(list = intersect(.b$CLEAR, ls(envir = globalenv(), all.names = TRUE)), envir = globalenv()))
    if (exists("CMP_RESULT", envir = globalenv())) rm("CMP_RESULT", envir = globalenv())
    if (exists("COX_RESULT", envir = globalenv())) rm("COX_RESULT", envir = globalenv())
    .b$set(COHORT = "custom", IN_CSV = spec$file, OUTCOME = spec$out, TIME = spec$time, AGE_COL = spec$age, DISEASE = d, AGE_MIN = amin,
           AGE_MAX = amax, OUT_DIR = dir_d, TUNE_FILE = .b$f07, BIOMARKERS = bms, ADJUST = adj)
    if (!is.null(.b$N_CORES)) .b$set(N_CORES = .b$N_CORES)
    source(.b$f08, local = FALSE)
    cr <- get("CMP_RESULT", envir = globalenv())
    if (!is.null(cr$error)) stop(cr$error)
    if (is.null(cr$line3ft) || !is.null(cr$line3ft$error) || !identical(cr$outcome, spec$out))
      stop(if (!is.null(cr$line3ft$error)) paste("line 3:", cr$line3ft$error) else "dementia_cp_08_compare.R gave no result for line 3")
    .b$set(BIOMARKERS = bms, COX_COVARIATES = cox)
    source(.b$f10, local = FALSE)
    TRUE
  }, error = function(e) { cat("\nSTOPPED:", conditionMessage(e), "\n"); conditionMessage(e) },
  finally = { sink(type = "message"); sink(); close(con) })
  if (!isTRUE(ok)) { base$status <- paste("error:", ok); return(base) }
  cr <- get("CMP_RESULT", envir = globalenv()); xr <- if (exists("COX_RESULT", envir = globalenv())) get("COX_RESULT", envir = globalenv()) else NULL
  if (!is.null(xr) && !identical(xr$outcome, spec$out)) xr <- NULL
  r3 <- cr$rule3; t2 <- if (!is.null(cr$line3ft2) && is.null(cr$line3ft2$error)) cr$line3ft2 else NULL
  eff <- if (is.null(xr)) NULL else xr$effects; lab2 <- if (!is.null(t2)) sprintf("line 3  second tier (x%g)", t2$bic) else "no second tier"
  cbind(base[, c("disease", "status")], data.frame(
    n = .b$cnt(cr$n), cases = .b$cnt(cr$cases), ages = base$ages, biomarkers = base$biomarkers,
    multiplier = r3$bic, false_alarm = round(r3$fa, 4),
    change_ages = .b$ages(cr$line3ft$per), change_points = .b$fmt(cr$line3ft$per, cr$biomarkers),
    multiplier_2 = r3$bic2, false_alarm_2 = round(r3$fa2, 4),
    change_ages_2 = .b$ages(if (is.null(t2)) cr$line3ft$per else t2$per), change_points_2 = .b$fmt(if (is.null(t2)) cr$line3ft$per else t2$per, cr$biomarkers),
    line1 = if (!is.null(cr$std1$error)) paste("not run:", cr$std1$error) else .b$fmt(cr$std1$per, cr$biomarkers),
    line2 = if (!is.null(cr$std2$error)) paste("not run:", cr$std2$error) else .b$fmt(cr$std2$per, cr$biomarkers),
    cox_bic_change_line3 = .b$cox(eff, "line 3  sparse group lasso", "bic_change"), cox_p_line3 = .b$cox(eff, "line 3  sparse group lasso", "p"),
    cox_bic_change_2 = if (is.null(t2)) .b$cox(eff, "line 3  sparse group lasso", "bic_change") else .b$cox(eff, lab2, "bic_change"),
    cox_bic_change_line1 = .b$cox(eff, "line 1", "bic_change"), cox_bic_change_line2 = .b$cox(eff, "line 2", "bic_change"),
    cox_covariates = if (is.null(xr)) "" else paste(xr$covariates, collapse = ";"),
    stringsAsFactors = FALSE))
}

## ---- run --------------------------------------------------------------------------------------------------------------------
## Everything per disease happens inside functions: the scripts are sourced into the session and overwrite ordinary names there.
.b$step <- function(i) {
  r <- .b$tab[i, ]; old <- .b$read_row(r$disease); st <- if (is.null(old)) "" else old$status
  if (!.b$RERUN && (identical(st, "done") || startsWith(st, "skipped"))) { cat(sprintf("  [%d] %-24s already %s\n", i, r$disease, st)); return(invisible(NULL)) }
  t1 <- Sys.time(); cat(sprintf("  [%d] %-24s running ... ", i, r$disease)); flush.console()
  row <- tryCatch(.b$run_one(r), error = function(e) data.frame(disease = r$disease, status = paste("error:", conditionMessage(e)), stringsAsFactors = FALSE))
  if (!nzchar(row$status)) row$status <- "done"
  row$minutes <- round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1)
  dir.create(file.path(.b$root, r$disease), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(row[, c(intersect(.b$COLS, names(row)), setdiff(names(row), .b$COLS)), drop = FALSE], .b$row_file(r$disease), row.names = FALSE, na = "")
  .b$write_sum()
  cat(sprintf("%s (%.1f min)%s\n", row$status, row$minutes, if (identical(row$status, "done")) paste0(" | change ages: ", row$change_ages, " | second tier: ", row$change_ages_2) else ""))
  invisible(NULL)
}
.b$report <- function() {
  S <- .b$write_sum(); if (is.null(S)) S <- data.frame(disease = character(0), status = character(0), stringsAsFactors = FALSE)
  dn <- S[S$status == "done", , drop = FALSE]
  cat(sprintf("\n==================== Summary (%s) ====================\n", .b$sum_file))
  cat(sprintf("  diseases in the table: %d | done: %d | skipped: %d | stopped with an error: %d | not run yet: %d\n", nrow(.b$tab), nrow(dn),
              sum(startsWith(S$status, "skipped")), sum(startsWith(S$status, "error")), nrow(.b$tab) - nrow(S)))
  if (nrow(dn)) {
    fa <- as.numeric(dn$false_alarm); fa2 <- as.numeric(dn$false_alarm_2)
    k1 <- sum(dn$change_ages != "none"); k2 <- sum(dn$change_ages_2 != "none")
    cat(sprintf("  with at least one change point: main result %d of %d; second tier %d of %d\n", k1, nrow(dn), k2, nrow(dn)))
    cat(sprintf("  if no disease had a real change, about %.1f (main result) and %.1f (second tier) of these %d would still show one by chance\n",
                sum(fa), sum(fa2), nrow(dn)))
    cat("  (the sum of the diseases' own false-alarm rates from rule 3). No correction across diseases is applied here.\n")
    w <- max(8, nchar(dn$disease))
    cat(sprintf("\n  %-*s %8s  %-30s %s\n", w, "disease", "cases", "change ages (main | second tier)", "change points (main)"))
    for (j in seq_len(nrow(dn))) cat(sprintf("  %-*s %8s  %-30s %s\n", w, dn$disease[j], dn$cases[j], paste(dn$change_ages[j], "|", dn$change_ages_2[j]), dn$change_points[j]))
  }
  bad <- S[!S$status %in% "done", , drop = FALSE]
  if (nrow(bad)) { cat("\n  not done:\n"); for (j in seq_len(nrow(bad))) cat(sprintf("    %-24s %s\n", bad$disease[j], bad$status[j])) }
  cat(sprintf("\n  per-disease logs: %s/<disease>/run.log | runtime %.1f min\n", .b$root, as.numeric(difftime(Sys.time(), .b$t0, units = "mins"))))
  S
}

cat(sprintf("cp_batch.R | disease table: %s (%d rows, running %d) | results: %s\n", basename(.b$DISEASES), nrow(.b$tab), length(.b$rows), .b$root))
cat(sprintf("  scripts: %s | MIN_CASES %g | RERUN %s\n", .b$SCRIPTS, .b$MIN_CASES, .b$RERUN))
invisible(lapply(.b$rows, .b$step))
suppressWarnings(rm(list = intersect(.b$CLEAR, ls(envir = globalenv(), all.names = TRUE)), envir = globalenv()))   # no per-disease setting is left in the session
if (!is.null(.b$N_CORES)) N_CORES <- .b$N_CORES
BATCH_RESULT <- .b$report()
