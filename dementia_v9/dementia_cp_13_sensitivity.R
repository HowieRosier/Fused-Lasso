## =============================================================================
## dementia_cp_13_sensitivity.R
## Line 3 (sparse group lasso, fine-tuned) on the paper's five biomarkers: how much do the change points depend on the
## settings of the method?
##
## SETTINGS CARD. Set these in the R console before source(); this file itself is not meant to be edited. Defaults in brackets.
##   1. What to analyse: COHORT and the cohort settings (as for dementia_cp_07_tune.R); custom cohorts also BIOMARKERS and ADJUST
##      (default: those of the dementia_cp_08_compare.R run on the same file and outcome in this R session)
##   2. Method: nothing to set. This script is the sensitivity analysis: it runs the grids below, written down before the run, and
##      marks the setting of the main analysis with '<- main'.
##   3. Running: N_CORES (all cores), NULL_SIMS (dementia 400; cvd and custom 500, as rule 3; fewer is faster, but the rates and the
##      multipliers by rule 3 are then less exact), IN_CSV, TUNE_FILE (~/dementia_cp_07_tune.R)
##   4. Fixed: everything else, including the grids.
##
## The main analysis is NOT changed by this script. Its settings were fixed before its results were seen:
##   age groups of at least 40 dementia cases; fine-tuning eps 1, halved at every stage, at most 6 stages; penalty
##   multiplier 2.5 = the smallest with a false alarm of at most 5% in data with no change (rule 3 of
##   dementia_cp_12_panel.R; with the v9 standard errors: 36% at 1.5, 14% at 2, 6.6% at 2.25, 3.8% at 2.5; 500 data sets).
## This script repeats the analysis with other settings, as a sensitivity table. The grids below were written down before
## the run; every setting is reported, none is picked afterwards.
##   A. Age groups: at least 30, 40, 60, 80, 100, 170 cases per group (40 = main analysis; 100 and 170 are the age groups
##      of the 10- and 18-biomarker panels). For each: the multiplier by rule 3 and the change points; also the change
##      points with the multiplier held at 2.5.
##   B. Penalty multiplier (main age groups): 1.5, 2, 2.25, 2.5, 2.75, 3, 3.5, 4. For each: false alarm and change points.
##   C. Fine-tuning (main age groups, main multiplier): starting eps 0.5, 1, 2 x decay 0.25, 0.5, 0.75; no fine-tuning at
##      all (the plain sparse group lasso); a finer search grid (mixing weight in steps of 0.1, 100 penalty strengths).
##      For each: change points, criterion (lower = better fit for the same penalty) and false alarm.
## Already searched inside line 3 in every run (not a setting to choose by hand): the mixing weight alpha (0, 0.25, 0.5,
## 0.75, 1) and the penalty strength lambda (60 values) - at every stage the pair with the smallest criterion is taken.
## 'false alarm' = share of simulated data sets with no change at all (estimate = standard error x noise) in which the
## method reports at least one change point.
## Per-age models and line 3 are the functions of dementia_cp_07_tune.R (read from TUNE_FILE). Every per-age model is
## adjusted as the paper's adjusted analysis (sex at birth, antihypertensive drugs, imp_bmi, imp_ldlc, imp_hdl, imp_trig).
## Output: model-level only (ages, jumps, rates). A CSV is saved in ~/dementia_v9/.
## Run:  source("~/dementia_cp_13_sensitivity.R")        (about 40 min on 4 cores; progress is printed)
## Options: NULL_SIMS (400), N_CORES, IN_CSV, TUNE_FILE ("~/dementia_cp_07_tune.R").
## CVD cohort: COHORT <- "cvd" (kept for the R session). Adjusted for sex at birth, antihypertensives, statins and imp_sbp, imp_bmi,
## imp_ldlc, imp_hdl, imp_trig; ages 30-79 (or AGE_MIN); the main multiplier is set by rule 3 from the CVD estimates (500 data
## sets, as dementia_cp_07_tune.R and dementia_cp_08_compare.R), and NULL_SIMS defaults to 500 so that every rate uses the same count.
## Second tier (CVD and later cohorts; decided 2026-12-01): rule 3 with at most 10% false alarm. A and C are repeated at the
## second-tier multiplier (A2, C2; C2 without false-alarm rates), B marks it, and the summary lists both tiers. The summary also
## counts, among the fine-tuning settings, those that reach the lowest criterion (within 0.5): a higher criterion is a worse fit.
## Any other cohort (version 1.3): COHORT <- "custom" with IN_CSV and OUTCOME (and the optional TIME, AGE_COL, DISEASE, AGE_MIN, AGE_MAX,
## OUT_DIR of dementia_cp_07_tune.R 8.3). Rule 3 and both tiers as for CVD. Biomarkers and adjustment: BIOMARKERS and ADJUST if set,
## otherwise those of the dementia_cp_08_compare.R run on the same file and outcome in this R session, otherwise the paper's five
## biomarkers without adjustment. The grids are the same for every cohort.
## =============================================================================

.o <- function(n, d) if (exists(n, envir = globalenv(), inherits = FALSE)) get(n, envir = globalenv()) else d
.COH13 <- tolower(as.character(.o("COHORT", "dementia")))
if (!.COH13 %in% c("dementia", "cvd", "custom")) stop("COHORT must be \"dementia\", \"cvd\" or \"custom\".", call. = FALSE)
C13 <- list(dem = .COH13 == "dementia", out = if (.COH13 == "dementia") "Dementia" else "CVD", lab = if (.COH13 == "dementia") "dementia" else "CVD",
            dir = if (.COH13 == "dementia") "~/dementia_v9" else "~/cvd_v9", glob = if (.COH13 == "dementia") "dementia_v9_analysis_*.csv" else "cvd_v9_analysis_*.csv")
C13$amin <- as.integer(.o("AGE_MIN", if (C13$dem) 45L else 30L)); C13$amax <- 79L
P <- list(IN_CSV = .o("IN_CSV", ""), TUNE_FILE = .o("TUNE_FILE", "~/dementia_cp_07_tune.R"),
          N_CORES = as.integer(.o("N_CORES", max(1L, parallel::detectCores()))), NULL_SIMS = as.integer(.o("NULL_SIMS", if (C13$dem) 400 else 500)))
suppressWarnings(rm(list = intersect("NULL_SIMS", ls(envir = globalenv())), envir = globalenv()))
## fixed before the run (see the header)
ORIG <- c("sbp", "bmi", "ldlc", "hdl", "trig"); ADJ_ORIG <- c("sex_at_birth", "anti", "imp_bmi", "imp_ldlc", "imp_hdl", "imp_trig")
if (!C13$dem) ADJ_ORIG <- c("sex_at_birth", "anti", "statin", "imp_sbp", "imp_bmi", "imp_ldlc", "imp_hdl", "imp_trig")   # CVD, fixed with the CVD cohort
`%||%` <- function(a, b) if (is.null(a)) b else a
if (.COH13 == "custom") {           # the cohort settings and row rules, from the functions of dementia_cp_07_tune.R 8.3
  tf0 <- path.expand(P$TUNE_FILE); if (!file.exists(tf0)) stop("dementia_cp_07_tune.R not found at ", tf0, " (set TUNE_FILE).", call. = FALSE)
  C13$E0 <- new.env(parent = globalenv())
  for (e in parse(tf0)) if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) &&
                            as.character(e[[2]]) %in% c("cust_spec", "cust_prep", "cnt", "drop_txt")) eval(e, C13$E0)
  if (!exists("cust_prep", envir = C13$E0, inherits = FALSE)) stop("dementia_cp_07_tune.R is older than version 8.3: COHORT = \"custom\" needs 8.3.", call. = FALSE)
  C13$cs <- C13$E0$cust_spec(); C13$lab <- C13$cs$label; C13$dir <- C13$cs$dir; C13$amin <- C13$cs$age_min; C13$amax <- C13$cs$age_max; P$IN_CSV <- C13$cs$file
  C13$cmp_ok <- exists("CMP_RESULT") && identical(CMP_RESULT$cohort, "custom") && identical(CMP_RESULT$outcome, C13$cs$out) &&
    identical(normalizePath(CMP_RESULT$file %||% "", mustWork = FALSE), normalizePath(C13$cs$file, mustWork = FALSE))
  C13$src <- c(biomarkers = if (exists("BIOMARKERS", envir = globalenv(), inherits = FALSE)) "BIOMARKERS" else if (C13$cmp_ok) "the 08 run in this R session" else "default",
               adjust = if (exists("ADJUST", envir = globalenv(), inherits = FALSE)) "ADJUST" else if (C13$cmp_ok) "the 08 run in this R session" else "default (none)")
  ORIG <- as.character(.o("BIOMARKERS", if (C13$cmp_ok) CMP_RESULT$biomarkers else ORIG))
  ADJ_ORIG <- as.character(.o("ADJUST", if (C13$cmp_ok) (CMP_RESULT$adjust %||% character(0)) else character(0)))
  suppressWarnings(rm(list = intersect(c("BIOMARKERS", "ADJUST"), ls(envir = globalenv())), envir = globalenv()))
}
BIN_GRID <- c(30, 40, 60, 80, 100, 170); BIN_MAIN <- 40; BIC_MAIN <- 2.5
BIC_GRID <- c(1.5, 2, 2.5, 3, 3.5, 4, 5, 6); FA_MAX <- 0.05                  # rule 3, as dementia_cp_12_panel.R
FA_MAX2 <- 0.10                                                              # second tier (CVD and later cohorts), as dementia_cp_07_tune.R 8.2
CRIT_TOL <- 0.5                                                              # 'reaches the lowest criterion' (summary): within 0.5
MULT_GRID <- c(1.5, 2, 2.25, 2.5, 2.75, 3, 3.5, 4)
EPS_GRID <- c(0.5, 1, 2); DECAY_GRID <- c(0.25, 0.5, 0.75); FT_MAIN <- list(eps0 = 1, decay = 0.5, stages = 6L)
ALPHA_MAIN <- c(0, 0.25, 0.5, 0.75, 1); NLAM_MAIN <- 60L

t0 <- Sys.time(); options(width = 170)
for (p in c("dplyr", "tidyr", "purrr", "tibble", "sparsegl")) if (!requireNamespace(p, quietly = TRUE)) utils::install.packages(p, quiet = TRUE)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(tibble); library(sparsegl) })
hdr <- function(s) cat("\n==================== ", s, " ====================\n", sep = "")
mins <- function() sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

## ---- the functions of 07 ---------------------------------------------------------------------------
tf <- path.expand(P$TUNE_FILE)
if (!file.exists(tf)) stop("dementia_cp_07_tune.R not found at ", tf, " (set TUNE_FILE).", call. = FALSE)
E <- new.env(parent = globalenv())
WANT <- c("form_for", "fit_kernel", "make_bins", "fit_bin", "step1", "ft_line3", if (!C13$dem) c("RULE3", "rule3_bic"))
for (e in parse(tf)) if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) && as.character(e[[2]]) %in% WANT) eval(e, E)
if (length(setdiff(WANT, ls(E)))) stop("These functions are missing in ", tf, ": ", paste(setdiff(WANT, ls(E)), collapse = ", "), call. = FALSE)
V07 <- sub('^SCRIPT_VERSION <- "(.*)".*$', "\\1", grep("^SCRIPT_VERSION <-", readLines(tf), value = TRUE)[1])
set_run <- function(bin_min) {
  E$biomarkers <- ORIG; E$K <- length(ORIG); E$form_txt <- paste("Dementia ~", paste(ORIG, collapse = " + "))
  E$cfg <- list(AGE_EST = "bins", ADJUST = ADJ_ORIG, BIN_MIN_EVENTS = bin_min, MIN_EVENTS = 100, H_MAX = 10, AGE_MIN = C13$amin, AGE_MAX = C13$amax)
}

## ---- data -----------------------------------------------------------------------------------------
loc <- if (nzchar(P$IN_CSV)) path.expand(P$IN_CSV) else {
  f <- sort(Sys.glob(path.expand(file.path(C13$dir, C13$glob))), decreasing = TRUE); if (length(f)) f[1] else "" }
if (!nzchar(loc) || !file.exists(loc)) stop(if (.COH13 == "custom") sprintf("Analysis file not found: %s", loc) else
  sprintf("Analysis file not found: run %s first (or set IN_CSV).", if (C13$dem) "dementia_cp_02_v9_cohort.R" else "cvd_cp_02_v9_cohort.R"), call. = FALSE)
C13$drop <- NULL
if (.COH13 == "custom") {           # the rows of 07 for this cohort (see the header of 07)
  .cp <- C13$E0$cust_prep(utils::read.csv(loc, check.names = FALSE), C13$cs, ORIG, ADJ_ORIG); A0 <- .cp$d; C13$drop <- .cp$drop; rm(.cp)
} else {
A0 <- utils::read.csv(loc, stringsAsFactors = FALSE)
miss <- setdiff(c(C13$out, "age", ORIG, ADJ_ORIG), names(A0))
if (length(miss)) stop("The analysis file has no column(s): ", paste(miss, collapse = ", "), call. = FALSE)
if (!C13$dem || C13$amin != 45L) {   # the rows of 07: time2 > 0, the age range, LDL < 400, TG < 700
  if (!C13$dem) A0$Dementia <- A0[[C13$out]]
  A0 <- A0[is.finite(A0$time2) & A0$time2 > 0 & is.finite(A0$age) & A0$age >= C13$amin & A0$age < 80 & A0$ldlc < 400 & A0$trig < 700, , drop = FALSE] }
}

prep <- function(bms, adjust) {     # as 07: complete biomarkers; text adjusters -> groups (missing = own group, < 200 pooled)
  d <- A0[stats::complete.cases(A0[, bms, drop = FALSE]), unique(c("Dementia", "age", bms, adjust)), drop = FALSE]
  for (v in adjust) {
    if (is.numeric(d[[v]]) || is.logical(d[[v]])) { d[[v]] <- as.numeric(d[[v]]); d <- d[is.finite(d[[v]]), , drop = FALSE]
    } else { x <- as.character(d[[v]]); x[is.na(x) | !nzchar(x)] <- "unknown"; tb <- table(x); x[x %in% names(tb)[tb < 200]] <- "other (pooled)"
      d[[v]] <- factor(x) }
  }
  d
}
perage <- function(d, bins) { for (bm in E$biomarkers) d[[bm]] <- as.numeric(scale(d[[bm]])); E$step1(d, bins) }   # as 07 run_once
mats <- function(pa) {              # as 07 step2: age groups x biomarkers; an age group with any estimate missing is left out
  bms <- E$biomarkers; ag <- sort(unique(pa$age_grid))
  grab <- function(col) vapply(bms, function(b) { x <- pa[pa$term == b, ]; x[[col]][match(ag, x$age_grid)] }, numeric(length(ag)))
  Y <- matrix(grab("estimate"), length(ag)); SE <- matrix(grab("se"), length(ag)); colnames(Y) <- colnames(SE) <- bms
  keep <- apply(Y, 1, function(r) all(is.finite(r))) & apply(SE, 1, function(r) all(is.finite(r) & r > 0))
  list(Y = Y[keep, , drop = FALSE], SE = SE[keep, , drop = FALSE], age = ag[keep], lost = ag[!keep])
}
## line 3; the defaults are those of 07 (and of the main analysis)
ft <- function(Y, SE, bic, eps0 = FT_MAIN$eps0, decay = FT_MAIN$decay, stages = FT_MAIN$stages, alphas = ALPHA_MAIN, nlambda = NLAM_MAIN)
  E$ft_line3(Y, SE, age_cost = bic - 1, jump_cost = 1, eps0 = eps0, decay = decay, max_stage = stages, alphas = alphas, nlambda = nlambda)
jumps_of <- function(M, cuts) lapply(seq_len(ncol(M$Y)), function(k) { cu <- cuts[[k]]; b <- nrow(M$Y); st <- c(1L, cu); en <- c(cu - 1L, b); w <- 1 / M$SE[, k]^2
  lev <- vapply(seq_along(st), function(i) sum(w[st[i]:en[i]] * M$Y[st[i]:en[i], k]) / sum(w[st[i]:en[i]]), numeric(1))
  if (length(cu)) data.frame(age = M$age[cu], jump = diff(lev)) else data.frame(age = numeric(0), jump = numeric(0)) })
## a jump at the second age group only moves the first group, one at the last group only the last: one age group on its own, marked *
edge_mark <- function(a, M) ifelse(a %in% c(M$age[2], M$age[length(M$age)]), "*", "")
cp_txt <- function(M, cuts) { J <- jumps_of(M, cuts); has <- vapply(J, nrow, integer(1)) > 0
  if (!any(has)) "none" else paste(vapply(which(has), function(k) sprintf("%s %s", ORIG[k], paste(sprintf("%d%s (%+.2f)", J[[k]]$age, edge_mark(J[[k]]$age, M), J[[k]]$jump),
                                                                                                    collapse = ", ")), ""), collapse = " | ") }
false_alarm <- function(SE, bic, ...) mean(unlist(parallel::mclapply(seq_len(P$NULL_SIMS), function(i) {   # data with no change: estimate = SE x noise
  set.seed(20261121 + i); r <- ft(SE * matrix(stats::rnorm(length(SE)), nrow(SE)), SE, bic, ...); any(lengths(r$cuts) > 0) },
  mc.cores = P$N_CORES, mc.set.seed = FALSE)))
choose_bic <- function(SE) {        # rule 3, as dementia_cp_12_panel.R
  tab <- data.frame(bic = numeric(0), fa = numeric(0))
  for (b in BIC_GRID) { tab <- rbind(tab, data.frame(bic = b, fa = false_alarm(SE, b))); if (tail(tab$fa, 1) <= FA_MAX) break }
  i <- match(tail(tab$bic, 1), BIC_GRID)
  if (tail(tab$fa, 1) <= FA_MAX && i > 1) { mid <- (BIC_GRID[i] + BIC_GRID[i - 1]) / 2
    tab <- rbind(tab, data.frame(bic = mid, fa = false_alarm(SE, mid))) }
  tab <- tab[order(tab$bic), ]
  pick <- if (any(tab$fa <= FA_MAX)) min(tab$bic[tab$fa <= FA_MAX]) else max(BIC_GRID)
  out <- list(bic = pick, fa = tab$fa[tab$bic == pick], tab = tab)
  if (!C13$dem) out <- add_tier2(out, SE)
  out
}
add_tier2 <- function(cb, SE) {     # the same rule with at most FA_MAX2: the first grid value at or under it, and the midpoint below it
  tab <- cb$tab; gt <- tab[tab$bic %in% BIC_GRID, , drop = FALSE]; gt <- gt[order(gt$bic), , drop = FALSE]; j <- which(gt$fa <= FA_MAX2)[1]
  if (!is.na(j)) { i2 <- match(gt$bic[j], BIC_GRID)
    if (i2 > 1) { mid2 <- (BIC_GRID[i2] + BIC_GRID[i2 - 1]) / 2
      if (!any(abs(tab$bic - mid2) < 1e-9)) tab <- rbind(tab, data.frame(bic = mid2, fa = false_alarm(SE, mid2))) } }
  tab <- tab[order(tab$bic), ]; ok <- tab$fa <= FA_MAX2
  cb$tab <- tab; cb$bic2 <- if (any(ok)) min(tab$bic[ok]) else max(BIC_GRID); cb$fa2 <- tab$fa[abs(tab$bic - cb$bic2) < 1e-9][1]; cb
}
pc <- function(x) sprintf("%.1f%%", 100 * x)
OUT <- list(); add <- function(..., second_tier = FALSE) OUT[[length(OUT) + 1]] <<- data.frame(..., second_tier = second_tier, stringsAsFactors = FALSE)

hdr("Settings")
set_run(BIN_MAIN); D <- prep(ORIG, ADJ_ORIG)
R3MAIN <- NULL
if (!C13$dem) {                     # CVD: the main multiplier by rule 3, from the main age groups
  M0x <- mats(perage(D, E$make_bins(D)))
  R3MAIN <- E$rule3_bic(M0x$SE, sims = P$NULL_SIMS, cores = P$N_CORES, cache_dir = C13$dir); BIC_MAIN <- R3MAIN$bic
  if (is.null(R3MAIN$bic2)) stop("dementia_cp_07_tune.R is older than version 8.2 (rule 3 without the second tier): upload 8.2 first.", call. = FALSE)
}
TIER2 <- !C13$dem && !isTRUE(all.equal(R3MAIN$bic2, BIC_MAIN)); BIC2_MAIN <- if (C13$dem) NA_real_ else R3MAIN$bic2
cnt13 <- function(n) if (is.finite(n) && n >= 1 && n <= 20) "<=20" else format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
cat(sprintf("  script: dementia_cp_13_sensitivity.R, version 1.3 (2026-12-04; grids fixed before the run) | input: %s | N %s, %s cases %s%s\n",
            basename(loc), cnt13(nrow(D)), C13$lab, cnt13(sum(D$Dementia)),
            if (.COH13 == "custom") sprintf(" | cohort %s, ages %d-%d", C13$lab, C13$amin, C13$amax) else
              if (!C13$dem || C13$amin != 45L) sprintf(" | cohort %s, ages %d-79", .COH13, C13$amin) else ""))
if (!is.null(C13$drop)) cat("  ", C13$E0$drop_txt(C13$drop, C13$amin, C13$amax), "\n", sep = "")
if (.COH13 == "custom") cat(sprintf("  biomarkers from: %s | adjustment from: %s\n", C13$src[["biomarkers"]], C13$src[["adjust"]]))
if (!is.null(R3MAIN)) cat(sprintf("  main multiplier: %g by rule 3 (false alarm %.1f%% in %d data sets; %s)%s\n", R3MAIN$bic, 100 * R3MAIN$fa, R3MAIN$sims,
                                  paste(sprintf("%g: %.1f%%", R3MAIN$tab$bic, 100 * R3MAIN$tab$fa), collapse = ", "), if (isTRUE(R3MAIN$cached)) " [reused from rule3_cache.csv]" else ""))
if (!C13$dem) cat(sprintf("  second tier: multiplier %g (false alarm %.1f%%; the same rule with at most %g%%)%s\n", BIC2_MAIN, 100 * R3MAIN$fa2, 100 * FA_MAX2,
                          if (TIER2) "" else ": the same as the main multiplier, so the second tier is the main result"))
cat(sprintf("  functions of dementia_cp_07_tune.R version %s | biomarkers: %s | adjusted for: %s | %d null data sets per false-alarm rate | %d core(s)\n",
            V07, paste(ORIG, collapse = ", "), if (length(ADJ_ORIG)) paste(ADJ_ORIG, collapse = ", ") else "nothing", P$NULL_SIMS, P$N_CORES))
cat("  '<- main' marks the setting of the main analysis. Jumps in log-odds per SD.\n")

## ---- A. age groups ----------------------------------------------------------------------------------
hdr("A. Age groups (how many cases each group must have)")
cat(sprintf("    %-10s %-11s %-26s %s\n", "min cases", "age groups", "multiplier (false alarm)", sprintf("change points   [in brackets: with the multiplier held at %g, where rule 3 gives another one]", BIC_MAIN)))
MA <- list()
for (bm in BIN_GRID) {
  set_run(bm); bins <- E$make_bins(D); M <- mats(perage(D, bins)); cb <- if (!is.null(R3MAIN) && bm == BIN_MAIN) R3MAIN else choose_bic(M$SE)
  r <- ft(M$Y, M$SE, cb$bic); r25 <- if (isTRUE(all.equal(cb$bic, BIC_MAIN))) r else ft(M$Y, M$SE, BIC_MAIN)
  r2 <- if (C13$dem) NULL else if (isTRUE(all.equal(cb$bic2, cb$bic))) r else ft(M$Y, M$SE, cb$bic2)
  MA[[as.character(bm)]] <- list(M = M, cb = cb, r = r, r2 = r2)
  same <- isTRUE(all.equal(cb$bic, BIC_MAIN))
  cat(sprintf("    %-10d %-11d %-26s %s%s%s  (%s)\n", bm, nrow(M$Y), sprintf("%g (%s)", cb$bic, pc(cb$fa)), cp_txt(M, r$cuts),
              if (same) "" else sprintf("   [at %g: %s]", BIC_MAIN, cp_txt(M, r25$cuts)), if (bm == BIN_MAIN) "   <- main" else "", mins()))
  add(part = "A age groups", setting = sprintf("at least %d cases", bm), main = bm == BIN_MAIN, age_groups = nrow(M$Y), multiplier = cb$bic, false_alarm = cb$fa,
      change_points = cp_txt(M, r$cuts), criterion = r$crit, stages = length(r$log) - 1L, change_points_at_2.5 = cp_txt(M, r25$cuts))
}
cat("  coarser age groups place a change less exactly (a jump can only sit between two groups) and average over more ages.\n")
if (C13$dem) {
cat(sprintf("  the main analysis uses the multiplier 2.5 (set earlier from 500 simulated data sets); with %d data sets per rate, rule 3 can land\n", P$NULL_SIMS))
cat("  one step beside it, and the brackets then show the result at 2.5.\n")
} else cat(sprintf("  the main analysis uses the multiplier %g (rule 3 on the main age groups); the brackets show the result at %g where another\n  setting gives another multiplier.\n", BIC_MAIN, BIC_MAIN))
if (!C13$dem) {
  cat(sprintf("\n  A2. Second tier: each setting with its own multiplier by the same rule with at most %g%% false alarm\n", 100 * FA_MAX2))
  cat(sprintf("    %-10s %-11s %-26s %s\n", "min cases", "age groups", "multiplier (false alarm)", "change points"))
  for (bm in BIN_GRID) { a <- MA[[as.character(bm)]]
    cat(sprintf("    %-10d %-11d %-26s %s%s\n", bm, nrow(a$M$Y), sprintf("%g (%s)", a$cb$bic2, pc(a$cb$fa2)), cp_txt(a$M, a$r2$cuts), if (bm == BIN_MAIN) "   <- main" else ""))
    add(part = "A2 age groups, second tier", setting = sprintf("at least %d cases", bm), main = bm == BIN_MAIN, age_groups = nrow(a$M$Y), multiplier = a$cb$bic2,
        false_alarm = a$cb$fa2, change_points = cp_txt(a$M, a$r2$cuts), criterion = a$r2$crit, stages = length(a$r2$log) - 1L, change_points_at_2.5 = NA_character_,
        second_tier = TRUE)
  }
}

## ---- B. penalty multiplier ----------------------------------------------------------------------------
hdr(sprintf("B. Penalty multiplier (age groups of at least %d cases)", BIN_MAIN))
M0 <- MA[[as.character(BIN_MAIN)]]$M; CB0 <- MA[[as.character(BIN_MAIN)]]$cb; BIC0 <- BIC_MAIN; FA_MAIN <- NA_real_
cat(sprintf("    %-11s %-13s %s\n", "multiplier", "false alarm", "change points"))
for (b in sort(unique(c(MULT_GRID, BIC0, if (!C13$dem) BIC2_MAIN)))) {
  hit <- which(abs(CB0$tab$bic - b) < 1e-9); fa <- if (length(hit)) CB0$tab$fa[hit[1]] else false_alarm(M0$SE, b)
  r <- ft(M0$Y, M0$SE, b)
  if (isTRUE(all.equal(b, BIC0))) FA_MAIN <- fa
  is2 <- TIER2 && isTRUE(all.equal(b, BIC2_MAIN))
  cat(sprintf("    %-11g %-13s %s%s\n", b, pc(fa), cp_txt(M0, r$cuts), if (isTRUE(all.equal(b, BIC0))) "   <- main" else if (is2) "   <- second tier" else ""))
  add(part = "B multiplier", setting = sprintf("multiplier %g", b), main = isTRUE(all.equal(b, BIC0)), age_groups = nrow(M0$Y), multiplier = b, false_alarm = fa,
      change_points = cp_txt(M0, r$cuts), criterion = r$crit, stages = length(r$log) - 1L, change_points_at_2.5 = NA_character_, second_tier = is2)
}
cat(sprintf("  the false-alarm rates here come from %d simulated data sets each, so they move by about 1 point from run to run.\n", P$NULL_SIMS))
cat(sprintf("  A smaller multiplier finds more change points, but more of them are false; a larger one keeps only the strongest. (%s)\n", mins()))

## ---- C. fine-tuning -----------------------------------------------------------------------------------
hdr(sprintf("C. Fine-tuning of line 3 (age groups of at least %d cases, multiplier %g)", BIN_MAIN, BIC0))
cat(sprintf("    %-44s %-7s %-10s %-12s %s\n", "setting", "stages", "criterion", "false alarm", "change points"))
rowC <- function(label, main = FALSE, ...) {
  r <- ft(M0$Y, M0$SE, BIC0, ...); fa <- if (main) FA_MAIN else false_alarm(M0$SE, BIC0, ...)
  cat(sprintf("    %-44s %-7d %-10.1f %-12s %s%s\n", label, length(r$log) - 1L, r$crit, pc(fa), cp_txt(M0, r$cuts), if (main) "   <- main" else ""))
  add(part = "C fine-tuning", setting = label, main = main, age_groups = nrow(M0$Y), multiplier = BIC0, false_alarm = fa, change_points = cp_txt(M0, r$cuts),
      criterion = r$crit, stages = length(r$log) - 1L, change_points_at_2.5 = NA_character_)
}
rowC("no fine-tuning (plain sparse group lasso)", stages = 0L)
for (e0 in EPS_GRID) for (dc in DECAY_GRID)
  rowC(sprintf("eps %g, x %g at every stage", e0, dc), main = isTRUE(all.equal(e0, FT_MAIN$eps0)) && isTRUE(all.equal(dc, FT_MAIN$decay)), eps0 = e0, decay = dc)
rowC("finer search grid (alpha by 0.1, 100 lambdas)", alphas = seq(0, 1, by = 0.1), nlambda = 100L)
cat("  criterion = misfit + penalty; with the same data and multiplier, a lower value is a better staircase. Settings that reach the\n")
cat("  same criterion and the same change points do not matter for the result.\n")
if (TIER2) {
  cat(sprintf("\n  C2. Second tier: the same settings with the second-tier multiplier %g (search only; the false alarm %.1f%% is that of the main setting)\n",
              BIC2_MAIN, 100 * R3MAIN$fa2))
  cat(sprintf("    %-44s %-7s %-10s %s\n", "setting", "stages", "criterion", "change points"))
  rowC2 <- function(label, main = FALSE, ...) {
    r <- ft(M0$Y, M0$SE, BIC2_MAIN, ...)
    cat(sprintf("    %-44s %-7d %-10.1f %s%s\n", label, length(r$log) - 1L, r$crit, cp_txt(M0, r$cuts), if (main) "   <- main" else ""))
    add(part = "C2 fine-tuning, second tier", setting = label, main = main, age_groups = nrow(M0$Y), multiplier = BIC2_MAIN, false_alarm = if (main) R3MAIN$fa2 else NA_real_,
        change_points = cp_txt(M0, r$cuts), criterion = r$crit, stages = length(r$log) - 1L, change_points_at_2.5 = NA_character_, second_tier = TRUE)
  }
  rowC2("no fine-tuning (plain sparse group lasso)", stages = 0L)
  for (e0 in EPS_GRID) for (dc in DECAY_GRID)
    rowC2(sprintf("eps %g, x %g at every stage", e0, dc), main = isTRUE(all.equal(e0, FT_MAIN$eps0)) && isTRUE(all.equal(dc, FT_MAIN$decay)), eps0 = e0, decay = dc)
  rowC2("finer search grid (alpha by 0.1, 100 lambdas)", alphas = seq(0, 1, by = 0.1), nlambda = 100L)
}

## ---- summary ------------------------------------------------------------------------------------------
hdr("Summary")
OUT <- do.call(rbind, OUT)
main_cp <- OUT$change_points[OUT$part == "B multiplier" & OUT$main]
ages_of <- function(txt, b) { m <- regmatches(txt, regexpr(paste0("(^| )", b, " [^|]*"), txt)); if (!length(m)) integer(0) else as.integer(regmatches(m, gregexpr("[0-9]+(?=\\*? \\()", m, perl = TRUE))[[1]]) }
near_in <- function(part, b, a, best = FALSE) { x <- OUT[OUT$part == part, , drop = FALSE]
  if (best) x <- x[x$criterion <= min(x$criterion) + CRIT_TOL, , drop = FALSE]
  sprintf("%d of %d", sum(vapply(x$change_points, function(t) any(abs(ages_of(t, b) - a) <= 2), logical(1))), nrow(x)) }
cat(sprintf("  main analysis: %s\n", main_cp))
for (b in ORIG) { a0 <- ages_of(main_cp, b); if (!length(a0)) next
  for (a in a0) { near <- function(part) near_in(part, b, a)
    cat(sprintf("    %s %d (within 2 years): age groups %s | multipliers %s | fine-tuning settings %s (those with the lowest criterion: %s)\n", b, a,
                near("A age groups"), near("B multiplier"), near("C fine-tuning"), near_in("C fine-tuning", b, a, best = TRUE))) } }
other <- unique(unlist(lapply(which(OUT$part %in% c("A age groups", "B multiplier", "C fine-tuning")), function(i) unlist(lapply(ORIG, function(b) { a <- ages_of(OUT$change_points[i], b); a0 <- ages_of(main_cp, b)
  a <- a[!vapply(a, function(x) any(abs(x - a0) <= 2), logical(1))]; if (length(a)) paste(b, a) else NULL })))))
cat(sprintf("  change points that appear only with other settings: %s\n", if (length(other)) paste(sort(other), collapse = ", ") else "none"))
cat(sprintf("  'the lowest criterion' = fine-tuning settings within %g of the lowest criterion in C; a setting with a higher criterion found a worse fit.\n", CRIT_TOL))
if (!C13$dem) {
  sec_cp <- OUT$change_points[OUT$part == "A2 age groups, second tier" & OUT$main]
  cat(sprintf("\n  second tier (multiplier %g, false alarm %.1f%%): %s%s\n", BIC2_MAIN, 100 * R3MAIN$fa2, sec_cp, if (TIER2) "" else "   (the same multiplier as the main analysis)"))
  if (TIER2) for (b in ORIG) { a0 <- ages_of(sec_cp, b); if (!length(a0)) next
    for (a in a0) cat(sprintf("    %s %d (within 2 years): age groups %s | multipliers %s | fine-tuning settings %s (those with the lowest criterion: %s)%s\n", b, a,
                              near_in("A2 age groups, second tier", b, a), near_in("B multiplier", b, a), near_in("C2 fine-tuning, second tier", b, a),
                              near_in("C2 fine-tuning, second tier", b, a, best = TRUE), if (!any(abs(ages_of(main_cp, b) - a) <= 2)) "   <- second tier only" else "")) }
  if (TIER2) cat("  (second tier: each age-group setting at its own second-tier multiplier (A2); the fine-tuning settings at the second-tier multiplier\n   of the main age groups (C2); multipliers: every row of B)\n")
}
if (any(grepl("*", OUT$change_points, fixed = TRUE))) cat("  * = the jump moves only the first or only the last age group: one group on its own, read with caution.\n")
if (!isTRUE(all.equal(BIC_MAIN, 2.5))) names(OUT)[names(OUT) == "change_points_at_2.5"] <- paste0("change_points_at_", BIC_MAIN)
fcsv <- file.path(path.expand(C13$dir), sprintf("sensitivity_%s.csv", format(Sys.time(), "%Y%m%d-%H%M")))
dir.create(dirname(fcsv), showWarnings = FALSE, recursive = TRUE); utils::write.csv(OUT, fcsv, row.names = FALSE)
SENS_RESULT <- OUT
cat(sprintf("\n  saved: %s (model-level numbers only) | total %s\n", basename(fcsv), mins()))
