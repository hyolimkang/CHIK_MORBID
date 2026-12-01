# ---------------------------------------------------------------------------
# v3_functions.R
#
# Shared helpers for the integrated v3 primary analysis (scripts 90-98):
#   population  = core-3 eligible confirmed cases (v2 rules), aged >= 1 year,
#                 without the all-seven-positive underlying-condition pattern;
#   outcomes    = unrestricted SINAN-recorded hospitalisation (H2) and
#                 chikungunya-attributed death within 84 days of onset
#                 (H0 on log(1 + age)).
# Both restrictions are post hoc and informed by data-quality assessment.
#
# Re-uses, read-only:
#   primary_models_functions.R (v2, corrected): cohorts (pm_build_cohorts with
#     the 84-day endpoint), model formulas, pm_fit(), pm_draw_coefs(),
#     pm_standardise(), pm_overall_table(), pm_age_table(), pm_contrasts()
#     (corrected within-count RR intervals), pm_support(), pm_age_support().
# Adapted from branch noncore-adjustment-sensitivity (82bb6db), not copied:
#   all-seven / all-fourteen flag rules (all_seven_yes_functions.R,
#   all14_clinical_signs_functions.R), non-core field status
#   (noncore_adjustment_functions.R), md5 helper.
# Sourced, not run on its own.
# ---------------------------------------------------------------------------

source("02_Script/primary_models_functions.R")

pm3_dir <- "03_Output/primary_analysis_v3_84d_age1plus_noall7"
v3_data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
v3_raw_dir <- "01_Data/sinan_chik_csv"
v3_dict_path <- "01_Data/sinan_chik_docs/dic_dados_chikungunya.pdf"
v3_rec_dir <- file.path(pm3_dir, "record_level")            # git-ignored
v3_flags_path <- file.path(v3_rec_dir, "v3_flags_by_cleaned_row.rds")
v3_cache_dir <- "03_Output/cache/v3"                         # git-ignored
hist_dirs <- c(noncore = "03_Output/noncore_adjustment_sensitivity",
               all7 = "03_Output/all_seven_yes_restricted_sensitivity",
               all14 = "03_Output/all14_clinical_signs_sensitivity",
               v2 = "03_Output/primary_analysis_v2_84d")

## ---- Reconciliation targets ----------------------------------------------------
## v2 cohorts (validated), v3 intermediate targets (instruction; the v2
## infant-exclusion sensitivity), and the historical flag counts of the
## noncore branch (scripts 70, 71 and 84; unrestricted mortality endpoint).
v3_expected <- list(
  cleaned_rows = 2362820L,
  eligible = 1074796L, hosp_n = 776072L, hosp_events = 25363L, death84_n = 983946L, death84_events = 1033L,
  death_n = 983947L, death_events = 1050L,
  eligible_age1 = 1066100L, eligible_age1_noall7 = 1065236L,
  hosp_age1_n = 769720L, hosp_age1_events = 24153L, death84_age1_n = 976225L, death84_age1_events = 992L,
  hist_all7_cleaned = 1540L, hist_all7_confirmed = 877L, hist_all7_eligible = 875L,
  hist_all7_hosp = 621L, hist_all7_hosp_events = 21L, hist_all7_death = 796L, hist_all7_death_events = 0L,
  hist_all14_cleaned = 1320L, hist_all14_recorded = 1928117L, hist_all14_eligible = 848L,
  hist_all14_hosp = 303L, hist_all14_hosp_events = 12L, hist_all14_death = 801L, hist_all14_death_events = 0L,
  hist_all14_among_all7 = 184L, hist_all7_recorded_other = 1926223L, hist_all14_among_other = 1136L)

## ---- Age groups ------------------------------------------------------------------
## Six reporting groups for the >= 1-year population (age stays continuous in
## the models). [lower, upper) on decoded age in years.
v3_age_levels <- c("1-4", "5-14", "15-39", "40-59", "60-74", "75+")
v3_age_labels <- setNames(c("1–4", "5–14", "15–39", "40–59", "60–74", "≥75"), v3_age_levels)
age_schemes$v3 <- list(breaks = c(1, 5, 15, 40, 60, 75, 101), levels = v3_age_levels)
cut_age_v3 <- function(a) cut_age_scheme(a, "v3")
## Seven groups of v2 (all ages) for comparisons.
v2_age_levels <- age_schemes$B$levels
cut_age_v2 <- function(a) cut_age_scheme(a, "B")
## Detailed bands for data-quality tables (infant bands as in v2 script 76).
dq_band_breaks <- c(c(0, 7, 28, 90, 182.625, 365.25) / 365.25, 5, 10, 15, 40, 60, 75, 101)
dq_band_levels <- c("0-6 days", "7-27 days", "28-89 days", "3-5 months", "6-11 months",
                    "1-4 years", "5-9 years", "10-14 years", "15-39 years", "40-59 years", "60-74 years", "75+ years")
cut_dq_band <- function(a) cut(a, dq_band_breaks, labels = dq_band_levels, right = FALSE, include.lowest = TRUE)
dq_band_is_infant <- function(b) as.character(b) %in% dq_band_levels[1:5]

## ---- Field definitions ---------------------------------------------------------------
## Seven SINAN underlying-condition fields (raw name -> cleaned column).
v3_comorb <- c(DIABETES = "diabetes", HIPERTENSA = "hypertension", RENAL = "renal_disease", HEPATOPAT = "hepatopathy",
               HEMATOLOG = "hematologic", ACIDO_PEPT = "peptic_ulcer", AUTO_IMUNE = "autoimmune")
v3_comorb_labels <- c(diabetes = "Diabetes", hypertension = "Hypertension", renal_disease = "Chronic kidney disease",
                      hepatopathy = "Hepatopathy", hematologic = "Haematological disease",
                      peptic_ulcer = "Peptic ulcer disease", autoimmune = "Autoimmune disease")
v3_noncore <- c("hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")
## Fourteen clinical-sign / laboratory-finding fields (dictionary items 24-37).
v3_signs <- c(FEBRE = "Fever", MIALGIA = "Myalgia", CEFALEIA = "Headache", EXANTEMA = "Rash (exanthema)",
              VOMITO = "Vomiting", NAUSEA = "Nausea", DOR_COSTAS = "Back pain", CONJUNTVIT = "Conjunctivitis",
              ARTRITE = "Arthritis", ARTRALGIA = "Severe arthralgia", PETEQUIA_N = "Petechiae",
              LEUCOPENIA = "Leukopenia", LACO = "Positive tourniquet test", DOR_RETRO = "Retro-orbital pain")
v3_sign_dict_item <- setNames(24:37, names(v3_signs))
v3_cleaned_signs <- c(FEBRE = "fever", ARTRALGIA = "arthralgia", EXANTEMA = "rash", MIALGIA = "myalgia", CEFALEIA = "headache")

## Raw yes/no codes: only "1" is yes; only "1"/"2" are recorded. 9, blank,
## row-level missing and structurally absent fields are never yes or no.
v3_code_flags <- function(codes, prefix) {
  yes <- codes == "1"; yes[is.na(yes)] <- FALSE
  rec <- codes == "1" | codes == "2"; rec[is.na(rec)] <- FALSE
  absent <- is.na(codes)
  k <- ncol(codes)
  n_yes <- as.integer(rowSums(yes)); n_rec <- as.integer(rowSums(rec))
  out <- data.table::data.table(n_yes, n_rec, k - as.integer(rowSums(absent)), n_yes == k, n_rec == k)
  data.table::setnames(out, paste0(prefix, c("_n_yes", "_n_recorded", "_n_available", "_all_yes", "_all_recorded")))
  out
}
## Cleaned-value all-seven rule (exactly "yes" in all seven, NA-safe).
v3_flag_all7_cleaned <- function(d) Reduce(`&`, lapply(unname(v3_comorb), function(v) d[[v]] %in% "yes"))

## Status of a cleaned yes/no/unknown field; unknown and missing never become "no".
v3_status <- function(x) factor(dplyr::case_when(x %in% "yes" ~ "yes", x %in% "no" ~ "no", x %in% "unknown" ~ "unknown",
                                                 is.na(x) ~ "missing", TRUE ~ "other"),
                                levels = c("yes", "no", "unknown", "missing", "other"))

## Core-3 eligibility of pm_build_cohorts(), as a logical mask over the cleaned
## file (dplyr::filter keeps rows whose conditions are all TRUE).
v3_eligible_mask <- function(ind) {
  yr <- lubridate::year(ind$event_date)
  m <- (ind$is_confirmed_chik %in% TRUE) & !is.na(yr) & yr >= 2017 &
    !is.na(ind$age_years) & ind$age_years >= 0 & ind$age_years <= 100 &
    ind$sex %in% c("male", "female") &
    ind$diabetes %in% c("no", "yes") & ind$hypertension %in% c("no", "yes") & ind$renal_disease %in% c("no", "yes")
  m & !is.na(m)
}

## ---- Restriction categories and scenarios ---------------------------------------
v3_restriction_levels <- c("Neither (retained)", "Infant only (<1 year)", "All-seven-positive only", "Both infant and all-seven-positive")
v3_restriction <- function(infant, all7)
  factor(dplyr::case_when(infant & all7 ~ v3_restriction_levels[4], infant ~ v3_restriction_levels[2],
                          all7 ~ v3_restriction_levels[3], TRUE ~ v3_restriction_levels[1]), levels = v3_restriction_levels)
## Scenarios of the 2 x 2 (Phase 4.1): A all ages / all-seven retained (v2),
## B all ages / excluded, C >= 1 year / retained, D >= 1 year / excluded (v3
## primary). Each is built directly from the full cohort.
v3_scen_labels <- c(A = "A: all ages, all-seven retained (v2)", B = "B: all ages, all-seven excluded",
                    C = "C: >=1 year, all-seven retained", D = "D: >=1 year, all-seven excluded (v3 primary)")
v3_keep <- function(d, s) switch(s, A = rep(TRUE, nrow(d)), B = !d$all7_yes, C = !d$infant,
                                 D = !d$infant & !d$all7_yes, stop("unknown scenario ", s))

## Empirical support class (v2 rule: >= 10 events and >= 10 non-events).
v3_support_cat <- function(e, ne) dplyr::case_when(e >= 10 & ne >= 10 ~ "Adequate (>=10 events and >=10 non-events)",
                                                   e >= 1 ~ "Sparse (1-9 events or <10 non-events)",
                                                   TRUE ~ "No observed events")
v3_support_class <- function(e, ne) dplyr::case_when(e >= 10 & ne >= 10 ~ "adequate", e >= 1 ~ "sparse", TRUE ~ "no events")

## ---- Small helpers --------------------------------------------------------------------
## Vectorised percentage (v2 correction: never use if() on vectors). Both
## arguments are recycled to a common length first: ifelse() takes its length
## from the test, so a scalar denominator (e.g. v3_pct(n, sum(n))) would
## otherwise return a single value recycled over every row.
v3_recycle <- function(k, n) { L <- max(length(k), length(n)); list(k = rep_len(k, L), n = rep_len(n, L)) }
v3_pct <- function(k, n) {
  r <- v3_recycle(k, n)
  ifelse(!is.na(r$n) & r$n > 0, 100 * r$k / r$n, NA_real_)
}
v3_wilson <- function(k, n, z = stats::qnorm(0.975)) {
  r <- v3_recycle(k, n); k <- r$k; n <- r$n
  p <- ifelse(n > 0, k / n, NA_real_); den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lo = ifelse(n > 0, 100 * pmax(0, ctr - half), NA_real_), hi = ifelse(n > 0, 100 * pmin(1, ctr + half), NA_real_))
}
v3_n <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
v3_log <- function(tag, ...) pm_log(tag, ...)
v3_md5 <- function(f) tibble::tibble(file = f, md5 = unname(tools::md5sum(f)), bytes = file.size(f))
## md5 of the decompressed CSV inside a raw zip (content, independent of packaging).
v3_inner_md5 <- function(f) {
  inside <- sub("\\.zip$", "", basename(f))
  out <- system(sprintf("unzip -p %s %s | md5", shQuote(f), shQuote(inside)), intern = TRUE)
  trimws(out[length(out)])
}

## Validation-check collector: one per script, written to validation/ and
## merged into VALIDATION_RESULTS.csv by the verification script.
v3_checker <- function(script) {
  env <- new.env(); env$rows <- list()
  env$add <- function(section, check, expected, observed, tol = NULL) {
    e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
    pass <- if (is.null(tol)) identical(e, o) else isTRUE(all(abs(as.numeric(expected) - as.numeric(observed)) <= tol))
    env$rows[[length(env$rows) + 1]] <- tibble::tibble(script = script, section = section, check = check,
                                                       expected = e, observed = o, pass = pass)
    invisible(pass)
  }
  env$table <- function() dplyr::bind_rows(env$rows)
  env$write <- function(stop_on_fail = TRUE) {
    val <- env$table()
    dir.create(file.path(pm3_dir, "validation"), recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(val, file.path(pm3_dir, "validation", paste0(script, "_validation.csv")))
    print(as.data.frame(val[!val$pass, c("section", "check", "expected", "observed")]), right = FALSE)
    if (stop_on_fail && !all(val$pass)) stop(sprintf("Script %s: %d of %d validation checks failed", script,
                                                     sum(!val$pass), nrow(val)))
    v3_log(script, "%d / %d validation checks passed", sum(val$pass), nrow(val))
    invisible(val)
  }
  env
}

## ---- Cohorts with flags -------------------------------------------------------------------
## v2 cohorts (pm_build_cohorts(extra = TRUE): eligible, hosp, death
## (unrestricted), death84) with the record-level flags of script 90 attached
## by the eligible-row mask, after checking that the flag file was built from
## this cleaned file and is aligned on exact age, sex, onset and notification
## dates. Adds to every cohort: infant, all7_yes, all14_yes, restriction,
## one_day_code, age_group_v3 (NA for infants), age_group_v2, the four non-core
## fields (cleaned values) and muni_notif6 (eligible only).
v3_build_cohorts <- function(flags_path = v3_flags_path, data_path = v3_data_path) {
  co <- pm_build_cohorts(data_path, extra = TRUE)
  ind <- readRDS(data_path)
  fl <- readRDS(flags_path)
  emask <- v3_eligible_mask(ind)
  fl_ok <- nrow(fl) == nrow(ind) && identical(fl$cleaned_row, seq_len(nrow(ind))) &&
    identical(attr(fl, "cleaned_md5"), unname(tools::md5sum(data_path)))
  el_ind <- ind[emask, c("age_years", "sex", "date_onset", "date_notification", "muni_notif6", v3_noncore)]
  el_ok <- sum(emask) == nrow(co$eligible) && identical(el_ind$age_years, co$eligible$age_years) &&
    identical(as.character(el_ind$sex), as.character(co$eligible$sex)) &&
    identical(el_ind$date_onset, co$eligible$date_onset)
  age_ok <- isTRUE(all(abs(fl$age_decoded[emask] - co$eligible$age_years) < 1e-9))
  rm(ind); invisible(gc())
  if (!(fl_ok && el_ok && age_ok)) stop("Record-level flags do not align with the cleaned file / eligible cohort")
  el <- as.data.frame(fl)[emask, , drop = FALSE]
  add <- data.frame(cleaned_row = el$cleaned_row, infant = co$eligible$age_years < 1, all7_yes = el$all7_yes, all14_yes = el$all14_yes,
                    all7_yes_cleaned = el$all7_yes_cleaned, cond_n_yes = el$cond_n_yes, cond_all_recorded = el$cond_all_recorded,
                    sign_n_yes = el$sign_n_yes, sign_all_recorded = el$sign_all_recorded, one_day_code = el$one_day_code,
                    age_code_unit = el$age_code_unit, stringsAsFactors = FALSE)
  add$restriction <- v3_restriction(add$infant, add$all7_yes)
  add$cleaned_row <- as.integer(add$cleaned_row)
  for (v in names(add)) co$eligible[[v]] <- add[[v]]
  for (v in v3_noncore) co$eligible[[v]] <- el_ind[[v]]
  co$eligible$muni_notif6 <- el_ind$muni_notif6
  co$eligible$age_group_v3 <- cut_age_v3(co$eligible$age_years)
  co$eligible$age_group_v2 <- cut_age_v2(co$eligible$age_years)
  masks <- list(hosp = co$eligible$hospitalised %in% c("no", "yes"), death = !is.na(co$eligible$died_from_chik),
                death84 = !is.na(co$eligible$died_from_chik_84d))
  carry <- c(names(add), v3_noncore, "age_group_v3", "age_group_v2")
  for (o in names(masks)) {
    stopifnot(sum(masks[[o]]) == nrow(co[[o]]), identical(co$eligible$age_years[masks[[o]]], co[[o]]$age_years))
    for (v in carry) co[[o]][[v]] <- co$eligible[[v]][masks[[o]]]
  }
  co$checks <- tibble::tibble(check = c("Flag file built from this cleaned file (row count, row index, md5)",
                                        "Eligible rows aligned on exact age, sex and onset date",
                                        "Flag-file decoded raw age = cleaned age (eligible rows)"),
                              pass = c(fl_ok, el_ok, age_ok))
  co
}

## Cached cohorts (individual level; git-ignored cache). Rebuilt when the
## cleaned file or the flag file changes.
v3_cohorts <- function(rebuild = FALSE) {
  dir.create(v3_cache_dir, recursive = TRUE, showWarnings = FALSE)
  key <- paste(c(unname(tools::md5sum(c(v3_data_path, v3_flags_path))), "cohort-v2"), collapse = "_")
  f <- file.path(v3_cache_dir, "v3_cohorts.rds")
  if (!rebuild && file.exists(f)) {
    co <- readRDS(f)
    if (identical(attr(co, "key"), key)) return(co)
  }
  co <- v3_build_cohorts()
  attr(co, "key") <- key
  saveRDS(co, f)
  co
}

## ---- Figure helpers ---------------------------------------------------------------------
v3_save_figure <- function(plot, dir, stem, width, height) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(dir, paste0(stem, ".pdf")), plot, width = width, height = height, units = "mm",
                  device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(dir, paste0(stem, ".png")), plot, width = width, height = height, units = "mm",
                  dpi = 600, bg = "white", device = ragg::agg_png)
}

## ---- Models (Phase 2 onwards) ----------------------------------------------------------
v3_n_threads <- max(1, min(8, parallel::detectCores() - 2))
v3_base_f <- "y ~ core_profile + sex + year + s(uf_residence, bs = 're')"
v3_formulas <- list(
  hosp_H2 = primary_models$hospitalisation_H2$formula,                                  # primary (age, years)
  hosp_H2_log = paste(v3_base_f, "+ s(log_age, k = 10, bs = 'ts') + s(log_age, core_profile, bs = 'fs', k = 10, m = 1)"),
  death_H0_log = primary_models_v2$mortality_H0_84d$formula,                            # primary (log(1 + age))
  death_H0_age = primary_models$mortality_H0$formula)
v3_primary <- list(
  hospitalisation_H2_v3 = list(outcome = "hosp", cohort = "hosp", formula = v3_formulas$hosp_H2, age_scale = "age (years)",
                               seed = 9301, label = "Hospitalisation"),
  mortality_H0_84d_v3 = list(outcome = "death84", cohort = "death84", formula = v3_formulas$death_H0_log,
                             age_scale = "log(1 + age)", seed = 9302, label = "Chikungunya-attributed death within 84 days"))
v3_B <- 4000
v3_same_formula <- function(fit, f) identical(paste(deparse(formula(fit), width.cutoff = 500L), collapse = ""),
                                             paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = ""))
## Digest of the records a model was fitted to / standardised over (cleaned-file row indices).
v3_cohort_digest <- function(d) digest::digest(as.integer(d$cleaned_row), algo = "md5")

## Model diagnostics (quantities of the historical dq_fit_diag()).
v3_fit_diag <- function(fit, model_id, kcheck_seed = 93) {
  V <- stats::vcov(fit, unconditional = TRUE)
  ev <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  set.seed(kcheck_seed)
  kc <- tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL)
  st <- summary(fit)$s.table
  tibble::tibble(
    model_id = model_id, formula = paste(deparse(formula(fit), width.cutoff = 500L), collapse = ""),
    n = nrow(fit$model), events = sum(fit$y), method = fit$method, discrete = isTRUE(fit$call$discrete),
    converged = isTRUE(fit$converged), outer_converged = if (is.null(fit$outer.info$conv)) NA_character_ else as.character(fit$outer.info$conv),
    n_warnings = length(fit$audit_warnings), warnings = paste(unique(fit$audit_warnings), collapse = " | "),
    aic = stats::AIC(fit), total_edf = sum(fit$edf), deviance_explained_pct = 100 * summary(fit)$dev.expl,
    n_coef = length(stats::coef(fit)), any_coef_na = anyNA(stats::coef(fit)),
    vcov_min_eigen = min(ev), vcov_max_eigen = max(ev), vcov_condition = max(ev) / min(ev), vcov_positive_definite = min(ev) > 0,
    smooth_terms = paste(rownames(st), collapse = "; "), smooth_edf = paste(sprintf("%.2f", st[, "edf"]), collapse = "; "),
    smoothing_parameters = paste(sprintf("%s=%.3g", names(fit$sp), fit$sp), collapse = "; "),
    k_index = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "k-index"]), collapse = "; ") else NA_character_,
    k_check_p = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "p-value"]), collapse = "; ") else NA_character_,
    k_prime_vs_edf = if (!is.null(kc)) paste(sprintf("%g/%.2f", kc[, "k'"], kc[, "edf"]), collapse = "; ") else NA_character_,
    fit_seconds = if (is.null(fit$audit_seconds)) NA_real_ else fit$audit_seconds)
}

## Observed vs expected events (calibration) by one or more grouping columns.
v3_oe_tab <- function(d, by) {
  d |> dplyr::group_by(dplyr::across(dplyr::all_of(by)), .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), observed = sum(y), expected = sum(p), .groups = "drop") |>
    dplyr::mutate(observed_risk_pct = v3_pct(observed, n), observed_lo95 = v3_wilson(observed, n)$lo,
                  observed_hi95 = v3_wilson(observed, n)$hi, predicted_risk_pct = v3_pct(expected, n),
                  o_e_ratio = observed / expected,
                  o_e_lo95 = ifelse(observed > 0, stats::qgamma(0.025, observed) / expected, 0),
                  o_e_hi95 = stats::qgamma(0.975, observed + 1) / expected,
                  o_e_ci_includes_1 = o_e_lo95 <= 1 & o_e_hi95 >= 1)
}
v3_fine_breaks <- c(1, 2, 3, 4, 5, 10, 15, 20, 40, 60, 75, 101)
v3_fine_labels <- c("1 y", "2 y", "3 y", "4 y", "5-9 y", "10-14 y", "15-19 y", "20-39 y", "40-59 y", "60-74 y", "75+ y")
cut_fine_v3 <- function(a) cut(a, v3_fine_breaks, labels = v3_fine_labels, right = FALSE, include.lowest = TRUE)

## Standardisation helpers: six v3 groups for >= 1-year targets; the seven v2
## groups for all-age targets (Scenarios A and B, own target).
v3_std <- function(fit, target, draws) {
  if (any(target$age_years < 1)) pm_standardise(fit, target, draws, groups = v2_age_levels, cut_fun = cut_age_v2)
  else pm_standardise(fit, target, draws, groups = v3_age_levels, cut_fun = cut_age_v3)
}
## pm_standardise() over additional covariates (non-core adjustment models):
## combinations of exact age, sex, year, state and `extra_vars`. With
## extra_vars = NULL it reproduces pm_standardise() exactly (checked in 96).
v3_std_vars <- function(fit, target, beta_draws, extra_vars = NULL, groups = v3_age_levels, cut_fun = cut_age_v3, block = 250,
                        profiles = core_profile_levels) {
  vars <- c("age_years", "sex", "year", "uf_residence", extra_vars)
  combo <- dplyr::count(as.data.frame(target)[, vars, drop = FALSE] |> tibble::as_tibble(), dplyr::across(dplyr::all_of(vars)), name = "n")
  combo$age_group <- factor(as.character(cut_fun(combo$age_years)), levels = groups)
  combo$log_age <- log1p(combo$age_years)
  stopifnot(!anyNA(combo$age_group))
  w <- combo$n; N <- sum(w); Na <- as.numeric(tapply(w, combo$age_group, sum))
  beta <- stats::coef(fit); B <- nrow(beta_draws); np <- length(profiles); ng <- length(groups)
  pt_all <- setNames(numeric(np), profiles); pt_age <- matrix(NA_real_, ng, np, dimnames = list(groups, profiles))
  dr_all <- matrix(NA_real_, B, np, dimnames = list(NULL, profiles))
  dr_age <- array(NA_real_, c(B, ng, np), dimnames = list(NULL, groups, profiles))
  for (p in profiles) {
    nd <- combo
    nd$core_profile <- factor(p, levels = core_profile_levels)
    nd$uf_residence <- factor(as.character(nd$uf_residence), levels = levels(fit$model$uf_residence))
    nd$year <- factor(as.character(nd$year), levels = levels(fit$model$year))
    X <- stats::predict(fit, newdata = nd, type = "lpmatrix")
    pr <- stats::plogis(as.numeric(X %*% beta))
    pt_all[p] <- sum(pr * w) / N
    pt_age[, p] <- as.numeric(rowsum(pr * w, combo$age_group, reorder = TRUE)) / Na
    for (i in seq.int(1, B, by = block)) {
      idx <- i:min(i + block - 1, B)
      W <- stats::plogis(X %*% t(beta_draws[idx, , drop = FALSE])) * w
      dr_all[idx, p] <- colSums(W) / N
      dr_age[idx, , p] <- t(rowsum(W, combo$age_group, reorder = TRUE) / Na)
    }
  }
  list(point = pt_all, draws = dr_all, point_age = pt_age, draws_age = dr_age, n_target = N, n_age = setNames(Na, groups),
       n_combos = nrow(combo))
}
## Identity checks of one standardisation (point and every draw).
v3_identity <- function(s) {
  wa <- s$n_age / s$n_target
  c(max_point = max(abs(s$point - colSums(s$point_age * wa))),
    max_draw = max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa)))),
    probs_ok = as.numeric(all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1) &&
                            all(s$point > 0 & s$point < 1)))
}
## Probability that each non-reference profile has the highest RR (from joint draws).
v3_rank_metrics <- function(s) {
  nonref <- setdiff(core_profile_levels, "None")
  rr_d <- s$draws[, nonref] / s$draws[, "None"]
  top <- nonref[apply(rr_d, 1, which.max)]
  rr <- s$point[nonref] / s$point[["None"]]
  tibble::tibble(core_profile = nonref, rr = unname(rr), rank_point = rank(-rr), prob_highest = vapply(nonref, function(p) mean(top == p), numeric(1)),
                 median_rank_draws = vapply(nonref, function(p) stats::median(apply(-rr_d, 1, rank)[match(p, nonref), ]), numeric(1)))
}
