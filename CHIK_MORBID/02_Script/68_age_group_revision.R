# ---------------------------------------------------------------------------
# 68_age_group_revision.R
#
# Co-author revision, task 1: refine the paediatric reporting age groups of
# the primary models (hospitalisation_H2, mortality_H0) WITHOUT refitting.
#   Option A: <1, 1-14, 15-39, 40-59, 60-74, >=75
#   Option B: <1, 1-4, 5-14, 15-39, 40-59, 60-74, >=75
#
# 1. Validity of fractional ages decoded from NU_IDADE_N (raw codes and
#    ANO_NASC, row-aligned to the cleaned file).
# 2. Feasibility: cases, events, non-events, crude risks by age group x profile.
# 3. Model adequacy at paediatric ages: observed vs model-predicted risks in
#    fine age bins (calibration, O/E).
# 4. Age-specific marginal risks, RRs and RDs (vs None) by g-computation within
#    each age group, from the validated models (reconstructed by script 67)
#    and the ORIGINAL 4,000 coefficient draws of script 62 (sign-aligned).
#    Checks: overall estimates unchanged; overall = weighted age-specific for
#    the point estimate and every draw; nested schemes collapse exactly.
# 5. Revised Figure 2 (recommended scheme), alternative scheme, supplementary
#    tables, RR figures and legends.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds, 01_Data/sinan_chik_csv/
#         03_Output/cache/primary_models_reconstructed/ (script 67)
#         03_Output/primary_models_H2_H0_final/ (read only)
# Writes: 03_Output/primary_models_H2_H0_revision1/{age_groups,figures,tables,legends,validation}/
# Runtime: ~12 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(tibble); library(purrr)
  library(readr); library(ggplot2); library(patchwork); library(officer); library(flextable)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/figure_revision_theme.R")
source("02_Script/primary_models_functions.R")

rev_dir <- "03_Output/primary_models_H2_H0_revision1"
ag_dir <- file.path(rev_dir, "age_groups"); fig_dir <- file.path(rev_dir, "figures")
tab_dir <- file.path(rev_dir, "tables"); leg_dir <- file.path(rev_dir, "legends")
val_dir <- file.path(rev_dir, "validation")
for (d in c(ag_dir, fig_dir, tab_dir, leg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
cache_dir <- "03_Output/cache/primary_models_reconstructed"
log68 <- function(...) pm_log("68", ...)
data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"

## Recommended reporting scheme (decided from sections 1-3 before any figure is
## drawn; rationale in REVISION_REPORT.md).
RECOMMENDED <- "A"
ALTERNATIVE <- setdiff(c("A", "B"), RECOMMENDED)
min_events <- 10                         # display criterion, unchanged (script 64)
out_lab <- c(hospitalisation_H2 = "Hospitalisation", mortality_H0 = "Chikungunya-attributed death")
draw_file <- c(hospitalisation_H2 = "coefficient_draws_hospitalisation.rds",
               mortality_H0 = "coefficient_draws_mortality.rds")
age_display <- c("0-14" = "0–14", "<1" = "<1", "1-14" = "1–14", "1-4" = "1–4", "5-14" = "5–14",
                 "15-39" = "15–39", "40-59" = "40–59", "60-74" = "60–74", "75+" = "≥75")
pct <- function(k, n) { len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_) }
wilson <- function(k, n, z = stats::qnorm(0.975)) {
  len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  p <- ifelse(n > 0, k / n, NA_real_); den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lo = ifelse(n > 0, 100 * pmax(0, ctr - half), NA_real_), hi = ifelse(n > 0, 100 * pmin(1, ctr + half), NA_real_))
}
checks <- list()
add_check <- function(section, check, value, tolerance, comparison = "<=") {
  pass <- if (comparison == "<=") isTRUE(value <= tolerance) else isTRUE(identical(as.character(value), as.character(tolerance)))
  checks[[length(checks) + 1]] <<- tibble::tibble(section = section, check = check, value = as.character(value),
                                                  tolerance = as.character(tolerance), pass = pass)
}

## ============================================================
## 0. Cohorts
## ============================================================
co <- pm_build_cohorts(data_path)
hosp_rows <- co$eligible$hospitalised %in% c("no", "yes")
death_rows <- !is.na(co$eligible$died_from_chik)
add_check("0 cohorts", "Hospitalisation cohort N / events", paste(nrow(co$hosp), sum(co$hosp$y)),
          paste(expected_counts$hosp_n, expected_counts$hosp_events), "identical")
add_check("0 cohorts", "Mortality cohort N / events", paste(nrow(co$death), sum(co$death$y)),
          paste(expected_counts$death_n, expected_counts$death_events), "identical")
add_check("0 cohorts", "Outcome cohorts are row subsets of eligible set", TRUE,
          identical(co$eligible$age_years[hosp_rows], co$hosp$age_years) &&
            identical(co$eligible$age_years[death_rows], co$death$age_years), "identical")
cohorts <- list(hospitalisation_H2 = co$hosp, mortality_H0 = co$death)

## ============================================================
## 1. Validity of decoded fractional ages (NU_IDADE_N)
## ============================================================
log68("age-code audit: reading raw NU_IDADE_N and ANO_NASC")
list_raw_files_02 <- function(year_start = 2015, year_end = 2025) {
  files <- list.files("01_Data/sinan_chik_csv", pattern = "^CHIKBR\\d{2}\\.csv(\\.zip)?$", full.names = TRUE)
  tibble::tibble(path = files, yy = as.integer(stringr::str_match(basename(files), "CHIKBR(\\d{2})")[, 2]),
                 is_zip = grepl("\\.zip$", files)) |>
    dplyr::mutate(year = ifelse(yy >= 50, 1900 + yy, 2000 + yy)) |>
    dplyr::filter(year >= year_start, year <= year_end) |>
    dplyr::arrange(year, dplyr::desc(is_zip)) |> dplyr::distinct(year, .keep_all = TRUE)
}
raw_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "NU_IDADE_N", "ANO_NASC")
raw <- dplyr::bind_rows(lapply(list_raw_files_02()$path, function(p) {
  inside <- sub("\\.zip$", "", basename(p))
  dt <- suppressWarnings(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(p), shQuote(inside)), sep = ",",
                                           encoding = "Latin-1", select = raw_cols, colClasses = "character",
                                           showProgress = FALSE, fill = TRUE))
  dt <- tibble::as_tibble(dt); for (cc in setdiff(raw_cols, names(dt))) dt[[cc]] <- NA_character_
  dt$raw_file <- basename(p); dt[, c(raw_cols, "raw_file")]
}))
parse_date_02 <- function(x) suppressWarnings(as.Date(x))
decode_age_years_02 <- function(x) {          # copy of script 02's decoder
  v <- suppressWarnings(as.integer(x)); unit <- v %/% 1000; value <- v %% 1000
  dplyr::case_when(unit == 1L ~ value / (24 * 365.25), unit == 2L ~ value / 365.25, unit == 3L ~ value / 12,
                   unit == 4L ~ as.numeric(value), TRUE ~ NA_real_)
}
raw <- raw |>
  dplyr::mutate(d_onset = parse_date_02(DT_SIN_PRI), d_notif = parse_date_02(DT_NOTIFIC),
                ev = dplyr::coalesce(d_onset, d_notif)) |>
  dplyr::filter(!is.na(ev), lubridate::year(ev) >= 2015, lubridate::year(ev) <= 2025)
ind <- readRDS(data_path)
aligned <- nrow(raw) == nrow(ind) && identical(raw$d_onset, ind$date_onset) &&
  identical(raw$d_notif, ind$date_notification) && identical(decode_age_years_02(raw$NU_IDADE_N), ind$age_years)
add_check("1 age codes", "Raw NU_IDADE_N row-aligned and decodes to cleaned age_years exactly", TRUE, aligned, "identical")
if (!aligned) stop("Raw age codes do not align with the cleaned file")
ind$nu_idade <- raw$NU_IDADE_N; ind$ano_nasc <- suppressWarnings(as.integer(raw$ANO_NASC)); ind$raw_file <- raw$raw_file
rm(raw); invisible(gc())
el <- ind |>
  dplyr::filter(is_confirmed_chik, lubridate::year(event_date) >= 2017, !is.na(age_years), age_years >= 0,
                age_years <= 100, sex %in% c("male", "female"),
                dplyr::if_all(dplyr::all_of(c("diabetes", "hypertension", "renal_disease")), ~ .x %in% c("no", "yes"))) |>
  dplyr::select(age_years, sex, evolution, nu_idade, ano_nasc, raw_file, date_onset)
rm(ind); invisible(gc())
same <- nrow(el) == nrow(co$eligible) && identical(el$age_years, co$eligible$age_years) &&
  identical(el$sex, as.character(co$eligible$sex)) && identical(el$evolution, co$eligible$evolution)
add_check("1 age codes", "Age-code columns row-identical to pm_build_cohorts() eligible set", TRUE, same, "identical")
if (!same) stop("Age-code audit rows do not align with the eligible cohort")

code <- suppressWarnings(as.integer(el$nu_idade))
audit <- co$eligible |>
  dplyr::select(age_years, core_profile, hospitalised, died_from_chik) |>
  dplyr::mutate(
    unit = code %/% 1000, value = code %% 1000,
    code_format = ifelse(grepl("\\.0$", el$nu_idade), "with '.0' suffix", "integer"),
    file_year = as.integer(sub("CHIKBR(\\d{2}).*", "20\\1", el$raw_file)),
    birth_year_age = lubridate::year(el$date_onset) - el$ano_nasc,
    birth_year_consistent = !is.na(birth_year_age) &
      (birth_year_age == floor(age_years) | birth_year_age == floor(age_years) + 1),
    any_core_condition = core_profile != "None",
    code_group = dplyr::case_when(
      unit == 1 ~ "Hours",
      unit == 2 & value == 1 ~ "Days: coded exactly 1 day",
      unit == 2 & value < 30 ~ "Days: 0 or 2-29",
      unit == 2 ~ "Days: >=30",
      unit == 3 & value < 12 ~ "Months: 0-11",
      unit == 3 ~ "Months: >=12",
      unit == 4 & value == 0 ~ "Years: 0",
      unit == 4 & value < 5 ~ "Years: 1-4",
      unit == 4 & value < 15 ~ "Years: 5-14",
      unit == 4 ~ "Years: >=15",
      TRUE ~ "Unparseable"),
    in_hosp = hosp_rows, in_death = death_rows)
rm(el); invisible(gc())
code_levels <- c("Hours", "Days: coded exactly 1 day", "Days: 0 or 2-29", "Days: >=30", "Months: 0-11",
                 "Months: >=12", "Years: 0", "Years: 1-4", "Years: 5-14", "Years: >=15", "Unparseable")
code_summary <- audit |>
  dplyr::mutate(code_group = factor(code_group, levels = code_levels)) |>
  dplyr::group_by(code_group, .drop = FALSE) |>
  dplyr::summarise(
    n_eligible = dplyr::n(), n_hosp_cohort = sum(in_hosp), n_death_cohort = sum(in_death),
    min_age_years = if (dplyr::n()) min(age_years) else NA_real_, max_age_years = if (dplyr::n()) max(age_years) else NA_real_,
    n_decoded_age_lt1 = sum(age_years < 1), n_noninteger_age_ge1 = sum(age_years >= 1 & age_years != floor(age_years)),
    pct_code_with_dot0_suffix = pct(sum(code_format != "integer"), dplyr::n()),
    pct_files_2021_2025 = pct(sum(file_year >= 2021), dplyr::n()),
    pct_birth_year_missing = pct(sum(is.na(birth_year_age)), dplyr::n()),
    pct_birth_year_consistent_of_available = pct(sum(birth_year_consistent & !is.na(birth_year_age)), sum(!is.na(birth_year_age))),
    pct_any_core_condition = pct(sum(any_core_condition), dplyr::n()),
    hosp_events = sum(in_hosp & hospitalised %in% "yes"), crude_hosp_risk_pct = pct(sum(in_hosp & hospitalised %in% "yes"), sum(in_hosp)),
    deaths = sum(in_death & died_from_chik %in% TRUE), crude_death_risk_pct = pct(sum(in_death & died_from_chik %in% TRUE), sum(in_death))) |>
  dplyr::mutate(code_group = as.character(code_group))
readr::write_csv(code_summary, file.path(ag_dir, "1a_age_code_validity_by_unit.csv"), na = "")
add_check("1 age codes", "Unparseable age codes in eligible cohort", sum(audit$code_group == "Unparseable"), 0)

days_lt30 <- audit |> dplyr::filter(unit %in% 1:2, age_years < 30 / 365.25) |>
  dplyr::mutate(age_days = ifelse(unit == 1, "<1 (coded in hours)", as.character(value))) |>
  dplyr::count(age_days, name = "n_eligible") |>
  dplyr::arrange(suppressWarnings(as.numeric(age_days)))
readr::write_csv(days_lt30, file.path(ag_dir, "1b_neonatal_age_heaping_days.csv"))
n1 <- sum(audit$unit == 2 & audit$value == 1); n2_7 <- mean(vapply(2:7, function(v) sum(audit$unit == 2 & audit$value == v), numeric(1)))

## ============================================================
## 2. Feasibility: age group x profile support (both cohorts, A and B)
## ============================================================
support_by <- function(cohort, scheme) {
  d <- cohort |> dplyr::mutate(age_group = cut_age_scheme(age_years, scheme))
  dplyr::bind_rows(
    d |> dplyr::group_by(age_group, core_profile, .drop = FALSE) |>
      dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y)) |> dplyr::ungroup() |>
      dplyr::mutate(core_profile = as.character(core_profile)),
    d |> dplyr::group_by(age_group, .drop = FALSE) |>
      dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y)) |> dplyr::ungroup() |>
      dplyr::mutate(core_profile = "All profiles")) |>
    dplyr::mutate(age_group = as.character(age_group), scheme = scheme,
                  n_nonevents = n_cases - n_events,
                  crude_risk_pct = pct(n_events, n_cases),
                  crude_risk_lo95 = wilson(n_events, n_cases)$lo, crude_risk_hi95 = wilson(n_events, n_cases)$hi,
                  support_category = dplyr::case_when(
                    n_events >= 10 & n_nonevents >= 10 ~ "Adequate (>=10 events and >=10 non-events)",
                    n_events >= 1 ~ "Sparse (1-9 events)", TRUE ~ "No observed events"))
}
feas <- purrr::imap_dfr(cohorts, function(cd, m) purrr::map_dfr(c("A", "B"), function(sc)
  support_by(cd, sc) |> dplyr::mutate(model_id = m, outcome = out_lab[[m]], .before = 1)))
readr::write_csv(feas, file.path(ag_dir, "2a_feasibility_age_group_by_profile.csv"))
feas_summary <- feas |>
  dplyr::filter(core_profile != "All profiles") |>
  dplyr::group_by(outcome, scheme, age_group) |>
  dplyr::summarise(profiles_adequate = sum(grepl("^Adequate", support_category)),
                   profiles_sparse = sum(grepl("^Sparse", support_category)),
                   profiles_no_events = sum(grepl("^No", support_category)),
                   events_none = n_events[core_profile == "None"],
                   events_other_profiles = sum(n_events[core_profile != "None"])) |>
  dplyr::ungroup() |>
  dplyr::left_join(dplyr::filter(feas, core_profile == "All profiles") |>
                     dplyr::select(outcome, scheme, age_group, n_cases, n_events, crude_risk_pct),
                   by = c("outcome", "scheme", "age_group"))
readr::write_csv(feas_summary, file.path(ag_dir, "2b_feasibility_summary_by_age_group.csv"))

## ============================================================
## 3. Model adequacy at paediatric ages (observed vs predicted)
## ============================================================
load_fit <- function(m) {
  f <- readRDS(file.path(cache_dir, paste0(m, "_reconstructed.rds")))
  stopifnot(!is.null(f$basis_sign_alignment))
  f
}
aligned_draws <- function(m, fit) {
  d <- readRDS(file.path(pm_dir, "estimates", draw_file[[m]]))
  stopifnot(identical(d$coef_names, names(coef(fit))), nrow(d$beta_draws) == 4000)
  sweep(d$beta_draws, 2, fit$basis_sign_alignment, `*`)
}
fine_breaks <- c(0, 0.25, 0.5, 1, 2, 3, 4, 5, 10, 15, 20, 40, 60, 75, 101)
fine_labels <- c("0–2 mo", "3–5 mo", "6–11 mo", "1 y", "2 y", "3 y", "4 y", "5–9 y", "10–14 y", "15–19 y",
                 "20–39 y", "40–59 y", "60–74 y", "≥75 y")
one_day <- list(hospitalisation_H2 = audit$unit[hosp_rows] == 2 & audit$value[hosp_rows] == 1,
                mortality_H0 = audit$unit[death_rows] == 2 & audit$value[death_rows] == 1)
calib <- list(); fits <- list()
for (m in names(cohorts)) {
  fits[[m]] <- load_fit(m)
  p <- as.numeric(stats::fitted(fits[[m]]))
  stopifnot(length(p) == nrow(cohorts[[m]]), identical(as.integer(fits[[m]]$y), cohorts[[m]]$y))
  base <- tibble::tibble(age = cohorts[[m]]$age_years, y = cohorts[[m]]$y, p = p, one_day = one_day[[m]])
  cal_one <- function(d, binning, lab_fun, subset_label) {
    d |> dplyr::mutate(bin = lab_fun(age)) |>
      dplyr::group_by(bin, .drop = FALSE) |>
      dplyr::summarise(n = dplyr::n(), observed = sum(y), expected = sum(p)) |>
      dplyr::ungroup() |>
      dplyr::mutate(model_id = m, outcome = out_lab[[m]], binning = binning, records = subset_label,
                    bin = as.character(bin),
                    observed_risk_pct = pct(observed, n), observed_lo95 = wilson(observed, n)$lo,
                    observed_hi95 = wilson(observed, n)$hi, predicted_risk_pct = 100 * expected / n,
                    o_e_ratio = observed / expected,
                    o_e_lo95 = ifelse(observed > 0, stats::qgamma(0.025, observed) / expected, 0),
                    o_e_hi95 = stats::qgamma(0.975, observed + 1) / expected)
  }
  fine_cut <- function(a) cut(a, fine_breaks, labels = fine_labels, right = FALSE, include.lowest = TRUE)
  calib[[m]] <- dplyr::bind_rows(
    cal_one(base, "Fine paediatric bins", fine_cut, "All records"),
    cal_one(dplyr::filter(base, !one_day), "Fine paediatric bins", fine_cut, "Excluding ages coded as exactly 1 day"),
    cal_one(base, "Option A groups", function(a) cut_age_scheme(a, "A"), "All records"),
    cal_one(base, "Option B groups", function(a) cut_age_scheme(a, "B"), "All records"))
}
calib <- dplyr::bind_rows(calib) |> dplyr::relocate(model_id, outcome, binning, records, bin)
readr::write_csv(calib, file.path(ag_dir, "3a_paediatric_observed_vs_predicted.csv"))
## Calibration-in-the-large overall (sanity: logistic fit with intercept => O = E).
for (m in names(cohorts))
  add_check("3 adequacy", paste(m, "- total observed / expected events (logistic GAM)"),
            abs(sum(cohorts[[m]]$y) / sum(stats::fitted(fits[[m]])) - 1), 1e-6)

## ============================================================
## 4. Age-specific g-computation (original, A, B) with original draws
## ============================================================
canon_risk <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
canon_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
canon_age <- readr::read_csv(file.path(pm_dir, "supplementary", "age_specific_profile_estimates.csv"), show_col_types = FALSE)
std <- list(); age_tabs <- list()
for (m in names(cohorts)) {
  draws <- aligned_draws(m, fits[[m]])
  for (sc in c("original", "A", "B")) {
    log68("standardising %s, scheme %s", m, sc)
    s <- pm_standardise(fits[[m]], cohorts[[m]], draws, groups = age_schemes[[sc]]$levels,
                        cut_fun = function(a) cut_age_scheme(a, sc))
    std[[m]][[sc]] <- s
    sup <- support_by(cohorts[[m]], sc) |> dplyr::filter(core_profile != "All profiles") |>
      dplyr::select(age_group, core_profile, n_cases, n_events, n_nonevents, support_category)
    age_tabs[[paste(m, sc)]] <- pm_age_table(s, m, out_lab[[m]]) |>
      dplyr::left_join(sup, by = c("age_group", "core_profile")) |>
      dplyr::mutate(scheme = sc, .before = 1,
                    displayed_in_figure2 = core_profile == "None" | (n_events >= min_events & n_nonevents >= min_events))
  }
  rm(draws); invisible(gc())
}
age_est <- dplyr::bind_rows(age_tabs)

## ---- 4a. Checks ----
rel <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
for (m in names(cohorts)) {
  cr <- dplyr::filter(canon_risk, model_id == m); crr <- dplyr::filter(canon_rr, model_id == m)
  crr <- crr[match(cr$core_profile, crr$core_profile), ]
  for (sc in c("original", "A", "B")) {
    s <- std[[m]][[sc]]; wa <- s$n_age / s$n_target
    add_check("4 identities", sprintf("%s %s - overall point = weighted age-specific (max abs)", m, sc),
              max(abs(s$point - colSums(s$point_age * wa))), 1e-12)
    add_check("4 identities", sprintf("%s %s - every draw: overall = weighted age-specific (max abs)", m, sc),
              max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa)))), 1e-12)
    add_check("4 identities", sprintf("%s %s - age-group N sum to cohort N", m, sc),
              abs(sum(s$n_age) - nrow(cohorts[[m]])), 0)
    ov <- pm_overall_table(s, m, out_lab[[m]], pm_support(cohorts[[m]]))
    ov <- ov[match(cr$core_profile, ov$core_profile), ]
    add_check("4 overall unchanged", sprintf("%s %s - overall risk point vs canonical (max rel)", m, sc),
              rel(ov$risk, cr$risk), 1e-6)
    add_check("4 overall unchanged", sprintf("%s %s - overall risk 95%% CI vs canonical (max rel)", m, sc),
              rel(c(ov$risk_lower, ov$risk_upper), c(cr$risk_lower, cr$risk_upper)), 1e-9)
    add_check("4 overall unchanged", sprintf("%s %s - overall RR and CI vs canonical (max rel)", m, sc),
              rel(c(ov$rr, ov$rr_lower, ov$rr_upper), c(crr$rr, crr$rr_lower, crr$rr_upper)), 1e-6)
    add_check("4 overall unchanged", sprintf("%s %s - overall RD CI vs canonical (max abs, pp)", m, sc),
              max(abs(c(ov$rd_vs_none_lower_pp, ov$rd_vs_none_upper_pp) - c(crr$rd_vs_none_lower_pp, crr$rd_vs_none_upper_pp))), 1e-9)
  }
  ## overall draws identical across schemes
  add_check("4 identities", sprintf("%s - overall draws identical across schemes (max abs)", m),
            max(abs(std[[m]]$A$draws - std[[m]]$original$draws), abs(std[[m]]$B$draws - std[[m]]$original$draws)), 0)
  ## original scheme reproduces canonical age-specific estimates (backward compatibility of pm_standardise)
  ca <- dplyr::filter(canon_age, model_id == m)
  ao <- dplyr::filter(age_est, scheme == "original", model_id == m)
  ao <- ao[match(paste(ca$age_group, ca$core_profile), paste(ao$age_group, ao$core_profile)), ]
  add_check("4 reproduction", sprintf("%s - original 5 groups: risk point vs canonical (max rel)", m),
            rel(ao$std_risk_pct, ca$std_risk_pct), 1e-6)
  add_check("4 reproduction", sprintf("%s - original 5 groups: risk CI vs canonical (max rel)", m),
            rel(c(ao$std_risk_lower_pct, ao$std_risk_upper_pct), c(ca$std_risk_lower_pct, ca$std_risk_upper_pct)), 1e-9)
  ## nested schemes collapse exactly (point and every draw), using target-age weights
  collapse_chk <- function(fine, coarse, parts, whole) {
    sf <- std[[m]][[fine]]; scs <- std[[m]][[coarse]]
    w <- sf$n_age[parts] / sum(sf$n_age[parts])
    pt <- colSums(sf$point_age[parts, , drop = FALSE] * w) - scs$point_age[whole, ]
    dr <- apply(sf$draws_age[, parts, , drop = FALSE], c(1, 3), function(v) sum(v * w)) - scs$draws_age[, whole, ]
    max(abs(c(pt, dr)))
  }
  add_check("4 nesting", sprintf("%s - B(1-4, 5-14) collapses to A(1-14), point and draws", m),
            collapse_chk("B", "A", c("1-4", "5-14"), "1-14"), 1e-12)
  add_check("4 nesting", sprintf("%s - A(<1, 1-14) collapses to original(0-14), point and draws", m),
            collapse_chk("A", "original", c("<1", "1-14"), "0-14"), 1e-12)
  add_check("4 nesting", sprintf("%s - B(<1) identical to A(<1), point and draws", m),
            max(abs(std[[m]]$B$draws_age[, "<1", ] - std[[m]]$A$draws_age[, "<1", ])), 0)
  add_check("4 support", sprintf("%s - age x profile cases/events sum to cohort (A and B)", m),
            paste(sapply(c("A", "B"), function(sc) { a <- dplyr::filter(age_est, model_id == m, scheme == sc)
              paste(sum(a$n_cases), sum(a$n_events)) }), collapse = " | "),
            paste(rep(paste(nrow(cohorts[[m]]), sum(cohorts[[m]]$y)), 2), collapse = " | "), "identical")
}
add_check("4 identities", "RR(None) = 1 and RD(None) = 0 in every age group",
          max(abs(c(age_est$rr[age_est$core_profile == "None"] - 1, age_est$rd_pp[age_est$core_profile == "None"]))), 1e-12)

age_out <- age_est |>
  dplyr::filter(scheme %in% c("A", "B")) |>
  dplyr::mutate(age_group = factor(age_group, levels = c("<1", "1-14", "1-4", "5-14", "15-39", "40-59", "60-74", "75+")),
                core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(scheme, model_id, age_group, core_profile) |>
  dplyr::mutate(age_group = as.character(age_group), core_profile = as.character(core_profile)) |>
  dplyr::select(scheme, outcome, model_id, age_group, core_profile, n_cases, n_events, n_nonevents, support_category,
                displayed_in_figure2, n_target_age, marginal_risk_pct = std_risk_pct,
                marginal_risk_lower_pct = std_risk_lower_pct, marginal_risk_upper_pct = std_risk_upper_pct,
                marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper,
                marginal_rd_pp = rd_pp, marginal_rd_lower_pp = rd_lower_pp, marginal_rd_upper_pp = rd_upper_pp)
readr::write_csv(age_out, file.path(ag_dir, "4a_age_specific_marginal_estimates_A_and_B.csv"))

## ============================================================
## 5. Figures, supplementary tables, legends
## ============================================================
widen_log <- function(old, lo, hi) c(if (min(lo) < old[1]) min(lo) * 0.92 else old[1],
                                     if (max(hi) > old[2]) max(hi) * 1.08 else old[2])
pal <- profile_colours
shp <- c("None" = 21, "DM" = 24, "HTN" = 22, "CKD" = 23, "DM+HTN" = 25, "DM+CKD" = 4, "HTN+CKD" = 23, "DM+HTN+CKD" = 21)
fill_solid <- c("None" = TRUE, "DM" = FALSE, "HTN" = FALSE, "CKD" = FALSE, "DM+HTN" = FALSE,
                "DM+CKD" = FALSE, "HTN+CKD" = TRUE, "DM+HTN+CKD" = TRUE)
st <- list(line_w = 0.35, line_alpha = 0.4, ci_w = 0.4, ci_alpha = 0.75, pt = 1.55, stroke = 0.55)
## Design of script 64 (Figure 2), with the age axis generalised to the scheme.
risk_panel <- function(d, levels, tag, y_lab, breaks, limits, title) {
  pd <- dplyr::filter(d, displayed_in_figure2) |>
    dplyr::mutate(age_group = factor(age_group, levels = levels),
                  core_profile = factor(core_profile, levels = core_profile_levels)) |> droplevels()
  stopifnot(min(pd$marginal_risk_lower_pct) >= limits[1], max(pd$marginal_risk_upper_pct) <= limits[2])
  pd <- pd |> dplyr::group_by(core_profile) |> dplyr::arrange(age_group, .by_group = TRUE) |>
    dplyr::mutate(run = cumsum(c(1, diff(as.integer(age_group)) != 1))) |> dplyr::ungroup()
  offsets <- setNames(seq(-0.3, 0.3, length.out = 8), core_profile_levels)
  pd <- dplyr::mutate(pd, x = as.integer(age_group) + offsets[as.character(core_profile)])
  profs <- levels(pd$core_profile)
  ggplot2::ggplot(pd, ggplot2::aes(x = x, y = marginal_risk_pct, colour = core_profile, shape = core_profile,
                                   group = core_profile)) +
    ggplot2::geom_line(ggplot2::aes(group = interaction(core_profile, run)), linewidth = st$line_w, alpha = st$line_alpha) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = marginal_risk_lower_pct, ymax = marginal_risk_upper_pct),
                            linewidth = st$ci_w, alpha = st$ci_alpha) +
    ggplot2::geom_point(ggplot2::aes(fill = core_profile), size = st$pt, stroke = st$stroke) +
    ggplot2::scale_x_continuous(breaks = seq_along(levels), labels = unname(age_display[levels]),
                                limits = c(0.55, length(levels) + 0.45), expand = c(0, 0)) +
    ggplot2::scale_y_log10(breaks = breaks, limits = limits,
                           labels = function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
    ggplot2::scale_colour_manual(values = pal[profs], labels = profile_display[profs], name = NULL) +
    ggplot2::scale_shape_manual(values = shp[profs], labels = profile_display[profs], name = NULL) +
    ggplot2::scale_fill_manual(values = ifelse(fill_solid[profs], pal[profs], "white"),
                               labels = profile_display[profs], name = NULL) +
    ggplot2::labs(tag = tag, title = title, x = "Age group (years)", y = y_lab) +
    theme_rev(base_size = 8.5) +
    ggplot2::theme(
      legend.text = ggplot2::element_text(size = 7.4), legend.key.width = ggplot2::unit(4.5, "mm"),
      axis.text.x = ggplot2::element_text(size = 8.5, colour = ink, face = "bold", margin = ggplot2::margin(t = 3)),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 5)),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(linewidth = 0.25, colour = "#E6E6E6"),
      panel.grid.minor.y = ggplot2::element_blank())
}
figure2 <- function(sc, stem, width) {
  lv <- age_schemes[[sc]]$levels
  d <- dplyr::filter(age_out, scheme == sc)
  h <- dplyr::filter(d, model_id == "hospitalisation_H2"); mo <- dplyr::filter(d, model_id == "mortality_H0")
  sh <- dplyr::filter(h, displayed_in_figure2); sm <- dplyr::filter(mo, displayed_in_figure2)
  lim_h <- widen_log(c(1.8, 36), sh$marginal_risk_lower_pct, sh$marginal_risk_upper_pct)
  lim_m <- widen_log(c(0.02, 14), sm$marginal_risk_lower_pct, sm$marginal_risk_upper_pct)
  brk_h <- c(1, 2, 3, 5, 10, 20, 30, 50); brk_h <- brk_h[brk_h >= lim_h[1] & brk_h <= lim_h[2]]
  brk_m <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30); brk_m <- brk_m[brk_m >= lim_m[1] & brk_m <= lim_m[2]]
  cA <- risk_panel(h, lv, "A", "Marginal risk of hospitalisation (%, log scale)", brk_h, lim_h,
                   "Hospitalisation by age group and multimorbidity profile")
  cB <- risk_panel(mo, lv, "B", "Marginal risk of death (%, log scale)", brk_m, lim_m,
                   "Death by age group and multimorbidity profile")
  fig <- (cA | cB) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 8.1, colour = ink, margin = ggplot2::margin(b = 6)),
      plot.title.position = "plot", plot.tag.position = "topleft",
      plot.tag = ggplot2::element_text(face = "bold", size = 12, colour = ink, margin = ggplot2::margin(r = 2)),
      legend.position = "bottom", legend.justification = "center", legend.box.margin = ggplot2::margin(t = 2),
      legend.text = ggplot2::element_text(size = 7.6, margin = ggplot2::margin(r = 6)),
      plot.margin = ggplot2::margin(6, 8, 4, 6)) &
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, override.aes = list(linewidth = 0.45)))
  save_figure(fig, stem, width = width, height = 95, dir = fig_dir, formats = c("pdf", "png"))
  readr::write_csv(d |> dplyr::mutate(panel = ifelse(model_id == "hospitalisation_H2", "A", "B"), .before = 1),
                   file.path(fig_dir, paste0(stem, "_cells_and_display_status.csv")))
  list(lim_h = lim_h, lim_m = lim_m, shown = sum(d$displayed_in_figure2))
}
log68("drawing Figure 2 (scheme %s) and alternative (scheme %s)", RECOMMENDED, ALTERNATIVE)
f2 <- figure2(RECOMMENDED, "Figure2_Age_Specific_Marginal_Risks_REVISED", 183)
f2alt <- figure2(ALTERNATIVE, paste0("SuppFigure_Age_Specific_Marginal_Risks_Option", ALTERNATIVE), 183)

## ---- Paediatric calibration figure ----
cal_fig <- calib |>
  dplyr::filter(binning == "Fine paediatric bins", bin %in% fine_labels[1:11]) |>
  dplyr::mutate(bin = factor(bin, levels = fine_labels))
cal_panel <- function(m, tag, title) {
  d <- dplyr::filter(cal_fig, model_id == m)
  ob <- dplyr::filter(d, records == "All records")
  ob1 <- dplyr::filter(d, records != "All records", bin == "0–2 mo")
  floor_y <- min(c(ob$observed_lo95[ob$observed_lo95 > 0], ob$predicted_risk_pct)) / 1.6
  ob <- dplyr::mutate(ob, obs_plot = ifelse(observed > 0, observed_risk_pct, NA_real_),
                      lo_plot = pmax(observed_lo95, floor_y))
  ggplot2::ggplot(ob, ggplot2::aes(x = bin)) +
    ggplot2::geom_line(ggplot2::aes(y = predicted_risk_pct, group = 1), colour = "#1F5FA8", linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(y = predicted_risk_pct, shape = "Model-predicted (mean fitted risk)"),
                        colour = "#1F5FA8", fill = "white", size = 1.7, stroke = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo_plot, ymax = observed_hi95), colour = ink, linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(y = obs_plot, shape = "Observed (95% CI)"), colour = ink, size = 1.6, na.rm = TRUE) +
    ggplot2::geom_point(data = ob1, ggplot2::aes(y = observed_risk_pct, shape = "Observed, excluding ages coded as 1 day"),
                        colour = "#D55E00", size = 1.8, stroke = 0.7, position = ggplot2::position_nudge(x = 0.22)) +
    ggplot2::geom_text(ggplot2::aes(y = floor_y / 1.35, label = observed), size = 2.1, colour = ink_soft,
                       family = "Arial", vjust = 0.5) +
    ggplot2::scale_shape_manual(values = c("Model-predicted (mean fitted risk)" = 23, "Observed (95% CI)" = 16,
                                           "Observed, excluding ages coded as 1 day" = 4), name = NULL) +
    ggplot2::scale_y_log10(labels = function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
    ggplot2::labs(tag = tag, title = title, x = "Age (mo, months; y, years)", y = "Risk (%, log scale)",
                  subtitle = "Numbers along the bottom: observed events in each age band") +
    theme_rev(8) + tag_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 7),
                   panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                   panel.grid.major.x = ggplot2::element_blank(), legend.position = "bottom")
}
cal_plot <- (cal_panel("hospitalisation_H2", "A", "Hospitalisation (H2 model)") |
               cal_panel("mortality_H0", "B", "Chikungunya-attributed death (H0 model)")) +
  patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
save_figure(cal_plot, "SuppFigure_Paediatric_Observed_vs_Predicted", width = 183, height = 92, dir = fig_dir,
            formats = c("pdf", "png"))

## ---- Supplementary age-specific RR figures (design of script 64) ----
rr_forest_fig <- function(d, levels, x_lim, breaks, event_word) {
  sa <- d |> dplyr::filter(core_profile != "None") |>
    dplyr::mutate(age_group = factor(age_group, levels = levels),
                  core_profile = factor(core_profile, levels = core_profile_levels),
                  adequate = n_events >= 10 & n_nonevents >= 10,
                  profile_label = factor(profile_display[as.character(core_profile)], levels = rev(profile_display[-1])),
                  status = dplyr::case_when(adequate ~ "adequate", n_events >= 1 ~ "sparse", TRUE ~ "none"),
                  lo = pmax(marginal_rr_lower, x_lim[1]), hi = pmin(marginal_rr_upper, x_lim[2]),
                  rr_plot = pmin(pmax(marginal_rr, x_lim[1]), x_lim[2]),
                  col = ifelse(status == "adequate", as.character(core_profile), "muted"))
  ggplot2::ggplot(dplyr::filter(sa, status != "none"), ggplot2::aes(y = profile_label)) +
    ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, yend = profile_label, colour = col), linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(x = rr_plot, colour = col, shape = core_profile,
                                     fill = ifelse(status == "adequate", as.character(core_profile), "open")),
                        size = 1.5, stroke = 0.6) +
    ggplot2::geom_text(data = dplyr::filter(sa, status == "none"),
                       ggplot2::aes(x = 1.08, label = paste0("0 ", tolower(event_word))), hjust = 0,
                       size = 1.8, colour = ink_muted, fontface = "italic", family = "Arial") +
    ggplot2::facet_grid(. ~ age_group, labeller = ggplot2::as_labeller(age_display)) +
    ggplot2::scale_x_log10(limits = x_lim, breaks = breaks, labels = as.character(breaks)) +
    ggplot2::scale_colour_manual(values = c(profile_colours, muted = "#A6A6A6"), guide = "none") +
    ggplot2::scale_fill_manual(values = c(scales::alpha(profile_colours, 0.25), open = "white"), guide = "none") +
    ggplot2::scale_shape_manual(values = profile_shapes, guide = "none") +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::labs(x = "Marginal risk ratio vs None (log scale)", y = NULL,
                  subtitle = paste0("Age group (years). Filled: ≥10 ", tolower(event_word),
                                    " and non-events in cell; open grey: sparse; intervals and points clipped at axis limits.")) +
    theme_rev() +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(2.5, "mm"),
                   panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                   plot.subtitle = ggplot2::element_text(size = 7), axis.text.x = ggplot2::element_text(size = 6))
}
lvR <- age_schemes[[RECOMMENDED]]$levels
save_figure(rr_forest_fig(dplyr::filter(age_out, scheme == RECOMMENDED, model_id == "hospitalisation_H2"), lvR,
                          c(0.3, 20), c(0.5, 1, 2, 5, 10), "Hospitalisations"),
            "SuppFigure_Age_Specific_Marginal_RR_Hospitalisation_REVISED", 183, 80, dir = fig_dir, formats = c("pdf", "png"))
save_figure(rr_forest_fig(dplyr::filter(age_out, scheme == RECOMMENDED, model_id == "mortality_H0"), lvR,
                          c(0.5, 100), c(1, 3, 10, 30, 100), "Deaths"),
            "SuppFigure_Age_Specific_Marginal_RR_Death_REVISED", 183, 80, dir = fig_dir, formats = c("pdf", "png"))

## ---- Supplementary table (recommended scheme): counts + marginal risk, RR, RD ----
fmt_ci <- function(e, l, u, k) ifelse(is.na(e), "–", sprintf(paste0("%.", k, "f (%.", k, "f–%.", k, "f)"), e, l, u))
neg <- function(x) gsub("-", "−", x)
st_tab <- age_out |>
  dplyr::filter(scheme == RECOMMENDED) |>
  dplyr::mutate(k_risk = ifelse(model_id == "mortality_H0", 3, 2), k_rd = k_risk,
                risk_txt = fmt_ci(marginal_risk_pct, marginal_risk_lower_pct, marginal_risk_upper_pct, k_risk),
                rr_txt = ifelse(core_profile == "None", "1 (reference)", fmt_ci(marginal_rr, marginal_rr_lower, marginal_rr_upper, 2)),
                rd_txt = ifelse(core_profile == "None", "0 (reference)",
                                neg(fmt_ci(marginal_rd_pp, marginal_rd_lower_pp, marginal_rd_upper_pp, k_rd))),
                shown = ifelse(displayed_in_figure2, "Yes", "No (sparse)"))
st_csv <- st_tab |> dplyr::transmute(outcome, age_group = age_display[age_group], profile = profile_display[core_profile],
                                     cases = n_cases, events = n_events, non_events = n_nonevents,
                                     marginal_risk_pct_95ci = risk_txt, marginal_rr_95ci = rr_txt,
                                     marginal_rd_pp_95ci = rd_txt, displayed_in_figure2 = shown)
readr::write_csv(st_csv, file.path(tab_dir, "SuppTable_Age_Specific_Marginal_Estimates_REVISED.csv"))
ft <- flextable::flextable(as.data.frame(st_csv)) |>
  flextable::set_header_labels(outcome = "Outcome", age_group = "Age (years)", profile = "Profile", cases = "Cases",
                               events = "Events", non_events = "Non-events",
                               marginal_risk_pct_95ci = "Marginal risk, % (95% CI)",
                               marginal_rr_95ci = "Marginal RR vs None (95% CI)",
                               marginal_rd_pp_95ci = "Marginal RD vs None, pp (95% CI)",
                               displayed_in_figure2 = "Shown in Figure 2") |>
  flextable::merge_v(j = c("outcome", "age_group")) |> flextable::colformat_int(j = c("cases", "events", "non_events"), big.mark = ",") |>
  flextable::font(part = "all", fontname = "Arial") |> flextable::fontsize(part = "all", size = 7) |>
  flextable::bold(part = "header") |> flextable::valign(valign = "top", part = "body") |>
  flextable::padding(part = "all", padding = 1.5) |> flextable::autofit()
doc <- officer::read_docx() |>
  officer::body_set_default_section(officer::prop_section(
    page_size = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(top = 0.5, bottom = 0.5, left = 0.5, right = 0.5))) |>
  officer::body_add_fpar(officer::fpar(officer::ftext(
    "Supplementary Table. Age-specific marginal risks, risk ratios and risk differences by multimorbidity profile",
    officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 10)))) |>
  flextable::body_add_flextable(ft) |>
  officer::body_add_fpar(officer::fpar(officer::ftext(paste0(
    "Marginal risks were obtained by g-computation within each age group from the primary models (hospitalisation: H2; ",
    "death: H0): each case in the age group was assigned each profile with their observed exact age, sex, year and state, ",
    "and predicted risks were averaged. RR and RD (percentage points) compare each profile with None in the same age group. ",
    "95% CIs are from the 4,000 parametric coefficient draws used for the overall estimates. Cells with fewer than 10 events ",
    "or 10 non-events are not shown in Figure 2; their model-based estimates rely heavily on the model structure ",
    "(H0 has no profile-by-age interaction; H2 has penalised profile-specific age deviations) and should not be interpreted. ",
    "pp, percentage points."), officer::fp_text(font.family = "Arial", font.size = 8))))
print(doc, target = file.path(tab_dir, "SuppTable_Age_Specific_Marginal_Estimates_REVISED.docx"))

## ---- Legends ----
write_legend <- function(title, legend, path) {   # layout of script 64
  body_text <- officer::fp_text(font.family = "Arial", font.size = 11)
  bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
  para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
  doc <- officer::read_docx() |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(legend, body_text), fp_p = para))
  doc <- officer::cursor_begin(doc)
  if (nchar(officer::docx_summary(doc)$text[1]) == 0) doc <- officer::body_remove(doc)
  print(doc, target = path)
}
models_text <- paste0(
  "Risks were estimated from outcome-specific penalised logistic generalised additive models including the eight ",
  "mutually exclusive profiles, sex, notification year and state of residence (random effect). The hospitalisation ",
  "model included a common smooth function of age plus penalised profile-specific age deviations; the mortality model ",
  "included a common smooth function of age without profile-by-age interaction. ")
dR <- dplyr::filter(age_out, scheme == RECOMMENDED)
never_shown <- dR |> dplyr::group_by(core_profile) |> dplyr::summarise(any = any(displayed_in_figure2)) |>
  dplyr::filter(!any) |> dplyr::pull(core_profile)
leg2 <- paste0(
  "(A) Marginal risk of hospitalisation by age group among 776,072 cases with recorded hospitalisation status ",
  "(25,363 hospitalisations). (B) Marginal risk of chikungunya-attributed death by age group among 983,947 cases with ",
  "recorded outcome (1,050 deaths). Age groups are ", paste(age_display[lvR], collapse = ", "), " years. ",
  "Profiles are the mutually exclusive combinations of diabetes (DM), hypertension (HTN) and chronic kidney disease (CKD); ",
  "None denotes cases with none of these conditions and is shown in every age group as the reference trajectory. ",
  models_text,
  "Estimates come from the same fitted models and coefficient draws as Figure 1. Marginal risks were obtained by ",
  "g-computation within each age group: every profile was assigned the observed joint distribution of exact age, sex, ",
  "notification year and state of residence of all cases in that age group. Only age × profile cells with at least 10 ",
  "outcome events and at least 10 non-events are displayed",
  if (length(never_shown)) paste0("; ", paste(profile_display[never_shown], collapse = ", "),
                                  " did not meet this threshold in any age group and ",
                                  ifelse(length(never_shown) > 1, "are", "is"), " not shown") else "",
  ". Lines connect estimates in adjacent displayed age groups only. Case and event counts and estimates for all ",
  "age × profile cells, including sparse cells not displayed here, are provided in Supplementary Table S[X]. Error bars ",
  "denote 95% confidence intervals from 4,000 parametric draws of the model coefficients. Vertical axes are logarithmic ",
  "and differ in scale between panels.")
write_legend("Figure 2. Age-specific marginal risks of hospitalisation and chikungunya-attributed death by multimorbidity profile",
             leg2, file.path(leg_dir, "Figure2_REVISED_Title_and_Legend.docx"))
cal_o <- dplyr::filter(calib, binning == "Option A groups", bin == "<1")
leg_cal <- paste0(
  "Observed risks (points, 95% Wilson CIs) and model-predicted risks (mean fitted probability of the primary model ",
  "among the same cases; diamonds) by fine age band in childhood and early adulthood, for (A) hospitalisation (H2 model) ",
  "and (B) chikungunya-attributed death (H0 model). Crosses show the observed risk in the youngest band after excluding ",
  "records whose age was coded as exactly 1 day (NU_IDADE_N = 2001), a code that is heavily over-represented. Numbers ",
  "give observed events. Agreement between observed and predicted risks indicates that the common smooth function of ",
  "age reproduces the empirical paediatric gradient.")
write_legend("Supplementary Figure. Observed and model-predicted risks at paediatric ages", leg_cal,
             file.path(leg_dir, "SuppFigure_Paediatric_Observed_vs_Predicted_Title_and_Legend.docx"))
writeLines(c("# Figure 2 (revised) - title and legend", "",
             "**Figure 2. Age-specific marginal risks of hospitalisation and chikungunya-attributed death by multimorbidity profile**",
             "", leg2, "", "# Supplementary figure - paediatric calibration", "", leg_cal),
           file.path(leg_dir, "Figure2_REVISED_and_calibration_legends.md"), useBytes = TRUE)

## ============================================================
## 6. Summary objects for the report and validation
## ============================================================
key68 <- tibble::tribble(
  ~quantity, ~value,
  "Recommended scheme", RECOMMENDED,
  "Records coded as exactly 1 day (eligible)", as.character(n1),
  "Mean records per day of age, days 2-7 (eligible)", sprintf("%.1f", n2_7),
  "Figure 2 cells shown (recommended)", as.character(f2$shown),
  "Figure 2 cells shown (alternative)", as.character(f2alt$shown),
  "Figure 2 hosp axis (recommended)", paste(signif(f2$lim_h, 3), collapse = "-"),
  "Figure 2 death axis (recommended)", paste(signif(f2$lim_m, 3), collapse = "-"))
readr::write_csv(key68, file.path(ag_dir, "0_key_numbers.csv"))
validation <- dplyr::bind_rows(checks)
readr::write_csv(validation, file.path(val_dir, "age_revision_checks.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_68.txt"))
print(as.data.frame(validation), right = FALSE)
if (!all(validation$pass)) stop("Age-revision validation failed - see age_revision_checks.csv")
log68("done: %d checks passed", nrow(validation))
