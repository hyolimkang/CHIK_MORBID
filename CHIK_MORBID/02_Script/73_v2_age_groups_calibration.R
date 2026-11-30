# ---------------------------------------------------------------------------
# 73_v2_age_groups_calibration.R
#
# Revised primary analysis (v2, 84-day mortality endpoint) - Phase 2.1-2.2
# (checkpoint 1: assessment only - no final refit, no coefficient draws, no
# g-computation).
#   2.1 Age x profile support tables for the six-group (A) and seven-group (B)
#       schemes, both outcome cohorts; validity of NU_IDADE_N-decoded ages.
#   2.2 Paediatric calibration: observed events vs predictions from each
#       individual's own profile and covariates (fitted values), by fine age
#       band and reporting group. Models:
#         hospitalisation_H2   validated model (reconstructed, script 67)
#         mortality_H0 on the 84-day endpoint (DIAGNOSTIC fit of the existing
#           structure) and two alternative age parametrisations of the same
#           complexity class for comparison: k = 20; smooth of log(1 + age).
#       Infant HTN hospitalisation: counts, recording consistency, H2 age
#       smooth and profile deviation, sparse-region predictions, and a
#       diagnostic H2 refit excluding ages coded as exactly 1 day.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds, raw CHIKBR zips (NU_IDADE_N)
#         03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds
# Writes: 03_Output/primary_analysis_v2_84d/{age_groups,diagnostics,validation}/
#         03_Output/cache/v2_diagnostic_fits/*.rds (git-ignored)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(readr); library(purrr)
  library(ggplot2); library(patchwork)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")
source("02_Script/figure_revision_theme.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
ag_dir <- file.path(pm2_dir, "age_groups"); dg_dir <- file.path(pm2_dir, "diagnostics"); val_dir <- file.path(pm2_dir, "validation")
cache_dir <- "03_Output/cache/v2_diagnostic_fits"
for (d in c(ag_dir, dg_dir, val_dir, cache_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log73 <- function(...) pm_log("73", ...)
n_threads <- max(1, min(8, parallel::detectCores() - 2))
min_events <- 10

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "73", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}
## Vectorised over k and n (2026-12 correction: the previous ifelse() version
## returned length(n) values, so a vector numerator over a scalar total was
## recycled to its first share; this affected only 2_2f).
pct <- function(k, n) {
  len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_)
}
wilson <- function(k, n, z = stats::qnorm(0.975)) {
  p <- ifelse(n > 0, k / n, NA_real_); den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lo = ifelse(n > 0, 100 * pmax(0, ctr - half), NA_real_), hi = ifelse(n > 0, 100 * pmin(1, ctr + half), NA_real_))
}
support_cat <- function(e, ne) dplyr::case_when(e >= min_events & ne >= min_events ~ "Adequate (>=10 events and >=10 non-events)",
                                                e >= 1 ~ "Sparse (1-9 events)", TRUE ~ "No observed events")

## ============================================================
## 0. Cohorts
## ============================================================
co <- pm_build_cohorts(data_path, extra = TRUE)
hosp_rows <- co$eligible$hospitalised %in% c("no", "yes")
d84_rows <- !is.na(co$eligible$died_from_chik_84d)
cohorts <- list(Hospitalisation = co$hosp, `Death within 84 days` = co$death84)
add_check("0 cohorts", "Hospitalisation N / events", paste(expected_counts$hosp_n, expected_counts$hosp_events),
          paste(nrow(co$hosp), sum(co$hosp$y)))
add_check("0 cohorts", "84-day mortality N / events", paste(expected_counts$death84_n, expected_counts$death84_events),
          paste(nrow(co$death84), sum(co$death84$y)))
add_check("0 cohorts", "Cohorts are row subsets of the eligible set", TRUE,
          identical(co$eligible$age_years[hosp_rows], co$hosp$age_years) &&
            identical(co$eligible$age_years[d84_rows], co$death84$age_years))

## ============================================================
## 2.1a Validity of decoded fractional ages (NU_IDADE_N) - as script 68
## ============================================================
log73("age-code audit")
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
                                           encoding = "Latin-1", select = intersect(raw_cols, names(data.table::fread(
                                             cmd = sprintf("unzip -p %s %s | head -1", shQuote(p), shQuote(inside)), nrows = 0))),
                                           colClasses = "character", showProgress = FALSE, fill = TRUE))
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
  dplyr::mutate(d_onset = parse_date_02(DT_SIN_PRI), d_notif = parse_date_02(DT_NOTIFIC), ev = dplyr::coalesce(d_onset, d_notif)) |>
  dplyr::filter(!is.na(ev), lubridate::year(ev) >= 2015, lubridate::year(ev) <= 2025)
ind <- readRDS(data_path)
aligned <- nrow(raw) == nrow(ind) && identical(raw$d_onset, ind$date_onset) &&
  identical(raw$d_notif, ind$date_notification) && identical(decode_age_years_02(raw$NU_IDADE_N), ind$age_years)
add_check("2.1 age codes", "Raw NU_IDADE_N row-aligned and decodes to cleaned age_years exactly", TRUE, aligned)
if (!aligned) stop("Raw age codes do not align with the cleaned file")
ind$nu_idade <- raw$NU_IDADE_N; ind$ano_nasc <- suppressWarnings(as.integer(raw$ANO_NASC)); ind$raw_file <- raw$raw_file
rm(raw); invisible(gc())
el_codes <- ind |>
  dplyr::filter(is_confirmed_chik, lubridate::year(event_date) >= 2017, !is.na(age_years), age_years >= 0,
                age_years <= 100, sex %in% c("male", "female"),
                dplyr::if_all(dplyr::all_of(c("diabetes", "hypertension", "renal_disease")), ~ .x %in% c("no", "yes"))) |>
  dplyr::select(age_years, sex, nu_idade, ano_nasc, raw_file, date_onset)
rm(ind); invisible(gc())
add_check("2.1 age codes", "Age-code rows identical to eligible set", TRUE,
          nrow(el_codes) == nrow(co$eligible) && identical(el_codes$age_years, co$eligible$age_years) &&
            identical(el_codes$sex, as.character(co$eligible$sex)))
code <- suppressWarnings(as.integer(el_codes$nu_idade))
el <- co$eligible |>
  dplyr::mutate(unit = code %/% 1000, value = code %% 1000,
                birth_year_age = lubridate::year(el_codes$date_onset) - el_codes$ano_nasc,
                birth_year_consistent = !is.na(birth_year_age) &
                  (birth_year_age == floor(age_years) | birth_year_age == floor(age_years) + 1),
                file_year = as.integer(sub("CHIKBR(\\d{2}).*", "20\\1", el_codes$raw_file)),
                code_group = dplyr::case_when(
                  unit == 1 ~ "Hours", unit == 2 & value == 1 ~ "Days: coded exactly 1 day", unit == 2 & value < 30 ~ "Days: 0 or 2-29",
                  unit == 2 ~ "Days: >=30", unit == 3 & value < 12 ~ "Months: 0-11", unit == 3 ~ "Months: >=12",
                  unit == 4 & value == 0 ~ "Years: 0", unit == 4 & value < 5 ~ "Years: 1-4", unit == 4 & value < 15 ~ "Years: 5-14",
                  unit == 4 ~ "Years: >=15", TRUE ~ "Unparseable"),
                one_day = unit == 2 & value == 1,
                in_hosp = hosp_rows, in_d84 = d84_rows)
rm(el_codes); invisible(gc())
code_levels <- c("Hours", "Days: coded exactly 1 day", "Days: 0 or 2-29", "Days: >=30", "Months: 0-11", "Months: >=12",
                 "Years: 0", "Years: 1-4", "Years: 5-14", "Years: >=15", "Unparseable")
code_summary <- el |>
  dplyr::mutate(code_group = factor(code_group, levels = code_levels)) |>
  dplyr::group_by(code_group, .drop = FALSE) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_hosp_cohort = sum(in_hosp), n_death84_cohort = sum(in_d84),
                   min_age_years = if (dplyr::n()) min(age_years) else NA_real_,
                   max_age_years = if (dplyr::n()) max(age_years) else NA_real_,
                   pct_birth_year_consistent_of_available = pct(sum(birth_year_consistent), sum(!is.na(birth_year_age))),
                   pct_any_core_condition = pct(sum(core_profile != "None"), dplyr::n()),
                   pct_htn = pct(sum(htn == 1), dplyr::n()), pct_dm = pct(sum(dm == 1), dplyr::n()),
                   hospitalisations = sum(in_hosp & hospitalised %in% "yes"),
                   crude_hosp_risk_pct = pct(sum(in_hosp & hospitalised %in% "yes"), sum(in_hosp)),
                   deaths_84d = sum(in_d84 & died_from_chik_84d %in% TRUE),
                   crude_death84_risk_pct = pct(sum(in_d84 & died_from_chik_84d %in% TRUE), sum(in_d84))) |>
  dplyr::mutate(code_group = as.character(code_group))
readr::write_csv(code_summary, file.path(ag_dir, "2_1a_age_code_validity.csv"), na = "")
add_check("2.1 age codes", "Unparseable age codes", 0, sum(el$code_group == "Unparseable"))
add_check("2.1 age codes", "Birth-year consistency for ages >= 1 year (% of available)", "100.0",
          formatC(pct(sum(el$birth_year_consistent[el$age_years >= 1 & !is.na(el$birth_year_age)]),
                      sum(el$age_years >= 1 & !is.na(el$birth_year_age))), format = "f", digits = 1))
n_one_day <- sum(el$one_day); n_2_7 <- mean(vapply(2:7, function(v) sum(el$unit == 2 & el$value == v), numeric(1)))

## ============================================================
## 2.1b Age x profile support tables (schemes A and B, both cohorts)
## ============================================================
log73("support tables")
support_by <- function(cohort, scheme) {
  d <- cohort |> dplyr::mutate(age_group = cut_age_scheme(age_years, scheme))
  dplyr::bind_rows(
    d |> dplyr::group_by(age_group, core_profile, .drop = FALSE) |>
      dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y)) |> dplyr::ungroup() |>
      dplyr::mutate(core_profile = as.character(core_profile)),
    d |> dplyr::group_by(age_group, .drop = FALSE) |>
      dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y)) |> dplyr::ungroup() |>
      dplyr::mutate(core_profile = "All profiles")) |>
    dplyr::mutate(age_group = as.character(age_group), scheme = scheme, n_nonevents = n_cases - n_events,
                  crude_risk_pct = pct(n_events, n_cases), crude_lo95 = wilson(n_events, n_cases)$lo,
                  crude_hi95 = wilson(n_events, n_cases)$hi, support_category = support_cat(n_events, n_nonevents))
}
feas <- purrr::imap_dfr(cohorts, function(cd, o) purrr::map_dfr(c("A", "B"), function(sc)
  support_by(cd, sc) |> dplyr::mutate(outcome = o, .before = 1)))
readr::write_csv(feas, file.path(ag_dir, "2_1b_age_by_profile_support_A_B.csv"))
feas_summary <- feas |>
  dplyr::filter(core_profile != "All profiles") |>
  dplyr::group_by(outcome, scheme, age_group) |>
  dplyr::summarise(profiles_adequate = paste(core_profile[grepl("^Adequate", support_category)], collapse = ", "),
                   n_profiles_adequate = sum(grepl("^Adequate", support_category)),
                   events_none = n_events[core_profile == "None"], nonevents_none = n_nonevents[core_profile == "None"]) |>
  dplyr::ungroup() |>
  dplyr::left_join(dplyr::filter(feas, core_profile == "All profiles") |>
                     dplyr::select(outcome, scheme, age_group, n_cases, n_events, crude_risk_pct, crude_lo95, crude_hi95),
                   by = c("outcome", "scheme", "age_group"))
readr::write_csv(feas_summary, file.path(ag_dir, "2_1c_support_summary_by_age_group.csv"))
for (o in names(cohorts)) for (sc in c("A", "B"))
  add_check("2.1 support", paste("Age x profile cells sum to cohort:", o, sc), nrow(cohorts[[o]]),
            sum(feas$n_cases[feas$outcome == o & feas$scheme == sc & feas$core_profile != "All profiles"]))
## Nesting: B(1-4) + B(5-14) = A(1-14) for every profile and outcome.
nest <- feas |> dplyr::filter(age_group %in% c("1-4", "5-14", "1-14")) |>
  dplyr::mutate(g = ifelse(age_group == "1-14", "A", "B")) |>
  dplyr::group_by(outcome, core_profile, g) |> dplyr::summarise(n = sum(n_cases), e = sum(n_events)) |>
  tidyr::pivot_wider(names_from = g, values_from = c(n, e))
add_check("2.1 support", "Scheme B (1-4, 5-14) collapses exactly to scheme A (1-14)", TRUE,
          all(nest$n_A == nest$n_B & nest$e_A == nest$e_B))

## ============================================================
## 2.2 Calibration
## ============================================================
fine_breaks <- c(0, 0.25, 0.5, 1, 2, 3, 4, 5, 10, 15, 20, 40, 60, 75, 101)
fine_labels <- c("0–2 mo", "3–5 mo", "6–11 mo", "1 y", "2 y", "3 y", "4 y", "5–9 y", "10–14 y", "15–19 y",
                 "20–39 y", "40–59 y", "60–74 y", "≥75 y")
fine_cut <- function(a) cut(a, fine_breaks, labels = fine_labels, right = FALSE, include.lowest = TRUE)
oe_tab <- function(d, by) {
  d |> dplyr::group_by(dplyr::across(dplyr::all_of(by)), .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), observed = sum(y), expected = sum(p)) |> dplyr::ungroup() |>
    dplyr::mutate(observed_risk_pct = pct(observed, n), observed_lo95 = wilson(observed, n)$lo,
                  observed_hi95 = wilson(observed, n)$hi, predicted_risk_pct = 100 * expected / n,
                  o_e_ratio = observed / expected,
                  o_e_lo95 = ifelse(observed > 0, stats::qgamma(0.025, observed) / expected, 0),
                  o_e_hi95 = stats::qgamma(0.975, observed + 1) / expected)
}
## Fits: H2 (validated, reconstructed) and diagnostic mortality fits.
log73("loading H2 and fitting diagnostic mortality models")
h2 <- readRDS("03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds")
add_check("2.2 models", "Reconstructed H2 matches hospitalisation cohort outcome", TRUE, identical(as.integer(h2$y), co$hosp$y))
base_f <- "y ~ core_profile + sex + year + s(uf_residence, bs = 're')"
d84 <- co$death84 |> dplyr::mutate(log_age = log1p(age_years))
mort_specs <- list(
  H0_84d = list(f = primary_models_v2$mortality_H0_84d$formula,
                label = "H0 (existing primary structure): s(age, k = 10)"),
  H0_84d_k20 = list(f = paste(base_f, "+ s(age_years, k = 20, bs = 'ts')"), label = "H0 with s(age, k = 20)"),
  H0_84d_logage = list(f = paste(base_f, "+ s(log_age, k = 10, bs = 'ts')"), label = "H0 with s(log(1 + age), k = 10)"))
mfits <- list()
for (m in names(mort_specs)) {
  cf <- file.path(cache_dir, paste0(m, "_diagnostic.rds"))
  if (file.exists(cf)) { mfits[[m]] <- readRDS(cf); next }
  log73("diagnostic fit %s", m)
  mfits[[m]] <- pm_fit(mort_specs[[m]]$f, d84, n_threads)
  saveRDS(mfits[[m]], cf)
}
## Information only: H2 with the same log(1 + age) scale (H2 is retained
## unless its reporting-group calibration is inadequate).
cf <- file.path(cache_dir, "H2_logage_diagnostic.rds")
if (file.exists(cf)) h2l <- readRDS(cf) else {
  log73("diagnostic fit H2_logage")
  h2l <- pm_fit(paste(base_f, "+ s(log_age, k = 10, bs = 'ts') + s(log_age, core_profile, bs = 'fs', k = 10, m = 1)"),
                co$hosp |> dplyr::mutate(log_age = log1p(age_years)), n_threads)
  saveRDS(h2l, cf)
}
diag_row <- function(fit, id, label, outcome) {
  set.seed(73)
  kc <- tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL)
  age_row <- if (!is.null(kc)) grep("age", rownames(kc)) else integer()
  st <- summary(fit)$s.table
  tibble::tibble(model = id, label = label, outcome = outcome, n = nrow(fit$model), events = sum(fit$y),
                 converged = isTRUE(fit$converged), n_warnings = length(fit$audit_warnings),
                 aic = stats::AIC(fit), total_edf = sum(fit$edf),
                 age_smooth_edf = paste(sprintf("%.2f", st[grep("age", rownames(st)), "edf"]), collapse = "; "),
                 age_k_index = if (length(age_row)) paste(sprintf("%.3f", kc[age_row, "k-index"]), collapse = "; ") else NA,
                 age_k_p = if (length(age_row)) paste(sprintf("%.3f", kc[age_row, "p-value"]), collapse = "; ") else NA,
                 deviance_explained_pct = 100 * summary(fit)$dev.expl)
}
diag <- dplyr::bind_rows(
  diag_row(h2, "hospitalisation_H2", "H2 (validated primary, reconstructed)", "Hospitalisation"),
  diag_row(h2l, "H2_logage", "H2 with s(log(1 + age)) and profile deviations on log(1 + age) (information only)",
           "Hospitalisation"),
  purrr::imap_dfr(mort_specs, function(s, m) diag_row(mfits[[m]], m, s$label, "Death within 84 days"))) |>
  dplyr::group_by(outcome) |> dplyr::mutate(delta_aic_vs_first = aic - aic[1]) |> dplyr::ungroup()
readr::write_csv(diag, file.path(dg_dir, "2_2a_model_diagnostics_preliminary.csv"))
## Conditional profile odds ratios (parametric profile terms) across the
## mortality diagnostic fits: does the age scale change the profile associations?
coef_cmp <- purrr::imap_dfr(mfits, function(f, m) {
  b <- coef(f); V <- stats::vcov(f, unconditional = TRUE); i <- grep("^core_profile", names(b))
  tibble::tibble(model = m, term = sub("core_profile", "", names(b)[i]), conditional_or = exp(b[i]),
                 or_lo = exp(b[i] - 1.96 * sqrt(diag(V)[i])), or_hi = exp(b[i] + 1.96 * sqrt(diag(V)[i])))
}) |> dplyr::group_by(term) |> dplyr::mutate(ratio_to_H0_84d = conditional_or / conditional_or[model == "H0_84d"]) |>
  dplyr::ungroup()
readr::write_csv(coef_cmp, file.path(dg_dir, "2_2i_mortality_conditional_profile_or_by_age_scale.csv"))

one_day_h <- el$one_day[hosp_rows]; one_day_d <- el$one_day[d84_rows]
cal_inputs <- c(
  list(hospitalisation_H2 = tibble::tibble(age = co$hosp$age_years, y = co$hosp$y, p = as.numeric(fitted(h2)),
                                           prof = co$hosp$core_profile, one_day = one_day_h, outcome = "Hospitalisation"),
       H2_logage = tibble::tibble(age = co$hosp$age_years, y = co$hosp$y, p = as.numeric(fitted(h2l)),
                                  prof = co$hosp$core_profile, one_day = one_day_h, outcome = "Hospitalisation")),
  purrr::map(mfits, function(f) tibble::tibble(age = d84$age_years, y = d84$y, p = as.numeric(fitted(f)),
                                                prof = d84$core_profile, one_day = one_day_d,
                                                outcome = "Death within 84 days")))
calib <- purrr::imap_dfr(cal_inputs, function(d, m) {
  d <- d |> dplyr::mutate(fine = fine_cut(age), A = cut_age_scheme(age, "A"), B = cut_age_scheme(age, "B"),
                          profile_group = ifelse(prof == "None", "None", "Any DM/HTN/CKD"))
  dplyr::bind_rows(
    oe_tab(d, "fine") |> dplyr::rename(bin = fine) |> dplyr::mutate(binning = "Fine age bands", records = "All"),
    oe_tab(dplyr::filter(d, !one_day), "fine") |> dplyr::rename(bin = fine) |>
      dplyr::mutate(binning = "Fine age bands", records = "Excluding ages coded as exactly 1 day"),
    oe_tab(d, "A") |> dplyr::rename(bin = A) |> dplyr::mutate(binning = "Scheme A (six groups)", records = "All"),
    oe_tab(d, "B") |> dplyr::rename(bin = B) |> dplyr::mutate(binning = "Scheme B (seven groups)", records = "All"),
    oe_tab(d, c("B", "profile_group")) |> dplyr::rename(bin = B) |>
      dplyr::mutate(binning = "Scheme B x profile group", records = "All")) |>
    dplyr::mutate(model = m, outcome = d$outcome[1], bin = as.character(bin), .before = 1)
})
readr::write_csv(calib, file.path(dg_dir, "2_2b_calibration_observed_vs_predicted.csv"))
for (m in names(cal_inputs))
  add_check("2.2 calibration", paste(m, "- total observed = total expected (logistic GAM, rel. diff < 1e-6)"), TRUE,
            abs(sum(cal_inputs[[m]]$y) / sum(cal_inputs[[m]]$p) - 1) < 1e-6)
## Global calibration across fine age bands (Poisson chi-square, all ages and ages < 15).
gof <- calib |> dplyr::filter(binning == "Fine age bands", records == "All") |>
  dplyr::mutate(paediatric = bin %in% fine_labels[1:9]) |>
  dplyr::group_by(model, outcome) |>
  dplyr::summarise(chi2_all_bands = sum((observed - expected)^2 / expected), df_all = dplyr::n(),
                   chi2_paediatric = sum(((observed - expected)^2 / expected)[paediatric]), df_paediatric = sum(paediatric)) |>
  dplyr::ungroup() |>
  dplyr::mutate(p_all = stats::pchisq(chi2_all_bands, df_all, lower.tail = FALSE),
                p_paediatric = stats::pchisq(chi2_paediatric, df_paediatric, lower.tail = FALSE))
readr::write_csv(gof, file.path(dg_dir, "2_2c_calibration_global_test.csv"))

## ============================================================
## 2.2 Infant HTN hospitalisation investigation
## ============================================================
log73("infant HTN investigation")
hc <- co$hosp |> dplyr::mutate(one_day = one_day_h, A = cut_age_scheme(age_years, "A"), p = as.numeric(fitted(h2)))
inf_tab <- hc |> dplyr::filter(A %in% c("<1", "1-14")) |>
  dplyr::group_by(A, core_profile) |>
  dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y), crude_risk_pct = pct(n_events, n_cases),
                   n_coded_1_day = sum(one_day), pct_coded_1_day = pct(n_coded_1_day, n_cases),
                   n_cases_excl_1day = sum(!one_day), n_events_excl_1day = sum(y[!one_day]),
                   crude_risk_excl_1day_pct = pct(n_events_excl_1day, n_cases_excl_1day),
                   h2_mean_fitted_pct = 100 * mean(p), o_e = n_events / sum(p)) |>
  dplyr::ungroup()
readr::write_csv(inf_tab, file.path(dg_dir, "2_2d_infant_profiles_hospitalisation.csv"))
## Recording consistency: comorbidity prevalence by age-code group and fine age band.
rec <- el |> dplyr::mutate(fine = fine_cut(age_years)) |>
  dplyr::filter(age_years < 15) |>
  dplyr::mutate(code_class = ifelse(one_day, "Coded exactly 1 day", "Other codes")) |>
  dplyr::group_by(fine, code_class) |>
  dplyr::summarise(n = dplyr::n(), pct_any = pct(sum(core_profile != "None"), n), pct_htn = pct(sum(htn == 1), n),
                   pct_dm = pct(sum(dm == 1), n), pct_ckd = pct(sum(ckd == 1), n),
                   pct_all_three = pct(sum(core_profile == "DM+HTN+CKD"), n)) |>
  dplyr::ungroup()
readr::write_csv(rec, file.path(dg_dir, "2_2e_paediatric_comorbidity_recording.csv"))
htn_inf <- el |> dplyr::filter(age_years < 1, htn == 1)
conc <- dplyr::bind_rows(
  htn_inf |> dplyr::count(level = as.character(file_year)) |> dplyr::mutate(dimension = "File year"),
  htn_inf |> dplyr::count(level = as.character(uf_residence)) |> dplyr::mutate(dimension = "State of residence"),
  htn_inf |> dplyr::count(level = ifelse(one_day, "Coded exactly 1 day", "Other codes")) |> dplyr::mutate(dimension = "Age code")) |>
  dplyr::group_by(dimension) |> dplyr::mutate(dimension_total = sum(n), pct = 100 * n / sum(n)) |>
  dplyr::arrange(dimension, dplyr::desc(n)) |> dplyr::ungroup()
add_check("2.2 infant HTN", "Infant HTN records by age code: exactly 1 day / other / total", "214,207,421",
          paste(conc$n[conc$dimension == "Age code" & conc$level == "Coded exactly 1 day"],
                conc$n[conc$dimension == "Age code" & conc$level == "Other codes"], nrow(htn_inf), sep = ","))
add_check("2.2 infant HTN", "Concentration shares sum to 100 within each dimension and equal n / total", TRUE,
          all(abs(tapply(conc$pct, conc$dimension, sum) - 100) < 1e-9) && all(abs(conc$pct - 100 * conc$n / conc$dimension_total) < 1e-12))
readr::write_csv(conc, file.path(dg_dir, "2_2f_infant_htn_concentration.csv"))

## Conditional profile log-odds ratios vs None across age, from the fitted
## smooths (profile main effect + profile-specific deviation), sex/year/state
## held at reference levels (they cancel in the contrast).
cond_or <- function(fit, label, ages = c(seq(0, 2, by = 0.05), seq(2.25, 20, by = 0.25), seq(21, 90, by = 1))) {
  ref <- fit$model[1, ]
  purrr::map_dfr(setdiff(core_profile_levels, "None"), function(p) {
    mk <- function(pp) data.frame(age_years = ages, core_profile = factor(pp, levels = core_profile_levels),
                                  sex = ref$sex, year = ref$year, uf_residence = ref$uf_residence)
    Xd <- stats::predict(fit, mk(p), type = "lpmatrix") - stats::predict(fit, mk("None"), type = "lpmatrix")
    est <- as.numeric(Xd %*% coef(fit)); se <- sqrt(rowSums((Xd %*% stats::vcov(fit, unconditional = TRUE)) * Xd))
    tibble::tibble(model = label, core_profile = p, age = ages, log_or = est, se = se,
                   or = exp(est), or_lo = exp(est - 1.96 * se), or_hi = exp(est + 1.96 * se))
  })
}
or_h2 <- cond_or(h2, "H2 (validated)")
## Diagnostic H2 refit excluding ages coded as exactly 1 day (not a candidate
## primary model - checks whether the infant HTN pattern is driven by them).
cf <- file.path(cache_dir, "H2_excl_1day_diagnostic.rds")
if (file.exists(cf)) h2x <- readRDS(cf) else {
  log73("diagnostic H2 refit excluding 1-day codes (n excluded = %d)", sum(one_day_h))
  h2x <- pm_fit(primary_models$hospitalisation_H2$formula, dplyr::filter(co$hosp, !one_day_h), n_threads)
  saveRDS(h2x, cf)
}
or_h2x <- cond_or(h2x, "H2 refitted excluding 1-day codes")
or_all <- dplyr::bind_rows(or_h2, or_h2x)
readr::write_csv(or_all, file.path(dg_dir, "2_2g_conditional_or_vs_none_by_age_H2.csv"))
## Sparse-region predictions: conditional OR at representative ages with the
## empirical support of the surrounding reporting group (scheme B).
rep_ages <- c(`<1` = 0.5, `1-4` = 2.5, `5-14` = 10, `15-39` = 27, `40-59` = 50, `60-74` = 67, `75+` = 82)
supB <- feas |> dplyr::filter(outcome == "Hospitalisation", scheme == "B", core_profile != "All profiles")
sparse_pred <- or_h2 |> dplyr::mutate(age = round(age, 6)) |> dplyr::filter(age %in% rep_ages) |>
  dplyr::mutate(age_group = names(rep_ages)[match(age, rep_ages)]) |>
  dplyr::left_join(dplyr::select(supB, age_group, core_profile, n_cases, n_events, support_category),
                   by = c("age_group", "core_profile")) |>
  dplyr::left_join(or_h2x |> dplyr::mutate(age = round(age, 6)) |> dplyr::filter(age %in% rep_ages) |>
                     dplyr::transmute(core_profile, age, or_excl_1day = or, or_excl_1day_lo = or_lo, or_excl_1day_hi = or_hi),
                   by = c("core_profile", "age"))
readr::write_csv(sparse_pred, file.path(dg_dir, "2_2h_sparse_region_predictions_H2.csv"))
add_check("2.2 infant HTN", "Diagnostic refit excludes exactly the 1-day-coded hospitalisation records",
          nrow(co$hosp) - sum(one_day_h), nrow(h2x$model))

## ============================================================
## Preliminary diagnostic figures
## ============================================================
log73("figures")
cal_plot <- function(models, title, tag) {
  d <- calib |> dplyr::filter(model %in% models, binning == "Fine age bands", records == "All",
                              bin %in% fine_labels[1:11]) |>
    dplyr::mutate(bin = factor(bin, levels = fine_labels), model = factor(model, levels = models))
  obs <- dplyr::distinct(d, bin, observed_risk_pct, observed_lo95, observed_hi95, observed)
  ggplot(d, aes(bin)) +
    geom_linerange(data = obs, aes(ymin = pmax(observed_lo95, 1e-3), ymax = observed_hi95), colour = ink, linewidth = 0.4) +
    geom_point(data = obs, aes(y = pmax(observed_risk_pct, 1e-3)), colour = ink, size = 1.6) +
    geom_point(aes(y = predicted_risk_pct, colour = model, shape = model), size = 1.7, stroke = 0.6,
               position = position_dodge(width = 0.5)) +
    geom_text(data = obs, aes(y = pmax(observed_lo95, 1e-3), label = observed), vjust = 1.6, size = 2, colour = ink_soft) +
    scale_y_log10(labels = function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
    scale_shape_manual(values = c(23, 24, 25, 22)[seq_along(models)], name = NULL) +
    scale_colour_manual(values = c("#1F5FA8", "#E69F00", "#009E73", "#CC79A7")[seq_along(models)], name = NULL) +
    labs(tag = tag, title = title, subtitle = "Black: observed risk (95% CI; numbers = events). Symbols: mean fitted risk",
         x = "Age band", y = "Risk (%, log scale)") +
    theme_rev(7.5) + tag_theme +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom",
          panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col)) +
    guides(colour = guide_legend(nrow = 2))
}
p1 <- cal_plot(c("hospitalisation_H2", "H2_logage"), "Hospitalisation: H2 and H2 on log(1 + age)", "A")
p2 <- cal_plot(names(mort_specs), "Death within 84 days: H0 and alternative age smooths", "B")
or_plot <- or_all |> dplyr::filter(core_profile %in% c("DM", "HTN", "CKD"), age <= 20)
p3 <- ggplot(or_plot, aes(age, or, colour = model, fill = model)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = ink_muted) +
  geom_ribbon(aes(ymin = or_lo, ymax = or_hi), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ core_profile, nrow = 1) +
  scale_y_log10() + scale_colour_manual(values = c("#1F5FA8", "#D55E00"), name = NULL) +
  scale_fill_manual(values = c("#1F5FA8", "#D55E00"), name = NULL) +
  labs(tag = "C", title = "H2 conditional odds ratio vs None by age (ages 0-20)",
       subtitle = "Profile main effect + penalised profile-specific age deviation; pointwise 95% CI",
       x = "Age (years)", y = "Conditional OR vs None (log scale)") +
  theme_rev(7.5) + tag_theme + theme(legend.position = "bottom", panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))
fig <- patchwork::wrap_plots(list(patchwork::wrap_plots(list(p1, p2), nrow = 1), p3), ncol = 1, heights = c(1.15, 1))
save_figure(fig, "Preliminary_Paediatric_Calibration_and_Infant_HTN", width = 183, height = 175, dir = dg_dir,
            formats = c("pdf", "png"))

val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "73_age_calibration_validation.csv"))
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_73.txt"))
if (!all(val$pass)) stop("Phase 2 checks failed - see 73_age_calibration_validation.csv")
log73("done: %d checks passed (1-day code n = %d; mean n per day for 2-7 days = %.1f)", nrow(val), n_one_day, n_2_7)
