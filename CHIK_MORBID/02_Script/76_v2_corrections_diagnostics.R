# ---------------------------------------------------------------------------
# 76_v2_corrections_diagnostics.R
#
# Revised primary analysis (v2) - corrections and outstanding checks requested
# at the Checkpoint 2 approval (2026-12). No primary model is refitted.
#   A  Within-count RR CI correction (pm_contrasts name-shadowing error):
#      regenerate primary and sensitivity contrast tables from the SAVED
#      standardised-risk draws; document corrected RR CIs for the original
#      validated analysis (its directory is not modified).
#   B  Model registry: model-fitting n vs standardisation-target n.
#   C  Infant comorbidity data quality (age bands and raw codes; state,
#      municipality and year; confirmation criterion; co-recording of the
#      seven SINAN conditions; outcome and comorbidity missingness; birth-year
#      consistency and the exactly-1-day code).
#   D  Mortality age smooth: log-age k = 10 (primary) vs k = 20 calibration.
#   E  Adequacy of 4,000 draws (order-statistic Monte Carlo bounds) and
#      extension to 20,000 draws by drawing 16,000 more from the EXISTING
#      fitted models (no refit); primary estimates remain the 4,000-draw set.
#
# Writes: 03_Output/primary_analysis_v2_84d/{corrections,diagnostics,estimates,sensitivity,validation}/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(readr); library(purrr)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
cor_dir <- file.path(pm2_dir, "corrections"); iq_dir <- file.path(pm2_dir, "diagnostics", "infant_data_quality")
mc_dir <- file.path(pm2_dir, "diagnostics", "draw_adequacy"); est_dir <- file.path(pm2_dir, "estimates")
sen_dir <- file.path(pm2_dir, "sensitivity"); val_dir <- file.path(pm2_dir, "validation")
for (d in c(cor_dir, iq_dir, mc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log76 <- function(...) pm_log("76", ...)
grp <- age_schemes$B$levels; cutB <- function(a) cut_age_scheme(a, "B")
lab <- c(hospitalisation_H2 = "Hospitalisation", mortality_H0_84d = "Chikungunya-attributed death within 84 days")
pct <- function(k, n) { len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_) }

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "76", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}
lt <- function(x, tol) isTRUE(x < tol)
test_results <- local({ source("02_Script/tests/test_primary_models_functions.R", local = TRUE); test_results })
abind_first <- function(a, b) {        # bind two draws x group x profile arrays along the draw dimension
  out <- array(NA_real_, c(dim(a)[1] + dim(b)[1], dim(a)[2], dim(a)[3]), dimnames = list(NULL, dimnames(a)[[2]], dimnames(a)[[3]]))
  out[seq_len(dim(a)[1]), , ] <- a; out[dim(a)[1] + seq_len(dim(b)[1]), , ] <- b; out
}
add_check("0 tests", "Regression tests (name shadowing, CI = draw quantiles, vectorised pct)", nrow(test_results),
          sum(test_results$pass))

## ============================================================
## Cohorts and targets (as scripts 74-75)
## ============================================================
co <- pm_build_cohorts(data_path, extra = TRUE)
el <- co$eligible
one_day <- pm_one_day_flag(data_path)
hosp_rows <- el$hospitalised %in% c("no", "yes"); d84_rows <- !is.na(el$died_from_chik_84d); d_rows <- !is.na(el$died_from_chik)
od_h <- one_day[hosp_rows]; od_d <- one_day[d84_rows]
targets <- list(
  hosp_full = co$hosp, hosp_excl1day = co$hosp[!od_h, ], hosp_age1plus = dplyr::filter(co$hosp, age_years >= 1),
  d84_full = co$death84, d84_excl1day = co$death84[!od_d, ], d84_age1plus = dplyr::filter(co$death84, age_years >= 1),
  unr_full = co$death, unr_identical = co$death[d84_rows[d_rows], ])

## ============================================================
## A. Within-count RR CI correction
## ============================================================
log76("A: regenerating contrast tables from saved draws")
std_p <- readRDS(file.path(est_dir, "primary_v2_standardised_risk_draws.rds"))
std_s <- readRDS(file.path(sen_dir, "sensitivity_standardised_risk_draws.rds"))
reg <- readr::read_csv(file.path(sen_dir, "sensitivity_model_registry.csv"), show_col_types = FALSE)
## Pre-correction tables: preserved once, then always read from the preserved copy (idempotent reruns).
pre_p <- file.path(cor_dir, "within_count_marginal_RDs_PRE_CORRECTION.csv")
pre_s <- file.path(cor_dir, "sensitivity_within_count_contrasts_PRE_CORRECTION.csv")
if (!file.exists(pre_p)) file.copy(file.path(est_dir, "within_count_marginal_RDs.csv"), pre_p)
if (!file.exists(pre_s)) file.copy(file.path(sen_dir, "sensitivity_within_count_contrasts.csv"), pre_s)
old_p <- readr::read_csv(pre_p, show_col_types = FALSE)
old_s <- readr::read_csv(pre_s, show_col_types = FALSE)
new_p <- dplyr::bind_rows(
  pm_contrasts(std_p$hospitalisation_H2, "hospitalisation_H2", lab[["hospitalisation_H2"]], pm_support(targets$hosp_full)),
  pm_contrasts(std_p$mortality_H0_84d, "mortality_H0_84d", lab[["mortality_H0_84d"]], pm_support(targets$d84_full)))
new_s <- purrr::map_dfr(names(std_s), function(id) {
  r <- dplyr::filter(reg, model_id == id)
  pm_contrasts(std_s[[id]], id, r$outcome, pm_support(targets[[r$target]])) |>
    dplyr::mutate(target = r$target, age_scale = r$age_scale, role = r$role)
})
## Verification against the pre-correction tables and an independent recomputation.
indep_rr <- function(s, a, b, q) qq(s$draws[, a] / s$draws[, b], q)
cmp_tab <- function(old, new) {
  stopifnot(identical(old$model_id, new$model_id), identical(old$contrast, new$contrast))
  rd_cols <- c("risk_a_pct", "risk_b_pct", "rd_pp", "rd_lower_pp", "rd_upper_pp", "rd_lower_simult_pp", "rd_upper_simult_pp",
               "prop_draws_rd_gt0")
  list(point_rr = max(abs(old$rr - new$rr)), rd = max(abs(as.matrix(old[, rd_cols]) - as.matrix(new[, rd_cols]))),
       zero_width = sum(new$rr_upper - new$rr_lower <= 0), n = nrow(new))
}
cp <- cmp_tab(old_p, new_p); cs <- cmp_tab(old_s, new_s)
## Pre-correction values come from CSV (about 15 significant digits), hence a 1e-12 tolerance.
add_check("A correction", "Primary contrasts: RR point estimates unchanged (max abs diff < 1e-12)", TRUE, lt(cp$point_rr, 1e-12))
add_check("A correction", "Primary contrasts: RD point estimates, pointwise and simultaneous CIs unchanged (< 1e-12)", TRUE, lt(cp$rd, 1e-12))
add_check("A correction", "Primary contrasts: RR intervals with zero width (was 12/12)", 0, cp$zero_width)
add_check("A correction", "Sensitivity contrasts: RR points and all RD columns unchanged (< 1e-12)", TRUE, lt(max(cs$point_rr, cs$rd), 1e-12))
add_check("A correction", "Sensitivity contrasts: RR intervals with zero width (was 108/108)", 0, cs$zero_width)
indep_p <- purrr::pmap_dbl(list(new_p$model_id, new_p$profile_a, new_p$profile_b), function(m, a, b)
  max(abs(c(indep_rr(std_p[[m]], a, b, 0.025), indep_rr(std_p[[m]], a, b, 0.975)) -
            unlist(new_p[new_p$model_id == m & new_p$profile_a == a & new_p$profile_b == b, c("rr_lower", "rr_upper")]))))
add_check("A correction", "Primary RR limits = 2.5%/97.5% quantiles of paired draw-level RRs (independent recomputation)", 0,
          max(indep_p))
add_check("A correction", "Overall and age-specific estimates unchanged (recomputed overall table equals estimates file)", TRUE, {
  ov <- dplyr::bind_rows(purrr::imap(std_p, function(s, m) pm_overall_table(s, m, lab[[m]],
         pm_support(targets[[ifelse(m == "hospitalisation_H2", "hosp_full", "d84_full")]]))))
  ref <- readr::read_csv(file.path(est_dir, "overall_marginal_RR_RD.csv"), show_col_types = FALSE)
  rr2 <- readr::read_csv(file.path(est_dir, "overall_marginal_risks.csv"), show_col_types = FALSE)
  max(abs(c(ov$rr_lower - ref$rr_lower, ov$rr_upper - ref$rr_upper, ov$risk - rr2$risk))) < 1e-12
})
readr::write_csv(new_p, file.path(est_dir, "within_count_marginal_RDs.csv"))
readr::write_csv(new_s, file.path(sen_dir, "sensitivity_within_count_contrasts.csv"))
corr_log <- dplyr::bind_rows(
  dplyr::transmute(old_p, table = "estimates/within_count_marginal_RDs.csv", model_id, contrast, rr,
                   rr_lower_before = rr_lower, rr_upper_before = rr_upper),
  dplyr::transmute(old_s, table = "sensitivity/sensitivity_within_count_contrasts.csv", model_id, contrast, rr,
                   rr_lower_before = rr_lower, rr_upper_before = rr_upper)) |>
  dplyr::mutate(rr_lower_after = c(new_p$rr_lower, new_s$rr_lower), rr_upper_after = c(new_p$rr_upper, new_s$rr_upper))
readr::write_csv(corr_log, file.path(cor_dir, "within_count_RR_CI_correction_log.csv"))
## Original validated analysis: corrected RR CIs from the original models and
## their original draws (H2 = primary hospitalisation set; H0 = M_unr_lin).
orig_file <- file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv")
orig <- readr::read_csv(orig_file, show_col_types = FALSE)
orig_fix <- dplyr::bind_rows(
  pm_contrasts(std_p$hospitalisation_H2, "hospitalisation_H2", "Hospitalisation", pm_support(targets$hosp_full)),
  pm_contrasts(std_s$M_unr_lin, "mortality_H0", "Chikungunya-attributed death", pm_support(targets$unr_full)))
add_check("A correction", "Original analysis: recomputed RD CIs match the validated file (rel. < 1e-6)", TRUE,
          lt(max(abs(c(orig_fix$rd_lower_pp / orig$rd_lower_pp, orig_fix$rd_upper_pp / orig$rd_upper_pp) - 1)), 1e-6))
add_check("A correction", "Original analysis file had degenerate RR CIs (rr_lower = rr = rr_upper)", 12,
          sum(orig$rr_lower == orig$rr & orig$rr_upper == orig$rr))
readr::write_csv(dplyr::transmute(orig_fix, model_id, contrast, rr, rr_lower_corrected = rr_lower, rr_upper_corrected = rr_upper,
                                  rr_lower_simult_corrected = rr_lower_simult, rr_upper_simult_corrected = rr_upper_simult,
                                  rr_lower_in_validated_file = orig$rr_lower, rr_upper_in_validated_file = orig$rr_upper),
                 file.path(cor_dir, "original_analysis_within_count_RR_CI_corrected.csv"))
writeLines(c(
  "# Correction log (2026-12)",
  "",
  "## 1. Within-count RR confidence intervals (`pm_contrasts()`)",
  "",
  "- **Error.** In `primary_models_functions.R`, the RR draw vector was named `rr`. Inside `dplyr::tibble()`, the point-estimate column `rr` was created first, so `qq(rr, 0.025)` and `qq(rr, 0.975)` took quantiles of the scalar point estimate. As a result, `rr_lower = rr = rr_upper` for every within-count contrast.",
  "- **Affected.**",
  "  - Columns `rr_lower` and `rr_upper` of `estimates/within_count_marginal_RDs.csv` (12 rows) and `sensitivity/sensitivity_within_count_contrasts.csv` (108 rows).",
  "  - The same columns of the original validated `03_Output/primary_models_H2_H0_final/estimates/within_count_standardised_RDs.csv` (12 rows). That file is not modified.",
  "  - The within-count RRs are not shown in any figure. Figure 3 uses RDs only.",
  "- **Not affected.** RR point estimates, all RD columns (pointwise and Bonferroni-simultaneous), and the overall and age-specific estimates.",
  "- **Fix.**",
  "  - Draw vectors are renamed `rd_draws` and `rr_draws`, and simultaneous RR limits are added.",
  "  - The tables were regenerated from the saved standardised-risk draws.",
  "  - Pre-correction copies are kept in this folder, and `within_count_RR_CI_correction_log.csv` lists the before and after values.",
  "  - Corrected RR CIs for the original analysis are in `original_analysis_within_count_RR_CI_corrected.csv`. They are computed from its original models and original draws, and the recomputed RD CIs equal the validated file.",
  "- **Regression tests.** `02_Script/tests/test_primary_models_functions.R` includes a static check against column/local-variable shadowing in all `pm_*` functions (with a positive control), plus functional CI-equals-draw-quantile tests.",
  "",
  "## 2. Infant HTN concentration percentages (script 73, `2_2f`)",
  "",
  "- **Error.** The `ifelse()`-based `pct()` returned `length(n)` values. With a vector of counts over a scalar total, the first share was recycled, so every row repeated it.",
  "- **Fix.** `pct()` is now vectorised (`rep_len`), and `2_2f` uses `100 * n / sum(n)`. The counts were already correct: 214 coded exactly 1 day and 207 otherwise, 421 in total. Shares now sum to 100% within each dimension.",
  "- **Checked.** No other output of scripts 72–73 changed. Every other `pct()` call there has a numerator and denominator of the same length, or scalar ones."),
  file.path(cor_dir, "CORRECTIONS.md"))

## ============================================================
## B. Model registry: fitting n vs target n
## ============================================================
reg2 <- (if ("fit_n" %in% names(reg)) dplyr::select(reg, -dplyr::any_of(c("target_description", "target_n", "target_events")))
         else dplyr::rename(reg, fit_n = n, fit_events = events)) |>
  dplyr::mutate(target_n = vapply(model_id, function(id) std_s[[id]]$n_target, numeric(1)),
                target_events = vapply(target, function(t) sum(targets[[t]]$y), numeric(1)),
                target_description = dplyr::recode(target, hosp_full = "Full hospitalisation cohort",
                  hosp_excl1day = "Hospitalisation cohort excluding ages coded exactly 1 day",
                  hosp_age1plus = "Hospitalisation cohort aged >= 1 year", d84_full = "Full 84-day mortality cohort",
                  d84_excl1day = "84-day mortality cohort excluding ages coded exactly 1 day",
                  d84_age1plus = "84-day mortality cohort aged >= 1 year", unr_full = "Unrestricted mortality cohort (983,947)",
                  unr_identical = "Unrestricted endpoint on the 84-day cohort rows (983,946)")) |>
  dplyr::relocate(target_description, target_n, target_events, .after = target)
readr::write_csv(reg2, file.path(sen_dir, "sensitivity_model_registry.csv"))
add_check("B registry", "Target n in registry = rows of the stated target (all models)", TRUE,
          all(reg2$target_n == vapply(reg2$target, function(t) nrow(targets[[t]]), numeric(1))))

## ============================================================
## C. Infant comorbidity data quality
## ============================================================
log76("C: infant data quality")
ind <- readRDS(data_path)
## Raw age code and birth year, row-aligned (as script 73).
files <- list.files("01_Data/sinan_chik_csv", pattern = "^CHIKBR\\d{2}\\.csv\\.zip$", full.names = TRUE)
files <- files[as.integer(sub(".*CHIKBR(\\d{2}).*", "\\1", basename(files))) %in% 15:25]
raw <- dplyr::bind_rows(lapply(sort(files), function(p) {
  inside <- sub("\\.zip$", "", basename(p))
  tibble::as_tibble(suppressWarnings(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(p), shQuote(inside)), sep = ",",
    encoding = "Latin-1", select = c("DT_NOTIFIC", "DT_SIN_PRI", "NU_IDADE_N", "ANO_NASC"), colClasses = "character",
    showProgress = FALSE, fill = TRUE)))
})) |>
  dplyr::mutate(d_onset = suppressWarnings(as.Date(DT_SIN_PRI)), d_notif = suppressWarnings(as.Date(DT_NOTIFIC)),
                ev = dplyr::coalesce(d_onset, d_notif)) |>
  dplyr::filter(!is.na(ev), lubridate::year(ev) >= 2015, lubridate::year(ev) <= 2025)
stopifnot(nrow(raw) == nrow(ind), identical(raw$d_onset, ind$date_onset), identical(raw$d_notif, ind$date_notification))
code <- suppressWarnings(as.integer(raw$NU_IDADE_N))
ind$code_unit <- code %/% 1000; ind$code_value <- code %% 1000; ind$ano_nasc <- suppressWarnings(as.integer(raw$ANO_NASC))
rm(raw, code); invisible(gc())
base <- ind |>
  dplyr::filter(is_confirmed_chik, lubridate::year(event_date) >= 2017, !is.na(age_years), age_years >= 0, age_years <= 100,
                sex %in% c("male", "female")) |>
  dplyr::mutate(core3_complete = dplyr::if_all(dplyr::all_of(c("diabetes", "hypertension", "renal_disease")), ~ .x %in% c("no", "yes")),
                age_band = cut(age_years, c(0, 7, 28, 90, 182.625, 365.25, 5 * 365.25, 15 * 365.25, 40 * 365.25, 101 * 365.25) / 365.25,
                               labels = c("0-6 days", "7-27 days", "28-89 days", "3-5 months", "6-11 months", "1-4 years",
                                          "5-14 years", "15-39 years", ">=40 years"), right = FALSE, include.lowest = TRUE),
                code_class = dplyr::case_when(code_unit == 1 ~ "Hours", code_unit == 2 & code_value == 1 ~ "Days: exactly 1 day",
                                              code_unit == 2 ~ "Days: other", code_unit == 3 ~ "Months", code_unit == 4 ~ "Years",
                                              TRUE ~ "Other/unparseable"),
                onset_year = lubridate::year(dplyr::coalesce(date_onset, event_date)),
                birth_year_consistent = !is.na(ano_nasc) & ano_nasc >= onset_year - floor(age_years) - 1 & ano_nasc <= onset_year - floor(age_years),
                dm = diabetes == "yes", htn = hypertension == "yes", ckd = renal_disease == "yes",
                n_core_yes = dm + htn + ckd,
                infant = age_years < 1)
eligible <- dplyr::filter(base, core3_complete)
add_check("C infant", "Eligible population rebuilt for data-quality checks", expected_counts$eligible, nrow(eligible))
add_check("C infant", "Eligible infants with HTN recorded", 421, sum(eligible$infant & eligible$htn))
summ_rec <- function(d) d |> dplyr::summarise(
  n = dplyr::n(), n_dm = sum(dm), pct_dm = pct(sum(dm), dplyr::n()), n_htn = sum(htn), pct_htn = pct(sum(htn), dplyr::n()),
  n_ckd = sum(ckd), pct_ckd = pct(sum(ckd), dplyr::n()), n_any = sum(n_core_yes > 0), pct_any = pct(sum(n_core_yes > 0), dplyr::n()),
  n_all_three = sum(n_core_yes == 3))
c1 <- dplyr::bind_rows(
  eligible |> dplyr::group_by(age_band, code_class) |> summ_rec() |> dplyr::ungroup(),
  eligible |> dplyr::group_by(age_band) |> summ_rec() |> dplyr::ungroup() |> dplyr::mutate(code_class = "All codes")) |>
  dplyr::arrange(age_band, code_class)
readr::write_csv(c1, file.path(iq_dir, "C1_core_condition_recording_by_age_band_and_age_code.csv"))
## State, year, municipality (eligible infants; prevalence uses eligible infants as denominator).
inf <- dplyr::filter(eligible, infant)
kids <- dplyr::filter(eligible, age_years >= 1, age_years < 5)
geo <- function(d, by) d |> dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
  dplyr::summarise(eligible = dplyr::n(), htn_n = sum(htn), htn_prev_pct = pct(sum(htn), dplyr::n()),
                   dm_n = sum(dm), dm_prev_pct = pct(sum(dm), dplyr::n()), one_day_coded_n = sum(code_class == "Days: exactly 1 day")) |>
  dplyr::ungroup()
c2s <- dplyr::full_join(geo(inf, "uf_residence") |> dplyr::rename_with(~ paste0("infant_", .x), -uf_residence),
                        geo(kids, "uf_residence") |> dplyr::rename_with(~ paste0("age1to4_", .x), -uf_residence), by = "uf_residence") |>
  dplyr::arrange(dplyr::desc(infant_htn_n))
c2y <- dplyr::full_join(geo(inf, "notif_year") |> dplyr::rename_with(~ paste0("infant_", .x), -notif_year),
                        geo(kids, "notif_year") |> dplyr::rename_with(~ paste0("age1to4_", .x), -notif_year), by = "notif_year")
readr::write_csv(c2s, file.path(iq_dir, "C2a_infant_htn_by_state.csv"))
readr::write_csv(c2y, file.path(iq_dir, "C2b_infant_htn_by_notification_year.csv"))
mun <- geo(inf, c("uf_residence", "muni_residence6")) |> dplyr::arrange(dplyr::desc(htn_n))
top10 <- utils::head(mun, 10)
c2m <- tibble::tibble(
  municipalities_with_eligible_infants = nrow(mun), municipalities_with_infant_htn = sum(mun$htn_n > 0),
  infant_htn_records = sum(mun$htn_n), top10_municipalities_share_of_infant_htn_pct = pct(sum(top10$htn_n), sum(mun$htn_n)),
  top10_municipalities_share_of_eligible_infants_pct = pct(sum(top10$eligible), sum(mun$eligible)),
  max_records_single_municipality = max(mun$htn_n))
readr::write_csv(c2m, file.path(iq_dir, "C2c_infant_htn_municipality_concentration.csv"))
readr::write_csv(dplyr::filter(mun, htn_n >= 5), file.path(iq_dir, "C2d_municipalities_with_ge5_infant_htn_records.csv"))
## Confirmation criterion.
c3 <- eligible |> dplyr::mutate(age_cat = dplyr::case_when(infant ~ "<1 year", age_years < 5 ~ "1-4 years",
                                                           age_years < 15 ~ "5-14 years", TRUE ~ ">=15 years"),
                                criterion = dplyr::coalesce(criterion, "missing")) |>
  dplyr::group_by(age_cat, criterion) |> summ_rec() |> dplyr::ungroup()
readr::write_csv(c3, file.path(iq_dir, "C3_core_condition_recording_by_confirmation_criterion.csv"))
## Co-recording across the seven SINAN conditions.
seven <- c(diabetes = "diabetes", hypertension = "hypertension", renal_disease = "renal_disease", hepatopathy = "hepatopathy",
           hematologic = "hematologic", peptic_ulcer = "peptic_ulcer", autoimmune = "autoimmune")
grp_def <- eligible |> dplyr::mutate(group = dplyr::case_when(
  infant & htn ~ "Infants with HTN", infant ~ "Infants without HTN", age_years < 5 & htn ~ "1-4 years with HTN",
  age_years < 5 ~ "1-4 years without HTN", age_years >= 15 & htn ~ ">=15 years with HTN", TRUE ~ NA_character_)) |>
  dplyr::filter(!is.na(group))
c4 <- purrr::map_dfr(names(seven), function(v) grp_def |> dplyr::group_by(group) |>
  dplyr::summarise(condition = v, n = dplyr::n(), n_yes = sum(.data[[v]] %in% "yes"),
                   n_known = sum(.data[[v]] %in% c("yes", "no")), pct_yes_of_known = pct(n_yes, n_known),
                   pct_missing_or_unknown = pct(n - n_known, n)) |> dplyr::ungroup())
c4b <- grp_def |> dplyr::mutate(n_yes7 = rowSums(sapply(seven, function(v) grp_def[[v]] %in% "yes"))) |>
  dplyr::group_by(group) |>
  dplyr::summarise(n = dplyr::n(), mean_conditions_yes = mean(n_yes7), pct_ge3_yes = pct(sum(n_yes7 >= 3), dplyr::n()),
                   pct_all_seven_yes = pct(sum(n_yes7 == 7), dplyr::n())) |> dplyr::ungroup()
readr::write_csv(c4, file.path(iq_dir, "C4a_seven_condition_recording_by_group.csv"))
readr::write_csv(c4b, file.path(iq_dir, "C4b_number_of_conditions_recorded_by_group.csv"))
## Differential outcome and comorbidity missingness.
c5 <- base |> dplyr::group_by(age_band) |>
  dplyr::summarise(n_confirmed_valid_age_sex = dplyr::n(), pct_core3_incomplete = pct(sum(!core3_complete), dplyr::n()),
                   n_eligible = sum(core3_complete),
                   pct_hosp_status_unknown_of_eligible = pct(sum(core3_complete & !hospitalised %in% c("no", "yes")), sum(core3_complete)),
                   pct_mortality_outcome_unknown_of_eligible = pct(sum(core3_complete & is.na(died_from_chik)), sum(core3_complete))) |>
  dplyr::ungroup()
c5b <- eligible |> dplyr::filter(infant) |> dplyr::group_by(htn) |>
  dplyr::summarise(n = dplyr::n(), pct_hosp_status_unknown = pct(sum(!hospitalised %in% c("no", "yes")), dplyr::n()),
                   pct_mortality_outcome_unknown = pct(sum(is.na(died_from_chik)), dplyr::n()),
                   pct_one_day_code = pct(sum(code_class == "Days: exactly 1 day"), dplyr::n())) |> dplyr::ungroup()
readr::write_csv(c5, file.path(iq_dir, "C5a_missingness_by_age_band.csv"))
readr::write_csv(c5b, file.path(iq_dir, "C5b_infant_outcome_missingness_by_htn.csv"))
## Birth-year consistency and the exactly-1-day code.
c6 <- eligible |> dplyr::filter(age_years < 5) |>
  dplyr::mutate(age_cat = ifelse(infant, "<1 year", "1-4 years")) |>
  dplyr::group_by(age_cat, code_class, htn) |>
  dplyr::summarise(n = dplyr::n(), pct_birth_year_missing = pct(sum(is.na(ano_nasc)), dplyr::n()),
                   pct_birth_year_consistent_of_available = pct(sum(birth_year_consistent), sum(!is.na(ano_nasc)))) |>
  dplyr::ungroup()
readr::write_csv(c6, file.path(iq_dir, "C6_birth_year_consistency_by_age_code.csv"))
c7 <- tibble::tibble(
  quantity = c("Eligible infants (< 1 year)", "Infant HTN records (count)", "Infant HTN prevalence among eligible infants (%)",
               "Infant HTN records coded exactly 1 day", "Eligible infants coded exactly 1 day",
               "HTN prevalence, infants coded exactly 1 day (%)", "HTN prevalence, infants with other codes (%)",
               "HTN prevalence, eligible 1-4 years (%)"),
  value = c(nrow(inf), sum(inf$htn), pct(sum(inf$htn), nrow(inf)), sum(inf$htn & inf$code_class == "Days: exactly 1 day"),
            sum(inf$code_class == "Days: exactly 1 day"),
            pct(sum(inf$htn & inf$code_class == "Days: exactly 1 day"), sum(inf$code_class == "Days: exactly 1 day")),
            pct(sum(inf$htn & inf$code_class != "Days: exactly 1 day"), sum(inf$code_class != "Days: exactly 1 day")),
            pct(sum(kids$htn), nrow(kids))))
readr::write_csv(c7, file.path(iq_dir, "C0_infant_htn_counts_vs_prevalence.csv"))
rm(ind, base); invisible(gc())

## ============================================================
## D. Mortality age smooth: log-age k = 10 vs k = 20
## ============================================================
log76("D: k = 10 vs k = 20 calibration")
fit_m <- readRDS(file.path(pm2_dir, "models", "mortality_H0_84d_primary.rds"))
fit_k20 <- readRDS(file.path(sen_dir, "models", "M_84d_log_k20.rds"))
add_check("D k20", "Log-age k = 20 fit uses the 84-day cohort and the log-age scale", TRUE,
          identical(as.integer(fit_k20$y), targets$d84_full$y) && grepl("s(log_age, k = 20", paste(deparse(formula(fit_k20)), collapse = ""), fixed = TRUE))
fine_breaks <- c(0, 0.25, 0.5, 1, 2, 3, 4, 5, 10, 15, 20, 40, 60, 75, 101)
fine_labels <- c("0–2 mo", "3–5 mo", "6–11 mo", "1 y", "2 y", "3 y", "4 y", "5–9 y", "10–14 y", "15–19 y", "20–39 y",
                 "40–59 y", "60–74 y", "≥75 y")
oe <- function(d, by) d |> dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
  dplyr::summarise(n = dplyr::n(), observed = sum(y), expected = sum(p)) |> dplyr::ungroup() |>
  dplyr::mutate(o_e = observed / expected, o_e_lo95 = ifelse(observed > 0, stats::qgamma(0.025, observed) / expected, 0),
                o_e_hi95 = stats::qgamma(0.975, observed + 1) / expected)
kc <- purrr::imap_dfr(list(`log-age k = 10 (primary)` = fit_m, `log-age k = 20` = fit_k20), function(f, m) {
  d <- tibble::tibble(y = targets$d84_full$y, p = as.numeric(fitted(f)), age = targets$d84_full$age_years) |>
    dplyr::mutate(fine = cut(age, fine_breaks, labels = fine_labels, right = FALSE, include.lowest = TRUE), B = cutB(age))
  dplyr::bind_rows(oe(d, "fine") |> dplyr::transmute(model = m, binning = "Fine age bands", bin = as.character(fine), n, observed, expected, o_e, o_e_lo95, o_e_hi95),
                   oe(d, "B") |> dplyr::transmute(model = m, binning = "Seven age groups", bin = as.character(B), n, observed, expected, o_e, o_e_lo95, o_e_hi95))
})
kc_gof <- kc |> dplyr::filter(binning == "Fine age bands") |> dplyr::group_by(model) |>
  dplyr::summarise(chi2_all = sum((observed - expected)^2 / expected), chi2_paediatric = sum(((observed - expected)^2 / expected)[1:9]),
                   p_paediatric = stats::pchisq(chi2_paediatric, 9, lower.tail = FALSE)) |>
  dplyr::left_join(tibble::tibble(model = c("log-age k = 10 (primary)", "log-age k = 20"), aic = c(stats::AIC(fit_m), stats::AIC(fit_k20)),
                                  age_edf = c(sum(fit_m$edf[grep("log_age", names(fit_m$edf))]), sum(fit_k20$edf[grep("log_age", names(fit_k20$edf))]))),
                   by = "model")
sa <- readr::read_csv(file.path(sen_dir, "sensitivity_age_specific_estimates.csv"), show_col_types = FALSE)
disp <- readr::read_csv(file.path(est_dir, "age_specific_marginal_estimates.csv"), show_col_types = FALSE) |>
  dplyr::filter(model_id == "mortality_H0_84d", displayed_in_figure2) |> dplyr::select(age_group, core_profile)
k20cells <- sa |> dplyr::filter(model_id == "M_84d_log_k20") |> dplyr::semi_join(disp, by = c("age_group", "core_profile"))
kc_gof$max_abs_change_displayed_age_specific_risk_pct <- c(NA, 100 * max(abs(k20cells$risk_ratio_vs_comparator - 1)))
readr::write_csv(kc, file.path(pm2_dir, "diagnostics", "2_4a_logage_k10_vs_k20_calibration.csv"))
readr::write_csv(kc_gof, file.path(pm2_dir, "diagnostics", "2_4b_logage_k10_vs_k20_summary.csv"))

## ============================================================
## E. Draw adequacy
## ============================================================
log76("E1: order-statistic Monte Carlo bounds for 4,000-draw limits")
a_s <- 0.05 / nrow(contrast_defs)
mc_bound <- function(x, q) {         # 95% Monte Carlo range of the q-quantile from B draws (order statistics)
  B <- length(x); xs <- sort(x); m <- B * q; h <- 1.96 * sqrt(B * q * (1 - q))
  c(lo = xs[max(1, floor(m - h))], hi = xs[min(B, ceiling(m + h))])
}
quant_rows <- function(s, m) {
  rows <- list()
  for (i in seq_len(nrow(contrast_defs))) {
    a <- contrast_defs$profile_a[i]; b <- contrast_defs$profile_b[i]
    for (meas in c("RD", "RR")) {
      x <- if (meas == "RD") 100 * (s$draws[, a] - s$draws[, b]) else s$draws[, a] / s$draws[, b]
      for (q in c(0.025, 0.975, a_s / 2, 1 - a_s / 2)) {
        bd <- mc_bound(x, q)
        rows[[length(rows) + 1]] <- tibble::tibble(model_id = m, quantity = paste(a, "vs", b), measure = meas,
          limit = ifelse(q %in% c(0.025, 0.975), "pointwise", "simultaneous"), quantile = q, estimate = qq(x, q),
          mc_lo = bd[["lo"]], mc_hi = bd[["hi"]],
          ci_width = if (q %in% c(0.025, 0.975)) qq(x, 0.975) - qq(x, 0.025) else qq(x, 1 - a_s / 2) - qq(x, a_s / 2))
      }
    }
  }
  for (p in setdiff(core_profile_levels, "None")) {
    x <- s$draws[, p] / s$draws[, "None"]
    for (q in c(0.025, 0.975)) {
      bd <- mc_bound(x, q)
      rows[[length(rows) + 1]] <- tibble::tibble(model_id = m, quantity = p, measure = "Overall RR vs None", limit = "pointwise",
        quantile = q, estimate = qq(x, q), mc_lo = bd[["lo"]], mc_hi = bd[["hi"]], ci_width = qq(x, 0.975) - qq(x, 0.025))
    }
  }
  dplyr::bind_rows(rows)
}
mcb <- purrr::imap_dfr(std_p, quant_rows) |>
  dplyr::mutate(mc_range_pct_of_ci_width = 100 * (mc_hi - mc_lo) / ci_width,
                null_value = ifelse(measure == "RD", 0, 1),
                mc_range_spans_null = mc_lo < null_value & mc_hi > null_value)
readr::write_csv(mcb, file.path(mc_dir, "E1_order_statistic_monte_carlo_bounds_4000_draws.csv"))

log76("E2: extending to 20,000 draws from the existing fitted models (no refit)")
h2 <- readRDS("03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds")
ext_file <- file.path(mc_dir, "extended_20000_standardised_risk_draws.rds")   # git-ignored (*_draws.rds)
if (file.exists(ext_file)) ext <- readRDS(ext_file) else {
  extra <- list(hospitalisation_H2 = list(fit = h2, target = targets$hosp_full, seed = 6212),
                mortality_H0_84d = list(fit = fit_m, target = targets$d84_full, seed = 7212))
  ext <- purrr::imap(extra, function(x, m) {
    bd <- pm_draw_coefs(x$fit, 16000, x$seed)
    s16 <- pm_standardise(x$fit, x$target, bd, groups = grp, cut_fun = cutB)
    s4 <- std_p[[m]]
    stopifnot(max(abs(s16$point - s4$point)) < 1e-12)
    list(point = s4$point, draws = rbind(s4$draws, s16$draws), point_age = s4$point_age,
         draws_age = abind_first(s4$draws_age, s16$draws_age), n_target = s4$n_target, n_age = s4$n_age)
  })
  saveRDS(ext, ext_file)
}
cmp20 <- purrr::imap_dfr(ext, function(s20, m) {
  o <- ifelse(m == "hospitalisation_H2", "hosp_full", "d84_full")
  c4 <- pm_contrasts(std_p[[m]], m, lab[[m]], pm_support(targets[[o]])); c20 <- pm_contrasts(s20, m, lab[[m]], pm_support(targets[[o]]))
  o4 <- pm_overall_table(std_p[[m]], m, lab[[m]], pm_support(targets[[o]])); o20 <- pm_overall_table(s20, m, lab[[m]], pm_support(targets[[o]]))
  dplyr::bind_rows(
    tibble::tibble(model_id = m, quantity = c4$contrast, measure = "RD (pp)",
                   lo_4000 = c4$rd_lower_pp, hi_4000 = c4$rd_upper_pp, lo_20000 = c20$rd_lower_pp, hi_20000 = c20$rd_upper_pp,
                   simult_lo_4000 = c4$rd_lower_simult_pp, simult_hi_4000 = c4$rd_upper_simult_pp,
                   simult_lo_20000 = c20$rd_lower_simult_pp, simult_hi_20000 = c20$rd_upper_simult_pp, null = 0),
    tibble::tibble(model_id = m, quantity = c4$contrast, measure = "RR",
                   lo_4000 = c4$rr_lower, hi_4000 = c4$rr_upper, lo_20000 = c20$rr_lower, hi_20000 = c20$rr_upper,
                   simult_lo_4000 = c4$rr_lower_simult, simult_hi_4000 = c4$rr_upper_simult,
                   simult_lo_20000 = c20$rr_lower_simult, simult_hi_20000 = c20$rr_upper_simult, null = 1),
    tibble::tibble(model_id = m, quantity = o4$core_profile, measure = "Overall RR vs None",
                   lo_4000 = o4$rr_lower, hi_4000 = o4$rr_upper, lo_20000 = o20$rr_lower, hi_20000 = o20$rr_upper,
                   simult_lo_4000 = NA, simult_hi_4000 = NA, simult_lo_20000 = NA, simult_hi_20000 = NA, null = 1) |>
      dplyr::filter(quantity != "None"))
}) |>
  dplyr::mutate(max_limit_change_pct_of_ci_width = 100 * pmax(abs(lo_20000 - lo_4000), abs(hi_20000 - hi_4000)) / (hi_4000 - lo_4000),
                max_simult_limit_change_pct_of_width = 100 * pmax(abs(simult_lo_20000 - simult_lo_4000), abs(simult_hi_20000 - simult_hi_4000)) /
                  (simult_hi_4000 - simult_lo_4000),
                pointwise_excludes_null_4000 = lo_4000 > null | hi_4000 < null, pointwise_excludes_null_20000 = lo_20000 > null | hi_20000 < null,
                simult_excludes_null_4000 = simult_lo_4000 > null | simult_hi_4000 < null,
                simult_excludes_null_20000 = simult_lo_20000 > null | simult_hi_20000 < null)
readr::write_csv(cmp20, file.path(mc_dir, "E2_limits_4000_vs_20000_draws.csv"))
add_check("E draws", "Extended draw sets: 20,000 draws, point estimates identical to the primary", TRUE,
          all(vapply(ext, function(s) nrow(s$draws) == 20000, logical(1))) &&
            all(vapply(names(ext), function(m) max(abs(ext[[m]]$point - std_p[[m]]$point)) == 0, logical(1))))
add_check("E draws", "Extended draws: overall = weighted age-specific for every draw (< 1e-12)", TRUE,
          all(vapply(ext, function(s) max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * s$n_age / s$n_target)))) < 1e-12, logical(1))))

## ============================================================
## F. Recover the one sensitivity model object that script 75 did not save
##    (hospitalisation refit excluding infants); its draws were saved. The
##    refit is deterministic and must reproduce the saved point estimates.
## ============================================================
f_obj <- file.path(sen_dir, "models", "H_H2_age1plus.rds")
if (file.exists(f_obj)) fit_a <- readRDS(f_obj) else {
  log76("F: recovering H_H2_age1plus model object")
  fit_a <- pm_fit(primary_models$hospitalisation_H2$formula, targets$hosp_age1plus, max(1, min(8, parallel::detectCores() - 2)))
  saveRDS(fit_a, f_obj)
}
s_chk <- pm_standardise(fit_a, targets$hosp_age1plus, matrix(coef(fit_a), 2, length(coef(fit_a)), byrow = TRUE),
                        groups = grp[-1], cut_fun = cutB)
add_check("F recovery", "Recovered H_H2_age1plus object reproduces the saved point estimates (< 1e-9)", TRUE,
          lt(max(abs(s_chk$point - std_s$H_H2_age1plus$point)), 1e-9))

val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "76_corrections_diagnostics_validation.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_76.txt"))
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
if (!all(val$pass)) stop("Script 76 checks failed - see 76_corrections_diagnostics_validation.csv")
log76("done: %d checks passed", nrow(val))
