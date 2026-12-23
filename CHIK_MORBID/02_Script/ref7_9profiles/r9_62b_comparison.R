# ---------------------------------------------------------------------------
# ref7_9profiles/r9_62b_comparison.R
#
# Separates the effect of the reference change from cohort changes, using only
# the stored estimate files written by r9_62 (no refitting here).
#   A0  stored original eight-profile outputs (primary_models_H2_H0_final/,
#       R 4.3.3 / mgcv 1.9-1, Windows)            -> comparison artefact
#   A   eight profiles, original cohort, refitted in this run
#   B   eight profiles, nine-profile records (same rows and standardisation
#       target as C)
#   C   nine profiles (reference none7)
#   A0 vs A : reproduction of the original estimates on this platform
#   A  vs B : cohort comparison (records lost to "unclassifiable")
#   B  vs C : effect of splitting the reference and refitting
# Differences between analyses are reported descriptively. The fits are
# separate models: shared draw indices do NOT give paired uncertainty for
# between-model differences, so no interval is attached to any difference.
# Output: 03_Output/primary_models_H2_H0_ref7_9profiles/comparison/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(tibble); library(purrr) })
source("02_Script/ref7_9profiles/r9_functions.R")
cdir <- file.path(r9_dir, "comparison")
rd <- function(...) readr::read_csv(file.path(...), show_col_types = FALSE)

dirs <- c(A = file.path(cdir, "estimates_A8_original_cohort"), B = file.path(cdir, "estimates_B8_same_records"),
          C = file.path(r9_dir, "estimates"))
supp <- c(A = dirs[["A"]], B = dirs[["B"]], C = file.path(r9_dir, "supplementary"))
pvar <- c(A = "core_profile", B = "core_profile", C = "profile9")
ref_of <- c(A = "None", B = "None", C = "none7")
denominator <- c(A = "Reference: no DM, HTN or CKD (old None); original cohort",
                 B = "Reference: no DM, HTN or CKD (old None); nine-profile records",
                 C = "Reference: no recorded underlying conditions (all seven fields no); nine-profile records")

## ---- Long format: one row per analysis x outcome x age x item x metric ----
long_one <- function(a) {
  ov <- rd(dirs[[a]], "overall_profile_estimates_full.csv") |> dplyr::rename(profile = !!pvar[[a]]) |>
    dplyr::mutate(age_group = "All ages")
  ag <- rd(supp[[a]], "age_specific_profile_estimates.csv") |> dplyr::rename(profile = !!pvar[[a]])
  cols <- c("outcome", "model_id", "age_group", "profile", "n_cases", "n_events", "crude_risk_pct", "support_category",
            "std_risk_pct", "std_risk_lower_pct", "std_risk_upper_pct", "rr", "rr_lower", "rr_upper",
            "rd_pp", "rd_lower_pp", "rd_upper_pp")
  d <- dplyr::bind_rows(dplyr::select(ov, dplyr::all_of(cols)), dplyr::select(ag, dplyr::all_of(cols)))
  prof <- dplyr::bind_rows(
    dplyr::transmute(d, outcome, model_id, age_group, profile, n_cases, n_events, crude_risk_pct, support_category,
                     metric = "Standardised risk (%)", est = std_risk_pct, lower = std_risk_lower_pct, upper = std_risk_upper_pct),
    dplyr::transmute(d, outcome, model_id, age_group, profile, n_cases, n_events, crude_risk_pct, support_category,
                     metric = "RR vs reference", est = rr, lower = rr_lower, upper = rr_upper),
    dplyr::transmute(d, outcome, model_id, age_group, profile, n_cases, n_events, crude_risk_pct, support_category,
                     metric = "RD vs reference (percentage points)", est = rd_pp, lower = rd_lower_pp, upper = rd_upper_pp)) |>
    dplyr::mutate(quantity = ifelse(age_group == "All ages", "overall", "age-specific"),
                  item = ifelse(profile == ref_of[[a]], "REFERENCE", profile))
  con <- rd(dirs[[a]], "within_count_standardised_RDs.csv")
  con <- dplyr::bind_rows(
    dplyr::transmute(con, outcome, model_id, age_group = "All ages", profile = contrast, n_cases = NA_real_,
                     n_events = pmin(n_events_a, n_events_b), crude_risk_pct = NA_real_,
                     support_category = ifelse(sparse, "Sparse (a profile with < 10 events)", "Adequate"),
                     metric = "Within-count RD (percentage points)", est = rd_pp, lower = rd_lower_pp, upper = rd_upper_pp),
    dplyr::transmute(con, outcome, model_id, age_group = "All ages", profile = contrast, n_cases = NA_real_,
                     n_events = pmin(n_events_a, n_events_b), crude_risk_pct = NA_real_,
                     support_category = ifelse(sparse, "Sparse (a profile with < 10 events)", "Adequate"),
                     metric = "Within-count RD, Bonferroni-simultaneous limits (percentage points)", est = rd_pp,
                     lower = rd_lower_simult_pp, upper = rd_upper_simult_pp)) |>
    dplyr::mutate(quantity = "within-count contrast", item = profile)
  dplyr::bind_rows(prof, con) |> dplyr::mutate(analysis = a)
}
long <- purrr::map_dfr(names(dirs), long_one)

wide <- long |>
  dplyr::select(quantity, outcome, model_id, age_group, item, metric, analysis, profile, n_cases, n_events,
                crude_risk_pct, support_category, est, lower, upper) |>
  tidyr::pivot_wider(names_from = analysis,
                     values_from = c(profile, n_cases, n_events, crude_risk_pct, support_category, est, lower, upper),
                     names_glue = "{analysis}_{.value}") |>
  dplyr::mutate(
    A_denominator = denominator[["A"]], B_denominator = denominator[["B"]], C_denominator = denominator[["C"]],
    B_minus_A = B_est - A_est, B_vs_A_pct = 100 * (B_est / A_est - 1),
    C_minus_B = C_est - B_est, C_vs_B_pct = 100 * (C_est / B_est - 1),
    C_ci_width_vs_B_pct = 100 * ((C_upper - C_lower) / (B_upper - B_lower) - 1),
    interval_note = "Differences are descriptive; separate fits give no paired uncertainty",
    quantity = factor(quantity, levels = c("overall", "age-specific", "within-count contrast")),
    age_group = factor(age_group, levels = c("All ages", age_levels)),
    item = factor(item, levels = c("REFERENCE", "other_only", core_positive_levels, unique(long$item[long$quantity == "within-count contrast"]))),
    model_id = factor(model_id, levels = names(primary_models))) |>
  dplyr::arrange(model_id, quantity, metric, age_group, item) |>
  dplyr::mutate(dplyr::across(c(quantity, age_group, item, model_id), as.character))
readr::write_csv(wide, file.path(cdir, "comparison_eight_vs_nine_profiles.csv"))

## ---- A0 vs A: stored original estimates reproduced on this platform ----
orig_ov <- dplyr::inner_join(
  rd(pm_dir, "estimates", "overall_standardised_risks.csv"),
  dplyr::select(rd(pm_dir, "estimates", "overall_standardised_RRs.csv"), model_id, core_profile, rr, rr_lower, rr_upper,
                rd_pp = rd_vs_none_pp, rd_lower_pp = rd_vs_none_lower_pp, rd_upper_pp = rd_vs_none_upper_pp),
  by = c("model_id", "core_profile"))
A_ov <- rd(dirs[["A"]], "overall_profile_estimates_full.csv")
j <- dplyr::inner_join(orig_ov, A_ov, by = c("model_id", "core_profile"), suffix = c("_stored", "_refit"))
orig_age <- rd(pm_dir, "supplementary", "age_specific_profile_estimates.csv")
A_age <- rd(dirs[["A"]], "age_specific_profile_estimates.csv")
ja <- dplyr::inner_join(orig_age, A_age, by = c("model_id", "age_group", "core_profile"), suffix = c("_stored", "_refit"))
orig_con <- rd(pm_dir, "estimates", "within_count_standardised_RDs.csv")
A_con <- rd(dirs[["A"]], "within_count_standardised_RDs.csv")
jc <- dplyr::inner_join(orig_con, A_con, by = c("model_id", "profile_a", "profile_b"), suffix = c("_stored", "_refit"))
rel <- function(a, b) max(abs(a / b - 1))
nonref <- j$core_profile != "None"; nonref_a <- ja$core_profile != "None"
repro <- purrr::map_dfr(names(primary_models), function(m) {
  x <- j[j$model_id == m, ]; nr <- x$core_profile != "None"
  y <- ja[ja$model_id == m, ]; nra <- y$core_profile != "None"; z <- jc[jc$model_id == m, ]
  tibble::tribble(
    ~check, ~n_values, ~max_abs_relative_difference,
    "Counts and events per profile identical (0 = yes)", nrow(x),
      as.numeric(!(all(x$n_cases_stored == x$n_cases_refit) && all(x$n_events_stored == x$n_events_refit))),
    "Overall standardised risk, point", nrow(x), rel(100 * x$risk, x$std_risk_pct),
    "Overall standardised risk, 95% limits", 2 * nrow(x),
      rel(c(100 * x$risk_lower, 100 * x$risk_upper), c(x$std_risk_lower_pct, x$std_risk_upper_pct)),
    "Overall RR vs None, point (non-reference)", sum(nr), rel(x$rr_stored[nr], x$rr_refit[nr]),
    "Overall RR vs None, 95% limits (non-reference)", 2 * sum(nr),
      rel(c(x$rr_lower_stored, x$rr_upper_stored)[c(nr, nr)], c(x$rr_lower_refit, x$rr_upper_refit)[c(nr, nr)]),
    "Age-specific standardised risk, point", nrow(y), rel(y$std_risk_pct_stored, y$std_risk_pct_refit),
    "Age-specific standardised risk, 95% limits", 2 * nrow(y),
      rel(c(y$std_risk_lower_pct_stored, y$std_risk_upper_pct_stored), c(y$std_risk_lower_pct_refit, y$std_risk_upper_pct_refit)),
    "Within-count RD, point", nrow(z), rel(z$rd_pp_stored, z$rd_pp_refit),
    "Within-count RD, 95% limits (max ABSOLUTE difference, percentage points)", 2 * nrow(z),
      max(abs(c(z$rd_lower_pp_stored - z$rd_lower_pp_refit, z$rd_upper_pp_stored - z$rd_upper_pp_refit)))) |>
    dplyr::mutate(model_id = m, .before = 1)
}) |>
  dplyr::mutate(comparison = "Stored original outputs (R 4.3.3, mgcv 1.9-1) vs analysis A refitted in this run",
                note = paste("Point estimates: same data, model and fitting method. Interval limits are Monte Carlo",
                             "quantiles of 4,000 coefficient draws; draws are not bit-identical across platforms",
                             "(basis eigenvector signs / BLAS), so limits agree to Monte Carlo error only."))
readr::write_csv(repro, file.path(cdir, "A_refit_vs_stored_original_estimates.csv"))
print(as.data.frame(repro[, 1:4]), digits = 3)

## ---- A vs B: cohort effect ----
ab <- wide |> dplyr::filter(!is.na(A_est), !is.na(B_est)) |>
  dplyr::group_by(model_id, quantity, metric) |>
  dplyr::summarise(n_values = dplyr::n(), max_abs_difference_B_minus_A = max(abs(B_minus_A)),
                   max_abs_pct_difference = max(abs(B_vs_A_pct[is.finite(B_vs_A_pct)])),
                   records_in_A = max(A_n_cases[item == "REFERENCE" & age_group == "All ages"], -Inf),
                   .groups = "drop") |>
  dplyr::select(-records_in_A)
readr::write_csv(ab, file.path(cdir, "A_vs_B_cohort_effect_summary.csv"))
print(as.data.frame(ab), digits = 3)

## ---- B vs C: reference risks (old None, none7, other_only) ----
risk_rows <- wide |> dplyr::filter(metric == "Standardised risk (%)", quantity != "within-count contrast")
ref_tab <- risk_rows |> dplyr::filter(item == "REFERENCE") |>
  dplyr::transmute(outcome, model_id, age_group,
                   A_old_none_n = A_n_cases, A_old_none_events = A_n_events, A_old_none_risk_pct = A_est,
                   A_old_none_lower = A_lower, A_old_none_upper = A_upper,
                   B_old_none_n = B_n_cases, B_old_none_events = B_n_events, B_old_none_crude_risk_pct = B_crude_risk_pct,
                   B_old_none_risk_pct = B_est, B_old_none_lower = B_lower, B_old_none_upper = B_upper,
                   C_none7_n = C_n_cases, C_none7_events = C_n_events, C_none7_crude_risk_pct = C_crude_risk_pct,
                   C_none7_risk_pct = C_est, C_none7_lower = C_lower, C_none7_upper = C_upper,
                   reference_risk_change_pp_C_minus_B = C_minus_B, reference_risk_change_pct = C_vs_B_pct) |>
  dplyr::left_join(
    risk_rows |> dplyr::filter(item == "other_only") |>
      dplyr::transmute(model_id, age_group, C_other_only_n = C_n_cases, C_other_only_events = C_n_events,
                       C_other_only_crude_risk_pct = C_crude_risk_pct, C_other_only_support = C_support_category,
                       C_other_only_risk_pct = C_est, C_other_only_lower = C_lower, C_other_only_upper = C_upper),
    by = c("model_id", "age_group")) |>
  dplyr::left_join(
    wide |> dplyr::filter(item == "other_only", metric == "RR vs reference") |>
      dplyr::transmute(model_id, age_group, other_only_vs_none7_rr = C_est, other_only_vs_none7_rr_lower = C_lower,
                       other_only_vs_none7_rr_upper = C_upper), by = c("model_id", "age_group")) |>
  dplyr::left_join(
    wide |> dplyr::filter(item == "other_only", metric == "RD vs reference (percentage points)") |>
      dplyr::transmute(model_id, age_group, other_only_vs_none7_rd_pp = C_est, other_only_vs_none7_rd_lower_pp = C_lower,
                       other_only_vs_none7_rd_upper_pp = C_upper), by = c("model_id", "age_group"))
readr::write_csv(ref_tab, file.path(cdir, "reference_risks_old_none_vs_none7_and_other_only.csv"))

## ---- B vs C: seven shared profiles ----
shared <- wide |> dplyr::filter(item %in% core_positive_levels) |>
  dplyr::transmute(outcome, model_id, age_group, profile = item, metric,
                   n_cases = C_n_cases, n_events = C_n_events, support_category = C_support_category,
                   counts_identical_B_C = B_n_cases == C_n_cases & B_n_events == C_n_events,
                   A_est, A_lower, A_upper, B_est, B_lower, B_upper, C_est, C_lower, C_upper,
                   C_minus_B, C_vs_B_pct, C_ci_width_vs_B_pct, B_denominator, C_denominator)
readr::write_csv(shared, file.path(cdir, "shared_profiles_eight_vs_nine.csv"))

## ---- Within-count contrasts A, B, C ----
wc <- wide |> dplyr::filter(quantity == "within-count contrast") |>
  dplyr::transmute(outcome, model_id, contrast = item, metric, sparse = C_support_category != "Adequate",
                   A_est, A_lower, A_upper, B_est, B_lower, B_upper, C_est, C_lower, C_upper, C_minus_B, C_vs_B_pct,
                   B_excludes_0 = B_lower > 0 | B_upper < 0, C_excludes_0 = C_lower > 0 | C_upper < 0,
                   same_sign_B_C = sign(B_est) == sign(C_est))
readr::write_csv(wc, file.path(cdir, "within_count_RDs_eight_vs_nine.csv"))

## ---- Compact descriptive summary of B -> C changes ----
summ <- dplyr::bind_rows(
  shared |> dplyr::group_by(model_id, quantity = ifelse(age_group == "All ages", "overall", "age-specific"), metric) |>
    dplyr::summarise(n_values = dplyr::n(), min_C_minus_B = min(C_minus_B), max_C_minus_B = max(C_minus_B),
                     min_pct_change = min(C_vs_B_pct), max_pct_change = max(C_vs_B_pct),
                     median_pct_change = stats::median(C_vs_B_pct), .groups = "drop"),
  wc |> dplyr::group_by(model_id, quantity = "within-count contrast", metric) |>
    dplyr::summarise(n_values = dplyr::n(), min_C_minus_B = min(C_minus_B), max_C_minus_B = max(C_minus_B),
                     min_pct_change = min(C_vs_B_pct), max_pct_change = max(C_vs_B_pct),
                     median_pct_change = stats::median(C_vs_B_pct), .groups = "drop"))
readr::write_csv(summ, file.path(cdir, "B_vs_C_change_summary.csv"))
print(as.data.frame(summ), digits = 3)
print(as.data.frame(ref_tab[ref_tab$age_group == "All ages", c("model_id", "B_old_none_risk_pct", "C_none7_risk_pct",
                                                               "C_other_only_risk_pct", "other_only_vs_none7_rr",
                                                               "reference_risk_change_pct")]), digits = 4)
r9_log("r9-62b", "done")
