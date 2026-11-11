# ---------------------------------------------------------------------------
# 66_noncore_covariate_audit.R
#
# Non-core comorbidity sensitivity analysis, step 1: recording and
# distribution audit of the four additional SINAN conditions
# (hepatopathy, haematological disease, peptic ulcer disease, autoimmune
# disease) in
#   - the core-3 eligible cohort (N = 1,074,796),
#   - the hospitalisation cohort (N = 776,072), and
#   - the mortality cohort (N = 983,947),
# plus, as recording CONTEXT only, all confirmed 2017+ cases with valid age
# and sex before the DM/HTN/CKD-recorded requirement.
#
# "Recorded" = explicitly yes or no. Unknown (SINAN code 9) and missing
# (blank) are kept separate and are never treated as absence of a condition.
# Purely descriptive: no hypothesis tests.
#
# Sections: 0 protected-file checksums  1 cohort reconstruction and
# reconciliation (stops on failure)  A recording completeness  B distribution
# across the eight core profiles (+ completeness by age, year, state and
# outcome status)  C complete-case sample audit  D all-"yes" recording
# pattern (records with all four non-core conditions = yes; in DM+HTN+CKD all
# seven comorbidity fields = yes), identified by this audit.
#
# Reads: 01_Data/chik_sinan_individual_2015_2025.rds; primary model objects
#        and estimates in 03_Output/primary_models_H2_H0_final/ (read-only).
# Writes: 03_Output/noncore_adjustment_sensitivity/{audit,validation}/
# Runtime: ~2 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(readr)
})
options(warn = 1)
source("02_Script/noncore_adjustment_functions.R")
for (d in c("audit", "validation")) dir.create(file.path(nc_dir, d), recursive = TRUE, showWarnings = FALSE)
log66 <- function(...) nc_log("66", ...)
aud <- function(...) file.path(nc_dir, "audit", ...)
pct <- function(x, n) 100 * x / ifelse(n > 0, n, NA_real_)   # vectorised over x and n

## ============================================================
## 0. Checksums of files this analysis must not modify (re-checked by 69)
## ============================================================
readr::write_csv(nc_protected_md5(), file.path(nc_dir, "validation", "protected_files_md5_before.csv"))

## ============================================================
## 1. Cohorts and reconciliation with the primary pipeline
## ============================================================
log66("reconstructing cohorts from %s", nc_data_path)
co <- nc_build_cohorts()
primary_fits <- list(
  hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
  death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
recon <- nc_reconcile(co, primary_fits)
rm(primary_fits); invisible(gc())
readr::write_csv(recon, file.path(nc_dir, "validation", "cohort_reconciliation_66.csv"))
print(as.data.frame(recon[, c("check", "outcome", "pass")]), right = FALSE)
if (!all(recon$pass)) stop("Cohort reconciliation failed - see validation/cohort_reconciliation_66.csv")
log66("reconciliation: %d / %d checks passed", sum(recon$pass), nrow(recon))

cohort_names <- c(context = "Confirmed 2017-2025, valid age/sex (before DM/HTN/CKD requirement; context only)",
                  eligible = "Core-3 eligible cohort", hosp = "Hospitalisation cohort", death = "Mortality cohort")
cohorts <- co[names(cohort_names)]

## ============================================================
## A. Recording completeness
## ============================================================
rec_one <- function(d, cid) {
  purrr::map_dfr(noncore_vars, function(v) {
    s <- nc_status(d[[paste0(v, "_raw")]]); n <- length(s)
    k <- sum(s %in% c("yes", "no")); y <- sum(s == "yes")
    ci <- nc_wilson(y, k)
    tibble::tibble(cohort = cid, cohort_label = cohort_names[[cid]], condition = v,
                   condition_label = noncore_labels[[v]], n_total = n,
                   n_yes = y, pct_yes = pct(y, n), n_no = sum(s == "no"), pct_no = pct(sum(s == "no"), n),
                   n_unknown = sum(s == "unknown"), pct_unknown = pct(sum(s == "unknown"), n),
                   n_missing = sum(s == "missing"), pct_missing = pct(sum(s == "missing"), n),
                   n_other_code = sum(s == "other"),
                   n_known = k, pct_known = pct(k, n),
                   prevalence_known_pct = pct(y, k), prevalence_lower_pct = ci$lower, prevalence_upper_pct = ci$upper)
  })
}
recA <- purrr::imap_dfr(cohorts, rec_one)
stopifnot(all(recA$n_other_code == 0),
          all(recA$n_yes + recA$n_no + recA$n_unknown + recA$n_missing == recA$n_total))
all4 <- purrr::imap_dfr(cohorts, function(d, cid) {
  st <- sapply(noncore_vars, function(v) as.character(nc_status(d[[paste0(v, "_raw")]])))
  tibble::tibble(cohort = cid, cohort_label = cohort_names[[cid]], n_total = nrow(d),
                 n_all_four_recorded = sum(d$nc_complete), pct_all_four_recorded = pct(sum(d$nc_complete), nrow(d)),
                 n_any_unknown = sum(rowSums(st == "unknown") > 0), n_any_missing = sum(rowSums(st == "missing") > 0),
                 n_not_complete = sum(!d$nc_complete), pct_not_complete = pct(sum(!d$nc_complete), nrow(d)),
                 n_events = if ("y" %in% names(d)) sum(d$y) else NA_integer_,
                 n_events_not_complete = if ("y" %in% names(d)) sum(d$y[!d$nc_complete]) else NA_integer_)
})
readr::write_csv(recA, aud("A_recording_completeness_by_condition.csv"))
readr::write_csv(all4, aud("A_all_four_recorded.csv"))
print(as.data.frame(all4[, c("cohort", "n_total", "n_all_four_recorded", "pct_all_four_recorded", "n_any_unknown", "n_any_missing")]))

## Missingness patterns across the four fields (K = recorded, U = unknown, M = missing).
patterns <- purrr::imap_dfr(cohorts, function(d, cid) {
  pat <- sapply(noncore_vars, function(v) {
    s <- as.character(nc_status(d[[paste0(v, "_raw")]]))
    dplyr::case_when(s %in% c("yes", "no") ~ "K", s == "unknown" ~ "U", TRUE ~ "M")
  })
  tibble::as_tibble(pat) |> dplyr::count(dplyr::across(dplyr::everything()), name = "n") |>
    dplyr::mutate(cohort = cid, pct = pct(n, nrow(d)), .before = 1) |> dplyr::arrange(cohort, dplyr::desc(n))
})
readr::write_csv(patterns, aud("A_recording_patterns.csv"))

## Context: block-level recording - non-core recording by whether DM/HTN/CKD were all recorded.
co$context$n_noncore_recorded <- rowSums(sapply(noncore_vars, function(v) co$context[[paste0(v, "_raw")]] %in% c("yes", "no")))
block <- co$context |>
  dplyr::group_by(core3_recorded) |>
  dplyr::summarise(n = dplyr::n(), n_all_four_noncore_recorded = sum(nc_complete),
                   n_no_noncore_recorded = sum(n_noncore_recorded == 0), .groups = "drop") |>
  dplyr::mutate(pct_all_four_noncore_recorded = pct(n_all_four_noncore_recorded, n),
                pct_no_noncore_recorded = pct(n_no_noncore_recorded, n),
                core3_recorded = ifelse(core3_recorded, "DM, HTN and CKD all recorded (yes/no)",
                                        "At least one of DM, HTN, CKD not recorded"))
readr::write_csv(block, aud("A_context_block_recording.csv"))
print(as.data.frame(block))

## ============================================================
## B. Distribution across the eight core profiles
## ============================================================
prof_one <- function(d, cid) {
  d$any_yes_complete <- d$nc_complete & rowSums(sapply(noncore_vars, function(u) d[[u]] %in% "yes")) > 0
  purrr::map_dfr(c(noncore_vars, "any_of_four"), function(v) {
    d |>
      dplyr::group_by(core_profile, .drop = FALSE) |>
      dplyr::summarise(
        n_profile = dplyr::n(),
        n_yes = if (v == "any_of_four") sum(any_yes_complete) else sum(.data[[paste0(v, "_raw")]] %in% "yes"),
        n_no = if (v == "any_of_four") sum(nc_complete & !any_yes_complete) else sum(.data[[paste0(v, "_raw")]] %in% "no"),
        n_unknown = if (v == "any_of_four") NA_integer_ else sum(.data[[paste0(v, "_raw")]] %in% "unknown"),
        n_missing = if (v == "any_of_four") NA_integer_ else sum(is.na(.data[[paste0(v, "_raw")]])),
        n_not_recorded = if (v == "any_of_four") sum(!nc_complete)
                         else sum(!(.data[[paste0(v, "_raw")]] %in% c("yes", "no"))),
        n_events = if ("y" %in% names(d)) sum(y) else NA_integer_,
        .groups = "drop") |>
      dplyr::mutate(cohort = cid, condition = v,
                    condition_label = if (v == "any_of_four") "Any of the four (among patients with all four recorded)" else noncore_labels[[v]],
                    core_profile = as.character(core_profile),
                    n_known = n_yes + n_no,
                    prevalence_known_pct = pct(n_yes, n_known),
                    prevalence_lower_pct = nc_wilson(n_yes, n_known)$lower,
                    prevalence_upper_pct = nc_wilson(n_yes, n_known)$upper,
                    pct_not_recorded = pct(n_not_recorded, n_profile), .before = 1)
  })
}
profB <- purrr::imap_dfr(cohorts[c("eligible", "hosp", "death")], prof_one) |>
  dplyr::mutate(core_profile = factor(core_profile, levels = core_profile_levels),
                ckd_containing = as.character(core_profile) %in% ckd_profiles) |>
  dplyr::arrange(cohort, condition, core_profile) |>
  dplyr::mutate(core_profile = as.character(core_profile))
stopifnot(all(profB$n_known + profB$n_not_recorded == profB$n_profile))
readr::write_csv(profB, aud("B_noncore_by_core_profile.csv"))

## Number of non-core conditions per patient (complete cases) by profile.
count_by_profile <- purrr::imap_dfr(cohorts[c("eligible", "hosp", "death")], function(d, cid) {
  d |> dplyr::filter(nc_complete) |>
    dplyr::mutate(n_noncore = rowSums(dplyr::across(dplyr::all_of(noncore_vars), ~ .x == "yes")),
                  n_noncore = factor(n_noncore, levels = 0:4)) |>
    dplyr::count(core_profile, n_noncore, .drop = FALSE) |>
    dplyr::group_by(core_profile) |> dplyr::mutate(pct = pct(n, sum(n))) |> dplyr::ungroup() |>
    dplyr::mutate(cohort = cid, core_profile = as.character(core_profile), .before = 1)
})
readr::write_csv(count_by_profile, aud("B_number_of_noncore_conditions_by_profile.csv"))

## Joint patterns of the four conditions among complete cases.
joint <- purrr::imap_dfr(cohorts[c("hosp", "death")], function(d, cid) {
  d |> dplyr::filter(nc_complete) |>
    dplyr::count(dplyr::across(dplyr::all_of(noncore_vars)), name = "n") |>
    dplyr::mutate(cohort = cid, pct = pct(n, sum(n)), .before = 1) |> dplyr::arrange(dplyr::desc(n))
})
readr::write_csv(joint, aud("B_noncore_joint_patterns_complete_cases.csv"))

## Do the conditions occur more often in CKD-containing profiles?
ckd_cmp <- profB |>
  dplyr::mutate(group = dplyr::case_when(core_profile == "None" ~ "None",
                                         ckd_containing ~ "CKD-containing profiles",
                                         TRUE ~ "DM/HTN profiles without CKD")) |>
  dplyr::group_by(cohort, condition, condition_label, group) |>
  dplyr::summarise(n_profile = sum(n_profile), n_yes = sum(n_yes), n_known = sum(n_known), .groups = "drop") |>
  dplyr::mutate(prevalence_known_pct = pct(n_yes, n_known),
                prevalence_lower_pct = nc_wilson(n_yes, n_known)$lower,
                prevalence_upper_pct = nc_wilson(n_yes, n_known)$upper) |>
  dplyr::group_by(cohort, condition) |>
  dplyr::mutate(ratio_vs_none = prevalence_known_pct / prevalence_known_pct[group == "None"],
                ratio_ckd_vs_nonckd = prevalence_known_pct[group == "CKD-containing profiles"] /
                  prevalence_known_pct[group == "DM/HTN profiles without CKD"]) |>
  dplyr::ungroup()
readr::write_csv(ckd_cmp, aud("B_ckd_containing_vs_other_profiles.csv"))
print(as.data.frame(dplyr::filter(ckd_cmp, cohort == "death") |>
                      dplyr::select(condition, group, n_known, prevalence_known_pct, ratio_vs_none)), digits = 3)

## Recording completeness by age group, year, state and outcome status.
strat_one <- function(d, cid, by, by_label) {
  d |>
    dplyr::mutate(stratum = as.character(.data[[by]])) |>
    dplyr::group_by(stratum) |>
    dplyr::summarise(n = dplyr::n(), n_all_four_recorded = sum(nc_complete),
                     dplyr::across(dplyr::all_of(paste0(noncore_vars, "_raw")),
                                   ~ 100 * mean(.x %in% c("yes", "no")), .names = "pct_recorded_{.col}"),
                     .groups = "drop") |>
    dplyr::rename_with(~ sub("_raw$", "", .x)) |>
    dplyr::mutate(cohort = cid, stratifier = by_label,
                  pct_all_four_recorded = pct(n_all_four_recorded, n),
                  n_not_complete = n - n_all_four_recorded, .before = 1)
}
cohorts_s <- purrr::map(cohorts, function(d) {
  if (!"hosp_status" %in% names(d) && "hospitalised" %in% names(d))
    d$hosp_status <- dplyr::case_when(d$hospitalised == "yes" ~ "Hospitalised", d$hospitalised == "no" ~ "Not hospitalised",
                                      TRUE ~ "Hospitalisation not recorded")
  if ("died_from_chik" %in% names(d))
    d$death_status <- dplyr::case_when(d$died_from_chik %in% TRUE ~ "Chikungunya-attributed death",
                                       d$died_from_chik %in% FALSE ~ "Survived / other cause",
                                       TRUE ~ "Death outcome not recorded")
  d
})
cohorts_s$hosp$hosp_status <- ifelse(cohorts_s$hosp$y == 1, "Hospitalised", "Not hospitalised")
cohorts_s$death$death_status <- ifelse(cohorts_s$death$y == 1, "Chikungunya-attributed death", "Survived / other cause")
strata <- dplyr::bind_rows(
  purrr::imap_dfr(cohorts_s, ~ strat_one(.x, .y, "age_group", "Age group")),
  purrr::imap_dfr(cohorts_s, ~ strat_one(.x, .y, "year", "Calendar year")),
  purrr::imap_dfr(cohorts_s, ~ strat_one(.x, .y, "uf_residence", "State of residence")),
  purrr::imap_dfr(cohorts_s[c("context", "eligible", "hosp")], ~ strat_one(.x, .y, "hosp_status", "Hospitalisation status")),
  purrr::imap_dfr(cohorts_s[c("context", "eligible", "death")], ~ strat_one(.x, .y, "death_status", "Mortality status")))
readr::write_csv(strata, aud("B_recording_completeness_by_stratum.csv"))
rng <- strata |> dplyr::group_by(cohort, stratifier) |>
  dplyr::summarise(n_strata = dplyr::n(), min_pct_all_four = min(pct_all_four_recorded),
                   max_pct_all_four = max(pct_all_four_recorded), .groups = "drop")
readr::write_csv(rng, aud("B_recording_completeness_range_by_stratifier.csv"))
print(as.data.frame(rng), digits = 4)

## ============================================================
## C. Complete-case sample audit
## ============================================================
cc_profile <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- co[[o]]
  d |> dplyr::group_by(core_profile, .drop = FALSE) |>
    dplyr::summarise(n_original = dplyr::n(), events_original = sum(y),
                     n_complete_case = sum(nc_complete), events_complete_case = sum(y[nc_complete]),
                     .groups = "drop") |>
    dplyr::mutate(outcome = o, core_profile = as.character(core_profile),
                  n_excluded = n_original - n_complete_case, events_excluded = events_original - events_complete_case,
                  pct_retained = pct(n_complete_case, n_original),
                  pct_events_retained = pct(events_complete_case, events_original),
                  fewer_than_10_events_cc = events_complete_case < 10, .before = 1)
})
cc_total <- cc_profile |> dplyr::group_by(outcome) |>
  dplyr::summarise(dplyr::across(c(n_original, events_original, n_complete_case, events_complete_case,
                                   n_excluded, events_excluded), sum), .groups = "drop") |>
  dplyr::mutate(core_profile = "All profiles", pct_retained = pct(n_complete_case, n_original),
                pct_events_retained = pct(events_complete_case, events_original),
                crude_risk_retained_pct = pct(events_complete_case, n_complete_case),
                crude_risk_excluded_pct = pct(events_excluded, n_excluded))
cc_tab <- dplyr::bind_rows(cc_profile, cc_total)
readr::write_csv(cc_tab, aud("C_complete_case_retention_by_profile.csv"))
print(as.data.frame(cc_tab[, c("outcome", "core_profile", "n_original", "events_original", "n_complete_case",
                               "events_complete_case", "pct_retained", "fewer_than_10_events_cc")]))

## Composition of retained vs excluded patients (marginal distributions only).
vars_c <-c(age_group = "Age group", sex = "Sex", year = "Calendar year", uf_residence = "State of residence",
            core_profile = "Core profile")
comp <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- co[[o]] |> dplyr::mutate(set = factor(ifelse(nc_complete, "retained", "excluded"), levels = c("retained", "excluded")))
  purrr::imap_dfr(vars_c, function(lbl, v) {
    d |> dplyr::count(set, level = as.character(.data[[v]]), .drop = FALSE) |>
      tidyr::complete(set, level, fill = list(n = 0L)) |>
      dplyr::group_by(set) |> dplyr::mutate(pct = pct(n, sum(n))) |> dplyr::ungroup() |>
      tidyr::pivot_wider(names_from = set, values_from = c(n, pct)) |>
      dplyr::mutate(outcome = o, variable = lbl, diff_pct_points = pct_excluded - pct_retained, .before = 1)
  })
})
age_cmp <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- co[[o]]
  tibble::tibble(outcome = o, variable = "Exact age (years)", level = c("mean", "median"),
                 retained = c(mean(d$age_years[d$nc_complete]), stats::median(d$age_years[d$nc_complete])),
                 excluded = c(if (any(!d$nc_complete)) mean(d$age_years[!d$nc_complete]) else NA_real_,
                              if (any(!d$nc_complete)) stats::median(d$age_years[!d$nc_complete]) else NA_real_))
})
readr::write_csv(comp, aud("C_retained_vs_excluded_composition.csv"))
readr::write_csv(age_cmp, aud("C_retained_vs_excluded_age.csv"))

## Crude outcome risk by non-core status among complete cases (context for
## confounding potential: association with the outcome).
crude <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- dplyr::filter(co[[o]], nc_complete)
  purrr::map_dfr(noncore_vars, function(v) {
    d |> dplyr::group_by(status = as.character(.data[[v]])) |>
      dplyr::summarise(n = dplyr::n(), events = sum(y), .groups = "drop") |>
      dplyr::mutate(outcome = o, condition = v, condition_label = noncore_labels[[v]],
                    crude_risk_pct = pct(events, n), .before = 1) |>
      dplyr::mutate(crude_rr_yes_vs_no = crude_risk_pct[status == "yes"] / crude_risk_pct[status == "no"])
  })
})
readr::write_csv(crude, aud("C_crude_outcome_risk_by_noncore_status.csv"))
## Events by profile x non-core status (sparse-cell screen for the adjustment models).
cells <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- dplyr::filter(co[[o]], nc_complete)
  purrr::map_dfr(noncore_vars, function(v) {
    d |> dplyr::filter(.data[[v]] == "yes") |>
      dplyr::group_by(core_profile, .drop = FALSE) |>
      dplyr::summarise(n_with_condition = dplyr::n(), events_with_condition = sum(y), .groups = "drop") |>
      dplyr::mutate(outcome = o, condition = v, core_profile = as.character(core_profile), .before = 1)
  })
})
readr::write_csv(cells, aud("C_events_by_profile_among_patients_with_condition.csv"))
print(as.data.frame(crude), digits = 3)

## Short, data-derived assessment of complete-case informativeness.
ct <- function(o, col) cc_total[[col]][cc_total$outcome == o]
min_ret <- cc_profile |> dplyr::group_by(outcome) |> dplyr::slice_min(pct_retained, n = 1, with_ties = FALSE)
sparse_cc <- dplyr::filter(cc_profile, fewer_than_10_events_cc)
max_comp_diff <- comp |> dplyr::filter(!is.na(diff_pct_points)) |> dplyr::group_by(outcome) |>
  dplyr::summarise(max_abs_diff = max(abs(diff_pct_points)), .groups = "drop")
fmt <- function(x, d = 0) format(round(x, d), big.mark = ",", nsmall = d, trim = TRUE)
assess <- c(
  "# Complete-case sample: data-derived assessment (generated by script 66)",
  "",
  sprintf("- Core-3 eligible cohort: %s patients; %s (%s%%) had all four non-core conditions recorded as yes or no; %s had at least one 'unknown' and %s had at least one blank value.",
          fmt(all4$n_total[all4$cohort == "eligible"]), fmt(all4$n_all_four_recorded[all4$cohort == "eligible"]),
          formatC(all4$pct_all_four_recorded[all4$cohort == "eligible"], format = "f", digits = 4),
          fmt(all4$n_any_unknown[all4$cohort == "eligible"]), fmt(all4$n_any_missing[all4$cohort == "eligible"])),
  sprintf("- Hospitalisation: %s of %s patients retained (%s%%), with %s of %s hospitalisations (%s excluded patients, %s with an event).",
          fmt(ct("hosp", "n_complete_case")), fmt(ct("hosp", "n_original")),
          formatC(ct("hosp", "pct_retained"), format = "f", digits = 4),
          fmt(ct("hosp", "events_complete_case")), fmt(ct("hosp", "events_original")),
          fmt(ct("hosp", "n_excluded")), fmt(ct("hosp", "events_excluded"))),
  sprintf("- Mortality: %s of %s patients retained (%s%%), with %s of %s deaths (%s excluded patients, %s with an event).",
          fmt(ct("death", "n_complete_case")), fmt(ct("death", "n_original")),
          formatC(ct("death", "pct_retained"), format = "f", digits = 4),
          fmt(ct("death", "events_complete_case")), fmt(ct("death", "events_original")),
          fmt(ct("death", "n_excluded")), fmt(ct("death", "events_excluded"))),
  sprintf("- Lowest profile-specific retention: %s.",
          paste(sprintf("%s %s %s%%", min_ret$outcome, min_ret$core_profile, formatC(min_ret$pct_retained, format = "f", digits = 3)), collapse = "; ")),
  sprintf("- Profiles with fewer than 10 events in the complete-case sample (descriptive flag, not a validity threshold): %s.",
          if (nrow(sparse_cc)) paste(sprintf("%s %s (%d events)", sparse_cc$outcome, sparse_cc$core_profile, sparse_cc$events_complete_case), collapse = "; ") else "none"),
  sprintf("- Largest absolute difference between retained and excluded patients in any age-group, sex, year, state or profile share: %s percentage points (these differences are computed on very few excluded patients and are unstable).",
          paste(sprintf("%s %.1f", max_comp_diff$outcome, max_comp_diff$max_abs_diff), collapse = "; ")),
  sprintf("- Context: among confirmed 2017+ cases with valid age/sex, %s%% of those with DM, HTN and CKD all recorded also had all four non-core fields recorded, versus %s%% of those with at least one core field unrecorded; non-core recording is therefore effectively a property of the whole comorbidity block, and the core-3 eligibility rule already selects patients whose block was completed.",
          formatC(block$pct_all_four_noncore_recorded[grepl("all recorded", block$core3_recorded)], format = "f", digits = 3),
          formatC(block$pct_all_four_noncore_recorded[grepl("not recorded", block$core3_recorded)], format = "f", digits = 2)),
  "",
  "Assessment: complete-case restriction removes a negligible number of patients and outcome events and cannot materially select the analytic population. The complete-case comparison is therefore informative for the adjustment question, and the selection effect (primary vs Model A) is expected to be negligible by construction. Recording completeness does not, however, establish recording accuracy: a 'no' may include unrecognised or unreported conditions, which this analysis cannot address."
)
writeLines(assess, aud("C_complete_case_assessment.md"), useBytes = TRUE)
cat(assess, sep = "\n")

## ============================================================
## D. All-"yes" recording pattern (identified by this audit)
## ============================================================
## Records with all four non-core conditions recorded as "yes" (in DM+HTN+CKD
## this means all seven SINAN comorbidity fields are "yes"). Under
## independence of the four fields such records would be extremely rare;
## their age distribution and outcome risk are compared with the remainder of
## the same profile. Descriptive only.
patD <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- dplyr::filter(co[[o]], nc_complete) |>
    dplyr::mutate(n_nc = rowSums(dplyr::across(dplyr::all_of(noncore_vars), ~ .x == "yes")), pattern = n_nc == 4)
  p_marg <- sapply(noncore_vars, function(v) mean(d[[v]] == "yes"))
  d |> dplyr::group_by(core_profile, .drop = FALSE) |>
    dplyr::summarise(
      n_profile = dplyr::n(), events_profile = sum(y),
      n_all_four_yes = sum(pattern), events_all_four_yes = sum(y[pattern]),
      n_all_seven_yes = sum(pattern & core_profile == "DM+HTN+CKD"),
      median_age_all_four_yes = if (any(pattern)) stats::median(age_years[pattern]) else NA_real_,
      q1_age_all_four_yes = if (any(pattern)) stats::quantile(age_years[pattern], 0.25, names = FALSE) else NA_real_,
      q3_age_all_four_yes = if (any(pattern)) stats::quantile(age_years[pattern], 0.75, names = FALSE) else NA_real_,
      pct_under15_all_four_yes = if (any(pattern)) 100 * mean(age_years[pattern] < 15) else NA_real_,
      median_age_rest = stats::median(age_years[!pattern]),
      pct_under15_rest = 100 * mean(age_years[!pattern] < 15),
      crude_risk_all_four_yes_pct = if (any(pattern)) 100 * mean(y[pattern]) else NA_real_,
      crude_risk_rest_pct = 100 * mean(y[!pattern]), .groups = "drop") |>
    dplyr::mutate(outcome = o, core_profile = as.character(core_profile),
                  pct_profile_all_four_yes = pct(n_all_four_yes, n_profile),
                  expected_all_four_yes_if_independent_cohortwide = n_profile * prod(p_marg), .before = 1)
})
readr::write_csv(patD, aud("D_all_yes_recording_pattern_by_profile.csv"))
patD_time <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- dplyr::filter(co[[o]], nc_complete, core_profile == "DM+HTN+CKD") |>
    dplyr::mutate(pattern = rowSums(dplyr::across(dplyr::all_of(noncore_vars), ~ .x == "yes")) == 4)
  dplyr::bind_rows(
    d |> dplyr::count(stratum = as.character(year), pattern) |> dplyr::mutate(stratifier = "Calendar year"),
    d |> dplyr::count(stratum = as.character(uf_residence), pattern) |> dplyr::mutate(stratifier = "State of residence")) |>
    tidyr::pivot_wider(names_from = pattern, values_from = n, values_fill = 0, names_prefix = "all_seven_yes_") |>
    dplyr::mutate(outcome = o, core_profile = "DM+HTN+CKD", .before = 1) |>
    dplyr::mutate(pct_all_seven_yes = pct(all_seven_yes_TRUE, all_seven_yes_TRUE + all_seven_yes_FALSE))
})
readr::write_csv(patD_time, aud("D_all_seven_yes_DM_HTN_CKD_by_year_and_state.csv"))
print(as.data.frame(patD[, c("outcome", "core_profile", "n_profile", "n_all_four_yes", "events_all_four_yes",
                             "median_age_all_four_yes", "median_age_rest", "crude_risk_all_four_yes_pct",
                             "crude_risk_rest_pct")]), digits = 3)
dD <- dplyr::filter(patD, core_profile == "DM+HTN+CKD")
patD_txt <- c("", "## All-'yes' recording pattern (section D)", "",
  sprintf("- %s: %s of %s DM+HTN+CKD patients (%.1f%%) have all seven comorbidity fields recorded as 'yes' (median age %.0f vs %.0f years in the rest of the profile; %.1f%% vs %.1f%% aged <15); crude %s risk %.2f%% (%d events) vs %.2f%% in the rest of the profile.",
          c(hosp = "Hospitalisation", death = "Mortality")[dD$outcome], fmt(dD$n_all_four_yes), fmt(dD$n_profile),
          dD$pct_profile_all_four_yes, dD$median_age_all_four_yes, dD$median_age_rest,
          dD$pct_under15_all_four_yes, dD$pct_under15_rest,
          c(hosp = "hospitalisation", death = "death")[dD$outcome], dD$crude_risk_all_four_yes_pct,
          dD$events_all_four_yes, dD$crude_risk_rest_pct),
  sprintf("- Across all profiles, %s records (hospitalisation cohort) and %s records (mortality cohort) have all four non-core conditions recorded as 'yes'; under independence of the four fields fewer than 1 such record would be expected.",
          fmt(sum(patD$n_all_four_yes[patD$outcome == "hosp"])), fmt(sum(patD$n_all_four_yes[patD$outcome == "death"]))),
  "- Interpretation: the pattern is consistent with a form-completion artefact (all comorbidity boxes marked 'yes') rather than genuine seven-fold multimorbidity. It inflates the recorded prevalence of the non-core conditions in CKD-containing profiles, dilutes the observed DM+HTN+CKD event risk, and means that adjustment for the four fields partly adjusts for this recording pattern. Script 67 therefore adds an exploratory, separately labelled refit excluding these records.")
write(patD_txt, aud("C_complete_case_assessment.md"), append = TRUE)
cat(patD_txt, sep = "\n")

## Provenance.
sink(file.path(nc_dir, "validation", "sessionInfo_66.txt")); print(utils::sessionInfo()); sink()
log66("done")
