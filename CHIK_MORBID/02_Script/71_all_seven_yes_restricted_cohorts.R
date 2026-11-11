# ---------------------------------------------------------------------------
# 71_all_seven_yes_restricted_cohorts.R
#
# Data-quality sensitivity analysis (post hoc), step 1: restricted cohorts.
#
# Exclusion rule (applied identically to both outcome cohorts): exclude ONLY
# records whose seven SINAN underlying-condition fields (diabetes,
# hypertension, renal_disease, hepatopathy, hematologic, peptic_ulcer,
# autoimmune) are all exactly "yes". NA, "no" and "unknown" never count as
# yes. Records with all four non-core conditions "yes" but not all seven, and
# records with five or six "yes" fields, are retained. No comorbidity value is
# altered and no other criterion (age, outcome, severity) is used.
#
# 1. Rebuild the primary cohorts from the cleaned file; confirm row-by-row
#    identity with the primary model frames; attach the flag (computed on the
#    full cleaned file) and reconcile all mandatory counts. Stops on failure.
# 2. Export aggregated retention, profile, age x profile, year, state,
#    excluded-vs-retained, crude-risk and all-four-vs-all-seven tables.
#
# Writes only aggregates: 03_Output/all_seven_yes_restricted_sensitivity/{audit,validation}/
# Runtime: ~1-2 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(readr)
})
options(warn = 1)
source("02_Script/all_seven_yes_functions.R")
for (d in c("audit", "validation", "models")) dir.create(file.path(dq_dir, d), recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Patient-level model objects and draws: never commit.", "*.rds"), file.path(dq_dir, "models", ".gitignore"))
log71 <- function(...) nc_log("71", ...)
aud <- function(...) file.path(dq_dir, "audit", ...)
pct <- function(x, n) 100 * x / ifelse(n > 0, n, NA_real_)

## 0. Checksums of everything this analysis must not change (re-checked by 74).
readr::write_csv(dq_md5(dq_protected_files()), file.path(dq_dir, "validation", "protected_files_md5_before.csv"))

## 1. Cohorts, flag and reconciliation.
log71("building cohorts and attaching the all-seven-yes flag")
primary_fits <- list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
                     death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
co <- dq_build(primary_fits)
rm(primary_fits); invisible(gc())
readr::write_csv(co$recon, file.path(dq_dir, "validation", "cohort_reconciliation_71.csv"))
readr::write_csv(co$universe, aud("all_seven_yes_universe_counts.csv"))
print(as.data.frame(co$recon[, c("check", "outcome", "expected", "observed", "pass")]), right = FALSE)
if (!all(co$recon$pass)) stop("Reconciliation or expected exclusion counts NOT reproduced - see validation/cohort_reconciliation_71.csv")
log71("reconciliation: %d / %d checks passed", sum(co$recon$pass), nrow(co$recon))

oc <- c("hosp", "death")
## 2a. Retention summary.
ret <- dplyr::bind_rows(
  tibble::tibble(cohort = "Core-3 eligible", n_original = nrow(co$eligible), events_original = NA_integer_,
                 n_excluded = sum(co$eligible$all_seven_yes), events_excluded = NA_integer_,
                 n_restricted = sum(!co$eligible$all_seven_yes), events_restricted = NA_integer_),
  purrr::map_dfr(oc, function(o) { d <- co[[o]]; tibble::tibble(
    cohort = c(hosp = "Hospitalisation", death = "Mortality")[[o]], n_original = nrow(d), events_original = sum(d$y),
    n_excluded = sum(d$all_seven_yes), events_excluded = sum(d$y[d$all_seven_yes]),
    n_restricted = sum(!d$all_seven_yes), events_restricted = sum(d$y[!d$all_seven_yes])) })) |>
  dplyr::mutate(pct_excluded = pct(n_excluded, n_original), pct_events_excluded = pct(events_excluded, events_original),
                crude_risk_original_pct = pct(events_original, n_original), crude_risk_restricted_pct = pct(events_restricted, n_restricted),
                crude_risk_excluded_pct = pct(events_excluded, n_excluded))
readr::write_csv(ret, aud("retention_summary.csv")); print(as.data.frame(ret))

## 2b. By profile.
by_prof <- purrr::map_dfr(oc, function(o) {
  co[[o]] |> dplyr::group_by(core_profile, .drop = FALSE) |>
    dplyr::summarise(n_original = dplyr::n(), events_original = sum(y), n_excluded = sum(all_seven_yes),
                     events_excluded = sum(y[all_seven_yes]), n_restricted = sum(!all_seven_yes),
                     events_restricted = sum(y[!all_seven_yes]), .groups = "drop") |>
    dplyr::mutate(outcome = o, core_profile = as.character(core_profile), pct_excluded = pct(n_excluded, n_original),
                  crude_risk_original_pct = pct(events_original, n_original), crude_risk_restricted_pct = pct(events_restricted, n_restricted),
                  crude_risk_excluded_pct = pct(events_excluded, n_excluded),
                  fewer_than_10_events_restricted = events_restricted < 10, .before = 1)
})
readr::write_csv(by_prof, aud("retention_by_profile.csv"))

## 2c. By age group x profile, with the primary support rule.
sup_cat <- function(e, ne) dplyr::case_when(e >= 10 & ne >= 10 ~ "Adequate (>=10 events and >=10 non-events)",
                                            e >= 1 ~ "Sparse (1-9 events)", TRUE ~ "No observed events")
by_age <- purrr::map_dfr(oc, function(o) {
  co[[o]] |> dplyr::group_by(age_group, core_profile, .drop = FALSE) |>
    dplyr::summarise(n_original = dplyr::n(), events_original = sum(y), n_excluded = sum(all_seven_yes),
                     events_excluded = sum(y[all_seven_yes]), n_restricted = sum(!all_seven_yes),
                     events_restricted = sum(y[!all_seven_yes]), .groups = "drop") |>
    dplyr::mutate(outcome = o, age_group = as.character(age_group), core_profile = as.character(core_profile),
                  nonevents_original = n_original - events_original, nonevents_restricted = n_restricted - events_restricted,
                  support_original = sup_cat(events_original, nonevents_original),
                  support_restricted = sup_cat(events_restricted, nonevents_restricted),
                  support_changed = support_original != support_restricted,
                  crude_risk_original_pct = pct(events_original, n_original), crude_risk_restricted_pct = pct(events_restricted, n_restricted),
                  pct_excluded = pct(n_excluded, n_original), .before = 1)
})
readr::write_csv(by_age, aud("retention_by_age_group_and_profile.csv"))

## 2d. Crude risk by 10-year age band x profile (support for the age-curve diagnostics).
band <- function(a) cut(a, c(seq(0, 90, 10), 101), right = FALSE, labels = c(paste0(seq(0, 80, 10), "-", seq(9, 89, 10)), "90-100"))
crude_band <- purrr::map_dfr(oc, function(o) {
  d <- co[[o]] |> dplyr::mutate(age_band = band(age_years))
  dplyr::bind_rows(
    d |> dplyr::group_by(age_band, core_profile, .drop = FALSE) |>
      dplyr::summarise(n = dplyr::n(), events = sum(y), mean_age = mean(age_years), .groups = "drop") |> dplyr::mutate(cohort = "original"),
    d |> dplyr::filter(!all_seven_yes) |> dplyr::group_by(age_band, core_profile, .drop = FALSE) |>
      dplyr::summarise(n = dplyr::n(), events = sum(y), mean_age = mean(age_years), .groups = "drop") |> dplyr::mutate(cohort = "restricted")) |>
    dplyr::mutate(outcome = o, age_band = as.character(age_band), core_profile = as.character(core_profile),
                  crude_risk_pct = pct(events, n), support = sup_cat(events, n - events), .before = 1)
})
readr::write_csv(crude_band, aud("crude_risk_by_10y_age_band_and_profile.csv"))

## 2e. Year and state of excluded records (marginal).
yr_st <- purrr::map_dfr(oc, function(o) {
  d <- co[[o]]
  dplyr::bind_rows(
    d |> dplyr::group_by(stratum = as.character(year)) |> dplyr::summarise(n_original = dplyr::n(), n_excluded = sum(all_seven_yes),
                                                                           events_excluded = sum(y[all_seven_yes]), .groups = "drop") |>
      dplyr::mutate(stratifier = "Calendar year"),
    d |> dplyr::group_by(stratum = as.character(uf_residence)) |> dplyr::summarise(n_original = dplyr::n(), n_excluded = sum(all_seven_yes),
                                                                                   events_excluded = sum(y[all_seven_yes]), .groups = "drop") |>
      dplyr::mutate(stratifier = "State of residence (IBGE code)")) |>
    dplyr::mutate(outcome = o, pct_excluded = pct(n_excluded, n_original), .before = 1)
})
readr::write_csv(yr_st, aud("excluded_by_year_and_state.csv"))

## 2f. Excluded vs retained characteristics (overall and within DM+HTN+CKD).
chars <- purrr::map_dfr(oc, function(o) {
  d <- co[[o]] |> dplyr::mutate(grp = dplyr::case_when(all_seven_yes ~ "Excluded (all seven 'yes')",
                                                       core_profile == "DM+HTN+CKD" ~ "Retained DM+HTN+CKD",
                                                       TRUE ~ "Retained, other profiles"))
  d |> dplyr::group_by(grp) |>
    dplyr::summarise(n = dplyr::n(), events = sum(y), crude_risk_pct = pct(sum(y), dplyr::n()),
                     mean_age = mean(age_years), median_age = stats::median(age_years),
                     q1_age = stats::quantile(age_years, 0.25, names = FALSE), q3_age = stats::quantile(age_years, 0.75, names = FALSE),
                     pct_female = 100 * mean(sex == "female"), pct_age_lt15 = 100 * mean(age_years < 15),
                     pct_age_15_39 = 100 * mean(age_years >= 15 & age_years < 40), pct_age_40_59 = 100 * mean(age_years >= 40 & age_years < 60),
                     pct_age_60_74 = 100 * mean(age_years >= 60 & age_years < 75), pct_age_75plus = 100 * mean(age_years >= 75),
                     .groups = "drop") |>
    dplyr::mutate(outcome = o, .before = 1)
})
readr::write_csv(chars, aud("excluded_vs_retained_characteristics.csv")); print(as.data.frame(chars), digits = 3)

## 2g. All-seven-yes vs the earlier all-four-non-core-yes restriction.
four_seven <- purrr::map_dfr(oc, function(o) {
  d <- co[[o]]
  d$all_four_noncore_yes <- Reduce(`&`, lapply(noncore_vars, function(v) d[[paste0(v, "_raw")]] %in% "yes"))
  d |> dplyr::group_by(core_profile, .drop = FALSE) |>
    dplyr::summarise(n_all_four_noncore_yes = sum(all_four_noncore_yes), n_all_seven_yes = sum(all_seven_yes),
                     n_four_not_seven = sum(all_four_noncore_yes & !all_seven_yes),
                     n_four_not_seven_retained = sum(all_four_noncore_yes & !all_seven_yes),   # by construction of the rule
                     events_all_four = sum(y[all_four_noncore_yes]), events_all_seven = sum(y[all_seven_yes]),
                     events_four_not_seven = sum(y[all_four_noncore_yes & !all_seven_yes]), .groups = "drop") |>
    dplyr::mutate(outcome = o, core_profile = as.character(core_profile), .before = 1)
})
## Explicit check that those records are present in the restricted cohort.
for (o in oc) {
  d <- co[[o]]; a4 <- Reduce(`&`, lapply(noncore_vars, function(v) d[[paste0(v, "_raw")]] %in% "yes"))
  keep_r <- !d$all_seven_yes
  stopifnot(all(keep_r[a4 & !d$all_seven_yes]))
  four_seven$n_four_not_seven_retained[four_seven$outcome == o] <-
    as.integer(tapply(keep_r & a4 & !d$all_seven_yes, d$core_profile, sum))[match(four_seven$core_profile[four_seven$outcome == o], core_profile_levels)]
}
readr::write_csv(four_seven, aud("all_seven_vs_all_four_noncore_comparison.csv")); print(as.data.frame(four_seven))

## Number of 'yes' among the seven fields in the eligible cohort (5 or 6 'yes' are retained).
nyes <- co$eligible |>
  dplyr::mutate(n_yes = dm + htn + ckd + rowSums(sapply(noncore_vars, function(v) co$eligible[[paste0(v, "_raw")]] %in% "yes"))) |>
  dplyr::count(n_yes, all_seven_yes, name = "n")
readr::write_csv(nyes, aud("number_of_yes_fields_eligible_cohort.csv"))
stopifnot(all(nyes$all_seven_yes == (nyes$n_yes == 7)))

## Short data-derived summary.
f <- function(x) format(x, big.mark = ",", trim = TRUE)
r <- function(o, col) ret[[col]][ret$cohort == o]
summ <- c("# Restricted cohorts: data-derived summary (script 71)", "",
  sprintf("- Exclusion rule: all seven SINAN underlying-condition fields exactly 'yes' (NA-safe). Cleaned file: %s records flagged; confirmed: %s; core-3 eligible: %s.",
          f(co$universe$n_all_seven_yes[1]), f(co$universe$n_all_seven_yes[2]), f(co$universe$n_all_seven_yes[3])),
  sprintf("- Hospitalisation: %s -> %s patients (%s excluded, %.3f%%); %s -> %s hospitalisations (%s excluded).",
          f(r("Hospitalisation", "n_original")), f(r("Hospitalisation", "n_restricted")), f(r("Hospitalisation", "n_excluded")),
          r("Hospitalisation", "pct_excluded"), f(r("Hospitalisation", "events_original")), f(r("Hospitalisation", "events_restricted")),
          f(r("Hospitalisation", "events_excluded"))),
  sprintf("- Mortality: %s -> %s patients (%s excluded, %.3f%%); %s -> %s deaths (%s excluded).",
          f(r("Mortality", "n_original")), f(r("Mortality", "n_restricted")), f(r("Mortality", "n_excluded")),
          r("Mortality", "pct_excluded"), f(r("Mortality", "events_original")), f(r("Mortality", "events_restricted")),
          f(r("Mortality", "events_excluded"))),
  "- All excluded records belong to the DM+HTN+CKD profile; every other profile is unchanged.",
  sprintf("- Records with all four non-core conditions 'yes' but not all seven are retained: %s (hospitalisation) and %s (mortality).",
          f(sum(four_seven$n_four_not_seven[four_seven$outcome == "hosp"])), f(sum(four_seven$n_four_not_seven[four_seven$outcome == "death"]))))
writeLines(summ, aud("RESTRICTED_COHORTS_SUMMARY.md")); cat(summ, sep = "\n")
sink(file.path(dq_dir, "validation", "sessionInfo_71.txt")); print(utils::sessionInfo()); sink()
log71("done")
