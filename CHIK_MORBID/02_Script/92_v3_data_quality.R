# ---------------------------------------------------------------------------
# 92_v3_data_quality.R
#
# v3 Phase 1.4: data-quality rationale for the two post hoc restrictions,
# documented independently of any model estimate. Population: the v2 core-3
# eligible cohort (1,074,796), i.e. the population to which the restrictions
# are applied. Denominators are stratum-specific; for the four non-core
# fields the denominator is records with the field recorded yes or no
# (unknown and missing are never counted as no).
#   DQ1 recorded prevalence of the seven conditions by detailed age band
#   DQ2 number of conditions recorded yes (0-7) by age
#   DQ3 all-seven-positive frequency by age, year, state, notifying
#       municipality (codes masked; concentration metrics)
#   DQ4 age-specific condition prevalence before/after all-seven exclusion
#   DQ5 share of the DM+HTN+CKD profile with the all-seven pattern
#   DQ6 exact one-day age code (NU_IDADE_N = 2001)
#   DQ7 outcome missingness and observed events by restriction category
#   DQ8 all-fourteen-positive records by restriction category
# Figures: SF_DQ1 infant recording, SF_DQ2 all-seven pattern.
# Writes: data_quality/ (aggregates only), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
dq_dir <- file.path(pm3_dir, "data_quality"); dqf_dir <- file.path(dq_dir, "figures")
for (d in c(dq_dir, dqf_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log92 <- function(...) v3_log("92", ...)
ck <- v3_checker("92")
o <- function(...) file.path(dq_dir, ...)

co <- v3_cohorts()
el <- co$eligible
el$band <- cut_dq_band(el$age_years)
el$infant_lab <- ifelse(el$infant, "<1 year", ">=1 year")
## Cleaned yes/no/unknown status of the seven fields (DM/HTN/CKD are yes/no by eligibility).
st <- data.frame(diabetes = ifelse(el$dm == 1, "yes", "no"), hypertension = ifelse(el$htn == 1, "yes", "no"),
                 renal_disease = ifelse(el$ckd == 1, "yes", "no"), stringsAsFactors = FALSE)
for (v in v3_noncore) st[[v]] <- as.character(el[[v]])
ck$add("0 setup", "Eligible cohort", v3_expected$eligible, nrow(el))
ck$add("0 setup", "No eligible record without a detailed age band", 0, sum(is.na(el$band)))
ck$add("0 setup", "Raw-code count of conditions recorded yes = cleaned count, every eligible record", TRUE,
       identical(as.integer(el$cond_n_yes), as.integer(rowSums(st == "yes", na.rm = TRUE))))
yes7_cl <- rowSums(st == "yes", na.rm = TRUE) == 7
ck$add("0 setup", "all7_yes = all seven cleaned statuses 'yes'", TRUE, identical(el$all7_yes, yes7_cl))

## ============================================================
## DQ1 Recorded prevalence by detailed age band
## ============================================================
dq1 <- purrr::map_dfr(names(st), function(v) {
  dplyr::tibble(band = el$band, s = st[[v]]) |>
    dplyr::group_by(band, .drop = FALSE) |>
    dplyr::summarise(n_band = dplyr::n(), n_recorded = sum(s %in% c("yes", "no")), n_yes = sum(s %in% "yes")) |>
    dplyr::ungroup() |>
    dplyr::mutate(condition = v, condition_label = v3_comorb_labels[[v]], .before = 1)
}) |>
  dplyr::mutate(band = as.character(band), infant_band = dq_band_is_infant(band),
                pct_recorded = v3_pct(n_recorded, n_band), pct_yes_of_recorded = v3_pct(n_yes, n_recorded),
                lo95 = v3_wilson(n_yes, n_recorded)$lo, hi95 = v3_wilson(n_yes, n_recorded)$hi)
readr::write_csv(dq1, o("DQ1_condition_prevalence_by_detailed_age_band.csv"))
ck$add("DQ1", "Bands partition the eligible cohort (each condition)", rep(nrow(el), 7),
       dq1 |> dplyr::group_by(condition) |> dplyr::summarise(n = sum(n_band)) |> dplyr::pull(n))
ck$add("DQ1", "Core-condition denominators = all records (recorded by eligibility)", TRUE,
       all(dq1$n_recorded[dq1$condition %in% c("diabetes", "hypertension", "renal_disease")] ==
             dq1$n_band[dq1$condition %in% c("diabetes", "hypertension", "renal_disease")]))
## Infant vs 1-4 years summary (ratios of recorded prevalence).
dq1b <- dplyr::bind_rows(
  purrr::map_dfr(names(st), function(v) dplyr::tibble(grp = el$age_group_v2, s = st[[v]]) |>
                   dplyr::group_by(grp, .drop = FALSE) |>
                   dplyr::summarise(n_recorded = sum(s %in% c("yes", "no")), n_yes = sum(s %in% "yes")) |>
                   dplyr::ungroup() |> dplyr::mutate(condition = v))) |>
  dplyr::mutate(age_group = as.character(grp), pct_yes_of_recorded = v3_pct(n_yes, n_recorded),
                lo95 = v3_wilson(n_yes, n_recorded)$lo, hi95 = v3_wilson(n_yes, n_recorded)$hi) |>
  dplyr::select(condition, age_group, n_recorded, n_yes, pct_yes_of_recorded, lo95, hi95)
ratio <- dq1b |> dplyr::filter(age_group %in% c("<1", "1-4", "5-14")) |>
  dplyr::select(condition, age_group, pct_yes_of_recorded) |>
  tidyr::pivot_wider(names_from = age_group, values_from = pct_yes_of_recorded) |>
  dplyr::mutate(ratio_infant_vs_1_4 = `<1` / `1-4`, ratio_infant_vs_5_14 = `<1` / `5-14`)
readr::write_csv(dq1b, o("DQ1b_condition_prevalence_by_v2_age_group.csv"))
readr::write_csv(ratio, o("DQ1c_infant_vs_child_prevalence_ratio.csv"))

## ============================================================
## DQ2 Number of conditions recorded yes (0-7)
## ============================================================
grp7 <- function(b) factor(dplyr::case_when(dq_band_is_infant(b) ~ "<1 year", b == "1-4 years" ~ "1-4 years",
                                            b %in% c("5-9 years", "10-14 years") ~ "5-14 years", b == "15-39 years" ~ "15-39 years",
                                            b == "40-59 years" ~ "40-59 years", b == "60-74 years" ~ "60-74 years",
                                            TRUE ~ "75+ years"),
                           levels = c("<1 year", "1-4 years", "5-14 years", "15-39 years", "40-59 years", "60-74 years", "75+ years"))
el$grp7 <- grp7(as.character(el$band))
dq2 <- el |> dplyr::filter(cond_all_recorded) |>
  dplyr::mutate(n_yes = factor(cond_n_yes, levels = 0:7)) |>
  dplyr::count(grp7, n_yes, .drop = FALSE) |>
  dplyr::group_by(grp7) |> dplyr::mutate(n_stratum = sum(n), pct_of_stratum = v3_pct(n, n_stratum)) |> dplyr::ungroup() |>
  dplyr::mutate(age_group = as.character(grp7), n_conditions_yes = as.integer(as.character(n_yes))) |>
  dplyr::select(age_group, n_conditions_yes, n, n_stratum, pct_of_stratum)
dq2_all <- el |> dplyr::filter(cond_all_recorded) |> dplyr::count(n_conditions_yes = cond_n_yes) |>
  dplyr::mutate(age_group = "All ages", n_stratum = sum(n), pct_of_stratum = v3_pct(n, n_stratum))
dq2 <- dplyr::bind_rows(dq2, dq2_all)
readr::write_csv(dq2, o("DQ2_number_of_conditions_recorded_yes_by_age.csv"))
ck$add("DQ2", "Strata partition records with all seven recorded", sum(el$cond_all_recorded),
       sum(dq2$n[dq2$age_group != "All ages"]))
ck$add("DQ2", "Percentages sum to 100 within each stratum", TRUE,
       all(abs(tapply(dq2$pct_of_stratum, dq2$age_group, sum) - 100) < 1e-9))
ck$add("DQ2", "Count at 7 = all-seven-positive records", sum(el$all7_yes), dq2$n[dq2$age_group == "All ages" & dq2$n_conditions_yes == 7])
## Spike metric: records with 7 vs 6 and 5 conditions yes.
spike <- dq2 |> dplyr::filter(n_conditions_yes %in% 5:7) |>
  dplyr::select(age_group, n_conditions_yes, n) |> tidyr::pivot_wider(names_from = n_conditions_yes, values_from = n, names_prefix = "n_yes_") |>
  dplyr::mutate(ratio_7_vs_6 = n_yes_7 / pmax(n_yes_6, 1))
readr::write_csv(spike, o("DQ2b_spike_at_seven.csv"))

## ============================================================
## DQ3 All-seven-positive frequency by age, year, state, municipality
## ============================================================
freq <- function(d, by, label) d |> dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_all7_recorded = sum(cond_all_recorded), n_all7 = sum(all7_yes)) |>
  dplyr::ungroup() |>
  dplyr::mutate(stratifier = label, pct_of_eligible = v3_pct(n_all7, n_eligible), pct_of_all7_recorded = v3_pct(n_all7, n_all7_recorded),
                lo95 = v3_wilson(n_all7, n_eligible)$lo, hi95 = v3_wilson(n_all7, n_eligible)$hi) |>
  dplyr::rename(stratum = !!by) |> dplyr::mutate(stratum = as.character(stratum))
dq3 <- dplyr::bind_rows(freq(el, "band", "Detailed age band"), freq(el, "grp7", "Age group"),
                        freq(el, "year", "Event year (onset, else notification)"), freq(el, "uf_residence", "State of residence"))
readr::write_csv(dq3, o("DQ3a_all7_frequency_by_age_year_state.csv"))
for (s in unique(dq3$stratifier)) ck$add("DQ3", paste("Strata sum to totals:", s), paste(nrow(el), sum(el$all7_yes)),
                                         paste(sum(dq3$n_eligible[dq3$stratifier == s]), sum(dq3$n_all7[dq3$stratifier == s])))
## Notifying municipality (codes masked; state kept).
mun <- el |> dplyr::mutate(muni = dplyr::coalesce(muni_notif6, "Unknown")) |>
  dplyr::group_by(muni) |> dplyr::summarise(state_code = substr(dplyr::first(muni), 1, 2), n_eligible = dplyr::n(),
                                            n_all7 = sum(all7_yes)) |> dplyr::ungroup()
mun_w <- mun |> dplyr::filter(n_all7 > 0) |> dplyr::arrange(dplyr::desc(n_all7), dplyr::desc(n_eligible))
tot7 <- sum(mun$n_all7)
conc <- tibble::tibble(
  n_municipalities_in_cohort = nrow(mun), n_municipalities_with_all7 = nrow(mun_w), n_all7_records = tot7,
  pct_all7_from_top1 = v3_pct(sum(head(mun_w$n_all7, 1)), tot7), pct_all7_from_top5 = v3_pct(sum(head(mun_w$n_all7, 5)), tot7),
  pct_all7_from_top10 = v3_pct(sum(head(mun_w$n_all7, 10)), tot7), pct_all7_from_top20 = v3_pct(sum(head(mun_w$n_all7, 20)), tot7),
  n_municipalities_with_ge10_all7 = sum(mun_w$n_all7 >= 10),
  pct_eligible_cases_in_top10_all7_municipalities = v3_pct(sum(head(mun_w$n_eligible, 10)), nrow(el)),
  median_within_municipality_pct_all7_ge10 = stats::median(v3_pct(mun_w$n_all7, mun_w$n_eligible)[mun_w$n_all7 >= 10]),
  max_within_municipality_pct_all7_ge10 = max(c(NA, v3_pct(mun_w$n_all7, mun_w$n_eligible)[mun_w$n_all7 >= 10]), na.rm = TRUE))
## Expected concentration if all-seven records were allocated to municipalities
## in proportion to their eligible cases (multinomial; 1,000 replicates).
set.seed(9201)
sim <- replicate(1000, sort(as.numeric(stats::rmultinom(1, tot7, mun$n_eligible / sum(mun$n_eligible))), decreasing = TRUE)[1:50])
obs_top <- cumsum(c(mun_w$n_all7, rep(0, 50))[1:50]) / tot7
sim_cum <- apply(sim, 2, cumsum) / tot7
null_curve <- tibble::tibble(top_k = 1:50, observed = 100 * obs_top, expected_median = 100 * apply(sim_cum, 1, stats::median),
                             expected_lo = 100 * apply(sim_cum, 1, stats::quantile, 0.025),
                             expected_hi = 100 * apply(sim_cum, 1, stats::quantile, 0.975))
conc$expected_pct_top10_if_proportional_median <- null_curve$expected_median[10]
conc$expected_pct_top10_if_proportional_lo95 <- null_curve$expected_lo[10]
conc$expected_pct_top10_if_proportional_hi95 <- null_curve$expected_hi[10]
readr::write_csv(null_curve, o("DQ3e_concentration_observed_vs_proportional_expectation.csv"))
readr::write_csv(conc, o("DQ3b_all7_concentration_by_notifying_municipality.csv"))
state_lookup <- c(`11` = "RO", `12` = "AC", `13` = "AM", `14` = "RR", `15` = "PA", `16` = "AP", `17` = "TO", `21` = "MA",
                  `22` = "PI", `23` = "CE", `24` = "RN", `25` = "PB", `26` = "PE", `27` = "AL", `28` = "SE", `29` = "BA",
                  `31` = "MG", `32` = "ES", `33` = "RJ", `35` = "SP", `41` = "PR", `42` = "SC", `43` = "RS", `50` = "MS",
                  `51` = "MT", `52` = "GO", `53` = "DF")
top_mun <- mun_w |> utils::head(20) |>
  dplyr::transmute(rank = dplyr::row_number(), notifying_state = unname(state_lookup[state_code]), n_eligible, n_all7,
                   pct_all7_within_municipality = v3_pct(n_all7, n_eligible))
readr::write_csv(top_mun, o("DQ3c_top20_notifying_municipalities_masked.csv"))
ck$add("DQ3", "Municipality table covers all all-seven records", sum(el$all7_yes), tot7)
## Cumulative concentration curves (all-seven records vs all eligible cases) for the figure.
lor <- dplyr::bind_rows(
  mun |> dplyr::arrange(dplyr::desc(n_all7)) |> dplyr::mutate(cum_share_munis = dplyr::row_number() / dplyr::n(),
                                                              cum_share = cumsum(n_all7) / sum(n_all7), series = "All-seven-positive records"),
  mun |> dplyr::arrange(dplyr::desc(n_eligible)) |> dplyr::mutate(cum_share_munis = dplyr::row_number() / dplyr::n(),
                                                                  cum_share = cumsum(n_eligible) / sum(n_eligible), series = "All eligible cases")) |>
  dplyr::select(series, cum_share_munis, cum_share)
readr::write_csv(lor, o("DQ3d_concentration_curves.csv"))

## ============================================================
## DQ4 Condition prevalence before and after all-seven exclusion
## ============================================================
dq4 <- purrr::map_dfr(c(before = "Before all-seven exclusion", after = "After all-seven exclusion"), function(lbl) {
  keep <- if (lbl == "Before all-seven exclusion") rep(TRUE, nrow(el)) else !el$all7_yes
  purrr::map_dfr(names(st), function(v) dplyr::tibble(grp = el$age_group_v2[keep], s = st[[v]][keep]) |>
                   dplyr::group_by(grp, .drop = FALSE) |>
                   dplyr::summarise(n_recorded = sum(s %in% c("yes", "no")), n_yes = sum(s %in% "yes")) |> dplyr::ungroup() |>
                   dplyr::mutate(condition = v)) |>
    dplyr::mutate(stage = lbl)
}) |>
  dplyr::mutate(age_group = as.character(grp), pct_yes_of_recorded = v3_pct(n_yes, n_recorded)) |>
  dplyr::select(stage, condition, age_group, n_recorded, n_yes, pct_yes_of_recorded)
dq4w <- dq4 |> tidyr::pivot_wider(names_from = stage, values_from = c(n_recorded, n_yes, pct_yes_of_recorded)) |>
  dplyr::mutate(abs_change_pp = `pct_yes_of_recorded_After all-seven exclusion` - `pct_yes_of_recorded_Before all-seven exclusion`,
                rel_change_pct = 100 * abs_change_pp / `pct_yes_of_recorded_Before all-seven exclusion`)
readr::write_csv(dq4w, o("DQ4_condition_prevalence_before_after_all7_exclusion.csv"))
## Profile distribution before/after.
dq4p <- dplyr::bind_rows(el |> dplyr::count(age_group = age_group_v2, core_profile) |> dplyr::mutate(stage = "Before"),
                         el[!el$all7_yes, ] |> dplyr::count(age_group = age_group_v2, core_profile) |> dplyr::mutate(stage = "After")) |>
  dplyr::group_by(stage, age_group) |> dplyr::mutate(pct_of_age_group = v3_pct(n, sum(n))) |> dplyr::ungroup()
readr::write_csv(dq4p, o("DQ4b_profile_distribution_before_after_all7_exclusion.csv"))

## ============================================================
## DQ5 DM+HTN+CKD profile affected by the all-seven pattern
## ============================================================
dq5 <- purrr::imap_dfr(list(`Core-3 eligible` = list(d = el, y = NULL), Hospitalisation = list(d = co$hosp, y = "y"),
                            `Mortality, 84-day` = list(d = co$death84, y = "y")), function(x, nm) {
  d <- x$d[x$d$core_profile == "DM+HTN+CKD", ]
  y <- if (is.null(x$y)) rep(NA_integer_, nrow(d)) else d$y
  dplyr::tibble(age_group = d$age_group_v2, all7 = d$all7_yes, y = y) |>
    dplyr::group_by(age_group, .drop = FALSE) |>
    dplyr::summarise(n_triple = dplyr::n(), n_triple_all7 = sum(all7), events_all7 = sum(y[all7]), events_not_all7 = sum(y[!all7])) |>
    dplyr::ungroup() |>
    dplyr::bind_rows(dplyr::tibble(age_group = "All ages", n_triple = nrow(d), n_triple_all7 = sum(d$all7_yes),
                                   events_all7 = sum(y[d$all7_yes]), events_not_all7 = sum(y[!d$all7_yes]))) |>
    dplyr::mutate(cohort = nm, .before = 1, age_group = as.character(age_group),
                  pct_triple_with_all7 = v3_pct(n_triple_all7, n_triple),
                  crude_risk_all7 = v3_pct(events_all7, n_triple_all7),
                  crude_risk_not_all7 = v3_pct(events_not_all7, n_triple - n_triple_all7))
})
readr::write_csv(dq5, o("DQ5_triple_profile_share_with_all7_pattern.csv"))
ck$add("DQ5", "Triple-profile all-seven counts = all all-seven records (eligible, hosp, death84)",
       paste(sum(el$all7_yes), sum(co$hosp$all7_yes), sum(co$death84$all7_yes)),
       paste(dq5$n_triple_all7[dq5$age_group == "All ages"], collapse = " "))

## ============================================================
## DQ6 Exact one-day age code
## ============================================================
dq6 <- el |> dplyr::filter(infant) |>
  dplyr::mutate(code_class = dplyr::case_when(one_day_code ~ "Days: exactly 1 day (code 2001)",
                                              age_code_unit %in% "Days" ~ "Days: other", TRUE ~ dplyr::coalesce(age_code_unit, "Other"))) |>
  dplyr::group_by(band, code_class) |>
  dplyr::summarise(n = dplyr::n(), n_htn = sum(htn), n_dm = sum(dm), n_ckd = sum(ckd), n_all7 = sum(all7_yes),
                   n_any_core = sum(core_profile != "None")) |> dplyr::ungroup() |>
  dplyr::mutate(band = as.character(band), pct_of_infants = v3_pct(n, sum(n)), pct_htn = v3_pct(n_htn, n), pct_dm = v3_pct(n_dm, n),
                pct_ckd = v3_pct(n_ckd, n), pct_any_core = v3_pct(n_any_core, n))
readr::write_csv(dq6, o("DQ6a_infant_records_by_age_band_and_code.csv"))
one <- tibble::tibble(
  universe = c("Cleaned file", "Core-3 eligible", "Core-3 eligible, <1 year", "v3 primary population"),
  n = c(v3_expected$cleaned_rows, nrow(el), sum(el$infant), sum(v3_keep(el, "D"))),
  n_one_day_code = c(sum(readRDS(v3_flags_path)$one_day_code), sum(el$one_day_code), sum(el$one_day_code & el$infant),
                     sum(el$one_day_code & v3_keep(el, "D")))) |>
  dplyr::mutate(pct = v3_pct(n_one_day_code, n))
readr::write_csv(one, o("DQ6b_one_day_code_frequency.csv"))
one_yr <- el |> dplyr::filter(infant) |> dplyr::group_by(year) |>
  dplyr::summarise(n_infants = dplyr::n(), n_one_day_code = sum(one_day_code)) |>
  dplyr::mutate(pct = v3_pct(n_one_day_code, n_infants))
readr::write_csv(one_yr, o("DQ6c_one_day_code_by_year_infants.csv"))
ck$add("DQ6", "One-day codes are all infants (age 1/365.25 years)", TRUE,
       all(el$infant[el$one_day_code]) && all(abs(el$age_years[el$one_day_code] - 1 / 365.25) < 1e-12))
ck$add("DQ6", "Infant code table partitions infants", sum(el$infant), sum(dq6$n))
ck$add("DQ6", "Infant shares sum to 100", TRUE, abs(sum(dq6$pct_of_infants) - 100) < 1e-9)

## ============================================================
## DQ7 Outcome missingness and events by restriction category
## ============================================================
dq7 <- el |> dplyr::group_by(restriction, .drop = FALSE) |>
  dplyr::summarise(n_eligible = dplyr::n(),
                   hosp_known = sum(hospitalised %in% c("no", "yes")), hosp_events = sum(hospitalised %in% "yes"),
                   mort_known_84d = sum(!is.na(died_from_chik_84d)), deaths_84d = sum(died_from_chik_84d %in% TRUE),
                   mort_unknown_evolucao = sum(is.na(died_from_chik)),
                   evolucao_4 = sum(evolution %in% "death_under_investigation"), evolucao_9 = sum(evolution %in% "unknown")) |>
  dplyr::ungroup() |>
  dplyr::mutate(restriction = as.character(restriction), pct_hosp_missing = v3_pct(n_eligible - hosp_known, n_eligible),
                pct_mort_missing = v3_pct(n_eligible - mort_known_84d, n_eligible),
                crude_hosp_risk_pct = v3_pct(hosp_events, hosp_known), crude_death84_risk_pct = v3_pct(deaths_84d, mort_known_84d),
                hosp_lo95 = v3_wilson(hosp_events, hosp_known)$lo, hosp_hi95 = v3_wilson(hosp_events, hosp_known)$hi,
                death_lo95 = v3_wilson(deaths_84d, mort_known_84d)$lo, death_hi95 = v3_wilson(deaths_84d, mort_known_84d)$hi)
## Same for the DM+HTN+CKD profile only (all-seven vs not).
dq7t <- el |> dplyr::filter(core_profile == "DM+HTN+CKD", !infant) |> dplyr::group_by(all7_yes) |>
  dplyr::summarise(n_eligible = dplyr::n(), hosp_known = sum(hospitalised %in% c("no", "yes")), hosp_events = sum(hospitalised %in% "yes"),
                   mort_known_84d = sum(!is.na(died_from_chik_84d)), deaths_84d = sum(died_from_chik_84d %in% TRUE),
                   median_age = stats::median(age_years)) |>
  dplyr::mutate(group = ifelse(all7_yes, "DM+HTN+CKD >=1 year, all-seven-positive", "DM+HTN+CKD >=1 year, not all-seven"),
                pct_hosp_missing = v3_pct(n_eligible - hosp_known, n_eligible), pct_mort_missing = v3_pct(n_eligible - mort_known_84d, n_eligible),
                crude_hosp_risk_pct = v3_pct(hosp_events, hosp_known), crude_death84_risk_pct = v3_pct(deaths_84d, mort_known_84d))
readr::write_csv(dq7, o("DQ7a_outcome_missingness_events_by_restriction.csv"))
readr::write_csv(dq7t, o("DQ7b_triple_profile_outcomes_by_all7.csv"))
ck$add("DQ7", "Categories partition the eligible cohort; hosp and 84-day totals reconcile",
       paste(nrow(el), nrow(co$hosp), sum(co$hosp$y), nrow(co$death84), sum(co$death84$y)),
       paste(sum(dq7$n_eligible), sum(dq7$hosp_known), sum(dq7$hosp_events), sum(dq7$mort_known_84d), sum(dq7$deaths_84d)))

## ============================================================
## DQ8 All-fourteen-positive records by restriction category
## ============================================================
dq8 <- purrr::imap_dfr(list(`Core-3 eligible` = el, Hospitalisation = co$hosp, `Mortality, 84-day` = co$death84), function(d, nm) {
  y <- if ("y" %in% names(d)) d$y else rep(NA_integer_, nrow(d))
  dplyr::tibble(restriction = d$restriction, a14 = d$all14_yes, y = y) |>
    dplyr::group_by(restriction, .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), n_all14 = sum(a14), events_all14 = sum(y[a14])) |> dplyr::ungroup() |>
    dplyr::mutate(cohort = nm, .before = 1, restriction = as.character(restriction), pct_all14 = v3_pct(n_all14, n))
})
readr::write_csv(dq8, o("DQ8_all14_by_restriction_category.csv"))

## ============================================================
## Figures
## ============================================================
txt <- 9.5
th <- theme_classic(base_size = txt, base_family = "Arial") +
  theme(axis.text = element_text(colour = "#333333", size = txt - 1), plot.title = element_text(face = "bold", size = txt + 1),
        plot.title.position = "plot", plot.subtitle = element_text(size = txt - 1, colour = "#4D4D4D"),
        legend.title = element_blank(), legend.text = element_text(size = txt - 1), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), panel.grid.major.y = element_line(colour = "#ECECEC", linewidth = 0.25))
band_lab <- c("0-6 d", "7-27 d", "28-89 d", "3-5 mo", "6-11 mo", "1-4 y", "5-9 y", "10-14 y", "15-39 y", "40-59 y", "60-74 y", "≥75 y")
cond_cols <- c(Diabetes = "#1B6CA8", Hypertension = "#C8553D", `Chronic kidney disease` = "#2A9D8F", Hepatopathy = "#8D6A9F",
               `Haematological disease` = "#E9A23B", `Peptic ulcer disease` = "#6C757D", `Autoimmune disease` = "#B5838D")
p1a <- dq1 |> dplyr::mutate(band = factor(band, levels = dq_band_levels, labels = band_lab),
                            condition_label = factor(condition_label, levels = names(cond_cols)),
                            pct = pmax(pct_yes_of_recorded, 0.01)) |>
  ggplot(aes(band, pct, colour = condition_label, group = condition_label)) +
  annotate("rect", xmin = 0.5, xmax = 5.5, ymin = 0, ymax = Inf, fill = "#F3EEF6", alpha = 0.8) +
  geom_line(linewidth = 0.55) + geom_point(size = 1.6) +
  scale_y_log10(limits = c(0.1, 50), breaks = c(0.1, 1, 10, 50), labels = c("0.1", "1", "10", "50")) +
  scale_colour_manual(values = cond_cols) +
  labs(x = NULL, y = "Recorded yes (% of recorded yes/no)", title = "A  Recorded underlying conditions by detailed age",
       subtitle = "Core-3 eligible cohort; shaded: infant age bands") +
  th + theme(legend.position = "right", axis.text.x = element_text(angle = 35, hjust = 1))
p1b <- dq2 |> dplyr::filter(age_group != "All ages") |>
  dplyr::mutate(age_group = factor(sub(" years", "", age_group), levels = c("<1 year", "1-4", "5-14", "15-39", "40-59", "60-74", "75+"),
                                   labels = c("<1", "1–4", "5–14", "15–39", "40–59", "60–74", "≥75")),
                zero = n == 0, pct = ifelse(zero, 3e-4, pct_of_stratum)) |>
  ggplot(aes(n_conditions_yes, pct, colour = age_group, group = age_group)) +
  geom_line(linewidth = 0.5) + geom_point(aes(shape = zero), size = 1.5, show.legend = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1)) +
  scale_y_log10(breaks = c(3e-4, 0.001, 0.01, 0.1, 1, 10, 100), labels = c("0", "0.001", "0.01", "0.1", "1", "10", "100")) +
  scale_x_continuous(breaks = 0:7) +
  scale_colour_manual(values = c("#7B2D8E", "#B565A7", "#E0A3C8", "#9DB4C0", "#5C7F94", "#2F4B5C", "#111D25")) +
  labs(x = "Number of the seven conditions recorded yes", y = "% of records (all seven recorded)",
       colour = "Age (years)", title = "B  Number of conditions recorded yes",
       subtitle = "Rise at seven after a declining distribution; open markers: no records") +
  th + theme(legend.position = "right", legend.title = element_text(size = txt - 1))
p1c <- dq6 |> dplyr::group_by(band) |>
  dplyr::summarise(one = sum(n[code_class == "Days: exactly 1 day (code 2001)"]), n = sum(n)) |>
  dplyr::mutate(band = factor(band, levels = dq_band_levels[1:5], labels = band_lab[1:5])) |>
  ggplot(aes(band)) + geom_col(aes(y = n, fill = "All infant records"), width = 0.7) +
  geom_col(aes(y = one, fill = "Coded exactly 1 day (2001)"), width = 0.7) +
  scale_fill_manual(values = c(`All infant records` = "#D9D2E0", `Coded exactly 1 day (2001)` = "#7B2D8E")) +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Eligible infant records", title = "C  Infant age codes",
       subtitle = paste0(v3_n(sum(el$one_day_code)), " of ", v3_n(sum(el$infant)), " infant records (",
                         formatC(v3_pct(sum(el$one_day_code), sum(el$infant)), format = "f", digits = 1), "%) coded exactly 1 day")) +
  th + theme(legend.position = "bottom")
f1 <- (p1a / (p1b | p1c)) + plot_layout(heights = c(1, 1))
v3_save_figure(f1, dqf_dir, "SF_DQ1_Infant_Comorbidity_Recording", 240, 200)

p2a <- dq3 |> dplyr::filter(stratifier == "Event year (onset, else notification)") |>
  ggplot(aes(stratum, pct_of_eligible)) + geom_pointrange(aes(ymin = lo95, ymax = hi95), colour = "#7B2D8E", size = 0.35) +
  labs(x = "Event year", y = "All-seven-positive (% of eligible)", title = "A  By year") + th
p2b <- dq3 |> dplyr::filter(stratifier == "State of residence", n_eligible >= 1000) |>
  dplyr::mutate(stratum = dplyr::coalesce(unname(state_lookup[stratum]), stratum),
                stratum = stats::reorder(stratum, pct_of_eligible)) |>
  ggplot(aes(pct_of_eligible, stratum)) + geom_pointrange(aes(xmin = lo95, xmax = hi95), colour = "#7B2D8E", size = 0.25) +
  labs(y = NULL, x = "All-seven-positive (% of eligible)", title = "B  By state of residence",
       subtitle = "States with ≥1,000 eligible cases") + th + theme(axis.text.y = element_text(size = txt - 2))
p2c <- dq5 |> dplyr::filter(age_group != "All ages", cohort == "Core-3 eligible", n_triple > 0) |>
  dplyr::mutate(age_group = factor(age_group, levels = v2_age_levels, labels = c("<1", "1–4", "5–14", "15–39", "40–59", "60–74", "≥75"))) |>
  ggplot(aes(age_group, pct_triple_with_all7)) + geom_col(fill = "#7B2D8E", width = 0.7) +
  geom_text(aes(label = paste0(n_triple_all7, "/", n_triple)), vjust = -0.4, size = 2.9, family = "Arial") +
  scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0, 0))) +
  labs(x = "Age group (years)", y = "% of DM+HTN+CKD records", title = "C  DM+HTN+CKD records with the all-seven pattern",
       subtitle = "Labels: all-seven-positive / all DM+HTN+CKD (core-3 eligible)") + th
p2d <- null_curve |> ggplot(aes(top_k)) +
  geom_ribbon(aes(ymin = expected_lo, ymax = expected_hi, fill = "Expected if proportional to eligible cases (95% range)"), alpha = 0.6) +
  geom_line(aes(y = expected_median), colour = "#5C7F94", linewidth = 0.5) +
  geom_line(aes(y = observed, colour = "Observed all-seven-positive records"), linewidth = 0.7) +
  scale_fill_manual(values = "#C9D6DE") + scale_colour_manual(values = "#7B2D8E") +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Top k notifying municipalities (ranked by all-seven records)", y = "Cumulative share of all-seven records (%)",
       title = "D  Concentration by notifying municipality",
       subtitle = paste0(conc$n_municipalities_with_all7, " municipalities; top 10 hold ",
                         formatC(conc$pct_all7_from_top10, format = "f", digits = 1), "% (expected ",
                         formatC(conc$expected_pct_top10_if_proportional_median, format = "f", digits = 1), "%)")) +
  th + theme(legend.position = c(0.6, 0.1), legend.spacing.y = unit(0, "mm"), legend.background = element_blank())
f2 <- (p2a | p2b) / (p2c | p2d)
v3_save_figure(f2, dqf_dir, "SF_DQ2_All_Seven_Positive_Pattern", 240, 200)
readr::write_csv(dplyr::bind_rows(dq1 |> dplyr::mutate(panel = "SF_DQ1 A"), dq2 |> dplyr::mutate(panel = "SF_DQ1 B")),
                 file.path(dqf_dir, "SF_DQ1_plotted_values.csv"))
readr::write_csv(dplyr::bind_rows(dq3 |> dplyr::mutate(panel = "SF_DQ2 A-B"), dq5 |> dplyr::mutate(panel = "SF_DQ2 C")),
                 file.path(dqf_dir, "SF_DQ2_plotted_values.csv"))

print(as.data.frame(ratio)); print(as.data.frame(spike)); print(as.data.frame(conc)); print(as.data.frame(dq5))
print(as.data.frame(dq7)); print(as.data.frame(dq7t)); print(as.data.frame(one))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_92.txt"))
ck$write()
log92("done")
