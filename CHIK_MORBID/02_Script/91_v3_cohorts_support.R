# ---------------------------------------------------------------------------
# 91_v3_cohorts_support.R
#
# v3 Phase 1.1, 1.3 and 1.5:
#   1.1 Reproduce the validated v2 cohorts (eligible, hospitalisation,
#       84-day mortality, unrestricted mortality) and the v2 outcome
#       classification (late deaths, invalid timing).
#   1.3 Attach the script-90 flags; mutually exclusive restriction categories
#       (infant only / all-seven-positive only / both / neither) for every
#       cohort; reconciliation targets; final v3 cohorts; changes by profile.
#   1.5 Empirical support in the six reporting age groups (Scenario D = v3
#       primary; C = >= 1 year with all-seven retained; A = v2, seven groups
#       for reference); sparse-cell changes (DM+CKD, DM+HTN+CKD); attrition
#       table and preliminary flowchart.
# Writes: cohorts/, figures/ (preliminary flowchart), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(grid) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
source("02_Script/v3_flowchart.R")
coh_dir <- file.path(pm3_dir, "cohorts"); fig_dir <- file.path(pm3_dir, "figures")
for (d in c(coh_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log91 <- function(...) v3_log("91", ...)
ck <- v3_checker("91")
o <- function(...) file.path(coh_dir, ...)

log91("building cohorts with flags")
co <- v3_cohorts(rebuild = TRUE)
el <- co$eligible
for (i in seq_len(nrow(co$checks))) ck$add("1.2 flag attachment", co$checks$check[i], TRUE, co$checks$pass[i])

## ============================================================
## 1.1 Reproduce the v2 cohorts
## ============================================================
ck$add("1.1 v2 cohorts", "Core-3 eligible", v3_expected$eligible, nrow(el))
ck$add("1.1 v2 cohorts", "Hospitalisation N / events", paste(v3_expected$hosp_n, v3_expected$hosp_events),
       paste(nrow(co$hosp), sum(co$hosp$y)))
ck$add("1.1 v2 cohorts", "84-day mortality N / events", paste(v3_expected$death84_n, v3_expected$death84_events),
       paste(nrow(co$death84), sum(co$death84$y)))
ck$add("1.1 v2 cohorts", "Unrestricted mortality N / events (sensitivity)", paste(v3_expected$death_n, v3_expected$death_events),
       paste(nrow(co$death), sum(co$death$y)))
late <- el$evolution %in% "death_chik" & el$death_timing %in% "after horizon"
invalid <- el$evolution %in% "death_chik" & el$death_timing %in% c("invalid (death before onset)", "missing interval")
ck$add("1.1 v2 cohorts", "Late chikungunya deaths reclassified as non-events / invalid timing excluded", "16;1",
       paste(sum(late), sum(invalid), sep = ";"))
ck$add("1.1 v2 cohorts", "84-day interval uses the actual onset date: chikungunya deaths with onset missing", 0,
       sum(el$evolution %in% "death_chik" & is.na(el$date_onset)))
ck$add("1.1 v2 cohorts", "Year covariate = year of onset, else notification (event_date)", TRUE,
       identical(as.character(el$year), as.character(lubridate::year(dplyr::coalesce(el$date_onset, el$event_date)))))
v2prof <- readr::read_csv(file.path(hist_dirs[["v2"]], "cohorts", "1_3a_profile_cases_events_nonevents.csv"), show_col_types = FALSE)
for (oc in c("Hospitalisation", "Death within 84 days (primary)")) {
  d <- if (oc == "Hospitalisation") co$hosp else co$death84
  s <- pm_support(d); v <- v2prof[v2prof$outcome == oc, ]; v <- v[match(core_profile_levels, v$core_profile), ]
  ck$add("1.1 v2 cohorts", paste("Profile cases/events identical to v2 1_3a:", oc),
         paste(v$n_cases, v$n_events, collapse = ";"), paste(s$n_cases, s$n_events, collapse = ";"))
}

## ============================================================
## 1.2 Flags at cohort level (historical reconciliation)
## ============================================================
hist_rows <- tibble::tribble(
  ~cohort, ~flag, ~hist_n, ~hist_events,
  "eligible", "all7_yes", v3_expected$hist_all7_eligible, NA,
  "hosp", "all7_yes", v3_expected$hist_all7_hosp, v3_expected$hist_all7_hosp_events,
  "death", "all7_yes", v3_expected$hist_all7_death, v3_expected$hist_all7_death_events,
  "eligible", "all14_yes", v3_expected$hist_all14_eligible, NA,
  "hosp", "all14_yes", v3_expected$hist_all14_hosp, v3_expected$hist_all14_hosp_events,
  "death", "all14_yes", v3_expected$hist_all14_death, v3_expected$hist_all14_death_events)
for (i in seq_len(nrow(hist_rows))) {
  d <- co[[hist_rows$cohort[i]]]; f <- d[[hist_rows$flag[i]]]
  obs <- if (is.na(hist_rows$hist_events[i])) sum(f) else paste(sum(f), sum(d$y[f]))
  exp <- if (is.na(hist_rows$hist_events[i])) hist_rows$hist_n[i] else paste(hist_rows$hist_n[i], hist_rows$hist_events[i])
  ck$add("1.2 historical", paste0(hist_rows$flag[i], " in ", hist_rows$cohort[i], " cohort (unrestricted endpoint; N events)"), exp, obs)
}
for (oc in c("eligible", "hosp", "death84"))
  ck$add("1.2 flags", paste("Every all-seven-positive record is DM+HTN+CKD:", oc), TRUE,
         all(co[[oc]]$core_profile[co[[oc]]$all7_yes] == "DM+HTN+CKD"))

## ============================================================
## 1.3 Restriction categories (mutually exclusive)
## ============================================================
levels_list <- list(`Core-3 eligible` = list(d = el, y = NULL), `Hospitalisation` = list(d = co$hosp, y = "y"),
                    `Mortality, 84-day (primary)` = list(d = co$death84, y = "y"),
                    `Mortality, unrestricted (sensitivity)` = list(d = co$death, y = "y"))
attr_tab <- purrr::imap_dfr(levels_list, function(x, nm) {
  d <- x$d
  dplyr::tibble(restriction = d$restriction, y = if (is.null(x$y)) NA_integer_ else d$y, all14 = d$all14_yes) |>
    dplyr::group_by(restriction, .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), events = sum(y), n_all14_yes = sum(all14)) |>
    dplyr::ungroup() |>
    dplyr::mutate(cohort = nm, .before = 1, pct_of_cohort = v3_pct(n, sum(n)),
                  crude_risk_pct = v3_pct(events, n), restriction = as.character(restriction))
})
readr::write_csv(attr_tab, o("1_3a_restriction_categories_by_cohort.csv"))
for (nm in names(levels_list))
  ck$add("1.3 restriction", paste("Categories partition the cohort:", nm), nrow(levels_list[[nm]]$d),
         sum(attr_tab$n[attr_tab$cohort == nm]))
g <- function(nm, cat, what = "n") attr_tab[[what]][attr_tab$cohort == nm & attr_tab$restriction == cat]
ret <- v3_restriction_levels[1]
n_age1 <- function(d) sum(!d$infant); e_age1 <- function(d) sum(d$y[!d$infant])
ck$add("1.3 targets", "Core-3 eligible after infant exclusion", v3_expected$eligible_age1, n_age1(el))
ck$add("1.3 targets", "Core-3 eligible after both restrictions", v3_expected$eligible_age1_noall7, g("Core-3 eligible", ret))
ck$add("1.3 targets", "Hospitalisation after infant exclusion: N / events",
       paste(v3_expected$hosp_age1_n, v3_expected$hosp_age1_events), paste(n_age1(co$hosp), e_age1(co$hosp)))
ck$add("1.3 targets", "84-day mortality after infant exclusion: N / events",
       paste(v3_expected$death84_age1_n, v3_expected$death84_age1_events), paste(n_age1(co$death84), e_age1(co$death84)))
ck$add("1.3 targets", "84-day mortality: deaths among all-seven-positive records aged >= 1 year", 0,
       sum(co$death84$y[co$death84$all7_yes & !co$death84$infant]))

## Final v3 cohorts (Scenario D), each built directly from the full cohort.
v3 <- list(eligible = el[v3_keep(el, "D"), ], hosp = co$hosp[v3_keep(co$hosp, "D"), ],
           death84 = co$death84[v3_keep(co$death84, "D"), ], death = co$death[v3_keep(co$death, "D"), ])
ck$add("1.3 final", "v3 cohorts = 'Neither' category (eligible, hosp, death84, death)",
       paste(g("Core-3 eligible", ret), g("Hospitalisation", ret), g("Mortality, 84-day (primary)", ret),
             g("Mortality, unrestricted (sensitivity)", ret), sep = ";"),
       paste(nrow(v3$eligible), nrow(v3$hosp), nrow(v3$death84), nrow(v3$death), sep = ";"))
ck$add("1.3 final", "No infant and no all-seven-positive record in any v3 cohort", 0,
       sum(vapply(v3, function(d) sum(d$infant | d$all7_yes), numeric(1))))
ck$add("1.3 final", "Outcome cohorts are subsets of the v3 eligible population (N check)", TRUE,
       nrow(v3$hosp) <= nrow(v3$eligible) && nrow(v3$death84) <= nrow(v3$death) && nrow(v3$death) <= nrow(v3$eligible))
v3_late <- sum(v3$eligible$evolution %in% "death_chik" & v3$eligible$death_timing %in% "after horizon")
v3_invalid <- sum(v3$eligible$evolution %in% "death_chik" &
                    v3$eligible$death_timing %in% c("invalid (death before onset)", "missing interval"))
ck$add("1.3 final", "v3: 84-day cohort = known-outcome cohort - invalid timing", nrow(v3$death) - v3_invalid, nrow(v3$death84))
ck$add("1.3 final", "v3: unrestricted deaths = 84-day deaths + late + invalid", sum(v3$death$y), sum(v3$death84$y) + v3_late + v3_invalid)
log91("v3 cohorts: eligible %d; hosp %d / %d; death84 %d / %d", nrow(v3$eligible), nrow(v3$hosp), sum(v3$hosp$y),
      nrow(v3$death84), sum(v3$death84$y))

## Where the 16 late and 1 invalid deaths fall.
timing_tab <- el |> dplyr::filter(evolution %in% "death_chik") |>
  dplyr::count(restriction, death_timing) |> tidyr::pivot_wider(names_from = death_timing, values_from = n, values_fill = 0)
readr::write_csv(timing_tab, o("1_3b_chik_death_timing_by_restriction.csv"))

## Sequential attrition table (flowchart counts).
ind <- readRDS(v3_data_path)
n_raw <- nrow(ind); conf <- ind$is_confirmed_chik %in% TRUE; n_conf <- sum(conf)
y17 <- conf & !is.na(ind$event_date) & lubridate::year(ind$event_date) >= 2017; n_2017 <- sum(y17)
valid <- y17 & !is.na(ind$age_years) & ind$age_years >= 0 & ind$age_years <= 100 & ind$sex %in% c("male", "female")
n_valid <- sum(valid); rm(ind, conf, y17, valid); invisible(gc())
fc <- list(n_raw = n_raw, n_conf = n_conf, n_2017 = n_2017, n_valid = n_valid, n_core3 = nrow(el),
           n_infant_only = g("Core-3 eligible", v3_restriction_levels[2]), n_all7_only = g("Core-3 eligible", v3_restriction_levels[3]),
           n_both = g("Core-3 eligible", v3_restriction_levels[4]), n_primary = nrow(v3$eligible),
           n_hosp = nrow(v3$hosp), e_hosp = sum(v3$hosp$y), n_hosp_unknown = nrow(v3$eligible) - nrow(v3$hosp),
           n_mort_known = nrow(v3$death), e_mort_known = sum(v3$death$y), n_mort_unknown = nrow(v3$eligible) - nrow(v3$death),
           n_invalid = v3_invalid, n_d84 = nrow(v3$death84), e_d84 = sum(v3$death84$y), n_late = v3_late)
fc$n_dq_total <- fc$n_infant_only + fc$n_all7_only + fc$n_both
ck$add("1.3 flowchart", "Core-3 = primary + infant only + all-seven only + both", fc$n_core3, fc$n_primary + fc$n_dq_total)
ck$add("1.3 flowchart", "Primary = hospitalisation + hospitalisation unknown", fc$n_primary, fc$n_hosp + fc$n_hosp_unknown)
ck$add("1.3 flowchart", "Primary = mortality known + unknown; known = 84-day + invalid", paste(fc$n_primary, fc$n_mort_known),
       paste(fc$n_mort_known + fc$n_mort_unknown, fc$n_d84 + fc$n_invalid))
attrition <- tibble::tibble(
  step = c("All SINAN chikungunya records, 2015-2025", "Confirmed chikungunya cases", "Notified/onset in 2017 or later",
           "Valid age (0-100 years) and sex", "DM, HTN and CKD status known (core-3 complete case; v2 eligible)",
           "Excluded (post hoc): aged <1 year only", "Excluded (post hoc): all-seven-positive only",
           "Excluded (post hoc): both aged <1 year and all-seven-positive",
           "Primary analytical population (>=1 year, without all-seven pattern)",
           "Hospitalisation status unknown (excluded)", "Primary hospitalisation cohort",
           "Mortality outcome unknown: EVOLUCAO 4, 9, blank or unmapped (excluded)", "Mortality outcome known (EVOLUCAO 1-3)",
           "Chikungunya-attributed death with invalid timing (excluded)", "Primary mortality cohort (84-day endpoint)",
           "Chikungunya-attributed deaths > 84 days after onset (reclassified as non-events, not excluded)"),
  n = c(fc$n_raw, fc$n_conf, fc$n_2017, fc$n_valid, fc$n_core3, fc$n_infant_only, fc$n_all7_only, fc$n_both, fc$n_primary,
        fc$n_hosp_unknown, fc$n_hosp, fc$n_mort_unknown, fc$n_mort_known, fc$n_invalid, fc$n_d84, fc$n_late),
  events = c(rep(NA, 10), fc$e_hosp, NA, fc$e_mort_known, NA, fc$e_d84, NA),
  type = c(rep("retained", 5), rep("excluded (data quality)", 3), "retained", "excluded (outcome)", "retained",
           "excluded (outcome)", "retained", "excluded (timing)", "retained", "reclassified"))
readr::write_csv(attrition, o("1_3c_attrition_v3.csv"), na = "")
v3_save_flowchart(fc, fig_dir, "SuppFigure_Cohort_Flowchart_v3_PRELIMINARY")

## Changes by profile: A (v2) -> C (>= 1 year) -> D (v3).
prof_change <- purrr::imap_dfr(list(Hospitalisation = co$hosp, `Mortality, 84-day` = co$death84,
                                    `Core-3 eligible` = el), function(d, nm) {
  y <- if ("y" %in% names(d)) d$y else rep(NA_integer_, nrow(d))
  purrr::map_dfr(c("A", "C", "D"), function(s) {
    k <- v3_keep(d, s)
    dplyr::tibble(core_profile = d$core_profile[k], y = y[k]) |>
      dplyr::group_by(core_profile, .drop = FALSE) |>
      dplyr::summarise(n = dplyr::n(), events = sum(y)) |> dplyr::mutate(scenario = s)
  }) |> dplyr::mutate(cohort = nm, .before = 1)
}) |>
  tidyr::pivot_wider(names_from = scenario, values_from = c(n, events)) |>
  dplyr::mutate(core_profile = as.character(core_profile),
                n_removed_infant = n_A - n_C, n_removed_all7 = n_C - n_D, pct_removed_total = v3_pct(n_A - n_D, n_A),
                events_removed_infant = events_A - events_C, events_removed_all7 = events_C - events_D,
                crude_risk_A = v3_pct(events_A, n_A), crude_risk_C = v3_pct(events_C, n_C), crude_risk_D = v3_pct(events_D, n_D),
                pct_of_cohort_D = v3_pct(n_D, ave(n_D, cohort, FUN = sum)))
readr::write_csv(prof_change, o("1_3d_profile_changes_A_C_D.csv"))
for (nm in unique(prof_change$cohort))
  ck$add("1.3 profiles", paste("All-seven exclusion removes only DM+HTN+CKD records:", nm), "DM+HTN+CKD",
         paste(prof_change$core_profile[prof_change$cohort == nm & prof_change$n_removed_all7 > 0], collapse = ";"))

## ============================================================
## 1.5 Empirical support (six reporting age groups)
## ============================================================
sup_rows <- function(d, s, scheme) {
  k <- v3_keep(d, s)
  ag <- if (scheme == "v3") d$age_group_v3[k] else d$age_group_v2[k]
  dplyr::tibble(age_group = ag, core_profile = d$core_profile[k], y = d$y[k]) |>
    dplyr::group_by(age_group, core_profile, .drop = FALSE) |>
    dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y)) |> dplyr::ungroup() |>
    dplyr::mutate(scenario = s, scheme = scheme, age_group = as.character(age_group), core_profile = as.character(core_profile),
                  n_nonevents = n_cases - n_events, crude_risk_pct = v3_pct(n_events, n_cases),
                  crude_lo95 = v3_wilson(n_events, n_cases)$lo, crude_hi95 = v3_wilson(n_events, n_cases)$hi,
                  support_class = v3_support_class(n_events, n_nonevents),
                  displayed_rule = core_profile == "None" | support_class == "adequate")
}
sup <- purrr::imap_dfr(list(Hospitalisation = co$hosp, `Mortality, 84-day` = co$death84), function(d, nm) dplyr::bind_rows(
  sup_rows(d, "D", "v3"), sup_rows(d, "C", "v3"), sup_rows(d, "A", "v2")) |> dplyr::mutate(outcome = nm, .before = 1))
readr::write_csv(sup, o("1_5a_age_profile_support_D_C_A.csv"))
for (nm in unique(sup$outcome)) for (s in c("D", "C"))
  ck$add("1.5 support", paste("Six age groups partition the cohort:", nm, s),
         nrow(if (nm == "Hospitalisation") co$hosp[v3_keep(co$hosp, s), ] else co$death84[v3_keep(co$death84, s), ]),
         sum(sup$n_cases[sup$outcome == nm & sup$scenario == s]))
ck$add("1.5 support", "No missing age group in the v3 cohorts", 0,
       sum(is.na(v3$hosp$age_group_v3)) + sum(is.na(v3$death84$age_group_v3)))
## C vs D cell by cell (infant cells removed entirely; A and C share every >= 1-year cell).
cd <- sup |> dplyr::filter(scenario %in% c("C", "D")) |>
  dplyr::select(outcome, scenario, age_group, core_profile, n_cases, n_events, n_nonevents, support_class) |>
  tidyr::pivot_wider(names_from = scenario, values_from = c(n_cases, n_events, n_nonevents, support_class)) |>
  dplyr::mutate(changed_class = support_class_C != support_class_D, cases_removed = n_cases_C - n_cases_D,
                events_removed = n_events_C - n_events_D)
readr::write_csv(cd, o("1_5b_support_change_C_vs_D.csv"))
sup_summary <- sup |> dplyr::group_by(outcome, scenario, scheme) |>
  dplyr::summarise(n_cells = dplyr::n(), n_nonref_cells = sum(core_profile != "None"),
                   n_nonref_adequate = sum(core_profile != "None" & support_class == "adequate"),
                   n_nonref_sparse = sum(core_profile != "None" & support_class == "sparse"),
                   n_nonref_no_events = sum(core_profile != "None" & support_class == "no events"),
                   n_displayed = sum(displayed_rule)) |> dplyr::ungroup()
readr::write_csv(sup_summary, o("1_5c_support_summary.csv"))
## Focus on the sparse multimorbidity profiles.
focus <- sup |> dplyr::filter(core_profile %in% c("DM+CKD", "DM+HTN+CKD", "HTN+CKD", "CKD")) |>
  dplyr::arrange(outcome, core_profile, scenario, age_group)
readr::write_csv(focus, o("1_5d_support_ckd_profiles.csv"))
## Overall profile support per scenario.
over <- purrr::imap_dfr(list(Hospitalisation = co$hosp, `Mortality, 84-day` = co$death84), function(d, nm)
  purrr::map_dfr(c("A", "B", "C", "D"), function(s) pm_support(d[v3_keep(d, s), ]) |> dplyr::mutate(scenario = s)) |>
    dplyr::mutate(outcome = nm, .before = 1))
readr::write_csv(over, o("1_5e_profile_support_scenarios_A_to_D.csv"))

## Key counts for the checkpoint report.
key <- tibble::tribble(
  ~quantity, ~value,
  "Core-3 eligible (v2)", nrow(el), "Infant only", fc$n_infant_only, "All-seven-positive only", fc$n_all7_only,
  "Both", fc$n_both, "v3 primary population", nrow(v3$eligible),
  "Hospitalisation v3 N", nrow(v3$hosp), "Hospitalisation v3 events", sum(v3$hosp$y),
  "Mortality 84-day v3 N", nrow(v3$death84), "Mortality 84-day v3 events", sum(v3$death84$y),
  "Mortality unrestricted v3 N", nrow(v3$death), "Mortality unrestricted v3 events", sum(v3$death$y),
  "v3 late deaths reclassified", v3_late, "v3 invalid timing excluded", v3_invalid,
  "All-fourteen-positive in v3 hospitalisation cohort", sum(v3$hosp$all14_yes),
  "All-fourteen-positive in v3 84-day mortality cohort", sum(v3$death84$all14_yes),
  "Hospitalisation events among v3 all-fourteen-positive", sum(v3$hosp$y[v3$hosp$all14_yes]),
  "Deaths among v3 all-fourteen-positive", sum(v3$death84$y[v3$death84$all14_yes]))
readr::write_csv(key, o("1_0_key_counts.csv"))
print(as.data.frame(key)); print(as.data.frame(attr_tab)); print(as.data.frame(sup_summary))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_91.txt"))
ck$write()
log91("done")
