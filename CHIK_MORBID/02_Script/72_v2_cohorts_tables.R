# ---------------------------------------------------------------------------
# 72_v2_cohorts_tables.R
#
# Revised primary analysis (v2, 84-day mortality endpoint) - Phase 1.
#   1.1 84-day mortality endpoint (pm_build_cohorts(extra = TRUE)); outcome
#       classification; reconciliation with the mortality timing audit
#       (script 66); administrative observation windows from the documented
#       file snapshots.
#   1.2 Hospitalisation cohort unchanged (all SINAN-recorded hospitalisations).
#   1.3 Inclusion/exclusion flowchart (design of script 22), Table 1 (design of
#       script 59), profile-specific cases/events/non-events, age-specific
#       descriptive statistics, cohort validation.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds
#         03_Output/mortality_timing_audit/tables/{06a,06h}*.csv (read only)
# Writes: 03_Output/primary_analysis_v2_84d/{cohorts,figures,tables,validation}/
# The original unrestricted outputs (primary_models_H2_H0_final, tables/,
# figures/) are not touched.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(lubridate); library(grid)
  library(officer); library(flextable)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
coh_dir <- file.path(pm2_dir, "cohorts"); fig_dir <- file.path(pm2_dir, "figures")
tab_dir <- file.path(pm2_dir, "tables"); val_dir <- file.path(pm2_dir, "validation")
for (d in c(coh_dir, fig_dir, tab_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log72 <- function(...) pm_log("72", ...)
audit_dir <- "03_Output/mortality_timing_audit/tables"

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "72", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}
pct <- function(k, n) ifelse(n > 0, 100 * k / n, NA_real_)
wilson <- function(k, n, z = stats::qnorm(0.975)) {
  p <- ifelse(n > 0, k / n, NA_real_); den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lo = ifelse(n > 0, 100 * pmax(0, ctr - half), NA_real_), hi = ifelse(n > 0, 100 * pmin(1, ctr + half), NA_real_))
}
n_fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

## ============================================================
## 1.1 Outcome definitions and cohorts
## ============================================================
log72("building cohorts")
co <- pm_build_cohorts(data_path, extra = TRUE)
el <- co$eligible
add_check("1.1 cohorts", "Eligible core-3 population", expected_counts$eligible, nrow(el))
add_check("1.2 hospitalisation", "Hospitalisation cohort N / events (unchanged)",
          paste(expected_counts$hosp_n, expected_counts$hosp_events), paste(nrow(co$hosp), sum(co$hosp$y)))
add_check("1.1 cohorts", "Original (unrestricted) mortality cohort N / deaths",
          paste(expected_counts$death_n, expected_counts$death_events), paste(nrow(co$death), sum(co$death$y)))
add_check("1.1 cohorts", "84-day mortality cohort N / events",
          paste(expected_counts$death84_n, expected_counts$death84_events), paste(nrow(co$death84), sum(co$death84$y)))
add_check("1.1 cohorts", "Original died_from_chik preserved (identical to default pm_build_cohorts)", TRUE,
          identical(co$death$y, pm_build_cohorts(data_path)$death$y))

## Outcome classification (all eligible cases).
evo_lab <- c(cured = "EVOLUCAO 1: cured", death_chik = "EVOLUCAO 2: chikungunya-attributed death",
             death_other = "EVOLUCAO 3: death from other causes",
             death_under_investigation = "EVOLUCAO 4: death under investigation", unknown = "EVOLUCAO 9: unknown")
classif <- el |>
  dplyr::mutate(evolucao = dplyr::coalesce(unname(evo_lab[evolution]), "Blank or unmapped"),
                timing = dplyr::case_when(
                  evolution %in% "death_chik" ~ death_timing,
                  !is.na(date_death) & !is.na(date_onset) & days_to_death > death_horizon_days ~ "death date > 84 d after onset",
                  !is.na(date_death) & !is.na(date_onset) ~ "death date 0-84 d (or before onset)",
                  !is.na(date_death) ~ "death date, onset missing",
                  TRUE ~ "no death date"),
                unrestricted = dplyr::case_when(died_from_chik %in% TRUE ~ "Event", died_from_chik %in% FALSE ~ "Non-event",
                                                TRUE ~ "Unknown (excluded)"),
                endpoint_84d = dplyr::case_when(died_from_chik_84d %in% TRUE ~ "Event", died_from_chik_84d %in% FALSE ~ "Non-event",
                                                TRUE ~ "Unknown (excluded)")) |>
  dplyr::count(evolucao, timing, unrestricted, endpoint_84d, name = "n") |>
  dplyr::arrange(evolucao, timing)
readr::write_csv(classif, file.path(coh_dir, "1_1a_outcome_classification_84d.csv"))
n_late <- sum(el$evolution %in% "death_chik" & el$death_timing %in% "after horizon")
n_invalid <- sum(el$evolution %in% "death_chik" & el$death_timing %in% c("invalid (death before onset)", "missing interval"))
n_within <- sum(el$died_from_chik_84d %in% TRUE)
add_check("1.1 cohorts", "Chikungunya deaths within 0-84 days (audit: 1,033)", 1033, n_within)
add_check("1.1 cohorts", "Chikungunya deaths after day 84, reclassified as non-events (audit: 16)",
          expected_counts$death84_late_reclassified, n_late)
add_check("1.1 cohorts", "Chikungunya deaths with invalid/missing timing, excluded (audit: 1)",
          expected_counts$death84_invalid_timing_excluded, n_invalid)
add_check("1.1 cohorts", "Deaths with missing onset or death date", 0,
          sum(el$evolution %in% "death_chik" & el$death_timing %in% "missing interval"))
add_check("1.1 cohorts", "Within + late + invalid = original deaths", expected_counts$death_events, n_within + n_late + n_invalid)
add_check("1.1 cohorts", "84-day cohort = original cohort minus invalid-timing records", nrow(co$death) - n_invalid, nrow(co$death84))
d_rows <- !is.na(el$died_from_chik); d84_rows <- !is.na(el$died_from_chik_84d)
add_check("1.1 cohorts", "84-day cohort is a subset of the original mortality cohort", TRUE, all(d_rows[d84_rows]))
add_check("1.1 cohorts", "Records whose outcome differs between endpoints (both cohorts) = late deaths", n_late,
          sum(el$died_from_chik[d84_rows] != el$died_from_chik_84d[d84_rows]))
add_check("1.1 cohorts", "Day 0 deaths retained as events", TRUE,
          all(el$died_from_chik_84d[el$evolution %in% "death_chik" & el$days_to_death %in% 0] %in% TRUE))
add_check("1.1 cohorts", "Cured cases retained regardless of closure date (all EVOLUCAO 1 are non-events)", TRUE,
          all(el$died_from_chik_84d[el$evolution %in% "cured"] %in% FALSE))
add_check("1.1 cohorts", "Interval computed from date_onset (no event_date substitution): deaths with onset missing", 0,
          sum(el$evolution %in% "death_chik" & is.na(el$date_onset)))

## Reconciliation with the mortality timing audit (script 66).
aud <- readr::read_csv(file.path(audit_dir, "06h_endpoint_feasibility_summary.csv"), show_col_types = FALSE)
a1 <- dplyr::filter(aud, definition == "D1_unrestricted"); a2 <- dplyr::filter(aud, definition == "D2_84d")
ev4_late <- sum(el$evolution %in% "death_under_investigation" & !is.na(el$days_to_death) &
                  el$days_to_death > death_horizon_days)
prof_now <- co$death84 |> dplyr::count(core_profile, wt = y, name = "events") |> dplyr::mutate(core_profile = as.character(core_profile))
recon <- tibble::tribble(
  ~quantity, ~audit_value, ~revised_value, ~note,
  "Original mortality cohort N", a1$n_analysed[a1$core_profile == "All profiles"], nrow(co$death), "identical",
  "Original recorded deaths", a1$n_events[a1$core_profile == "All profiles"], sum(co$death$y), "identical",
  "Deaths within 84 days (events)", a2$n_events[a2$core_profile == "All profiles"], n_within, "identical",
  "Deaths after day 84 (non-events)", a2$nonevent_chik_death_after_horizon[a2$core_profile == "All profiles"], n_late, "identical",
  "Deaths with invalid timing (excluded)", a2$unresolved_chik_death_timing[a2$core_profile == "All profiles"], n_invalid, "identical",
  "84-day cohort N", a2$n_analysed[a2$core_profile == "All profiles"], nrow(co$death84),
  paste0("audit D2 additionally counted ", ev4_late, " EVOLUCAO 4 records (death under investigation) whose death ",
         "date was > 84 d after onset as non-events; the agreed definition excludes every EVOLUCAO 4 record"))
readr::write_csv(recon, file.path(coh_dir, "1_1b_reconciliation_with_timing_audit.csv"))
add_check("1.1 audit", "Audit D2 N - EVOLUCAO 4 deaths after day 84 = revised N", a2$n_analysed[a2$core_profile == "All profiles"] - ev4_late,
          nrow(co$death84))
add_check("1.1 audit", "EVOLUCAO 4 deaths after day 84 (difference vs audit D2)", 3, ev4_late)
add_check("1.1 audit", "Profile events equal audit D2 (all 8)",
          paste(a2$n_events[match(core_profile_levels, a2$core_profile)], collapse = ","),
          paste(prof_now$events[match(core_profile_levels, prof_now$core_profile)], collapse = ","))

## Administrative observation windows: every record's onset (event date if
## onset missing) must precede its file's snapshot by >= 84 days.
snap <- readr::read_csv(file.path(audit_dir, "06a_data_extraction_snapshot_by_file.csv"), show_col_types = FALSE) |>
  dplyr::transmute(source_year = as.integer(file_year), raw_file, snapshot_proxy = as.Date(snapshot_proxy))
win <- el[d84_rows, ] |>
  dplyr::mutate(source_year = as.integer(source_year), start = dplyr::coalesce(date_onset, event_date)) |>
  dplyr::left_join(snap, by = "source_year") |>
  dplyr::mutate(potential_followup = as.integer(snapshot_proxy - start))
win_tab <- win |>
  dplyr::group_by(raw_file, snapshot_proxy) |>
  dplyr::summarise(n_cohort = dplyr::n(), events_84d = sum(died_from_chik_84d), latest_onset = max(start),
                   min_potential_followup_days = min(potential_followup),
                   n_potential_followup_lt84 = sum(potential_followup < death_horizon_days)) |>
  dplyr::ungroup()
readr::write_csv(win_tab, file.path(coh_dir, "1_1c_administrative_observation_windows.csv"))
add_check("1.1 windows", "Every 84-day-cohort record has a file snapshot date", 0, sum(is.na(win$snapshot_proxy)))
add_check("1.1 windows", "Records with < 84 days between onset and file snapshot", 0, sum(win$potential_followup < death_horizon_days))
rm(win); invisible(gc())

## Late and invalid deaths by profile (no individual records written).
late_prof <- el |> dplyr::filter(evolution %in% "death_chik") |>
  dplyr::count(core_profile, death_timing) |>
  tidyr::pivot_wider(names_from = death_timing, values_from = n, values_fill = 0)
readr::write_csv(late_prof, file.path(coh_dir, "1_1d_chik_deaths_by_timing_and_profile.csv"))

## ============================================================
## 1.3 Profile-specific and age-specific descriptives
## ============================================================
cohort_list <- list(`Hospitalisation` = co$hosp, `Death within 84 days (primary)` = co$death84,
                    `Death, unrestricted (sensitivity)` = co$death)
prof_tab <- purrr::imap_dfr(cohort_list, function(d, o) {
  pm_support(d) |> dplyr::mutate(outcome = o, .before = 1)
}) |>
  dplyr::mutate(crude_risk_pct = pct(n_events, n_cases), crude_lo95 = wilson(n_events, n_cases)$lo,
                crude_hi95 = wilson(n_events, n_cases)$hi, sparse_lt10_events = n_events < 10)
readr::write_csv(prof_tab, file.path(coh_dir, "1_3a_profile_cases_events_nonevents.csv"))
age_desc <- purrr::imap_dfr(cohort_list, function(d, o) purrr::map_dfr(c("A", "B"), function(sc) {
  d |> dplyr::mutate(age_group = cut_age_scheme(age_years, sc)) |>
    dplyr::group_by(age_group, .drop = FALSE) |>
    dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y), median_age = stats::median(age_years),
                     pct_female = 100 * mean(sex == "female"), pct_any_condition = 100 * mean(core_profile != "None"),
                     pct_dm = 100 * mean(grepl("DM", core_profile)), pct_htn = 100 * mean(grepl("HTN", core_profile)),
                     pct_ckd = 100 * mean(grepl("CKD", core_profile))) |>
    dplyr::ungroup() |>
    dplyr::mutate(outcome = o, scheme = sc, age_group = as.character(age_group), .before = 1,
                  n_nonevents = n_cases - n_events, crude_risk_pct = pct(n_events, n_cases),
                  crude_lo95 = wilson(n_events, n_cases)$lo, crude_hi95 = wilson(n_events, n_cases)$hi,
                  pct_of_cohort = 100 * n_cases / sum(n_cases))
}))
readr::write_csv(age_desc, file.path(coh_dir, "1_3b_age_group_descriptives.csv"))
for (o in names(cohort_list)) for (sc in c("A", "B"))
  add_check("1.3 descriptives", paste("Age groups partition cohort:", o, sc), nrow(cohort_list[[o]]),
            sum(age_desc$n_cases[age_desc$outcome == o & age_desc$scheme == sc]))

## ============================================================
## 1.3 Flowchart (design: script 22)
## ============================================================
log72("flowchart")
ind <- readRDS(data_path)
core_cols <- c("diabetes", "hypertension", "renal_disease")
n_raw <- nrow(ind)
c_conf <- dplyr::filter(ind, is_confirmed_chik); n_conf <- nrow(c_conf)
c_2017 <- dplyr::filter(c_conf, lubridate::year(event_date) >= 2017); n_2017 <- nrow(c_2017)
c_valid <- dplyr::filter(c_2017, !is.na(age_years), age_years >= 0, age_years <= 100, sex %in% c("male", "female"))
n_valid <- nrow(c_valid)
n_core3 <- nrow(dplyr::filter(c_valid, dplyr::if_all(dplyr::all_of(core_cols), ~ .x %in% c("no", "yes"))))
rm(ind, c_conf, c_2017, c_valid); invisible(gc())
add_check("1.3 flowchart", "Flowchart core-3 N = eligible", nrow(el), n_core3)
n_hosp <- nrow(co$hosp); n_mort_known <- nrow(co$death); n_d84 <- nrow(co$death84)
attrition <- tibble::tibble(
  step = c("All SINAN chikungunya records, 2015-2025", "Confirmed chikungunya cases", "Notified/onset in 2017 or later",
           "Valid age and sex", "DM, HTN and CKD status known (core-3 complete case)",
           "Hospitalisation cohort: status known (all recorded hospitalisations)",
           "Mortality outcome known (EVOLUCAO 1, 2 or 3)",
           "Primary mortality cohort: 84-day endpoint"),
  parent_n = c(NA, n_raw, n_conf, n_2017, n_valid, n_core3, n_core3, n_mort_known),
  retained_n = c(n_raw, n_conf, n_2017, n_valid, n_core3, n_hosp, n_mort_known, n_d84),
  events = c(NA, NA, NA, NA, NA, sum(co$hosp$y), sum(co$death$y), sum(co$death84$y)),
  exclusion_reason = c(NA, "Not confirmed chikungunya", "Before 2017 or missing event date", "Invalid/missing age or sex",
                       "At least one core-condition field unknown/missing", "Hospitalisation status unknown",
                       "Outcome unknown (EVOLUCAO 4, 9, blank or unmapped)",
                       "Chikungunya-attributed death with invalid timing (death before symptom onset)")) |>
  dplyr::mutate(excluded_n = parent_n - retained_n,
                note = c(rep(NA, 7), paste0(n_late, " chikungunya-attributed deaths > 84 days after onset reclassified as ",
                                            "non-events (not excluded)")))
readr::write_csv(attrition, file.path(coh_dir, "1_3c_flowchart_attrition.csv"), na = "")
add_check("1.3 flowchart", "Excluded invalid timing = 1", 1, attrition$excluded_n[8])

cols <- list(ink = "#17252F", line = "#6D8796", retained_fill = "#DCEBF2", retained_key_fill = "#C9E0EB",
             retained_border = "#5B7B8C", excluded_fill = "#F1F3F4", excluded_border = "#9AA5AC",
             excluded_text = "#39444B", note = "#5C6970", recl_fill = "#FFF4E0", recl_border = "#C99A3D")
font_family <- "Arial"
fmt_n <- function(x) paste0("N = ", n_fmt(x))
draw_box <- function(x, y, w, h, label, n_text, fill, border, label_size = 8.2, n_size = 8.4, label_face = "bold",
                     text_col = cols$ink, sub = NULL, sub_size = 6.6) {
  grid.roundrect(x = unit(x, "npc"), y = unit(y, "npc"), width = unit(w, "npc"), height = unit(h, "npc"),
                 r = unit(2.1, "mm"), gp = gpar(fill = fill, col = border, lwd = 0.75))
  off <- if (is.null(sub)) c(0.16, -0.23) else c(0.24, -0.06)
  grid.text(label, x = unit(x, "npc"), y = unit(y + h * off[1], "npc"),
            gp = gpar(fontfamily = font_family, fontsize = label_size, fontface = label_face, col = text_col, lineheight = 0.98))
  grid.text(n_text, x = unit(x, "npc"), y = unit(y + h * off[2], "npc"),
            gp = gpar(fontfamily = font_family, fontsize = n_size, fontface = "bold", col = text_col))
  if (!is.null(sub)) grid.text(sub, x = unit(x, "npc"), y = unit(y - h * 0.31, "npc"),
                               gp = gpar(fontfamily = font_family, fontsize = sub_size, col = text_col, lineheight = 0.98))
}
draw_exclusion <- function(x, y, w, h, reason, n_excluded) {
  draw_box(x, y, w, h, paste("Excluded", reason, sep = "\n"), paste0("n = ", n_fmt(n_excluded)),
           cols$excluded_fill, cols$excluded_border, label_size = 6.6, n_size = 7.3, label_face = "plain",
           text_col = cols$excluded_text)
}
draw_arrow <- function(x0, y0, x1, y1) grid.lines(x = unit(c(x0, x1), "npc"), y = unit(c(y0, y1), "npc"),
                                                   arrow = arrow(type = "closed", length = unit(2.0, "mm")),
                                                   gp = gpar(col = cols$line, fill = cols$line, lwd = 0.75, lineend = "round"))
draw_line <- function(x0, y0, x1, y1) grid.lines(x = unit(c(x0, x1), "npc"), y = unit(c(y0, y1), "npc"),
                                                  gp = gpar(col = cols$line, lwd = 0.75, lineend = "round"))
draw_flowchart <- function() {
  grid.newpage(); pushViewport(viewport(gp = gpar(fontfamily = font_family)))
  grid.text("Flowchart of cohort selection from Brazilian SINAN chikungunya surveillance data, 2015-2025",
            x = unit(0.5, "npc"), y = unit(0.975, "npc"),
            gp = gpar(fontfamily = font_family, fontsize = 10.2, fontface = "bold", col = cols$ink))
  grid.lines(x = unit(c(0.055, 0.945), "npc"), y = unit(c(0.953, 0.953), "npc"), gp = gpar(col = "#D5DADD", lwd = 0.55))
  x_main <- 0.345; w_main <- 0.425; h_main <- 0.068
  x_excl <- 0.79; w_excl <- 0.34; h_excl <- 0.058
  y_main <- c(raw = 0.893, confirmed = 0.778, year2017 = 0.663, valid = 0.548, core3 = 0.433)
  draw_box(x_main, y_main[["raw"]], w_main, h_main, "All SINAN chikungunya records\n2015-2025", fmt_n(n_raw),
           cols$retained_fill, cols$retained_border)
  draw_box(x_main, y_main[["confirmed"]], w_main, h_main, "Confirmed chikungunya cases", fmt_n(n_conf),
           cols$retained_fill, cols$retained_border)
  draw_box(x_main, y_main[["year2017"]], w_main, h_main, "Notified/onset in 2017 or later", fmt_n(n_2017),
           cols$retained_fill, cols$retained_border)
  draw_box(x_main, y_main[["valid"]], w_main, h_main, "Valid age (0-100 years) and sex", fmt_n(n_valid),
           cols$retained_fill, cols$retained_border)
  draw_box(x_main, y_main[["core3"]], w_main, h_main, "DM, HTN and CKD status known\n(core-3 complete case)",
           fmt_n(n_core3), cols$retained_key_fill, cols$retained_border)
  steps <- list(list("raw", "confirmed", "Not confirmed chikungunya", attrition$excluded_n[2]),
                list("confirmed", "year2017", "Before 2017 or missing\nevent date", attrition$excluded_n[3]),
                list("year2017", "valid", "Invalid/missing age or sex", attrition$excluded_n[4]),
                list("valid", "core3", "At least one DM, HTN or CKD\nfield unknown/missing", attrition$excluded_n[5]))
  for (st in steps) {
    y0 <- y_main[[st[[1]]]] - h_main / 2; y1 <- y_main[[st[[2]]]] + h_main / 2; yb <- mean(c(y0, y1))
    draw_arrow(x_main, y0, x_main, y1)
    draw_line(x_main, yb, x_main + w_main / 2 + 0.010, yb)
    draw_arrow(x_main + w_main / 2 + 0.010, yb, x_excl - w_excl / 2, yb)
    draw_exclusion(x_excl, yb, w_excl, h_excl, st[[3]], st[[4]])
  }
  ## Outcome-specific cohorts, derived independently from the core-3 population.
  x_hosp <- 0.165; x_death <- 0.465; w_fin <- 0.262; h_fin <- 0.085
  y_branch <- 0.352; y_known <- 0.268; y_final <- 0.083; y_invalid <- 0.172
  grid.text("Outcome-specific cohorts\nconstructed independently", x = unit(x_main - 0.012, "npc"), y = unit(0.374, "npc"),
            just = c("right", "centre"),
            gp = gpar(fontfamily = font_family, fontsize = 7.1, fontface = "italic", col = cols$note, lineheight = 1))
  draw_line(x_main, y_main[["core3"]] - h_main / 2, x_main, y_branch)
  draw_line(x_hosp, y_branch, x_death, y_branch)
  draw_arrow(x_hosp, y_branch, x_hosp, y_final + h_fin / 2)
  draw_arrow(x_death, y_branch, x_death, y_known + h_fin / 2)
  draw_box(x_hosp, y_final, w_fin, h_fin, "Primary hospitalisation cohort\nHospitalisation status known",
           fmt_n(n_hosp), cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
           sub = paste0(n_fmt(sum(co$hosp$y)), " SINAN-recorded hospitalisations\n(no time restriction)"))
  draw_box(x_death, y_known, w_fin, h_fin, "Mortality outcome known\n(EVOLUCAO 1, 2 or 3)", fmt_n(n_mort_known),
           cols$retained_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
           sub = paste0(n_fmt(sum(co$death$y)), " recorded chikungunya-attributed deaths"))
  draw_arrow(x_death, y_known - h_fin / 2, x_death, y_final + h_fin / 2)
  draw_box(x_death, y_final, w_fin, h_fin, "Primary mortality cohort\n84-day endpoint", fmt_n(n_d84),
           cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
           sub = paste0(n_fmt(sum(co$death84$y)), " chikungunya-attributed deaths\nwithin 84 days of symptom onset"))
  ## Exclusions.
  draw_line(x_death, y_branch, x_main + w_main / 2, y_branch)
  draw_arrow(x_main + w_main / 2, y_branch, x_excl - w_excl / 2, y_branch)
  draw_exclusion(x_excl, y_branch, w_excl, h_excl, "Hospitalisation status unknown", attrition$excluded_n[6])
  draw_arrow(x_death + w_fin / 2, y_known, x_excl - w_excl / 2, y_known)
  draw_exclusion(x_excl, y_known, w_excl, h_excl, "Mortality outcome unknown\n(EVOLUCAO 4, 9, blank or unmapped)",
                 attrition$excluded_n[7])
  draw_line(x_death, y_invalid, x_excl - w_excl / 2 - 0.002, y_invalid)
  draw_arrow(x_excl - w_excl / 2 - 0.002, y_invalid, x_excl - w_excl / 2, y_invalid)
  draw_exclusion(x_excl, y_invalid, w_excl, h_excl, "Chikungunya-attributed death with\ninvalid timing (death before onset)",
                 attrition$excluded_n[8])
  ## Reclassified (not excluded) late deaths.
  draw_box(x_excl, y_final, w_excl, h_excl,
           paste0("Reclassified as non-events (not excluded)\n", "Chikungunya-attributed deaths > 84 days\nafter symptom onset"),
           paste0("n = ", n_late), cols$recl_fill, cols$recl_border, label_size = 6.4, n_size = 7.3, label_face = "plain",
           text_col = cols$excluded_text)
  grid.lines(x = unit(c(x_death + w_fin / 2, x_excl - w_excl / 2), "npc"), y = unit(c(y_final, y_final), "npc"),
             gp = gpar(col = cols$recl_border, lwd = 0.75, lty = "22"))
  grid.text(paste("DM = diabetes mellitus; HTN = hypertension; CKD = chronic kidney disease. Onset-to-death intervals use",
                  "the recorded dates of symptom onset and death.\nCured cases (EVOLUCAO 1) and deaths from other causes",
                  "(EVOLUCAO 3) are non-events irrespective of case-closure date."),
            x = unit(0.055, "npc"), y = unit(0.022, "npc"), just = c("left", "centre"),
            gp = gpar(fontfamily = font_family, fontsize = 6.2, col = cols$note, lineheight = 1.05))
  popViewport()
}
fw <- 190; fh <- 240
grDevices::cairo_pdf(file.path(fig_dir, "SuppFigure_Cohort_Flowchart_84d.pdf"), width = fw / 25.4, height = fh / 25.4,
                     family = font_family)
draw_flowchart(); invisible(grDevices::dev.off())
ragg::agg_png(file.path(fig_dir, "SuppFigure_Cohort_Flowchart_84d.png"), width = fw, height = fh, units = "mm", res = 600,
              background = "white")
draw_flowchart(); invisible(grDevices::dev.off())

## ============================================================
## 1.3 Table 1 (design: script 59)
## ============================================================
log72("Table 1")
hosp_t <- el |> dplyr::filter(hospitalised %in% c("no", "yes")) |> dplyr::mutate(event = hospitalised == "yes")
death_t <- el |> dplyr::filter(!is.na(died_from_chik_84d)) |> dplyr::mutate(event = died_from_chik_84d)
n_elig <- nrow(el)
pct_fmt <- function(p) ifelse(p < 0.1, formatC(p, format = "f", digits = 2), formatC(p, format = "f", digits = 1))
np <- function(n, d) paste0(n_fmt(n), " (", pct_fmt(100 * n / d), "%)")
med_iqr <- function(x) { q <- stats::quantile(x, c(0.5, 0.25, 0.75), names = FALSE)
  paste0(format(q[1], trim = TRUE), " (", format(q[2], trim = TRUE), "–", format(q[3], trim = TRUE), ")") }
na_txt <- "—"
col_values <- function(d, which) {
  N <- nrow(d)
  prof_n <- vapply(core_profile_levels, function(p) sum(d$core_profile == p), numeric(1))
  c(elig = n_fmt(n_elig),
    unknown = np(if (which == "hosp") n_elig - N else sum(is.na(el$died_from_chik)), n_elig),
    invalid = if (which == "hosp") na_txt else n_fmt(n_invalid),
    final = n_fmt(N), age = med_iqr(d$age_years),
    female = np(sum(d$sex == "female"), N), male = np(sum(d$sex == "male"), N),
    hosp = if (which == "hosp") np(sum(d$event), N) else na_txt,
    died = if (which == "death") np(sum(d$event), N) else na_txt,
    late = if (which == "death") n_fmt(n_late) else na_txt,
    dm = np(sum(d$dm), N), htn = np(sum(d$htn), N), ckd = np(sum(d$ckd), N),
    setNames(np(prof_n, N), paste0("p_", core_profile_levels)))
}
vh <- col_values(hosp_t, "hosp"); vd <- col_values(death_t, "death")
row_pct <- function(d, key) { N <- nrow(d)
  switch(key, female = 100 * mean(d$sex == "female"), male = 100 * mean(d$sex == "male"),
         dm = 100 * mean(d$dm == 1), htn = 100 * mean(d$htn == 1), ckd = 100 * mean(d$ckd == 1),
         if (startsWith(key, "p_")) 100 * mean(d$core_profile == sub("^p_", "", key)) else NA_real_) }
for (key in names(vh)) {          # same decimals within a row (script 59 rule)
  ph <- row_pct(hosp_t, key); pd <- row_pct(death_t, key)
  if (!is.na(ph) && !is.na(pd) && min(ph, pd) < 0.1) {
    vh[[key]] <- sub("\\(.*%\\)", paste0("(", formatC(ph, format = "f", digits = 2), "%)"), vh[[key]])
    vd[[key]] <- sub("\\(.*%\\)", paste0("(", formatC(pd, format = "f", digits = 2), "%)"), vd[[key]])
  }
}
sections <- c("Cohort selection and outcome completeness", "Demographic characteristics", "Clinical outcomes",
              "Core conditions", "Joint comorbidity profiles")
profile_labels <- c("None", "DM only", "HTN only", "CKD only", "DM + HTN", "DM + CKD", "HTN + CKD", "DM + HTN + CKD")
rows <- list(list(sections[1], NULL), list("Eligible core-3 population, N", "elig"),
             list("Outcome status unknown, n (%)", "unknown"),
             list("Excluded: chikungunya-attributed death with invalid timing, n", "invalid"),
             list("Final analysis cohort, N", "final"),
             list(sections[2], NULL), list("Age, median (IQR), years", "age"), list("Female, n (%)", "female"),
             list("Male, n (%)", "male"), list(sections[3], NULL),
             list("Hospitalised (SINAN-recorded), n (%)", "hosp"),
             list("Chikungunya-attributed death within 84 days of symptom onset, n (%)", "died"),
             list("Chikungunya-attributed death > 84 days after onset (non-event), n", "late"),
             list(sections[4], NULL), list("Diabetes mellitus (DM), n (%)", "dm"), list("Hypertension (HTN), n (%)", "htn"),
             list("Chronic kidney disease (CKD), n (%)", "ckd"), list(sections[5], NULL))
rows <- c(rows, lapply(seq_along(core_profile_levels), function(i)
  list(paste0(profile_labels[i], ", n (%)"), paste0("p_", core_profile_levels[i]))))
main_table <- data.frame(characteristic = vapply(rows, `[[`, character(1), 1),
                         hospitalisation = vapply(rows, function(r) if (is.null(r[[2]])) "" else vh[[r[[2]]]], character(1)),
                         mortality = vapply(rows, function(r) if (is.null(r[[2]])) "" else vd[[r[[2]]]], character(1)),
                         stringsAsFactors = FALSE)
section_rows <- which(main_table$characteristic %in% sections)
final_row <- which(main_table$characteristic == "Final analysis cohort, N")
utils::write.csv(data.frame(row = seq_len(nrow(main_table)), main_table,
                            is_section_heading = seq_len(nrow(main_table)) %in% section_rows),
                 file.path(tab_dir, "Table1_REVISED_84d_Values.csv"), row.names = FALSE, fileEncoding = "UTF-8")
add_check("1.3 Table 1", "Table 1 mortality N / deaths", paste(n_fmt(expected_counts$death84_n), "1,033 (0.1%)"),
          paste(vd[["final"]], vd[["died"]]))
add_check("1.3 Table 1", "Table 1 hospitalisation N / events unchanged", paste("776,072", "25,363 (3.3%)"),
          paste(vh[["final"]], vh[["hosp"]]))
add_check("1.3 Table 1", "Table 1 unknown + invalid + final = eligible (mortality)", n_elig,
          sum(is.na(el$died_from_chik)) + n_invalid + nrow(death_t))
add_check("1.3 Table 1", "Table 1 profile counts sum to N (both columns)", paste(nrow(hosp_t), nrow(death_t)),
          paste(sum(vapply(core_profile_levels, function(p) sum(hosp_t$core_profile == p), numeric(1))),
                sum(vapply(core_profile_levels, function(p) sum(death_t$core_profile == p), numeric(1)))))

ft <- flextable(main_table) |>
  set_header_labels(characteristic = "Characteristic", hospitalisation = "Hospitalisation\ncohort",
                    mortality = "Mortality cohort\n(84-day endpoint)")
for (sr in section_rows) ft <- merge_at(ft, i = sr, j = 1:3, part = "body")
thin_rule <- fp_border(color = "#D0D7DB", width = 0.6); header_rule <- fp_border(color = "#7E8A90", width = 1.0)
section_rule <- fp_border(color = "#AEB9BE", width = 0.75)
ft <- ft |> border_remove() |> hline_top(part = "header", border = header_rule) |>
  hline_bottom(part = "header", border = header_rule) |>
  hline(i = seq_len(nrow(main_table)), part = "body", border = thin_rule) |>
  hline(i = setdiff(section_rows - 1L, 0L), part = "body", border = section_rule) |>
  bg(part = "header", bg = "#EEF1F3") |> bg(i = section_rows, part = "body", bg = "#F5F7F8") |>
  color(part = "all", color = "#263238") |> font(part = "all", fontname = font_family) |>
  fontsize(part = "header", size = 9) |> fontsize(part = "body", size = 8.5) |> bold(part = "header", bold = TRUE) |>
  bold(i = section_rows, part = "body", bold = TRUE) |> bold(i = final_row, part = "body", bold = TRUE) |>
  align(j = "characteristic", align = "left", part = "all") |>
  align(j = c("hospitalisation", "mortality"), align = "center", part = "all") |> valign(part = "all", valign = "center") |>
  padding(part = "all", padding.top = 3.5, padding.bottom = 3.5, padding.left = 5, padding.right = 5) |>
  height(part = "header", height = 0.44) |> height(part = "body", height = 0.30) |>
  height(i = section_rows, part = "body", height = 0.27) |>
  width(j = "characteristic", width = 3.1) |> width(j = "hospitalisation", width = 1.6) |> width(j = "mortality", width = 1.6) |>
  set_table_properties(layout = "fixed", opts_word = list(split = FALSE, keep_with_next = TRUE))
table_note <- paste0(
  "Hospitalisation and mortality cohorts were defined independently from the same eligible core-3 population. The ",
  "hospitalisation outcome is any SINAN-recorded hospitalisation, without a time restriction. The mortality outcome is ",
  "SINAN-recorded chikungunya-attributed death (EVOLUCAO 2) within 84 days of symptom onset, computed from the recorded ",
  "dates of onset and death; it reflects deaths recorded by surveillance, not mortality established through complete ",
  "active follow-up. Cured cases and deaths from other causes are non-events irrespective of case-closure date; ",
  n_late, " chikungunya-attributed deaths more than 84 days after onset are non-events, and ", n_invalid,
  " record with death recorded before symptom onset was excluded. Outcome status unknown comprises EVOLUCAO 4 (death ",
  "under investigation), 9 (unknown) and blank or unmapped values. Percentages in the cohort-selection section use the ",
  "eligible population as denominator; all other percentages use the outcome-specific analysis cohort. Core-condition ",
  "prevalences are marginal, whereas joint profiles are mutually exclusive. Percentages below 0.1% are shown to two ",
  "decimal places. CKD, chronic kidney disease; DM, diabetes mellitus; HTN, hypertension; IQR, interquartile range.")
doc <- read_docx() |>
  body_add_fpar(fpar(ftext("Table 1. ", prop = fp_text(font.family = font_family, bold = TRUE, font.size = 10)),
                     ftext("Study population characteristics and outcome completeness",
                           prop = fp_text(font.family = font_family, font.size = 10)))) |>
  body_add_par(value = "", style = "Normal") |> body_add_flextable(value = ft, align = "center") |>
  body_add_par(value = "", style = "Normal") |>
  body_add_fpar(fpar(ftext("Note. ", prop = fp_text(font.family = font_family, italic = TRUE, font.size = 8)),
                     ftext(table_note, prop = fp_text(font.family = font_family, font.size = 8))))
print(doc, target = file.path(tab_dir, "Table1_REVISED_84d.docx"))
flextable::save_as_image(ft, path = file.path(tab_dir, "Table1_REVISED_84d.png"), res = 200)

## ============================================================
## Validation
## ============================================================
val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "72_cohort_validation.csv"))
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_72.txt"))
if (!all(val$pass)) stop("Cohort validation failed - see 72_cohort_validation.csv")
log72("done: %d checks passed", nrow(val))
