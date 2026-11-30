# ---------------------------------------------------------------------------
# 66_mortality_timing_audit.R
#
# Descriptive audit of the timing of SINAN-recorded deaths in the primary
# mortality cohort, and feasibility of fixed-horizon (84- and 168-day)
# chikungunya-attributed mortality endpoints.
#
# Motivation: a co-author suggested restricting the mortality endpoint to
# deaths within 84 days of symptom onset (Cerqueira-Silva et al., Lancet
# Infect Dis 2024;24:504-13). This script only DESCRIBES death timing, date
# quality and outcome ascertainment. It does not refit any model, rerun
# g-computation, or change any manuscript output.
#
# Cohort: pm_build_cohorts() (primary_models_functions.R) - the mortality_H0
#   cohort of script 62 (N = 983,947; 1,050 chikungunya-attributed deaths) -
#   with the Gate 3.1 EVOLUCAO classes (script 38). Timing uses the original
#   cleaned dates (date_death - date_onset). event_date is NOT used because it
#   substitutes the notification date when onset is missing.
# Extra raw field: DT_DIGITA (date of FIRST data entry; the dictionary states it
#   is not updated when a record is edited), read from the raw CHIKBR zips with
#   script 02's file order, parser and filters, and row-aligned to the cleaned
#   file (alignment verified on five date columns).
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds
#         01_Data/sinan_chik_csv/CHIKBR15-25.csv.zip
#         03_Output/primary_models_H2_H0_final/validation/
#           cohort_reconciliation.csv, evolucao_mapping_check.csv (read only)
# Writes: 03_Output/mortality_timing_audit/{tables,figures,figure_data,legends,validation}/
# Runtime: ~3 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(lubridate)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")
source("02_Script/figure_revision_theme.R")   # theme_rev(), palette, save_figure(), fmt_int()

out_dir <- "03_Output/mortality_timing_audit"
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
fd_dir  <- file.path(out_dir, "figure_data")
leg_dir <- file.path(out_dir, "legends")
val_dir <- file.path(out_dir, "validation")
for (d in c(tab_dir, fig_dir, fd_dir, leg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_tab <- function(x, name, dir = tab_dir) readr::write_csv(x, file.path(dir, name), na = "")
log66 <- function(...) pm_log("66", ...)

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
raw_dir <- "01_Data/sinan_chik_csv"
sparse_deaths <- 10   # same sparse-cell threshold as the manuscript figures (script 64)

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(section = section, check = check, expected = e,
                                                   observed = o, pass = identical(e, o))
}

## k and n are recycled to a common length (ifelse() would otherwise return
## length(n) values when n is a scalar denominator).
pct <- function(k, n) {
  len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_)
}
qna <- function(x, p) { x <- x[!is.na(x)]; if (length(x)) as.numeric(stats::quantile(x, p, names = FALSE)) else NA_real_ }
## Wilson score interval, in percent.
wilson <- function(k, n, z = stats::qnorm(0.975)) {
  len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  p <- ifelse(n > 0, k / n, NA_real_)
  den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lo = ifelse(n > 0, 100 * pmax(0, ctr - half), NA_real_),
       hi = ifelse(n > 0, 100 * pmin(1, ctr + half), NA_real_))
}
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)

## ============================================================
## 1. Analytical cohort: reproduce the primary mortality cohort
## ============================================================
log66("building cohorts with pm_build_cohorts()")
co <- pm_build_cohorts(data_path)
co$hosp <- NULL; invisible(gc())
death_support <- pm_support(co$death)

add_check("1 cohort", "Eligible core-3 population", expected_counts$eligible, nrow(co$eligible))
add_check("1 cohort", "Primary mortality cohort N", expected_counts$death_n, nrow(co$death))
add_check("1 cohort", "Chikungunya-attributed deaths", expected_counts$death_events, sum(co$death$y))
recon62 <- readr::read_csv("03_Output/primary_models_H2_H0_final/validation/cohort_reconciliation.csv",
                           show_col_types = FALSE)
add_check("1 cohort", "Profile N equal script-62 reconciliation (Table 1)",
          recon62$observed[recon62$check == "Profile N match Table 1" & recon62$outcome == "death"],
          paste(death_support$n_cases, collapse = ","))
add_check("1 cohort", "Profile deaths equal script-62 reconciliation",
          recon62$observed[recon62$check == "Profile events match validated profile caches" & recon62$outcome == "death"],
          paste(death_support$n_events, collapse = ","))
evo62 <- readr::read_csv("03_Output/primary_models_H2_H0_final/validation/evolucao_mapping_check.csv",
                         show_col_types = FALSE)
evo_now <- dplyr::count(co$eligible, evolution, died_from_chik)
add_check("1 cohort", "EVOLUCAO x died_from_chik table equals script 62",
          paste(evo62$evolution, evo62$died_from_chik, evo62$n), paste(evo_now$evolution, evo_now$died_from_chik, evo_now$n))

## ---- 1a. Attach the original cleaned dates (same filter as pm_build_cohorts) ----
ind <- readRDS(data_path)
ind$row_id <- seq_len(nrow(ind))
date_cols <- c("date_notification", "date_onset", "date_investigation", "date_closure", "date_death")
el_dates <- ind |>
  dplyr::filter(
    is_confirmed_chik,
    lubridate::year(event_date) >= 2017,
    !is.na(age_years), age_years >= 0, age_years <= 100,
    sex %in% c("male", "female"),
    dplyr::if_all(dplyr::all_of(c("diabetes", "hypertension", "renal_disease")), ~ .x %in% c("no", "yes"))
  ) |>
  dplyr::select(row_id, dplyr::all_of(date_cols), clinical_form, source_year,
                chk_age = age_years, chk_sex = sex, chk_evolution = evolution,
                chk_died = died_from_chik, chk_uf = uf_residence)
same_rows <- nrow(el_dates) == nrow(co$eligible) &&
  identical(el_dates$chk_age, co$eligible$age_years) &&
  identical(el_dates$chk_sex, as.character(co$eligible$sex)) &&
  identical(el_dates$chk_evolution, co$eligible$evolution) &&
  identical(el_dates$chk_died, co$eligible$died_from_chik) &&
  identical(el_dates$chk_uf, as.character(co$eligible$uf_residence))
add_check("1 cohort", "Date-augmented cohort row-identical to pm_build_cohorts() eligible set", TRUE, same_rows)
if (!same_rows) stop("Date-augmented cohort does not align with pm_build_cohorts()")
cohort <- dplyr::bind_cols(co$eligible, dplyr::select(el_dates, -dplyr::starts_with("chk_")))
rm(el_dates); invisible(gc())

## ---- 1b. Raw first-entry date (DT_DIGITA) and per-file snapshot dates ----
## File list, order, date parser and event-date filter copied from script 02.
list_raw_files_02 <- function(year_start = 2015, year_end = 2025) {
  files <- list.files(raw_dir, pattern = "^CHIKBR\\d{2}\\.csv(\\.zip)?$", full.names = TRUE)
  tibble::tibble(path = files,
                 yy = as.integer(stringr::str_match(basename(files), "CHIKBR(\\d{2})")[, 2]),
                 is_zip = grepl("\\.zip$", files)) |>
    dplyr::mutate(year = ifelse(yy >= 50, 1900 + yy, 2000 + yy)) |>
    dplyr::filter(year >= year_start, year <= year_end) |>
    dplyr::arrange(year, dplyr::desc(is_zip)) |>
    dplyr::distinct(year, .keep_all = TRUE)
}
raw_index <- list_raw_files_02()
add_check("1 cohort", "Raw yearly files 2015-2025 present", paste(2015:2025, collapse = ","),
          paste(raw_index$year, collapse = ","))
raw_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "DT_INVEST", "DT_ENCERRA", "DT_OBITO", "DT_DIGITA")
read_raw_dates <- function(path) {
  inside <- sub("\\.zip$", "", basename(path))
  dt <- suppressWarnings(if (grepl("\\.zip$", path)) {
    data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(path), shQuote(inside)), sep = ",",
                      encoding = "Latin-1", select = raw_cols, colClasses = "character",
                      showProgress = FALSE, fill = TRUE)
  } else {
    data.table::fread(path, sep = ",", encoding = "Latin-1", select = raw_cols,
                      colClasses = "character", showProgress = FALSE, fill = TRUE)
  })
  dt <- tibble::as_tibble(dt)
  for (cc in setdiff(raw_cols, names(dt))) dt[[cc]] <- NA_character_
  dt$raw_file <- basename(path)
  dt[, c(raw_cols, "raw_file")]
}
log66("reading raw date fields from %d files", nrow(raw_index))
raw <- dplyr::bind_rows(lapply(raw_index$path, read_raw_dates))
parse_date_02 <- function(x) suppressWarnings(as.Date(x))
raw <- raw |>
  dplyr::mutate(d_notif = parse_date_02(DT_NOTIFIC), d_onset = parse_date_02(DT_SIN_PRI),
                d_invest = parse_date_02(DT_INVEST), d_closure = parse_date_02(DT_ENCERRA),
                d_death = parse_date_02(DT_OBITO), d_entry = parse_date_02(DT_DIGITA)) |>
  dplyr::select(raw_file, dplyr::starts_with("d_"))

## File metadata. The local file date is when the zip was downloaded; dates after
## it are impossible and are excluded from the snapshot proxy (and counted).
inner_stamp <- function(p) {
  x <- tryCatch(system2("unzip", c("-l", shQuote(p)), stdout = TRUE), error = function(e) character())
  if (length(x) < 4) return(NA_character_)
  f <- strsplit(trimws(x[4]), "\\s+")[[1]]
  paste(f[2], f[3])
}
file_meta <- raw_index |>
  dplyr::transmute(raw_file = basename(path), file_year = as.integer(year),
                   md5 = unname(tools::md5sum(path)), size_bytes = file.info(path)$size,
                   local_file_date = as.Date(file.info(path)$mtime),
                   inner_csv_timestamp = vapply(path, inner_stamp, character(1), USE.NAMES = FALSE))
max_le <- function(x, cap) { x <- x[!is.na(x) & x <= cap]; if (length(x)) max(x) else as.Date(NA) }
snap <- raw |>
  dplyr::left_join(dplyr::select(file_meta, raw_file, local_file_date), by = "raw_file") |>
  dplyr::group_by(raw_file) |>
  dplyr::summarise(
    n_raw_rows = dplyr::n(),
    max_notification = max_le(d_notif, local_file_date[1]),
    max_onset = max_le(d_onset, local_file_date[1]),
    max_investigation = max_le(d_invest, local_file_date[1]),
    max_closure = max_le(d_closure, local_file_date[1]),
    max_entry = max_le(d_entry, local_file_date[1]),
    max_death = max_le(d_death, local_file_date[1]),
    n_dates_after_local_file_date = sum(d_notif > local_file_date[1], na.rm = TRUE) +
      sum(d_onset > local_file_date[1], na.rm = TRUE) + sum(d_invest > local_file_date[1], na.rm = TRUE) +
      sum(d_closure > local_file_date[1], na.rm = TRUE) + sum(d_entry > local_file_date[1], na.rm = TRUE) +
      sum(d_death > local_file_date[1], na.rm = TRUE),
    pct_entry_date_missing = 100 * mean(is.na(d_entry))) |>
  dplyr::mutate(snapshot_proxy = pmax(max_closure, max_entry, max_investigation, max_notification, na.rm = TRUE))

raw_kept <- raw |>
  dplyr::mutate(ev = dplyr::coalesce(d_onset, d_notif)) |>
  dplyr::filter(!is.na(ev), lubridate::year(ev) >= 2015, lubridate::year(ev) <= 2025)
rm(raw); invisible(gc())
aligned <- nrow(raw_kept) == nrow(ind) &&
  identical(raw_kept$d_onset, ind$date_onset) && identical(raw_kept$d_death, ind$date_death) &&
  identical(raw_kept$d_closure, ind$date_closure) && identical(raw_kept$d_notif, ind$date_notification) &&
  identical(raw_kept$d_invest, ind$date_investigation) &&
  identical(as.integer(sub("CHIKBR(\\d{2}).*", "20\\1", raw_kept$raw_file)), as.integer(ind$source_year))
add_check("1 cohort", "Raw DT_DIGITA rows aligned to cleaned file (5 dates + source year identical)", TRUE, aligned)
if (!aligned) stop("Raw extract does not align with the cleaned individual file")
extra <- tibble::tibble(row_id = seq_len(nrow(raw_kept)), date_entry = raw_kept$d_entry,
                        raw_file = raw_kept$raw_file)
rm(raw_kept, ind); invisible(gc())
cohort <- cohort |>
  dplyr::left_join(extra, by = "row_id") |>
  dplyr::left_join(dplyr::select(snap, raw_file, snapshot_proxy), by = "raw_file")
rm(extra); invisible(gc())
add_check("1 cohort", "Row count unchanged after joins", nrow(co$eligible), nrow(cohort))

## ============================================================
## 2. Timing variables and chronology flags
## ============================================================
uf_abbr <- c(`11` = "RO", `12` = "AC", `13` = "AM", `14` = "RR", `15` = "PA", `16` = "AP", `17` = "TO",
             `21` = "MA", `22` = "PI", `23` = "CE", `24` = "RN", `25` = "PB", `26` = "PE", `27` = "AL",
             `28` = "SE", `29` = "BA", `31` = "MG", `32` = "ES", `33` = "RJ", `35` = "SP", `41` = "PR",
             `42` = "SC", `43` = "RS", `50` = "MS", `51` = "MT", `52` = "GO", `53` = "DF")
region_levels <- c("North", "Northeast", "Southeast", "South", "Centre-West", "Unknown")
outcome_levels <- c("Cured (1)", "Chikungunya-attributed death (2)", "Other-cause death (3)",
                    "Death under investigation (4)", "Unknown outcome (9)", "Blank or unmapped outcome")
interval_levels <- c("Day 0", "Days 1–7", "Days 8–14", "Days 15–28", "Days 29–56", "Days 57–84",
                     "Days 85–168", "Days 169–364", "Days 365–728", "Days >728")
interval_of <- function(d) cut(d, breaks = c(-0.5, 0.5, 7.5, 14.5, 28.5, 56.5, 84.5, 168.5, 364.5, 728.5, Inf),
                               labels = interval_levels)
timing_cat_levels <- c("0–84 days", "85–168 days", ">168 days", "Missing or invalid timing")

cohort <- cohort |>
  dplyr::mutate(
    outcome_class = factor(dplyr::case_when(
      evolution %in% "cured" ~ outcome_levels[1],
      evolution %in% "death_chik" ~ outcome_levels[2],
      evolution %in% "death_other" ~ outcome_levels[3],
      evolution %in% "death_under_investigation" ~ outcome_levels[4],
      evolution %in% "unknown" ~ outcome_levels[5],
      TRUE ~ outcome_levels[6]), levels = outcome_levels),
    in_death_cohort = !is.na(died_from_chik),
    recorded_death = evolution %in% c("death_chik", "death_other", "death_under_investigation"),
    is_chik = evolution %in% "death_chik",
    is_other = evolution %in% "death_other",
    is_inv = evolution %in% "death_under_investigation",
    days_to_death = as.numeric(date_death - date_onset),
    timing_status = dplyr::case_when(
      !recorded_death ~ NA_character_,
      is.na(date_onset) & is.na(date_death) ~ "Missing onset and death dates",
      is.na(date_onset) ~ "Missing onset date",
      is.na(date_death) ~ "Missing death date",
      days_to_death < 0 ~ "Death before onset",
      TRUE ~ "Valid"),
    valid_timing = timing_status %in% "Valid",
    timing_cat = factor(dplyr::case_when(
      !recorded_death ~ NA_character_,
      !valid_timing ~ timing_cat_levels[4],
      days_to_death <= 84 ~ timing_cat_levels[1],
      days_to_death <= 168 ~ timing_cat_levels[2],
      TRUE ~ timing_cat_levels[3]), levels = timing_cat_levels),
    chik_valid = is_chik & valid_timing,
    chik_le84 = chik_valid & days_to_death <= 84,
    chik_85_168 = chik_valid & days_to_death > 84 & days_to_death <= 168,
    chik_gt168 = chik_valid & days_to_death > 168,
    calendar_year = as.integer(as.character(year)),
    state = dplyr::coalesce(unname(uf_abbr[as.character(uf_residence)]), "Unknown"),
    region = factor(dplyr::case_when(
      state == "Unknown" ~ "Unknown",
      substr(as.character(uf_residence), 1, 1) == "1" ~ "North",
      substr(as.character(uf_residence), 1, 1) == "2" ~ "Northeast",
      substr(as.character(uf_residence), 1, 1) == "3" ~ "Southeast",
      substr(as.character(uf_residence), 1, 1) == "4" ~ "South",
      substr(as.character(uf_residence), 1, 1) == "5" ~ "Centre-West",
      TRUE ~ "Unknown"), levels = region_levels),
    all_cases = factor("All profiles"),
    closure_days = as.numeric(date_closure - date_onset),
    potential_fu = as.numeric(snapshot_proxy - date_onset)
  )
add_check("2 timing", "Symptom-onset date missing in eligible cohort (event year = onset year if 0)",
          0, sum(is.na(cohort$date_onset)))
deaths <- dplyr::filter(cohort, recorded_death)
chik <- dplyr::filter(deaths, is_chik)
n_chik <- nrow(chik)
add_check("2 timing", "Recorded chikungunya-attributed deaths in eligible cohort", expected_counts$death_events, n_chik)

## ---- 2a. Date completeness and chronology, by outcome class (all eligible) ----
chron_summary <- function(d) {
  d |>
    dplyr::summarise(
      n = dplyr::n(),
      in_primary_mortality_cohort = sum(in_death_cohort),
      onset_date_missing = sum(is.na(date_onset)),
      death_date_present = sum(!is.na(date_death)),
      death_date_missing = sum(is.na(date_death)),
      notification_date_missing = sum(is.na(date_notification)),
      investigation_date_missing = sum(is.na(date_investigation)),
      closure_date_missing = sum(is.na(date_closure)),
      entry_date_missing = sum(is.na(date_entry)),
      death_before_onset = sum(days_to_death < 0, na.rm = TRUE),
      death_on_day0 = sum(days_to_death == 0, na.rm = TRUE),
      interval_gt84 = sum(days_to_death > 84, na.rm = TRUE),
      interval_gt168 = sum(days_to_death > 168, na.rm = TRUE),
      interval_gt365 = sum(days_to_death > 365, na.rm = TRUE),
      death_before_notification = sum(date_death < date_notification, na.rm = TRUE),
      death_before_investigation = sum(date_death < date_investigation, na.rm = TRUE),
      closure_before_death = sum(date_closure < date_death, na.rm = TRUE),
      first_entry_before_death = sum(date_entry < date_death, na.rm = TRUE),
      death_after_file_snapshot = sum(date_death > snapshot_proxy, na.rm = TRUE),
      notification_before_onset = sum(date_notification < date_onset, na.rm = TRUE),
      investigation_before_notification = sum(date_investigation < date_notification, na.rm = TRUE),
      closure_before_onset = sum(date_closure < date_onset, na.rm = TRUE))
}
chron_outcome <- dplyr::bind_rows(
  cohort |> dplyr::group_by(outcome_class, .drop = FALSE) |> chron_summary() |>
    dplyr::mutate(outcome_class = as.character(outcome_class)),
  cohort |> chron_summary() |> dplyr::mutate(outcome_class = "All eligible cases", .before = 1))
write_tab(chron_outcome, "02a_date_completeness_chronology_by_outcome.csv")

## ---- 2b. Same, for recorded deaths, by profile / age / year / region / state ----
strat_vars <- c(core_profile = "Profile", age_group = "Age group", calendar_year = "Calendar year",
                region = "Region", state = "State of residence")
completeness_by <- function(var, label) {
  cohort |>
    dplyr::group_by(stratum = .data[[var]], .drop = FALSE) |>
    dplyr::summarise(
      n_eligible = dplyr::n(),
      n_primary_mortality_cohort = sum(in_death_cohort),
      n_unresolved_outcome = sum(!in_death_cohort),
      n_under_investigation = sum(is_inv),
      n_unknown_outcome = sum(evolution %in% "unknown"),
      n_blank_outcome = sum(is.na(evolution)),
      n_chik_deaths = sum(is_chik),
      chik_valid_timing = sum(chik_valid),
      chik_missing_or_invalid_timing = sum(is_chik & !valid_timing),
      chik_day0 = sum(chik_valid & days_to_death == 0),
      chik_after_84 = sum(chik_valid & days_to_death > 84),
      chik_after_168 = sum(chik_gt168),
      chik_death_before_notification = sum(is_chik & date_death < date_notification, na.rm = TRUE),
      chik_closure_before_death = sum(is_chik & date_closure < date_death, na.rm = TRUE),
      chik_entry_date_available = sum(is_chik & !is.na(date_entry)),
      chik_first_entry_before_death = sum(is_chik & date_entry < date_death, na.rm = TRUE),
      n_other_cause_deaths = sum(is_other),
      other_missing_or_invalid_timing = sum(is_other & !valid_timing),
      investigation_missing_or_invalid_timing = sum(is_inv & !valid_timing),
      nondeath_with_death_date = sum(!recorded_death & !is.na(date_death))) |>
    dplyr::mutate(stratifier = label, stratum = as.character(stratum),
                  pct_unresolved_outcome = pct(n_unresolved_outcome, n_eligible), .before = 1) |>
    dplyr::relocate(stratifier, stratum)
}
completeness_strata <- purrr::imap_dfr(strat_vars, function(label, var) completeness_by(var, label))
write_tab(completeness_strata, "02b_date_completeness_by_profile_age_year_region_state.csv")

## ---- 2c. Day-0 deaths: does the pattern suggest default/imputed onset dates? ----
day0_pattern <- chik |>
  dplyr::filter(valid_timing) |>
  dplyr::mutate(group = dplyr::case_when(days_to_death == 0 ~ "Day 0", days_to_death <= 7 ~ "Days 1–7",
                                         TRUE ~ "Days >7")) |>
  dplyr::group_by(group) |>
  dplyr::summarise(
    n = dplyr::n(),
    onset_equals_notification = sum(date_onset == date_notification),
    notification_on_or_after_death = sum(date_notification >= date_death),
    onset_notification_death_same_day = sum(date_onset == date_notification & date_death == date_onset),
    hospitalised_yes = sum(hospitalised %in% "yes"),
    hospitalised_no = sum(hospitalised %in% "no"),
    hospitalised_unknown_or_missing = sum(!hospitalised %in% c("yes", "no"))) |>
  dplyr::mutate(pct_onset_equals_notification = pct(onset_equals_notification, n),
                pct_notification_on_or_after_death = pct(notification_on_or_after_death, n),
                pct_hospitalised_yes = pct(hospitalised_yes, n))
write_tab(day0_pattern, "02c_day0_deaths_recording_pattern.csv")

## ---- 2c-bis. Onset-to-notification gap by timing category ----
## A long gap between onset and notification (often with notification after the
## death) is a marker of retrospective notification or an imprecise onset date.
gap_by_timing <- chik |>
  dplyr::filter(valid_timing) |>
  dplyr::mutate(timing_group = ifelse(days_to_death <= 84, "Died within 84 days", "Died after day 84"),
                gap = as.numeric(date_notification - date_onset)) |>
  dplyr::group_by(timing_group) |>
  dplyr::summarise(n = dplyr::n(), median_onset_to_notification_days = qna(gap, 0.5),
                   q1_gap = qna(gap, 0.25), q3_gap = qna(gap, 0.75),
                   n_gap_gt28 = sum(gap > 28), n_gap_gt84 = sum(gap > 84),
                   n_notified_after_death = sum(date_notification > date_death)) |>
  dplyr::mutate(pct_gap_gt28 = pct(n_gap_gt28, n), pct_gap_gt84 = pct(n_gap_gt84, n),
                pct_notified_after_death = pct(n_notified_after_death, n))
write_tab(gap_by_timing, "02e_onset_to_notification_gap_by_timing.csv")

## ---- 2d. Review list: chikungunya deaths >84 days or with invalid timing ----
## No exact dates, ages or municipalities are written (aggregate-safe fields only).
review_list <- chik |>
  dplyr::filter(!valid_timing | days_to_death > 84) |>
  dplyr::transmute(
    timing_status, interval_days = days_to_death,
    review_flag = dplyr::case_when(!valid_timing ~ "Invalid: death before onset or missing date",
                                   days_to_death > 365 ~ "Implausible for acute-phase death (>365 d): review",
                                   days_to_death > 168 ~ "Unusually long (>168 d): review, retained",
                                   TRUE ~ "Late (85–168 d): retained"),
    onset_to_notification_days = as.numeric(date_notification - date_onset),
    notification_to_death_days = as.numeric(date_death - date_notification),
    death_to_closure_days = as.numeric(date_closure - date_death),
    first_entry_before_death = date_entry < date_death,
    file_year = as.integer(sub("CHIKBR(\\d{2}).*", "20\\1", raw_file)),
    onset_year = calendar_year, core_profile, age_group, clinical_form, hospitalised) |>
  dplyr::arrange(dplyr::desc(interval_days))
write_tab(review_list, "02d_review_list_late_or_invalid_chik_deaths.csv")

## ============================================================
## 3. Overall distribution of time to death
## ============================================================
class_label <- c(death_chik = "Chikungunya-attributed death (EVOLUCAO 2)",
                 death_other = "Other-cause death (EVOLUCAO 3)",
                 death_under_investigation = "Death under investigation (EVOLUCAO 4)",
                 all = "All recorded deaths (EVOLUCAO 2-4)")
deaths_of <- function(cl) if (cl == "all") deaths else dplyr::filter(deaths, evolution == cl)
timing_stats <- function(v) {
  n <- length(v)
  tibble::tibble(n_valid_timing = n,
                 mean_days = if (n) mean(v) else NA_real_, sd_days = if (n > 1) stats::sd(v) else NA_real_,
                 median_days = qna(v, 0.5), q1_days = qna(v, 0.25), q3_days = qna(v, 0.75),
                 min_days = if (n) min(v) else NA_real_, max_days = if (n) max(v) else NA_real_,
                 p90_days = qna(v, 0.90), p95_days = qna(v, 0.95), p99_days = qna(v, 0.99))
}
overall_summary <- purrr::map_dfr(names(class_label), function(cl) {
  d <- deaths_of(cl); v <- d$days_to_death[d$valid_timing]; n_all <- nrow(d)
  dplyr::bind_cols(
    tibble::tibble(death_class = class_label[[cl]],
                   in_primary_mortality_cohort = dplyr::case_when(cl == "death_chik" ~ "Yes (events)",
                                                                  cl == "death_other" ~ "Yes (non-events)",
                                                                  cl == "death_under_investigation" ~ "No (excluded, unresolved)",
                                                                  TRUE ~ "Partly"),
                   n_recorded_deaths = n_all,
                   n_missing_onset = sum(d$timing_status %in% c("Missing onset date", "Missing onset and death dates")),
                   n_missing_death_date = sum(d$timing_status %in% c("Missing death date", "Missing onset and death dates")),
                   n_death_before_onset = sum(d$timing_status %in% "Death before onset")),
    timing_stats(v),
    tibble::tibble(n_day0 = sum(v == 0),
                   n_within_84 = sum(v <= 84), n_after_84 = sum(v > 84),
                   pct_after_84_of_valid = pct(sum(v > 84), length(v)),
                   pct_after_84_of_all_recorded = pct(sum(v > 84), n_all),
                   n_after_168 = sum(v > 168),
                   pct_after_168_of_valid = pct(sum(v > 168), length(v)),
                   pct_after_168_of_all_recorded = pct(sum(v > 168), n_all)))
})
write_tab(overall_summary, "03a_overall_timing_summary_by_death_class.csv")

interval_table <- function(d) {
  n_all <- nrow(d); v <- d$days_to_death[d$valid_timing]; n_v <- length(v)
  tibble::tibble(interval = interval_levels, n = as.integer(table(interval_of(v)))) |>
    dplyr::mutate(pct_of_valid = pct(n, n_v), pct_of_all_recorded = pct(n, n_all),
                  cum_n = cumsum(n), cum_pct_of_valid = pct(cum_n, n_v),
                  cum_pct_of_all_recorded = pct(cum_n, n_all)) |>
    dplyr::bind_rows(tibble::tibble(interval = "Missing or invalid dates", n = n_all - n_v,
                                    pct_of_all_recorded = pct(n_all - n_v, n_all))) |>
    dplyr::mutate(denominator_valid = n_v, denominator_all_recorded = n_all)
}
intervals_chik <- interval_table(chik)
write_tab(intervals_chik, "03b_interval_distribution_chik_deaths.csv")

threshold_table <- function(d, thresholds = c(28, 56, 84, 90, 168, 365)) {
  n_all <- nrow(d); v <- d$days_to_death[d$valid_timing]; n_v <- length(v); n_u <- n_all - n_v
  purrr::map_dfr(thresholds, function(t) {
    k <- sum(v <= t); ci <- wilson(k, n_v)
    tibble::tibble(threshold_days = t, n_within = k,
                   pct_within_of_valid = pct(k, n_v), pct_within_of_valid_lo95 = ci$lo, pct_within_of_valid_hi95 = ci$hi,
                   pct_within_of_all_recorded = pct(k, n_all),
                   bound_lower_pct = pct(k, n_all), bound_upper_pct = pct(k + n_u, n_all),
                   n_after = n_v - k, pct_after_of_valid = pct(n_v - k, n_v),
                   pct_after_of_all_recorded = pct(n_v - k, n_all),
                   n_valid_timing = n_v, n_all_recorded = n_all, n_unknown_or_invalid_timing = n_u)
  })
}
thresholds_chik <- threshold_table(chik)
write_tab(thresholds_chik, "03c_cumulative_thresholds_chik_deaths.csv")

## ============================================================
## 4. Differences by profile, age group, calendar year, region
## ============================================================
timing_by <- function(var) {
  cohort |>
    dplyr::group_by(stratum = .data[[var]], .drop = FALSE) |>
    dplyr::summarise(
      n_mortality_cohort = sum(in_death_cohort),
      n_chik_deaths = sum(is_chik),
      n_valid_timing = sum(chik_valid),
      median_days = qna(days_to_death[chik_valid], 0.50),
      q1_days = qna(days_to_death[chik_valid], 0.25),
      q3_days = qna(days_to_death[chik_valid], 0.75),
      n_within_84 = sum(chik_le84), n_85_168 = sum(chik_85_168), n_after_168 = sum(chik_gt168)) |>
    dplyr::mutate(
      stratum = as.character(stratum),
      n_missing_or_invalid_timing = n_chik_deaths - n_valid_timing,
      n_after_84 = n_85_168 + n_after_168,
      pct_after_84_of_valid = pct(n_after_84, n_valid_timing),
      pct_after_84_of_valid_lo95 = wilson(n_after_84, n_valid_timing)$lo,
      pct_after_84_of_valid_hi95 = wilson(n_after_84, n_valid_timing)$hi,
      pct_within_84_of_all_recorded = pct(n_within_84, n_chik_deaths),
      sparse_flag = dplyr::case_when(n_chik_deaths == 0 ~ "No deaths",
                                     n_chik_deaths < sparse_deaths ~ "Sparse (<10 deaths): do not interpret proportions",
                                     n_after_84 < 5 ~ "Few late deaths (<5): proportions imprecise",
                                     TRUE ~ "")) |>
    dplyr::relocate(stratum, n_mortality_cohort, n_chik_deaths, n_valid_timing, n_missing_or_invalid_timing)
}
by_profile <- dplyr::bind_rows(timing_by("core_profile"), timing_by("all_cases")) |>
  dplyr::mutate(share_of_valid_deaths_pct = pct(n_valid_timing, sum(chik$valid_timing)),
                share_of_deaths_after_84_pct = pct(n_after_84, sum(chik$valid_timing & chik$days_to_death > 84)),
                concentration_ratio_after_84 = share_of_deaths_after_84_pct / share_of_valid_deaths_pct) |>
  dplyr::rename(core_profile = stratum)
write_tab(by_profile, "04a_timing_by_profile.csv")

chik_v <- dplyr::filter(chik, valid_timing)
group_defs <- c(`CKD-containing profiles` = "ckd", `DM-containing profiles` = "dm", `HTN-containing profiles` = "htn")
by_condition_group <- purrr::imap_dfr(group_defs, function(var, nm) {
  g <- chik_v[[var]] == 1; late <- chik_v$days_to_death > 84
  ft <- stats::fisher.test(matrix(c(sum(late & g), sum(!late & g), sum(late & !g), sum(!late & !g)), 2))
  k <- c(sum(late & g), sum(late & !g)); n <- c(sum(g), sum(!g)); ci <- wilson(k, n)
  tibble::tibble(grouping = nm, contains_condition = c("Yes", "No"), n_valid_deaths = n, n_after_84 = k,
                 pct_after_84 = pct(k, n), pct_after_84_lo95 = ci$lo, pct_after_84_hi95 = ci$hi,
                 share_of_valid_deaths_pct = pct(n, nrow(chik_v)), share_of_deaths_after_84_pct = pct(k, sum(late)),
                 n_after_168 = c(sum(chik_v$days_to_death > 168 & g), sum(chik_v$days_to_death > 168 & !g)),
                 unadjusted_fisher_or = c(unname(ft$estimate), NA), unadjusted_fisher_p = c(ft$p.value, NA),
                 note = "Unadjusted, descriptive; few late deaths - not an adjusted association")
})
write_tab(by_condition_group, "04b_late_deaths_by_condition_group.csv")

by_age <- timing_by("age_group") |> dplyr::rename(age_group = stratum)
by_year <- timing_by("calendar_year") |> dplyr::rename(calendar_year = stratum)
by_region <- timing_by("region") |> dplyr::rename(region = stratum)
write_tab(by_age, "04c_timing_by_age_group.csv")
write_tab(by_year, "04d_timing_by_calendar_year.csv")
write_tab(by_region, "04e_timing_by_region.csv")

## ============================================================
## 5. Chikungunya-attributed vs other-cause deaths
## ============================================================
cmp_intervals <- purrr::map_dfr(names(class_label), function(cl)
  interval_table(deaths_of(cl)) |> dplyr::mutate(death_class = class_label[[cl]], .before = 1))
cmp_thresholds <- purrr::map_dfr(names(class_label), function(cl)
  threshold_table(deaths_of(cl)) |> dplyr::mutate(death_class = class_label[[cl]], .before = 1))
write_tab(cmp_intervals, "05a_interval_distribution_by_death_class.csv")
write_tab(cmp_thresholds, "05b_cumulative_thresholds_by_death_class.csv")

valid_deaths <- dplyr::filter(deaths, valid_timing)
share_scheme <- function(lab_fun, scheme) {
  valid_deaths |>
    dplyr::mutate(interval = lab_fun(days_to_death)) |>
    dplyr::group_by(interval, .drop = FALSE) |>
    dplyr::summarise(n_chik = sum(is_chik), n_other = sum(is_other), n_investigation = sum(is_inv)) |>
    dplyr::mutate(scheme = scheme, interval = as.character(interval),
                  chik_share_of_attributed_pct = pct(n_chik, n_chik + n_other),
                  chik_share_lo95 = wilson(n_chik, n_chik + n_other)$lo,
                  chik_share_hi95 = wilson(n_chik, n_chik + n_other)$hi,
                  chik_share_incl_investigation_pct = pct(n_chik, n_chik + n_other + n_investigation),
                  sparse_flag = ifelse(n_chik + n_other < sparse_deaths, "Sparse (<10 attributed deaths)", "")) |>
    dplyr::relocate(scheme)
}
coarse_of <- function(d) cut(d, c(-0.5, 28.5, 84.5, Inf), labels = c("Days 0–28", "Days 29–84", "Days >84"))
chik_share <- dplyr::bind_rows(share_scheme(interval_of, "Ten intervals"), share_scheme(coarse_of, "Three windows"))
write_tab(chik_share, "05c_chik_share_of_recorded_deaths_by_interval.csv")

## ============================================================
## 6. Feasibility of fixed-horizon endpoints
## ============================================================
## ---- 6a. Data extraction / administrative observation limits per file ----
eligible_by_file <- cohort |>
  dplyr::group_by(raw_file) |>
  dplyr::summarise(n_eligible = dplyr::n(), latest_onset_eligible = max(date_onset, na.rm = TRUE),
                   min_potential_followup_days = min(potential_fu, na.rm = TRUE))
extraction <- file_meta |>
  dplyr::left_join(snap, by = "raw_file") |>
  dplyr::left_join(eligible_by_file, by = "raw_file") |>
  dplyr::mutate(snapshot_lag_after_file_year_end_days = as.numeric(snapshot_proxy - as.Date(paste0(file_year, "-12-31"))),
                used_in_cohort = dplyr::coalesce(n_eligible, 0L) > 0)
write_tab(extraction, "06a_data_extraction_snapshot_by_file.csv")

followup_by_year <- cohort |>
  dplyr::group_by(calendar_year) |>
  dplyr::summarise(n_eligible = dplyr::n(), latest_onset = max(date_onset, na.rm = TRUE),
                   earliest_snapshot_proxy = min(snapshot_proxy, na.rm = TRUE),
                   min_potential_followup_days = min(potential_fu, na.rm = TRUE),
                   median_potential_followup_days = stats::median(potential_fu, na.rm = TRUE),
                   n_potential_followup_lt84 = sum(potential_fu < 84, na.rm = TRUE),
                   n_potential_followup_lt168 = sum(potential_fu < 168, na.rm = TRUE),
                   n_potential_followup_missing = sum(is.na(potential_fu)))
write_tab(followup_by_year, "06b_potential_followup_by_onset_year.csv")

closure_summary <- function(d) {
  d |> dplyr::summarise(
    n_cured = dplyr::n(),
    closure_missing = sum(is.na(date_closure)),
    closure_before_onset = sum(closure_days < 0, na.rm = TRUE),
    median_closure_days_after_onset = qna(closure_days, 0.5),
    q1_closure_days = qna(closure_days, 0.25), q3_closure_days = qna(closure_days, 0.75),
    p90_closure_days = qna(closure_days, 0.90),
    median_closure_days_after_notification = qna(as.numeric(date_closure - date_notification), 0.5),
    n_closed_within_60_days_of_notification = sum(as.numeric(date_closure - date_notification) <= 60, na.rm = TRUE),
    n_closure_ge84 = sum(closure_days >= 84, na.rm = TRUE),
    n_closure_ge168 = sum(closure_days >= 168, na.rm = TRUE)) |>
    dplyr::mutate(pct_closed_within_60_days_of_notification = pct(n_closed_within_60_days_of_notification, n_cured),
                  pct_closure_ge84 = pct(n_closure_ge84, n_cured), pct_closure_ge168 = pct(n_closure_ge168, n_cured))
}
cured <- dplyr::filter(cohort, evolution %in% "cured")
closure_by_year <- dplyr::bind_rows(
  cured |> dplyr::group_by(calendar_year) |> closure_summary() |> dplyr::mutate(calendar_year = as.character(calendar_year)),
  cured |> closure_summary() |> dplyr::mutate(calendar_year = "All years", .before = 1))
write_tab(closure_by_year, "06c_closure_timing_cured_cases_by_year.csv")

update_evidence <- purrr::map_dfr(c(names(class_label), "chik_after_84"), function(cl) {
  d <- if (cl == "chik_after_84") dplyr::filter(chik, valid_timing, days_to_death > 84) else deaths_of(cl)
  gap <- as.numeric(d$date_death - d$date_entry)
  tibble::tibble(
    death_class = if (cl == "chik_after_84") "Chikungunya-attributed deaths >84 days" else class_label[[cl]],
    n = nrow(d),
    first_entry_date_available = sum(!is.na(d$date_entry)),
    first_entry_before_death = sum(gap > 0, na.rm = TRUE),
    pct_first_entry_before_death_of_available = pct(sum(gap > 0, na.rm = TRUE), sum(!is.na(d$date_entry))),
    median_days_first_entry_to_death = qna(gap[gap > 0], 0.5),
    closure_date_available = sum(!is.na(d$date_closure)),
    closure_before_death = sum(d$date_closure < d$date_death, na.rm = TRUE),
    median_days_death_to_closure = qna(as.numeric(d$date_closure - d$date_death), 0.5),
    death_after_file_snapshot = sum(d$date_death > d$snapshot_proxy, na.rm = TRUE),
    death_in_year_after_onset_year = sum(lubridate::year(d$date_death) > lubridate::year(d$date_onset), na.rm = TRUE))
})
write_tab(update_evidence, "06d_record_update_evidence.csv")

death_year_cross <- deaths |>
  dplyr::filter(!is.na(date_death)) |>
  dplyr::count(death_class = as.character(outcome_class), onset_year = calendar_year,
               death_year = lubridate::year(date_death)) |>
  tidyr::pivot_wider(names_from = death_year, values_from = n, values_fill = 0, names_prefix = "death_")
write_tab(death_year_cross, "06e_onset_year_by_death_year.csv")

resolution_month <- cohort |>
  dplyr::filter(calendar_year >= 2024) |>
  dplyr::mutate(onset_month = format(date_onset, "%Y-%m")) |>
  dplyr::group_by(onset_month) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_unresolved_outcome = sum(!in_death_cohort),
                   n_cured = sum(evolution %in% "cured"), n_chik_deaths = sum(is_chik),
                   n_other_cause_deaths = sum(is_other), n_under_investigation = sum(is_inv),
                   n_closure_missing = sum(is.na(date_closure)),
                   min_potential_followup_days = min(potential_fu, na.rm = TRUE)) |>
  dplyr::mutate(pct_unresolved_outcome = pct(n_unresolved_outcome, n_eligible),
                pct_closure_missing = pct(n_closure_missing, n_eligible))
write_tab(resolution_month, "06f_outcome_resolution_by_onset_month_2024_2025.csv")

## ---- 6b. Candidate endpoint definitions (original outcome untouched) ----
classify_endpoint <- function(d, H, strict) {
  fixed <- is.finite(H); ev <- d$evolution; vt <- d$valid_timing; dd <- d$days_to_death
  dplyr::case_when(
    is.na(ev) ~ "Unresolved: outcome blank or unmapped",
    ev == "unknown" ~ "Unresolved: outcome unknown (EVOLUCAO 9)",
    ev == "death_chik" & !fixed ~ "Event: chikungunya-attributed death",
    ev == "death_chik" & !vt ~ "Unresolved: chikungunya-attributed death, missing or invalid timing",
    ev == "death_chik" & dd <= H ~ "Event: chikungunya-attributed death within horizon",
    ev == "death_chik" ~ "Non-event by horizon: chikungunya-attributed death after horizon",
    ev == "death_under_investigation" & fixed & vt & dd > H ~ "Non-event by horizon: death after horizon, attribution pending",
    ev == "death_under_investigation" ~ "Unresolved: death under investigation (EVOLUCAO 4)",
    ev == "death_other" & fixed & vt & dd <= H ~ "Non-event: other-cause death within horizon (competing event)",
    ev == "death_other" & fixed & vt ~ "Non-event by horizon: other-cause death after horizon",
    ev == "death_other" ~ "Non-event: other-cause death (competing event)",
    ev == "cured" & fixed & is.na(d$potential_fu) ~ "Unresolved: potential follow-up unknown",
    ev == "cured" & fixed & d$potential_fu < H ~ "Unresolved: insufficient potential follow-up before data snapshot",
    ev == "cured" & strict & is.na(d$date_closure) ~ "Unresolved: cured, closure date missing",
    ev == "cured" & strict & d$closure_days < H ~ "Unresolved: cured, case closed before horizon",
    ev == "cured" ~ "Non-event: cured",
    TRUE ~ "UNCLASSIFIED")
}
endpoint_defs <- tibble::tribble(
  ~definition, ~description, ~horizon_days, ~strict_followup,
  "D1_unrestricted", "1. Original: SINAN-recorded chikungunya-attributed death, no time limit (primary analysis)", Inf, FALSE,
  "D2_84d", "2. Chikungunya-attributed death within 84 days of symptom onset", 84, FALSE,
  "D3_168d", "3. Chikungunya-attributed death within 168 days of symptom onset", 168, FALSE,
  "D2s_84d_documented_followup", "Feasibility diagnostic: as 2, but a cured case counts as a non-event only if its closure date is >=84 days after onset", 84, TRUE,
  "D3s_168d_documented_followup", "Feasibility diagnostic: as 3, but a cured case counts as a non-event only if its closure date is >=168 days after onset", 168, TRUE)
for (i in seq_len(nrow(endpoint_defs)))
  cohort[[paste0("ep_", endpoint_defs$definition[i])]] <- classify_endpoint(cohort, endpoint_defs$horizon_days[i],
                                                                              endpoint_defs$strict_followup[i])
ep_cols <- paste0("ep_", endpoint_defs$definition)
ep_y <- function(cat) ifelse(startsWith(cat, "Event"), 1L, ifelse(startsWith(cat, "Non-event"), 0L, NA_integer_))

ep_long <- purrr::map_dfr(seq_len(nrow(endpoint_defs)), function(i) {
  col <- ep_cols[i]
  dplyr::bind_rows(
    cohort |> dplyr::count(core_profile = as.character(core_profile), category = .data[[col]]),
    cohort |> dplyr::count(category = .data[[col]]) |> dplyr::mutate(core_profile = "All profiles")) |>
    dplyr::mutate(definition = endpoint_defs$definition[i], .before = 1)
}) |>
  dplyr::mutate(outcome_status = dplyr::case_when(startsWith(category, "Event") ~ "Event",
                                                  startsWith(category, "Non-event") ~ "Non-event",
                                                  TRUE ~ "Unresolved (excluded)"))
write_tab(ep_long, "06g_endpoint_feasibility_long.csv")

profile_order <- c("All profiles", core_profile_levels)
ep_summary <- ep_long |>
  dplyr::group_by(definition, core_profile) |>
  dplyr::summarise(
    n_eligible = sum(n),
    n_analysed = sum(n[outcome_status != "Unresolved (excluded)"]),
    n_events = sum(n[outcome_status == "Event"]),
    n_nonevents = sum(n[outcome_status == "Non-event"]),
    nonevent_cured = sum(n[category == "Non-event: cured"]),
    nonevent_chik_death_after_horizon = sum(n[category == "Non-event by horizon: chikungunya-attributed death after horizon"]),
    nonevent_competing_other_cause_death = sum(n[grepl("other-cause death.*competing", category)]),
    nonevent_other_cause_death_after_horizon = sum(n[category == "Non-event by horizon: other-cause death after horizon"]),
    nonevent_death_after_horizon_attribution_pending = sum(n[category == "Non-event by horizon: death after horizon, attribution pending"]),
    n_unresolved = sum(n[outcome_status == "Unresolved (excluded)"]),
    unresolved_outcome_unknown_or_blank = sum(n[grepl("outcome unknown|outcome blank", category)]),
    unresolved_under_investigation = sum(n[category == "Unresolved: death under investigation (EVOLUCAO 4)"]),
    unresolved_chik_death_timing = sum(n[grepl("missing or invalid timing", category)]),
    unresolved_insufficient_potential_followup = sum(n[grepl("potential follow-up", category)]),
    unresolved_cured_closed_before_horizon = sum(n[category == "Unresolved: cured, case closed before horizon"]),
    unresolved_cured_closure_missing = sum(n[category == "Unresolved: cured, closure date missing"]),
    n_unclassified = sum(n[category == "UNCLASSIFIED"])) |>
  dplyr::ungroup() |>
  dplyr::left_join(endpoint_defs, by = "definition") |>
  dplyr::group_by(core_profile) |>
  dplyr::mutate(events_unrestricted = n_events[definition == "D1_unrestricted"],
                analysed_unrestricted = n_analysed[definition == "D1_unrestricted"]) |>
  dplyr::ungroup() |>
  dplyr::mutate(events_lost_vs_unrestricted = events_unrestricted - n_events,
                pct_events_lost_vs_unrestricted = pct(events_lost_vs_unrestricted, events_unrestricted),
                change_in_analysed_n_vs_unrestricted = n_analysed - analysed_unrestricted,
                crude_risk_per_10000 = 1e4 * n_events / n_analysed,
                sparse_flag = ifelse(n_events < sparse_deaths, "Sparse (<10 events)", ""),
                definition = factor(definition, levels = endpoint_defs$definition),
                core_profile = factor(core_profile, levels = profile_order)) |>
  dplyr::arrange(definition, core_profile) |>
  dplyr::relocate(definition, description, horizon_days, strict_followup, core_profile)
write_tab(ep_summary, "06h_endpoint_feasibility_summary.csv")

## Endpoint checks
y_d1 <- ep_y(cohort$ep_D1_unrestricted)
add_check("6 endpoints", "D1 reproduces primary outcome row by row", TRUE,
          identical(y_d1[cohort$in_death_cohort], co$death$y) && all(is.na(y_d1[!cohort$in_death_cohort])))
ov <- dplyr::filter(ep_summary, core_profile == "All profiles")
for (i in seq_len(nrow(ov))) {
  add_check("6 endpoints", paste(ov$definition[i], "- categories partition eligible cohort"),
            expected_counts$eligible, ov$n_analysed[i] + ov$n_unresolved[i])
  add_check("6 endpoints", paste(ov$definition[i], "- no unclassified records"), 0, ov$n_unclassified[i])
  add_check("6 endpoints", paste(ov$definition[i], "- profile rows sum to overall (analysed, events)"),
            paste(ov$n_analysed[i], ov$n_events[i]),
            paste(sum(ep_summary$n_analysed[ep_summary$definition == ov$definition[i] & ep_summary$core_profile != "All profiles"]),
                  sum(ep_summary$n_events[ep_summary$definition == ov$definition[i] & ep_summary$core_profile != "All profiles"])))
  if (is.finite(ov$horizon_days[i]))
    add_check("6 endpoints", paste(ov$definition[i], "- events + late reclassified + unresolved timing = recorded chik deaths"),
              n_chik, ov$n_events[i] + ov$nonevent_chik_death_after_horizon[i] + ov$unresolved_chik_death_timing[i])
}
ev_ <- setNames(ov$n_events, as.character(ov$definition))
add_check("6 endpoints", "D1 analysed N and events equal primary cohort",
          paste(expected_counts$death_n, expected_counts$death_events),
          paste(ov$n_analysed[ov$definition == "D1_unrestricted"], ev_[["D1_unrestricted"]]))
add_check("6 endpoints", "Events nested: 84d <= 168d <= unrestricted", TRUE,
          ev_[["D2_84d"]] <= ev_[["D3_168d"]] && ev_[["D3_168d"]] <= ev_[["D1_unrestricted"]])

## ============================================================
## 7. Figures
## ============================================================
log66("drawing figures")
tcol <- c("0–84 days" = "#1F5FA8", "85–168 days" = "#E69F00", ">168 days" = "#8C2D04",
          "Missing or invalid timing" = "#BDBDBD")
ccol <- c(chik = "#1F5FA8", other = "#CC79A7")
bs <- 7
vc <- chik_v$days_to_death
n_vc <- length(vc); n_bad <- n_chik - n_vc
med <- qna(vc, 0.5); q1 <- qna(vc, 0.25); q3 <- qna(vc, 0.75)
cum_at <- function(v, t) 100 * mean(v <= t)
x_max_all <- max(28, ceiling(max(valid_deaths$days_to_death[valid_deaths$evolution %in% c("death_chik", "death_other")]) / 28) * 28)

bin_counts <- function(x, breaks) {
  tibble::tibble(bin_lo = utils::head(breaks, -1), bin_hi = breaks[-1]) |>
    dplyr::mutate(n = purrr::map2_int(bin_lo, bin_hi, function(lo, hi)
                    sum(if (lo == 0) x >= 0 & x <= hi else x > lo & x <= hi)),
                  bin_label = ifelse(bin_lo == 0, paste0("0–", bin_hi), paste0(bin_lo + 1, "–", bin_hi)))
}
## Panel A: weekly right-closed bins; first bin [0, 7] includes day 0.
a_main <- bin_counts(vc, seq(0, 168, 7)) |>
  dplyr::mutate(segment = "Days 0–168", timing_cat = ifelse(bin_hi <= 84, "0–84 days", "85–168 days"))
n_tail <- sum(vc > 168)
tail_hi <- max(196, ceiling(max(vc) / 28) * 28)
a_tail <- bin_counts(vc, seq(168, tail_hi, 7)) |> dplyr::mutate(segment = "Beyond 168 days", timing_cat = ">168 days")
a_data <- dplyr::bind_rows(a_main, a_tail)
readr::write_csv(a_data, file.path(fd_dir, "fig_main_panelA_histogram_bins.csv"))
add_check("7 figures", "Panel A bins (main + tail) sum to valid-timing chik deaths", n_vc, sum(a_data$n))

ymax_a <- max(a_main$n)
p_a_main <- ggplot(a_main) +
  geom_rect(aes(xmin = bin_lo, xmax = bin_hi, ymin = 0, ymax = n, fill = timing_cat), colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = c(84, 168), linetype = "22", linewidth = 0.3, colour = ink_soft) +
  annotate("text", x = c(84, 168), y = ymax_a * 1.06, label = c("84 d", "168 d"), hjust = 1.08, vjust = 0,
           size = 2.2, colour = ink_soft, family = "Arial") +
  annotate("label", x = 89, y = ymax_a * 0.93, hjust = 0, vjust = 1, size = 2.3, family = "Arial", colour = ink,
           lineheight = 1.05, fill = "white", linewidth = 0, border.colour = NA, label.padding = unit(0.6, "mm"),
           label = sprintf("Median %s days\nIQR %s–%s days\n%s%% within 84 days\n%s%% within 168 days\nDay 0: %d deaths",
                           f1(med, 0), f1(q1, 0), f1(q3, 0), f1(cum_at(vc, 84)), f1(cum_at(vc, 168)), sum(vc == 0))) +
  scale_x_continuous(breaks = seq(0, 168, 28), limits = c(0, 168), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = tcol, guide = "none") +
  labs(tag = "A", title = "Time from symptom onset to death",
       subtitle = sprintf("Chikungunya-attributed deaths with valid dates\n(n = %s); weekly bins", fmt_int(n_vc)),
       x = "Days from symptom onset to death", y = "Deaths per weekly bin") +
  theme_rev(bs) + tag_theme + theme(panel.grid.major.x = element_blank(),
                                    panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))
p_a_tail <- ggplot(a_tail) +
  geom_rect(aes(xmin = bin_lo, xmax = bin_hi, ymin = 0, ymax = n, fill = timing_cat), colour = "white", linewidth = 0.15) +
  scale_x_continuous(breaks = seq(168, tail_hi, 28), limits = c(168, tail_hi), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(breaks = function(l) seq(0, max(1, ceiling(l[2])), by = 1),
                     limits = c(0, max(2, max(a_tail$n) + 1)), expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = tcol, guide = "none") +
  annotate("text", x = (168 + tail_hi) / 2, y = max(2, max(a_tail$n) + 1) * 0.96, vjust = 1, size = 2.2,
           family = "Arial", colour = ink_soft,
           label = if (n_tail > 0) sprintf("n = %d\nmax %s d", n_tail, f1(max(vc), 0)) else "No deaths\n>168 days") +
  labs(title = "Tail", subtitle = ">168 days\n", x = NULL, y = NULL) +
  theme_rev(bs) + theme(panel.grid.major.x = element_blank(),
                        panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
                        plot.title = element_text(size = bs, face = "bold"),
                        axis.text.x = element_text(size = bs - 1.5))

## Panel B: ECDF of valid intervals (conditional on recorded death).
ecdf_tbl <- function(v, label) {
  u <- sort(unique(v))
  tibble::tibble(group = label, days = c(0, u, x_max_all),
                 cum_n = c(0, vapply(u, function(x) sum(v <= x), numeric(1)), length(v))) |>
    dplyr::mutate(cum_pct = 100 * cum_n / length(v), n_group = length(v))
}
b_data <- ecdf_tbl(vc, "Chikungunya-attributed")
b_marks <- tibble::tibble(days = c(28, 84, 168)) |>
  dplyr::mutate(cum_pct = vapply(days, function(t) cum_at(vc, t), numeric(1)),
                label = sprintf("Day %d: %s%%", days, f1(cum_pct)))
readr::write_csv(b_data, file.path(fd_dir, "fig_main_panelB_ecdf.csv"))
readr::write_csv(b_marks, file.path(fd_dir, "fig_main_panelB_markers.csv"))
p_b <- ggplot(b_data, aes(days, cum_pct)) +
  geom_vline(xintercept = c(84, 168), linetype = "22", linewidth = 0.3, colour = ink_soft) +
  geom_step(direction = "hv", linewidth = 0.55, colour = ccol[["chik"]]) +
  geom_point(data = b_marks, size = 1.6, shape = 21, fill = "white", colour = ink, stroke = 0.5) +
  geom_text(data = b_marks, aes(label = label), hjust = -0.12, vjust = 1.6, size = 2.3, family = "Arial", colour = ink) +
  scale_x_continuous(breaks = seq(0, x_max_all, 28), limits = c(0, x_max_all), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"), limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(tag = "B", title = "Cumulative percentage of recorded deaths",
       subtitle = "Conditional on a recorded death; not a survival curve\nor a cumulative incidence of death",
       x = "Days from symptom onset to death", y = "Recorded deaths (cumulative %)") +
  theme_rev(bs) + tag_theme + theme(panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))

## Panel C: timing categories by profile (denominator = all recorded deaths).
c_counts <- dplyr::bind_rows(
  chik |> dplyr::count(core_profile = as.character(core_profile), timing_cat, .drop = FALSE),
  chik |> dplyr::count(timing_cat, .drop = FALSE) |> dplyr::mutate(core_profile = "All profiles")) |>
  tidyr::complete(core_profile, timing_cat, fill = list(n = 0L)) |>
  dplyr::group_by(core_profile) |>
  dplyr::mutate(total = sum(n), prop = ifelse(total > 0, n / total, 0)) |>
  dplyr::ungroup() |>
  dplyr::mutate(core_profile = factor(core_profile, levels = profile_order),
                timing_cat = factor(as.character(timing_cat), levels = timing_cat_levels)) |>
  dplyr::arrange(core_profile, timing_cat) |>
  dplyr::group_by(core_profile) |>
  dplyr::mutate(xmax = cumsum(prop), xmin = xmax - prop) |>
  dplyr::ungroup()
row_pos <- setNames(c(1, 2.5 + 0:7), profile_order)
c_rows <- by_profile |>
  dplyr::mutate(core_profile = factor(core_profile, levels = profile_order)) |>
  dplyr::arrange(core_profile) |>
  dplyr::mutate(pos = row_pos[as.character(core_profile)],
                sparse = n_chik_deaths < sparse_deaths,
                label = paste0(ifelse(core_profile == "All profiles", "All profiles",
                                      profile_display[as.character(core_profile)]), ifelse(sparse, " †", "")),
                txt_n = fmt_int(n_chik_deaths),
                txt_late = ifelse(n_valid_timing > 0, sprintf("%d (%s%%)", n_after_84, f1(pct_after_84_of_valid)), "–"))
c_counts <- dplyr::left_join(c_counts, dplyr::select(c_rows, core_profile, pos), by = "core_profile")
readr::write_csv(dplyr::left_join(c_counts, dplyr::select(c_rows, core_profile, label, sparse), by = "core_profile"),
                 file.path(fd_dir, "fig_main_panelC_profile_timing.csv"))
add_check("7 figures", "Panel C totals equal profile table deaths",
          paste(c_rows$n_chik_deaths, collapse = ","),
          paste(dplyr::distinct(c_counts, core_profile, total)$total, collapse = ","))
p_c <- ggplot(c_counts) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = pos - 0.36, ymax = pos + 0.36, fill = timing_cat),
            colour = NA) +
  geom_text(data = c_rows, aes(x = 1.03, y = pos, label = txt_n), hjust = 0, size = 2.3, family = "Arial", colour = ink) +
  geom_text(data = c_rows, aes(x = 1.22, y = pos, label = txt_late), hjust = 0, size = 2.3, family = "Arial", colour = ink) +
  annotate("text", x = c(1.03, 1.22), y = min(row_pos) - 0.95, label = c("Deaths", ">84 d, n (%)"),
           hjust = 0, size = 2.3, family = "Arial", fontface = "bold", colour = ink) +
  scale_y_reverse(breaks = c_rows$pos, labels = c_rows$label, expand = expansion(add = c(0.55, 0.3))) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = function(x) paste0(100 * x, "%"),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(max(row_pos) + 0.5, min(row_pos) - 1.2), clip = "off") +
  scale_fill_manual(values = tcol, drop = FALSE, name = NULL) +
  labs(tag = "C", title = "Timing of death by comorbidity profile",
       subtitle = "Share of recorded chikungunya-attributed deaths\n† fewer than 10 deaths",
       x = "Recorded deaths in profile (%)", y = NULL) +
  theme_rev(bs) + tag_theme +
  theme(legend.position = "bottom", legend.justification = "left", axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), panel.grid.major.x = element_line(linewidth = 0.2, colour = grid_col),
        plot.margin = margin(4, 96, 4, 4), legend.key.size = unit(2.8, "mm"),
        legend.text = element_text(size = bs - 0.8)) +
  guides(fill = guide_legend(nrow = 1))

## Panel D: ECDFs, chikungunya-attributed vs other-cause deaths.
vo <- valid_deaths$days_to_death[valid_deaths$is_other]
lab_chik <- sprintf("Chikungunya-attributed (n = %s)", fmt_int(length(vc)))
lab_other <- sprintf("Other cause (n = %s)", fmt_int(length(vo)))
d_data <- dplyr::bind_rows(ecdf_tbl(vc, lab_chik), ecdf_tbl(vo, lab_other)) |>
  dplyr::mutate(group = factor(group, levels = c(lab_chik, lab_other)))
d_marks <- tidyr::expand_grid(days = c(84, 168), group = c(lab_chik, lab_other)) |>
  dplyr::mutate(cum_pct = ifelse(group == lab_chik, vapply(days, function(t) cum_at(vc, t), numeric(1)),
                                 vapply(days, function(t) cum_at(vo, t), numeric(1))))
readr::write_csv(d_data, file.path(fd_dir, "fig_main_panelD_ecdf_by_attribution.csv"))
readr::write_csv(d_marks, file.path(fd_dir, "fig_main_panelD_markers.csv"))
d_note <- sprintf("Within 84 d: %s%% vs %s%%\nWithin 168 d: %s%% vs %s%%\n(chikungunya vs other cause)",
                  f1(cum_at(vc, 84)), f1(cum_at(vo, 84)), f1(cum_at(vc, 168)), f1(cum_at(vo, 168)))
p_d <- ggplot(d_data, aes(days, cum_pct, colour = group)) +
  geom_vline(xintercept = c(84, 168), linetype = "22", linewidth = 0.3, colour = ink_soft) +
  geom_step(direction = "hv", linewidth = 0.55) +
  annotate("label", x = x_max_all * 0.97, y = 22, hjust = 1, vjust = 0.5, size = 2.3, family = "Arial",
           colour = ink, lineheight = 1.05, label = d_note, fill = "white", linewidth = 0, border.colour = NA,
           label.padding = unit(0.8, "mm")) +
  scale_colour_manual(values = setNames(unname(ccol), c(lab_chik, lab_other))) +
  scale_x_continuous(breaks = seq(0, x_max_all, 28), limits = c(0, x_max_all), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"), limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(tag = "D", title = "Timing by outcome attribution",
       subtitle = "Deaths with valid dates;\ndescriptive and unadjusted",
       x = "Days from symptom onset to death", y = "Recorded deaths (cumulative %)") +
  theme_rev(bs) + tag_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.50), legend.justification = c(1, 0.5),
        legend.background = element_rect(fill = "white", colour = NA),
        panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col)) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 0.8)))

## wrap_plots() nests each sub-patchwork (the A main + tail pair stays one panel).
pA <- patchwork::wrap_plots(list(p_a_main, p_a_tail), nrow = 1, widths = c(4.2, 1))
row_top <- patchwork::wrap_plots(list(pA, p_b), nrow = 1, widths = c(1.15, 1))
row_bottom <- patchwork::wrap_plots(list(patchwork::free(p_c), p_d), nrow = 1, widths = c(1.15, 1))
fig_main <- patchwork::wrap_plots(list(row_top, row_bottom), ncol = 1, heights = c(1, 1.05))
save_figure(fig_main, "Figure_mortality_timing_audit", width = 183, height = 165, dir = fig_dir,
            formats = c("pdf", "png"))

## ---- Supplementary figure: by calendar year ----
s_year <- cohort |>
  dplyr::group_by(calendar_year) |>
  dplyr::summarise(
    n_eligible = dplyr::n(), n_unresolved_outcome = sum(!in_death_cohort),
    n_recorded_deaths = sum(recorded_death), n_recorded_deaths_valid = sum(recorded_death & valid_timing),
    n_chik_valid = sum(chik_valid), n_chik_after_84 = sum(chik_valid & days_to_death > 84),
    n_cured = sum(evolution %in% "cured"),
    n_cured_closure_ge84 = sum(evolution %in% "cured" & closure_days >= 84, na.rm = TRUE),
    n_cured_closure_ge168 = sum(evolution %in% "cured" & closure_days >= 168, na.rm = TRUE)) |>
  dplyr::mutate(pct_unresolved_outcome = pct(n_unresolved_outcome, n_eligible),
                pct_deaths_valid_dates = pct(n_recorded_deaths_valid, n_recorded_deaths),
                pct_chik_after_84 = pct(n_chik_after_84, n_chik_valid),
                pct_chik_after_84_lo95 = wilson(n_chik_after_84, n_chik_valid)$lo,
                pct_chik_after_84_hi95 = wilson(n_chik_after_84, n_chik_valid)$hi,
                pct_cured_closure_ge84 = pct(n_cured_closure_ge84, n_cured),
                pct_cured_closure_ge168 = pct(n_cured_closure_ge168, n_cured))
readr::write_csv(s_year, file.path(fd_dir, "fig_supp_by_calendar_year.csv"))
add_check("7 figures", "Supplementary year data: chik valid deaths sum to overall", n_vc, sum(s_year$n_chik_valid))
yrs <- sort(unique(s_year$calendar_year))
s_long_a <- s_year |>
  dplyr::select(calendar_year, `Eligible cases with unresolved outcome (EVOLUCAO 4, 9 or blank)` = pct_unresolved_outcome,
                `Recorded deaths (EVOLUCAO 2–4) with valid onset and death dates` = pct_deaths_valid_dates) |>
  tidyr::pivot_longer(-calendar_year, names_to = "series", values_to = "pct")
s_long_c <- s_year |>
  dplyr::select(calendar_year, `Closed ≥84 days after onset` = pct_cured_closure_ge84,
                `Closed ≥168 days after onset` = pct_cured_closure_ge168) |>
  tidyr::pivot_longer(-calendar_year, names_to = "series", values_to = "pct") |>
  dplyr::mutate(series = factor(series, levels = c("Closed ≥84 days after onset", "Closed ≥168 days after onset")))
sup_theme <- theme_rev(bs) + tag_theme +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.justification = "left",
        panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col), panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 0, size = bs - 1.5))
s_a <- ggplot(s_long_a, aes(calendar_year, pct, colour = series, shape = series)) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.5, fill = "white", stroke = 0.5) +
  scale_colour_manual(values = c("#7A7A7A", "#1F5FA8")) + scale_shape_manual(values = c(21, 16)) +
  scale_x_continuous(breaks = yrs) +
  scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  labs(tag = "A", title = "Outcome and date completeness", subtitle = "% of eligible cases or of recorded deaths\n",
       x = "Year of symptom onset", y = "Percentage") +
  sup_theme
s_b <- ggplot(s_year, aes(calendar_year, pct_chik_after_84)) +
  geom_linerange(aes(ymin = pct_chik_after_84_lo95, ymax = pct_chik_after_84_hi95), linewidth = 0.45, colour = tcol[["85–168 days"]]) +
  geom_point(size = 1.6, colour = tcol[["85–168 days"]]) +
  scale_x_continuous(breaks = yrs, labels = paste0(s_year$calendar_year, "\n", s_year$n_chik_after_84, "/", s_year$n_chik_valid)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05))) +
  labs(tag = "B", title = "Deaths after day 84",
       subtitle = "% of chikungunya-attributed deaths with valid\ndates (95% Wilson CI); below axis: n late / n valid",
       x = "Year of symptom onset", y = "Deaths after day 84 (%)") +
  sup_theme + theme(axis.text.x = element_text(size = bs - 2.2, lineheight = 0.95))
s_c <- ggplot(s_long_c, aes(calendar_year, pct, colour = series, shape = series)) +
  geom_line(linewidth = 0.45) + geom_point(size = 1.5, fill = "white", stroke = 0.5) +
  scale_colour_manual(values = c("#4D4D4D", "#4D4D4D")) + scale_shape_manual(values = c(16, 21)) +
  scale_linetype_manual(values = c("solid", "22")) + aes(linetype = series) +
  scale_x_continuous(breaks = yrs) +
  scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  labs(tag = "C", title = "Closure of cured cases", subtitle = "% of cases recorded as cured whose case was\nclosed at least 84 or 168 days after onset",
       x = "Year of symptom onset", y = "Percentage") +
  sup_theme
fig_supp <- patchwork::wrap_plots(list(s_a, s_b, s_c), nrow = 1)
save_figure(fig_supp, "FigureS_mortality_timing_by_year", width = 183, height = 82, dir = fig_dir,
            formats = c("pdf", "png"))

## ============================================================
## 8. Key numbers, titles and legends
## ============================================================
th <- function(t, col) thresholds_chik[[col]][thresholds_chik$threshold_days == t]
d2 <- dplyr::filter(ep_summary, core_profile == "All profiles")
key <- tibble::tribble(
  ~quantity, ~value,
  "Eligible core-3 population", nrow(cohort),
  "Primary mortality cohort N", sum(cohort$in_death_cohort),
  "Recorded chikungunya-attributed deaths", n_chik,
  "Chik deaths with valid onset and death dates", n_vc,
  "Chik deaths with missing onset date", sum(chik$timing_status %in% c("Missing onset date", "Missing onset and death dates")),
  "Chik deaths with missing death date", sum(chik$timing_status %in% c("Missing death date", "Missing onset and death dates")),
  "Chik deaths recorded before onset (invalid)", sum(chik$timing_status %in% "Death before onset"),
  "Chik deaths on day 0", sum(vc == 0),
  "Median days onset-to-death (chik)", med,
  "Q1 days", q1, "Q3 days", q3,
  "Mean days", mean(vc), "SD days", stats::sd(vc),
  "P90 days", qna(vc, 0.9), "P95 days", qna(vc, 0.95), "P99 days", qna(vc, 0.99),
  "Min days (valid)", min(vc), "Max days (valid)", max(vc),
  "Chik deaths >84 days", sum(vc > 84), "Chik deaths >168 days", sum(vc > 168),
  "% >84 of valid", th(84, "pct_after_of_valid"), "% >84 of all recorded", th(84, "pct_after_of_all_recorded"),
  "% >168 of valid", th(168, "pct_after_of_valid"), "% >168 of all recorded", th(168, "pct_after_of_all_recorded"),
  "% within 84 lower bound", th(84, "bound_lower_pct"), "% within 84 upper bound", th(84, "bound_upper_pct"),
  "Other-cause deaths", sum(deaths$is_other), "Other-cause deaths valid", length(vo),
  "Other-cause median days", qna(vo, 0.5), "Other-cause >84 days", sum(vo > 84),
  "Deaths under investigation", sum(deaths$is_inv),
  "D2_84d events", ev_[["D2_84d"]], "D3_168d events", ev_[["D3_168d"]],
  "D2_84d analysed N", d2$n_analysed[d2$definition == "D2_84d"],
  "D3_168d analysed N", d2$n_analysed[d2$definition == "D3_168d"],
  "D2s strict analysed N", d2$n_analysed[d2$definition == "D2s_84d_documented_followup"],
  "D3s strict analysed N", d2$n_analysed[d2$definition == "D3s_168d_documented_followup"])
write_tab(key, "00_key_numbers.csv")

title_main <- "Figure. Timing of SINAN-recorded chikungunya-attributed deaths relative to symptom onset among confirmed chikungunya cases, Brazil, 2017–2025."
leg_main <- paste0(
  "The cohort is the primary mortality cohort (n = ", fmt_int(sum(cohort$in_death_cohort)), " confirmed cases with symptom onset in 2017–2025 ",
  "and a resolved SINAN outcome; ", fmt_int(n_chik), " chikungunya-attributed deaths, EVOLUCAO = 2). ",
  "Time to death is the death date minus the symptom-onset date as recorded; notification dates were not substituted. ",
  "Deaths recorded before symptom onset (n = ", fmt_int(n_bad), ") were excluded from A, B and D and are shown ",
  "as missing or invalid timing in C. ",
  "(A) Distribution of onset-to-death intervals among the ", fmt_int(n_vc), " deaths with valid dates, in weekly bins ",
  "(0–7, 8–14, …, 162–168 days; the first bin includes the ", sum(vc == 0), " deaths on the day of onset). ",
  "The right-hand panel shows deaths after day 168 (n = ", n_tail, ") on its own count scale; no interval was truncated. ",
  "Bar colours mark deaths within 84 days and at 85–168 days; dashed lines mark days 84 and 168. ",
  "(B) Empirical cumulative distribution of the same intervals, with the cumulative percentage at 28, 84 and 168 days. ",
  "It is conditional on a recorded death. It is not a survival curve or a cumulative incidence of death. ",
  "(C) Percentage of recorded chikungunya-attributed deaths in each mutually exclusive profile of diabetes (DM), ",
  "hypertension (HTN) and chronic kidney disease (CKD) occurring 0–84, 85–168 and more than 168 days after onset. ",
  "Deaths without valid timing are shown separately, and the denominator is all recorded deaths in the profile. ",
  "Columns give the number of recorded deaths and the number after day 84 (percentage of deaths with valid dates). ",
  "† fewer than 10 deaths; percentages for these profiles are unstable. ",
  "(D) Empirical cumulative distributions for chikungunya-attributed deaths (n = ", fmt_int(length(vc)), ") and deaths ",
  "attributed to another cause (EVOLUCAO = 3; n = ", fmt_int(length(vo)), ") with valid dates. Differences are descriptive and unadjusted. ",
  "Deaths still under investigation (EVOLUCAO = 4; n = ", sum(deaths$is_inv), ") are not shown. ",
  "Source: SINAN chikungunya notifications (Ministry of Health open data).")
title_supp <- "Supplementary Figure. Outcome completeness, death-date validity, late deaths and case-closure timing by year of symptom onset, Brazil, 2017–2025."
leg_supp <- paste0(
  "(A) Percentage of eligible confirmed cases (n = ", fmt_int(nrow(cohort)), ") whose SINAN outcome was unresolved ",
  "(death under investigation, unknown or blank; excluded from the primary mortality cohort), and percentage of recorded deaths ",
  "(EVOLUCAO = 2–4) with valid onset and death dates (death on or after onset). ",
  "(B) Percentage of chikungunya-attributed deaths with valid dates that occurred more than 84 days after onset, with 95% ",
  "Wilson confidence intervals. Labels give deaths after day 84 / deaths with valid dates; most years have very few late deaths. ",
  "(C) Among cases recorded as cured, the percentage whose case-closure date was at least 84 and at least 168 days after onset. ",
  "SINAN does not actively follow up cases after closure, so a closure date earlier than the horizon means survival to that ",
  "horizon was not documented in the record.")
write_legend <- function(title, legend, path) {   # same layout as script 64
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
write_legend(title_main, leg_main, file.path(leg_dir, "Figure_mortality_timing_audit_title_legend.docx"))
write_legend(title_supp, leg_supp, file.path(leg_dir, "FigureS_mortality_timing_by_year_title_legend.docx"))
writeLines(c("# Figure titles and legends (mortality timing audit)", "",
             paste0("**", title_main, "**"), "", leg_main, "",
             paste0("**", title_supp, "**"), "", leg_supp, ""),
           file.path(leg_dir, "figure_titles_and_legends.md"), useBytes = TRUE)

## ============================================================
## 9. Validation summary
## ============================================================
add_check("3 timing", "Interval bins sum to valid-timing chik deaths", n_vc,
          sum(intervals_chik$n[intervals_chik$interval %in% interval_levels]))
add_check("3 timing", "Valid + missing/invalid = recorded chik deaths", n_chik,
          sum(intervals_chik$n))
add_check("3 timing", "Interval percentages of valid deaths sum to 100", "100.000",
          formatC(sum(intervals_chik$pct_of_valid, na.rm = TRUE), format = "f", digits = 3))
add_check("3 timing", "Final cumulative % of valid deaths = 100", "100.000",
          formatC(intervals_chik$cum_pct_of_valid[intervals_chik$interval == "Days >728"], format = "f", digits = 3))
add_check("4 strata", "Profile shares of valid deaths sum to 100", "100.000",
          formatC(sum(by_profile$share_of_valid_deaths_pct[by_profile$core_profile != "All profiles"]), format = "f", digits = 3))
add_check("4 strata", "Condition-group shares sum to 100 within grouping", "100.000,100.000,100.000",
          paste(formatC(tapply(by_condition_group$share_of_valid_deaths_pct, by_condition_group$grouping, sum), format = "f", digits = 3), collapse = ","))
add_check("3 timing", "Cumulative count at day 365 + after = valid deaths", n_vc,
          th(365, "n_within") + th(365, "n_after"))
add_check("4 strata", "Profile rows sum to overall (deaths, valid, >84)",
          paste(n_chik, n_vc, sum(vc > 84)),
          paste(sum(by_profile$n_chik_deaths[by_profile$core_profile != "All profiles"]),
                sum(by_profile$n_valid_timing[by_profile$core_profile != "All profiles"]),
                sum(by_profile$n_after_84[by_profile$core_profile != "All profiles"])))
add_check("4 strata", "Profile mortality-cohort N equal script 62", paste(death_support$n_cases, collapse = ","),
          paste(by_profile$n_mortality_cohort[by_profile$core_profile != "All profiles"], collapse = ","))
add_check("4 strata", "Age-group rows sum to overall deaths", n_chik, sum(by_age$n_chik_deaths))
add_check("4 strata", "Year rows sum to overall deaths", n_chik, sum(by_year$n_chik_deaths))
add_check("4 strata", "Region rows sum to overall deaths", n_chik, sum(by_region$n_chik_deaths))
add_check("5 attribution", "Other-cause deaths equal script-62 EVOLUCAO table",
          evo62$n[evo62$evolution %in% "death_other"], sum(deaths$is_other))
add_check("5 attribution", "Deaths under investigation equal script-62 EVOLUCAO table",
          evo62$n[evo62$evolution %in% "death_under_investigation"], sum(deaths$is_inv))
add_check("6 feasibility", "Every eligible case has a file snapshot date", 0, sum(is.na(cohort$snapshot_proxy)))

validation <- dplyr::bind_rows(checks)
readr::write_csv(validation, file.path(val_dir, "validation_checks.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_66.txt"))
print(as.data.frame(validation), right = FALSE)
if (!all(validation$pass)) stop("Validation failed - see ", file.path(val_dir, "validation_checks.csv"))
log66("done: %d checks passed; outputs in %s", nrow(validation), out_dir)
