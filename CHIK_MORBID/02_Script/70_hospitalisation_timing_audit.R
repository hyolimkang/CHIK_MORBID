# ---------------------------------------------------------------------------
# 70_hospitalisation_timing_audit.R
#
# Descriptive audit of the time from symptom onset to hospital admission in
# the primary hospitalisation cohort, and assessment of whether a time
# restriction on the hospitalisation outcome is warranted. Companion to the
# mortality timing audit (script 66); the 84-day mortality cut-off is NOT
# carried over - each candidate window (7, 14, 28, 84, 168 days) is evaluated
# on the hospitalisation data themselves.
#
# Cohort: pm_build_cohorts() - the hospitalisation_H2 cohort of script 62
#   (N = 776,072; 25,363 hospitalisations; HOSPITALIZ 1 = yes, 2 = no).
# Admission date: DT_INTERNA is not carried into the cleaned file (script 02),
#   so it is read from the raw CHIKBR zips with script 02's file order, parser
#   and filters and row-aligned to the cleaned file (alignment verified on five
#   cleaned date columns, the source year and the HOSPITALIZ recode).
# Interval: date_admission - date_onset, where date_onset is the cleaned
#   DT_SIN_PRI. event_date is NOT used (it substitutes the notification date
#   when onset is missing); records without an onset date are counted, not
#   imputed.
# Age groups: revised paediatric scheme A (<1, 1-14, 15-39, 40-59, 60-74, 75+;
#   script 68 recommendation).
#
# Descriptive only: no model is refitted, no g-computation is rerun and no
# manuscript output is changed. Crude and Mantel-Haenszel (age group x sex)
# risk ratios under candidate restrictions are used only to gauge whether a
# restriction would reclassify events differentially across profiles.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds
#         01_Data/sinan_chik_csv/CHIKBR15-25.csv.zip (DT_INTERNA, HOSPITALIZ, dates)
#         03_Output/primary_models_H2_H0_final/validation/cohort_reconciliation.csv (read only)
# Writes: 03_Output/hospitalisation_timing_audit/{tables,figures,figure_data,legends,validation}/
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

out_dir <- "03_Output/hospitalisation_timing_audit"
tab_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
fd_dir  <- file.path(out_dir, "figure_data")
leg_dir <- file.path(out_dir, "legends")
val_dir <- file.path(out_dir, "validation")
for (d in c(tab_dir, fig_dir, fd_dir, leg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_tab <- function(x, name, dir = tab_dir) readr::write_csv(x, file.path(dir, name), na = "")
log70 <- function(...) pm_log("70", ...)

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
raw_dir <- "01_Data/sinan_chik_csv"
AGE_SCHEME <- "A"                       # revised paediatric age groups (script 68)
thresholds <- c(7, 14, 28, 84, 168)     # candidate windows, days from onset
sparse_n <- 10                          # percentiles not interpreted below 10 valid intervals

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(section = section, check = check, expected = e,
                                                   observed = o, pass = identical(e, o))
}
pct <- function(k, n) {
  len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_)
}
qna <- function(x, p) { x <- x[!is.na(x)]; if (length(x)) as.numeric(stats::quantile(x, p, names = FALSE)) else NA_real_ }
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
age_display <- c("<1" = "<1", "1-14" = "1–14", "15-39" = "15–39", "40-59" = "40–59", "60-74" = "60–74", "75+" = "≥75")
age_levels_rev <- age_schemes[[AGE_SCHEME]]$levels

## ============================================================
## 1. Analytical cohort: reproduce the primary hospitalisation cohort
## ============================================================
log70("building cohorts with pm_build_cohorts()")
co <- pm_build_cohorts(data_path)
co$death <- NULL; invisible(gc())
hosp_support <- pm_support(co$hosp)
add_check("1 cohort", "Eligible core-3 population", expected_counts$eligible, nrow(co$eligible))
add_check("1 cohort", "Primary hospitalisation cohort N", expected_counts$hosp_n, nrow(co$hosp))
add_check("1 cohort", "Hospitalisations", expected_counts$hosp_events, sum(co$hosp$y))
recon62 <- readr::read_csv("03_Output/primary_models_H2_H0_final/validation/cohort_reconciliation.csv",
                           show_col_types = FALSE)
add_check("1 cohort", "Profile N equal script-62 reconciliation (Table 1)",
          recon62$observed[recon62$check == "Profile N match Table 1" & recon62$outcome == "hosp"],
          paste(hosp_support$n_cases, collapse = ","))
add_check("1 cohort", "Profile hospitalisations equal script-62 reconciliation",
          recon62$observed[recon62$check == "Profile events match validated profile caches" & recon62$outcome == "hosp"],
          paste(hosp_support$n_events, collapse = ","))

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
                chk_age = age_years, chk_sex = sex, chk_hosp = hospitalised, chk_uf = uf_residence)
same_rows <- nrow(el_dates) == nrow(co$eligible) &&
  identical(el_dates$chk_age, co$eligible$age_years) &&
  identical(el_dates$chk_sex, as.character(co$eligible$sex)) &&
  identical(el_dates$chk_hosp, co$eligible$hospitalised) &&
  identical(el_dates$chk_uf, as.character(co$eligible$uf_residence))
add_check("1 cohort", "Date-augmented cohort row-identical to pm_build_cohorts() eligible set", TRUE, same_rows)
if (!same_rows) stop("Date-augmented cohort does not align with pm_build_cohorts()")
cohort <- dplyr::bind_cols(co$eligible, dplyr::select(el_dates, -dplyr::starts_with("chk_")))
rm(el_dates); invisible(gc())

## ---- 1b. Raw admission date (DT_INTERNA) and HOSPITALIZ, row-aligned ----
## File list, order, date parser and event-date filter copied from script 02 (as script 66).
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
raw_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "DT_INVEST", "DT_ENCERRA", "DT_OBITO", "DT_DIGITA",
              "DT_INTERNA", "HOSPITALIZ")
read_raw <- function(path) {
  inside <- sub("\\.zip$", "", basename(path))
  hdr <- names(data.table::fread(cmd = sprintf("unzip -p %s %s | head -1", shQuote(path), shQuote(inside)),
                                 sep = ",", nrows = 0, colClasses = "character"))
  present <- intersect(raw_cols, hdr)
  dt <- suppressWarnings(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(path), shQuote(inside)),
                                           sep = ",", encoding = "Latin-1", select = present,
                                           colClasses = "character", showProgress = FALSE, fill = TRUE))
  dt <- tibble::as_tibble(dt)
  for (cc in setdiff(raw_cols, names(dt))) dt[[cc]] <- NA_character_
  dt$raw_file <- basename(path)
  dt$file_has_interna <- "DT_INTERNA" %in% hdr
  dt[, c(raw_cols, "raw_file", "file_has_interna")]
}
log70("reading raw fields from %d files", nrow(raw_index))
raw <- dplyr::bind_rows(lapply(raw_index$path, read_raw))
parse_date_02 <- function(x) suppressWarnings(as.Date(x))

## Raw-file quality of DT_INTERNA (all raw rows, before any filter).
raw_fmt <- raw |>
  dplyr::mutate(nonblank = !is.na(DT_INTERNA) & DT_INTERNA != "",
                iso = grepl("^\\d{4}-\\d{2}-\\d{2}$", DT_INTERNA),
                parsed = !is.na(parse_date_02(DT_INTERNA))) |>
  dplyr::group_by(raw_file, file_has_interna) |>
  dplyr::summarise(n_raw_rows = dplyr::n(),
                   n_HOSPITALIZ_1 = sum(HOSPITALIZ %in% "1"), n_HOSPITALIZ_2 = sum(HOSPITALIZ %in% "2"),
                   n_HOSPITALIZ_9 = sum(HOSPITALIZ %in% "9"),
                   n_HOSPITALIZ_blank = sum(is.na(HOSPITALIZ) | HOSPITALIZ == ""),
                   n_DT_INTERNA_nonblank = sum(nonblank), n_DT_INTERNA_not_ISO = sum(nonblank & !iso),
                   n_DT_INTERNA_unparseable = sum(nonblank & !parsed),
                   n_DT_INTERNA_when_HOSPITALIZ_1 = sum(parsed & HOSPITALIZ %in% "1"),
                   pct_DT_INTERNA_when_HOSPITALIZ_1 = pct(sum(parsed & HOSPITALIZ %in% "1"), sum(HOSPITALIZ %in% "1")),
                   n_DT_INTERNA_when_HOSPITALIZ_not_1 = sum(parsed & !(HOSPITALIZ %in% "1"))) |>
  dplyr::ungroup()
write_tab(raw_fmt, "01a_raw_DT_INTERNA_quality_by_file.csv")
add_check("1 cohort", "All non-blank DT_INTERNA values are ISO dates and parse", "0,0",
          paste(sum(raw_fmt$n_DT_INTERNA_not_ISO), sum(raw_fmt$n_DT_INTERNA_unparseable), sep = ","))

raw <- raw |>
  dplyr::mutate(d_notif = parse_date_02(DT_NOTIFIC), d_onset = parse_date_02(DT_SIN_PRI),
                d_invest = parse_date_02(DT_INVEST), d_closure = parse_date_02(DT_ENCERRA),
                d_death = parse_date_02(DT_OBITO), d_entry = parse_date_02(DT_DIGITA),
                d_adm = parse_date_02(DT_INTERNA)) |>
  dplyr::select(raw_file, HOSPITALIZ, dplyr::starts_with("d_"))

## Snapshot proxy per file (as script 66): latest administrative date not after the
## local download date. Admission dates after it are impossible.
file_meta <- raw_index |>
  dplyr::transmute(raw_file = basename(path), local_file_date = as.Date(file.info(path)$mtime))
max_le <- function(x, cap) { x <- x[!is.na(x) & x <= cap]; if (length(x)) max(x) else as.Date(NA) }
snap <- raw |>
  dplyr::left_join(file_meta, by = "raw_file") |>
  dplyr::group_by(raw_file) |>
  dplyr::summarise(local_file_date = local_file_date[1],
                   snapshot_proxy = max(max_le(d_closure, local_file_date[1]), max_le(d_entry, local_file_date[1]),
                                        max_le(d_invest, local_file_date[1]), max_le(d_notif, local_file_date[1]),
                                        na.rm = TRUE))

raw_kept <- raw |>
  dplyr::mutate(ev = dplyr::coalesce(d_onset, d_notif)) |>
  dplyr::filter(!is.na(ev), lubridate::year(ev) >= 2015, lubridate::year(ev) <= 2025)
rm(raw); invisible(gc())
hosp_recode <- unname(c(`1` = "yes", `2` = "no", `9` = "unknown")[raw_kept$HOSPITALIZ])
aligned <- nrow(raw_kept) == nrow(ind) &&
  identical(raw_kept$d_onset, ind$date_onset) && identical(raw_kept$d_death, ind$date_death) &&
  identical(raw_kept$d_closure, ind$date_closure) && identical(raw_kept$d_notif, ind$date_notification) &&
  identical(raw_kept$d_invest, ind$date_investigation) &&
  identical(as.integer(sub("CHIKBR(\\d{2}).*", "20\\1", raw_kept$raw_file)), as.integer(ind$source_year))
add_check("1 cohort", "Raw rows aligned to cleaned file (5 dates + source year identical)", TRUE, aligned)
if (!aligned) stop("Raw extract does not align with the cleaned individual file")
add_check("1 cohort", "Raw HOSPITALIZ (1/2/9) recode identical to cleaned 'hospitalised'", TRUE,
          identical(hosp_recode, ind$hospitalised))
extra <- tibble::tibble(row_id = seq_len(nrow(raw_kept)), date_admission = raw_kept$d_adm,
                        date_entry = raw_kept$d_entry, raw_file = raw_kept$raw_file)
rm(raw_kept, ind, hosp_recode); invisible(gc())
cohort <- cohort |>
  dplyr::left_join(extra, by = "row_id") |>
  dplyr::left_join(dplyr::select(snap, raw_file, snapshot_proxy, local_file_date), by = "raw_file")
rm(extra); invisible(gc())
add_check("1 cohort", "Row count unchanged after joins", nrow(co$eligible), nrow(cohort))

## Hospitalisation cohort (HOSPITALIZ yes/no) with dates.
hc <- cohort |> dplyr::filter(hospitalised %in% c("no", "yes")) |>
  dplyr::mutate(y = as.integer(hospitalised == "yes"))
same_hosp <- nrow(hc) == nrow(co$hosp) && identical(hc$y, co$hosp$y) &&
  identical(hc$age_years, co$hosp$age_years) && identical(hc$core_profile, co$hosp$core_profile) &&
  identical(hc$year, co$hosp$year) && identical(hc$uf_residence, co$hosp$uf_residence)
add_check("1 cohort", "Date-augmented hospitalisation cohort row-identical to pm_build_cohorts()$hosp", TRUE, same_hosp)
if (!same_hosp) stop("Hospitalisation cohort does not align")
nonhosp_with_adm <- sum(hc$y == 0 & !is.na(hc$date_admission))
rm(cohort, co); invisible(gc())

## ============================================================
## 2. Timing variables and classes
## ============================================================
cls_levels <- c("Valid interval (admission on or after onset)", "Admission date missing",
                "Onset date missing (admission recorded)", "Negative interval (admission before onset)")
cls_valid <- cls_levels[1]
interval_levels <- c("Day 0", "Days 1–7", "Days 8–14", "Days 15–28", "Days 29–84", "Days 85–168", "Days >168")
interval_of <- function(d) cut(d, breaks = c(-0.5, 0.5, 7.5, 14.5, 28.5, 84.5, 168.5, Inf),
                               labels = interval_levels, right = TRUE)
year_err <- function(d) {   # |days| within 3 days of a whole number of years (possible year-entry error)
  k <- round(abs(d) / 365.25)
  !is.na(d) & k >= 1 & abs(abs(d) - 365.25 * k) <= 3
}

hc <- hc |>
  dplyr::mutate(
    age_group_rev = factor(as.character(cut_age_scheme(age_years, AGE_SCHEME)), levels = age_levels_rev),
    days_to_adm = as.integer(date_admission - date_onset),
    days_notif_to_adm = as.integer(date_admission - date_notification),
    timing_class = dplyr::case_when(
      y == 0 ~ NA_character_,
      is.na(date_admission) ~ cls_levels[2],
      is.na(date_onset) ~ cls_levels[3],
      days_to_adm < 0 ~ cls_levels[4],
      TRUE ~ cls_levels[1]),
    timing_class = factor(timing_class, levels = cls_levels),
    valid = !is.na(timing_class) & timing_class == cls_valid,
    interval = interval_of(ifelse(valid, days_to_adm, NA_integer_)),
    year_num = as.integer(as.character(year)))
H <- dplyr::filter(hc, y == 1)
n_H <- nrow(H); v_all <- H$days_to_adm[H$valid]; n_v <- length(v_all)
add_check("2 timing", "Timing classes partition hospitalisations", n_H, sum(table(H$timing_class)))
add_check("2 timing", "Interval bins partition valid intervals", n_v, sum(!is.na(H$interval)))
add_check("2 timing", "Interval uses date_onset only: no valid interval where onset missing", 0,
          sum(H$valid & is.na(H$date_onset)))

## Chronology flags (hospitalisations with admission and onset dates).
H <- H |>
  dplyr::mutate(
    flag_after_closure = !is.na(date_admission) & !is.na(date_closure) & date_admission > date_closure,
    flag_after_death = !is.na(date_admission) & !is.na(date_death) & date_admission > date_death,
    flag_after_snapshot = !is.na(date_admission) & date_admission > snapshot_proxy,
    flag_before_2015 = !is.na(date_admission) & date_admission < as.Date("2015-01-01"),
    flag_year_error = year_err(days_to_adm),
    flag_diff_calendar_year = !is.na(days_to_adm) & lubridate::year(date_admission) != lubridate::year(date_onset))

## ============================================================
## 3. Availability and completeness of DT_INTERNA by calendar year
## ============================================================
log70("completeness and distribution summaries")
summ_adm <- function(d) {
  v <- d$days_to_adm[d$valid]; nv <- length(v); nh <- nrow(d)
  out <- tibble::tibble(
    n_hospitalised = nh,
    n_admission_date_missing = sum(d$timing_class == cls_levels[2]),
    n_onset_date_missing = sum(d$timing_class == cls_levels[3]),
    n_negative_interval = sum(d$timing_class == cls_levels[4]),
    n_valid_interval = nv,
    pct_admission_date_recorded = pct(nh - sum(d$timing_class == cls_levels[2]), nh),
    pct_valid_interval = pct(nv, nh),
    pct_negative_of_dated = pct(sum(d$timing_class == cls_levels[4]), sum(!is.na(d$days_to_adm))),
    median_days = qna(v, 0.5), q1_days = qna(v, 0.25), q3_days = qna(v, 0.75),
    p05_days = qna(v, 0.05), p10_days = qna(v, 0.10), p90_days = qna(v, 0.90),
    p95_days = qna(v, 0.95), p99_days = qna(v, 0.99),
    max_days = if (nv) max(v) else NA_real_,
    n_day0 = sum(v == 0), pct_day0 = pct(sum(v == 0), nv),
    percentiles_interpretable = nv >= sparse_n)
  for (t in thresholds) {
    k <- sum(v > t); ci <- wilson(k, nv)
    out[[paste0("pct_within_", t)]] <- pct(nv - k, nv)
    out[[paste0("n_beyond_", t)]] <- k
    out[[paste0("pct_beyond_", t)]] <- pct(k, nv)
    out[[paste0("pct_beyond_", t, "_lower")]] <- ci$lo
    out[[paste0("pct_beyond_", t, "_upper")]] <- ci$hi
  }
  out
}
group_summ <- function(d, ...) {
  d |> dplyr::group_by(...) |> dplyr::group_modify(~ summ_adm(.x)) |> dplyr::ungroup()
}
cohort_n <- function(...) hc |> dplyr::group_by(...) |>
  dplyr::summarise(n_cohort = dplyr::n(), crude_hosp_risk_pct = 100 * mean(y)) |> dplyr::ungroup()

by_year <- group_summ(H, year) |>
  dplyr::left_join(cohort_n(year), by = "year") |>
  dplyr::left_join(hc |> dplyr::filter(y == 0) |> dplyr::group_by(year) |>
                     dplyr::summarise(n_not_hospitalised_with_admission_date = sum(!is.na(date_admission))),
                   by = "year") |>
  dplyr::relocate(n_cohort, crude_hosp_risk_pct, .after = year)
overall <- summ_adm(H) |> dplyr::mutate(group = "All hospitalisations", .before = 1)
write_tab(by_year, "03a_completeness_and_timing_by_calendar_year.csv")
by_file <- group_summ(H, raw_file)
write_tab(by_file, "03b_completeness_and_timing_by_source_file.csv")
add_check("3 completeness", "Year rows sum to hospitalisations", n_H, sum(by_year$n_hospitalised))
add_check("3 completeness", "Source-file rows sum to hospitalisations", n_H, sum(by_file$n_hospitalised))

## Admission dates on non-hospitalised records (internal inconsistency).
add_check("3 completeness", "Non-hospitalised records with an admission date (reported, not used)",
          nonhosp_with_adm, sum(by_year$n_not_hospitalised_with_admission_date))

## ============================================================
## 4. Distribution: overall, by age group, by profile, by age x profile
## ============================================================
by_age <- group_summ(H, age_group_rev) |>
  dplyr::left_join(cohort_n(age_group_rev), by = "age_group_rev") |>
  dplyr::relocate(n_cohort, crude_hosp_risk_pct, .after = age_group_rev)
by_profile <- group_summ(H, core_profile) |>
  dplyr::left_join(cohort_n(core_profile), by = "core_profile") |>
  dplyr::relocate(n_cohort, crude_hosp_risk_pct, .after = core_profile)
by_age_profile <- group_summ(H, age_group_rev, core_profile) |>
  dplyr::left_join(cohort_n(age_group_rev, core_profile), by = c("age_group_rev", "core_profile")) |>
  dplyr::relocate(n_cohort, crude_hosp_risk_pct, .after = core_profile)
by_form <- group_summ(H |> dplyr::mutate(clinical_form = dplyr::coalesce(clinical_form, "missing")), clinical_form)
write_tab(overall, "04a_overall_timing_summary.csv")
write_tab(by_age, "04b_timing_by_age_group.csv")
write_tab(by_profile, "04c_timing_by_profile.csv")
write_tab(by_age_profile, "04d_timing_by_age_group_and_profile.csv")
write_tab(by_form, "04e_timing_by_clinical_form.csv")

dist_long <- dplyr::bind_rows(
  H |> dplyr::filter(valid) |> dplyr::count(interval, .drop = FALSE) |> dplyr::mutate(grouping = "Overall", group = "All"),
  H |> dplyr::filter(valid) |> dplyr::count(group = as.character(age_group_rev), interval, .drop = FALSE) |>
    dplyr::mutate(grouping = "Age group"),
  H |> dplyr::filter(valid) |> dplyr::count(group = as.character(core_profile), interval, .drop = FALSE) |>
    dplyr::mutate(grouping = "Profile")) |>
  tidyr::complete(tidyr::nesting(grouping, group), interval, fill = list(n = 0L)) |>
  dplyr::group_by(grouping, group) |>
  dplyr::mutate(n_valid = sum(n), pct_of_valid = pct(n, n_valid), cum_pct_of_valid = cumsum(pct_of_valid)) |>
  dplyr::ungroup() |>
  dplyr::select(grouping, group, interval, n, n_valid, pct_of_valid, cum_pct_of_valid)
write_tab(dist_long, "04f_interval_distribution_overall_age_profile.csv")
cum_days <- c(0:28, 35, 42, 56, 84, 112, 168, 365)
cum_tab <- tibble::tibble(day = cum_days,
                          n_within = vapply(cum_days, function(t) sum(v_all <= t), numeric(1))) |>
  dplyr::mutate(pct_within = pct(n_within, n_v), n_beyond = n_v - n_within, pct_beyond = pct(n_beyond, n_v))
write_tab(cum_tab, "04g_cumulative_percentage_by_day_overall.csv")

add_check("4 strata", "Age-group rows sum to overall (hosp, valid, >28)",
          paste(n_H, n_v, sum(v_all > 28)),
          paste(sum(by_age$n_hospitalised), sum(by_age$n_valid_interval), sum(by_age$n_beyond_28)))
add_check("4 strata", "Profile rows sum to overall (hosp, valid, >28)",
          paste(n_H, n_v, sum(v_all > 28)),
          paste(sum(by_profile$n_hospitalised), sum(by_profile$n_valid_interval), sum(by_profile$n_beyond_28)))
add_check("4 strata", "Age x profile rows sum to overall hospitalisations", n_H, sum(by_age_profile$n_hospitalised))
add_check("4 strata", "Profile hospitalisations equal script-62 events", paste(hosp_support$n_events, collapse = ","),
          paste(by_profile$n_hospitalised, collapse = ","))
add_check("4 strata", "Profile cohort N equal script-62 (Table 1)", paste(hosp_support$n_cases, collapse = ","),
          paste(by_profile$n_cohort, collapse = ","))
add_check("4 strata", "Interval percentages sum to 100 within each group", "TRUE",
          as.character(all(abs(tapply(dist_long$pct_of_valid, paste(dist_long$grouping, dist_long$group), sum) - 100) < 1e-9)))
add_check("4 strata", "Within + beyond = valid at each threshold (overall)", "TRUE",
          as.character(all(abs(sapply(thresholds, function(t) overall[[paste0("pct_within_", t)]] +
                                        overall[[paste0("pct_beyond_", t)]]) - 100) < 1e-9)))

## ============================================================
## 5. Anatomy of long and negative intervals
## ============================================================
band_levels <- c("Negative (admission before onset)", "Days 0–7", "Days 8–14", "Days 15–28", "Days 29–84",
                 "Days 85–168", "Days >168")
anat <- H |>
  dplyr::filter(!is.na(days_to_adm)) |>
  dplyr::mutate(band = factor(dplyr::case_when(
    days_to_adm < 0 ~ band_levels[1], days_to_adm <= 7 ~ band_levels[2], days_to_adm <= 14 ~ band_levels[3],
    days_to_adm <= 28 ~ band_levels[4], days_to_adm <= 84 ~ band_levels[5], days_to_adm <= 168 ~ band_levels[6],
    TRUE ~ band_levels[7]), levels = band_levels)) |>
  dplyr::group_by(band) |>
  dplyr::summarise(
    n = dplyr::n(),
    median_days = qna(days_to_adm, 0.5),
    pct_possible_year_entry_error = pct(sum(flag_year_error), n),
    pct_admission_in_other_calendar_year = pct(sum(flag_diff_calendar_year), n),
    pct_admission_before_2015 = pct(sum(flag_before_2015), n),
    pct_admission_after_snapshot = pct(sum(flag_after_snapshot), n),
    pct_admission_after_closure = pct(sum(flag_after_closure), sum(!is.na(date_closure))),
    pct_admission_after_recorded_death = pct(sum(flag_after_death), sum(!is.na(date_death))),
    median_days_notification_to_admission = qna(days_notif_to_adm, 0.5),
    pct_admitted_gt7d_after_notification = pct(sum(days_notif_to_adm > 7, na.rm = TRUE), sum(!is.na(days_notif_to_adm))),
    pct_chronic_clinical_form = pct(sum(clinical_form %in% "chronic"), sum(!is.na(clinical_form))),
    pct_chik_attributed_death = pct(sum(died_from_chik %in% TRUE), n)) |>
  dplyr::ungroup()
write_tab(anat, "05a_anatomy_of_intervals_by_band.csv")
add_check("5 anatomy", "Bands sum to hospitalisations with both dates", sum(!is.na(H$days_to_adm)), sum(anat$n))
chron <- tibble::tibble(
  flag = c("Admission after case closure date", "Admission after recorded death date",
           "Admission after file snapshot date", "Admission before 2015-01-01",
           "Interval within 3 days of a whole number of years", "Admission in a different calendar year from onset"),
  n = c(sum(H$flag_after_closure), sum(H$flag_after_death), sum(H$flag_after_snapshot), sum(H$flag_before_2015),
        sum(H$flag_year_error), sum(H$flag_diff_calendar_year)),
  denominator = c(sum(!is.na(H$date_admission) & !is.na(H$date_closure)),
                  sum(!is.na(H$date_admission) & !is.na(H$date_death)),
                  sum(!is.na(H$date_admission)), sum(!is.na(H$date_admission)),
                  sum(!is.na(H$days_to_adm)), sum(!is.na(H$days_to_adm)))) |>
  dplyr::mutate(pct = pct(n, denominator))
write_tab(chron, "05b_admission_date_chronology_flags.csv")

## ============================================================
## 6. Would a time restriction change the outcome? (descriptive)
## ============================================================
log70("restriction scenarios")
mh_rr <- function(y, e, s) {   # Mantel-Haenszel risk ratio, exposed e vs unexposed, strata s
  t <- tibble::tibble(y, e, s) |> dplyr::group_by(s) |>
    dplyr::summarise(a = sum(y[e]), n1 = sum(e), c = sum(y[!e]), n0 = sum(!e), N = dplyr::n())
  sum(t$a * t$n0 / t$N) / sum(t$c * t$n1 / t$N)
}
hc$stratum <- interaction(hc$age_group_rev, hc$sex, drop = TRUE)
hc$valid_h <- hc$y == 1 & !is.na(hc$timing_class) & hc$timing_class == cls_valid
hc$days_v <- ifelse(hc$valid_h, hc$days_to_adm, NA_integer_)
scen <- tibble::tibble(window = c("Unrestricted", paste0("<=", thresholds, " days")),
                       t = c(Inf, thresholds))
scen_rows <- list()
for (approach in c("Unclassifiable kept as events", "Unclassifiable excluded")) {
  for (i in seq_len(nrow(scen))) {
    t <- scen$t[i]
    if (approach == "Unclassifiable kept as events") {
      keep <- rep(TRUE, nrow(hc))
      ys <- as.integer(hc$y == 1 & (!hc$valid_h | hc$days_v <= t))
    } else {
      keep <- hc$y == 0 | hc$valid_h
      ys <- as.integer(hc$valid_h & hc$days_v <= t)
    }
    d <- tibble::tibble(ys = ys[keep], prof = hc$core_profile[keep], s = hc$stratum[keep], y0 = hc$y[keep])
    none <- d$prof == "None"
    r_none <- mean(d$ys[none])
    for (p in c("All profiles", core_profile_levels)) {
      sel <- if (p == "All profiles") rep(TRUE, nrow(d)) else d$prof == p
      rr_c <- if (p %in% c("All profiles", "None")) NA_real_ else mean(d$ys[sel]) / r_none
      rr_mh <- if (p %in% c("All profiles", "None")) NA_real_ else {
        sub <- sel | none; mh_rr(d$ys[sub], d$prof[sub] == p, d$s[sub]) }
      scen_rows[[length(scen_rows) + 1]] <- tibble::tibble(
        approach = approach, window = scen$window[i], core_profile = p,
        n_cohort = sum(sel), n_events = sum(d$ys[sel]),
        n_events_reclassified_as_non_events = sum(d$y0[sel] == 1 & d$ys[sel] == 0),
        pct_of_unrestricted_events_retained = pct(sum(d$ys[sel]), sum(hc$y[if (p == "All profiles") TRUE else hc$core_profile == p])),
        crude_risk_pct = 100 * mean(d$ys[sel]), crude_rr_vs_none = rr_c, mh_rr_vs_none_age_sex = rr_mh)
    }
  }
}
scen_tab <- dplyr::bind_rows(scen_rows)
ref <- scen_tab |> dplyr::filter(approach == "Unclassifiable kept as events", window == "Unrestricted") |>
  dplyr::select(core_profile, ref_crude_rr = crude_rr_vs_none, ref_mh_rr = mh_rr_vs_none_age_sex)
scen_tab <- scen_tab |>
  dplyr::left_join(ref, by = "core_profile") |>
  dplyr::mutate(ratio_crude_rr_to_unrestricted = crude_rr_vs_none / ref_crude_rr,
                ratio_mh_rr_to_unrestricted = mh_rr_vs_none_age_sex / ref_mh_rr,
                window = factor(window, levels = scen$window),
                core_profile = factor(core_profile, levels = c("All profiles", core_profile_levels))) |>
  dplyr::select(-ref_crude_rr, -ref_mh_rr) |>
  dplyr::arrange(approach, window, core_profile)
write_tab(scen_tab, "06a_restriction_scenarios_by_profile.csv")
add_check("6 restriction", "Unrestricted (kept) events equal 25,363", expected_counts$hosp_events,
          scen_tab$n_events[scen_tab$approach == "Unclassifiable kept as events" & scen_tab$window == "Unrestricted" &
                              scen_tab$core_profile == "All profiles"])
add_check("6 restriction", "Unrestricted (kept) profile events equal script 62", paste(hosp_support$n_events, collapse = ","),
          paste(scen_tab$n_events[scen_tab$approach == "Unclassifiable kept as events" & scen_tab$window == "Unrestricted" &
                                    scen_tab$core_profile != "All profiles"], collapse = ","))
scen_summary <- scen_tab |>
  dplyr::filter(core_profile != "All profiles", core_profile != "None") |>
  dplyr::group_by(approach, window) |>
  dplyr::summarise(max_abs_change_mh_rr_pct = 100 * max(abs(ratio_mh_rr_to_unrestricted - 1)),
                   profile_max_change = as.character(core_profile[which.max(abs(ratio_mh_rr_to_unrestricted - 1))])) |>
  dplyr::ungroup() |>
  dplyr::left_join(scen_tab |> dplyr::filter(core_profile == "All profiles") |>
                     dplyr::select(approach, window, n_cohort, n_events, n_events_reclassified_as_non_events,
                                   pct_of_unrestricted_events_retained), by = c("approach", "window"))
write_tab(scen_summary, "06b_restriction_scenarios_summary.csv")

## Reclassification by age group (kept-as-events approach).
recl_age <- purrr::map_dfr(thresholds, function(t) {
  H |> dplyr::group_by(age_group_rev) |>
    dplyr::summarise(n_hospitalised = dplyr::n(), n_reclassified = sum(valid & days_to_adm > t)) |>
    dplyr::mutate(window = paste0("<=", t, " days"), pct_reclassified = pct(n_reclassified, n_hospitalised))
})
write_tab(recl_age, "06c_reclassified_hospitalisations_by_age_group.csv")

## ============================================================
## 7. Figure
## ============================================================
log70("drawing figure")
bs <- 7
cum_at <- function(v, t) 100 * mean(v <= t)
med <- qna(v_all, 0.5); q1 <- qna(v_all, 0.25); q3 <- qna(v_all, 0.75)
tcol <- c("0–7 days" = "#1F5FA8", "8–14 days" = "#5B9BD5", "15–28 days" = "#E69F00", ">28 days" = "#8C2D04")
x_hist <- 42
a_data <- tibble::tibble(day = 0:x_hist, n = vapply(0:x_hist, function(t) sum(v_all == t), numeric(1))) |>
  dplyr::mutate(band = factor(dplyr::case_when(day <= 7 ~ "0–7 days", day <= 14 ~ "8–14 days",
                                               day <= 28 ~ "15–28 days", TRUE ~ ">28 days"), levels = names(tcol)))
n_tail <- sum(v_all > x_hist)
readr::write_csv(a_data, file.path(fd_dir, "fig_panelA_daily_counts_days_0_42.csv"))
add_check("7 figure", "Panel A daily counts + tail = valid intervals", n_v, sum(a_data$n) + n_tail)
ymax_a <- max(a_data$n)
note_a <- sprintf("Median %s d (IQR %s–%s)\nWithin 7 d: %s%%\nWithin 14 d: %s%%\nWithin 28 d: %s%%\nWithin 84 d: %s%%\nWithin 168 d: %s%%\n>%d d (not drawn): %s",
                  f1(med, 0), f1(q1, 0), f1(q3, 0), f1(cum_at(v_all, 7)), f1(cum_at(v_all, 14)), f1(cum_at(v_all, 28)),
                  f1(cum_at(v_all, 84)), f1(cum_at(v_all, 168)), x_hist, fmt_int(n_tail))
p_a <- ggplot(a_data) +
  geom_col(aes(day, n, fill = band), width = 0.85) +
  geom_vline(xintercept = c(7.5, 14.5, 28.5), linetype = "22", linewidth = 0.3, colour = ink_soft) +
  annotate("text", x = c(7.5, 14.5, 28.5), y = ymax_a * 1.04, label = c("7 d", "14 d", "28 d"), hjust = -0.1,
           vjust = 0, size = 2.2, colour = ink_soft, family = "Arial") +
  annotate("label", x = 29.4, y = ymax_a * 0.97, hjust = 0, vjust = 1, size = 2.1, family = "Arial",
           colour = ink, lineheight = 1.05, fill = "white", linewidth = 0, border.colour = NA,
           label.padding = unit(0.6, "mm"), label = note_a) +
  scale_x_continuous(breaks = seq(0, x_hist, 7), limits = c(-0.6, x_hist + 4), expand = c(0, 0)) +
  scale_y_continuous(labels = fmt_int, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = tcol, guide = "none") +
  labs(tag = "A", title = "Time from symptom onset to hospital admission",
       subtitle = sprintf("Hospitalisations with valid dates (n = %s of %s); daily bins, days 0–%d",
                          fmt_int(n_v), fmt_int(n_H), x_hist),
       x = "Days from symptom onset to admission", y = "Hospitalisations per day") +
  theme_rev(bs) + tag_theme + theme(panel.grid.major.x = element_blank(),
                                    panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))

## ECDFs on a pseudo-log day axis so the 7-168-day windows are all visible.
x_max <- 365
ecdf_grid <- function(v, group, days = 0:x_max) {
  tibble::tibble(group = group, day = days, cum_pct = vapply(days, function(t) cum_at(v, t), numeric(1)), n = length(v))
}
day_trans <- scales::pseudo_log_trans(sigma = 1, base = exp(1))
day_breaks <- c(0, 1, 3, 7, 14, 28, 84, 168, 365)
ecdf_panel <- function(dat, cols, tag, title, subtitle, legend_lab) {
  ggplot(dat, aes(day, cum_pct, colour = group)) +
    geom_vline(xintercept = thresholds, linetype = "22", linewidth = 0.25, colour = ink_muted) +
    geom_step(direction = "hv", linewidth = 0.45) +
    scale_colour_manual(values = cols, labels = legend_lab, name = NULL) +
    scale_x_continuous(trans = day_trans, breaks = day_breaks, limits = c(0, x_max), expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"), limits = c(0, 100),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(tag = tag, title = title, subtitle = subtitle,
         x = "Days from symptom onset to admission (pseudo-log scale)", y = "Hospitalisations admitted (cumulative %)") +
    theme_rev(bs) + tag_theme +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.04), legend.justification = c(1, 0),
          legend.background = element_rect(fill = "white", colour = NA), legend.key.height = unit(2.6, "mm"),
          legend.text = element_text(size = bs - 1),
          panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col)) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 0.8)))
}
Hv <- dplyr::filter(H, valid)
b_data <- purrr::map_dfr(age_levels_rev, function(a) ecdf_grid(Hv$days_to_adm[Hv$age_group_rev == a], a)) |>
  dplyr::mutate(group = factor(group, levels = age_levels_rev))
age_cols <- setNames(c("#9E0142", "#F46D43", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2"), age_levels_rev)
lab_b <- setNames(sprintf("%s (n = %s)", age_display[age_levels_rev],
                          fmt_int(by_age$n_valid_interval[match(age_levels_rev, by_age$age_group_rev)])), age_levels_rev)
readr::write_csv(b_data, file.path(fd_dir, "fig_panelB_ecdf_by_age_group.csv"))
p_b <- ecdf_panel(b_data, age_cols, tag = "B", title = "By age group",
                  subtitle = "Revised paediatric age groups; conditional on hospitalisation", legend_lab = lab_b)

c_data <- purrr::map_dfr(core_profile_levels, function(p) ecdf_grid(Hv$days_to_adm[Hv$core_profile == p], p)) |>
  dplyr::mutate(group = factor(group, levels = core_profile_levels))
lab_c <- setNames(sprintf("%s (n = %s)", profile_display[core_profile_levels],
                          fmt_int(by_profile$n_valid_interval[match(core_profile_levels, by_profile$core_profile)])),
                  core_profile_levels)
readr::write_csv(c_data, file.path(fd_dir, "fig_panelC_ecdf_by_profile.csv"))
p_c <- ecdf_panel(c_data, profile_colours, tag = "C", title = "By multimorbidity profile",
                  subtitle = "Conditional on hospitalisation", legend_lab = lab_c)

ccol <- setNames(c("#1F5FA8", "#BDBDBD", "#E69F00", "#8C2D04"), cls_levels)
cls_short <- setNames(c("Valid interval", "Admission date missing", "Onset date missing", "Admission before onset"), cls_levels)
d_data <- H |> dplyr::count(year_num, timing_class, .drop = FALSE) |>
  dplyr::group_by(year_num) |> dplyr::mutate(total = sum(n), prop = n / total) |> dplyr::ungroup() |>
  dplyr::mutate(timing_class = factor(timing_class, levels = rev(cls_levels)))
readr::write_csv(d_data, file.path(fd_dir, "fig_panelD_timing_class_by_year.csv"))
add_check("7 figure", "Panel D totals equal year table", paste(by_year$n_hospitalised, collapse = ","),
          paste(dplyr::distinct(d_data, year_num, total)$total, collapse = ","))
d_lab <- dplyr::distinct(d_data, year_num, total)
cls_present <- cls_levels[cls_levels %in% as.character(H$timing_class)]   # empty classes left out of the legend
p_d <- ggplot(d_data, aes(factor(year_num), prop, fill = timing_class)) +
  geom_col(width = 0.75, colour = NA) +
  geom_text(data = d_lab, aes(x = factor(year_num), y = 1.015, label = fmt_int(total)), inherit.aes = FALSE,
            vjust = 0, size = 2.0, family = "Arial", colour = ink_soft) +
  scale_fill_manual(values = ccol, labels = cls_short[cls_present], breaks = cls_present, name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(x) paste0(100 * x, "%"),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(tag = "D", title = "Admission-date completeness by year",
       subtitle = "Share of hospitalisations; numbers above bars = hospitalisations",
       x = "Year of symptom onset (notification if onset missing)", y = "Hospitalisations (%)") +
  theme_rev(bs) + tag_theme +
  theme(legend.position = "bottom", legend.key.size = unit(2.6, "mm"), legend.text = element_text(size = bs - 1),
        panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col)) +
  guides(fill = guide_legend(nrow = 1))

fig <- patchwork::wrap_plots(list(p_a, p_b, p_c, p_d), ncol = 2, widths = c(1, 1), heights = c(1, 1.08))
save_figure(fig, "Figure_hospitalisation_timing_audit", width = 183, height = 170, dir = fig_dir,
            formats = c("pdf", "png"))
add_check("7 figure", "Figure files written (pdf, png)", "TRUE,TRUE",
          paste(file.exists(file.path(fig_dir, c("Figure_hospitalisation_timing_audit.pdf",
                                                  "Figure_hospitalisation_timing_audit.png"))), collapse = ","))

## ============================================================
## 8. Key numbers and legend
## ============================================================
key <- tibble::tribble(
  ~quantity, ~value,
  "Hospitalisation cohort N", fmt_int(nrow(hc)),
  "Hospitalisations", fmt_int(n_H),
  "Admission date recorded, n (%)", sprintf("%s (%s%%)", fmt_int(n_H - overall$n_admission_date_missing), f1(overall$pct_admission_date_recorded)),
  "Onset date missing (admission recorded)", fmt_int(overall$n_onset_date_missing),
  "Negative interval", sprintf("%s (%s%% of dated)", fmt_int(overall$n_negative_interval), f1(overall$pct_negative_of_dated, 2)),
  "Valid interval, n (%)", sprintf("%s (%s%%)", fmt_int(n_v), f1(overall$pct_valid_interval)),
  "Median (IQR) days", sprintf("%s (%s–%s)", f1(med, 0), f1(q1, 0), f1(q3, 0)),
  "P90 / P95 / P99 days", sprintf("%s / %s / %s", f1(overall$p90_days, 0), f1(overall$p95_days, 0), f1(overall$p99_days, 0)),
  "Day 0, n (%)", sprintf("%s (%s%%)", fmt_int(overall$n_day0), f1(overall$pct_day0)),
  "Non-hospitalised records with an admission date", fmt_int(nonhosp_with_adm),
  "Admitted on or before the notification date (of admissions with both dates)",
    sprintf("%s%%", f1(pct(sum(H$days_notif_to_adm <= 0, na.rm = TRUE), sum(!is.na(H$days_notif_to_adm))))),
  "Median (IQR) days notification to admission",
    sprintf("%s (%s to %s)", f1(qna(H$days_notif_to_adm, 0.5), 0), f1(qna(H$days_notif_to_adm, 0.25), 0),
            f1(qna(H$days_notif_to_adm, 0.75), 0)))
for (t in thresholds) key <- dplyr::bind_rows(key, tibble::tibble(
  quantity = sprintf("Beyond %d days, n (%% of valid)", t),
  value = sprintf("%s (%s%%)", fmt_int(overall[[paste0("n_beyond_", t)]]), f1(overall[[paste0("pct_beyond_", t)]], 2))))
write_tab(key, "00_key_numbers.csv")

title_fig <- "Supplementary Figure. Time from symptom onset to hospital admission among hospitalised chikungunya cases"
leg_fig <- paste0(
  "Hospitalisations in the primary hospitalisation cohort (confirmed chikungunya, 2017–2025, complete diabetes, hypertension and ",
  "chronic kidney disease status, recorded hospitalisation status; n = ", fmt_int(n_H), " hospitalisations among ",
  fmt_int(nrow(hc)), " cases). The interval is the SINAN admission date (DT_INTERNA) minus the date of symptom onset ",
  "(DT_SIN_PRI); the notification date is never substituted for a missing onset date. (A) Daily distribution over days 0–",
  x_hist, " for the ", fmt_int(n_v), " hospitalisations with both dates and admission on or after onset; ", fmt_int(n_tail),
  " admissions after day ", x_hist, " are not drawn but are included in the summary statistics. (B, C) Cumulative percentage ",
  "admitted by days since onset, by revised age group and by multimorbidity profile, on a pseudo-logarithmic day axis; dashed ",
  "lines mark 7, 14, 28, 84 and 168 days. Curves are conditional on hospitalisation and are not cumulative incidence curves. ",
  "(D) Completeness of the admission date and validity of the interval among hospitalisations, by year of symptom onset ",
  "(notification year when onset is missing, as in the cohort definition). Descriptive and unadjusted.")
write_legend <- function(title, legend, path) {   # same layout as scripts 64 and 66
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
write_legend(title_fig, leg_fig, file.path(leg_dir, "Figure_hospitalisation_timing_audit_title_legend.docx"))
writeLines(c(paste0("**", title_fig, "**"), "", leg_fig),
           file.path(leg_dir, "Figure_hospitalisation_timing_audit_title_legend.md"), useBytes = TRUE)

## ============================================================
## 9. Validation summary
## ============================================================
add_check("4 strata", "Year rows (valid intervals) sum to overall", n_v, sum(by_year$n_valid_interval))
add_check("4 strata", "Overall percentiles monotone (p05<=q1<=median<=q3<=p95<=p99<=max)", "TRUE",
          as.character(with(overall, p05_days <= q1_days && q1_days <= median_days && median_days <= q3_days &&
                              q3_days <= p95_days && p95_days <= p99_days && p99_days <= max_days)))
add_check("6 restriction", "Kept-as-events: cohort N unchanged in every window", "TRUE",
          as.character(all(scen_tab$n_cohort[scen_tab$approach == "Unclassifiable kept as events" &
                                               scen_tab$core_profile == "All profiles"] == nrow(hc))))
add_check("6 restriction", "Kept-as-events: events reclassified at each window equal valid intervals beyond it",
          paste(c(0, sapply(thresholds, function(t) sum(v_all > t))), collapse = ","),
          paste(scen_tab$n_events_reclassified_as_non_events[scen_tab$approach == "Unclassifiable kept as events" &
                                                               scen_tab$core_profile == "All profiles"], collapse = ","))
validation <- dplyr::bind_rows(checks)
readr::write_csv(validation, file.path(val_dir, "validation_checks.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_70.txt"))
print(as.data.frame(validation), right = FALSE)
if (!all(validation$pass)) stop("Validation failed - see ", file.path(val_dir, "validation_checks.csv"))
log70("done: %d checks passed; outputs in %s", nrow(validation), out_dir)
