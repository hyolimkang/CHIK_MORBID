# ---------------------------------------------------------------------------
# ref7_9profiles/r9_63_sensitivity.R   (adapted from script 63)
#
# The ten sensitivity refits of script 63 under the nine-profile definition:
# same specifications, 1,000 coefficient draws each (seeds 6300 + i; primary
# model on restricted targets 6350 + i), same targets and restrictions.
#   Hospitalisation (vs hospitalisation_H2): H0, H2_k5, H2_k15, H2_sp_x0.25,
#     H2_sp_x4, H2_age15plus, H2_C1 (state-years with >= 100 eligible cases and
#     >= 70% hospitalisation recording)
#   Mortality (vs mortality_H0): fs_original, fs_global, H0_k20
# State-year completeness is derived from the SAME source population as the
# original analysis (the full eligible core-3 population, unclassifiable
# records included), so the qualifying state-years are unchanged; the
# restricted cohort then excludes unclassifiable records like the main fit.
# None of these estimates enters Figures 1-3 or Table 2.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(tibble); library(purrr); library(readr)
})
options(warn = 1)
source("02_Script/ref7_9profiles/r9_functions.R")

B_sens <- 1000
n_threads <- max(1, min(8, parallel::detectCores() - 2))
log63 <- function(...) r9_log("r9-63", ...)
pv <- "profile9"; lv <- profile9_levels; ref <- profile9_ref
t_start <- Sys.time()

co <- r9_build_cohorts()
cohorts <- list(hosp = co$hosp9, death = co$death9)
stopifnot(nrow(co$hosp) == expected_counts$hosp_n, nrow(co$death) == expected_counts$death_n,
          !anyNA(cohorts$hosp$profile9), !anyNA(cohorts$death$profile9))

primary <- list(
  hospitalisation_H2 = readRDS(file.path(r9_dir, "models", "hospitalisation_H2_profile9_primary.rds")),
  mortality_H0 = readRDS(file.path(r9_dir, "models", "mortality_H0_profile9_primary.rds")))
stopifnot(nrow(primary$hospitalisation_H2$model) == nrow(cohorts$hosp),
          nrow(primary$mortality_H0$model) == nrow(cohorts$death))

base <- "y ~ profile9 + sex + year + s(uf_residence, bs = 're')"
h2_terms <- function(k) sprintf("+ s(age_years, k = %d, bs = 'ts') + s(age_years, profile9, bs = 'fs', k = %d, m = 1)", k, k)

## Restricted targets.
hosp15 <- dplyr::filter(cohorts$hosp, age_years >= 15) |> dplyr::mutate(age_group = droplevels(age_group))
completeness <- co$eligible |>
  dplyr::group_by(uf_residence, year) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_known = sum(hospitalised %in% c("no", "yes")),
                   n_unclassifiable = sum(profile9_status == "unclassifiable"), .groups = "drop") |>
  dplyr::mutate(recording = n_known / n_eligible, qualifies = n_eligible >= 100 & recording >= 0.70)
qual <- dplyr::filter(completeness, qualifies)
hosp_c1_orig_n <- nrow(dplyr::semi_join(co$hosp, qual, by = c("uf_residence", "year")))
hosp_c1 <- cohorts$hosp |> dplyr::semi_join(qual, by = c("uf_residence", "year")) |>
  dplyr::mutate(uf_residence = droplevels(uf_residence), year = droplevels(year))
## Would the qualifying set change if unclassifiable records were removed first?
alt_qual <- co$eligible |> dplyr::filter(profile9_status != "unclassifiable") |>
  dplyr::group_by(uf_residence, year) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_known = sum(hospitalised %in% c("no", "yes")), .groups = "drop") |>
  dplyr::filter(n_eligible >= 100, n_known / n_eligible >= 0.70)
elig_doc <- tibble::tribble(
  ~item, ~value,
  "State-years in the eligible population", nrow(completeness),
  "Qualifying state-years (>= 100 eligible, >= 70% hospitalisation recording; original source population)", nrow(qual),
  "Qualifying state-years if unclassifiable records were removed before computing completeness", nrow(alt_qual),
  "Qualifying sets identical (1 = yes)",
    as.numeric(setequal(paste(qual$uf_residence, qual$year), paste(alt_qual$uf_residence, alt_qual$year))),
  "Unclassifiable eligible records located in qualifying state-years", sum(qual$n_unclassifiable),
  "C1 restricted hospitalisation cohort, eight-profile records (original analysis definition)", hosp_c1_orig_n,
  "C1 restricted hospitalisation cohort, nine-profile records (this run)", nrow(hosp_c1),
  "Age >= 15 hospitalisation cohort, eight-profile records", sum(co$hosp$age_years >= 15),
  "Age >= 15 hospitalisation cohort, nine-profile records (this run)", nrow(hosp15))
readr::write_csv(elig_doc, file.path(r9_dir, "validation", "sensitivity_eligibility_changes.csv"))
readr::write_csv(dplyr::mutate(completeness, uf_residence = as.character(uf_residence), year = as.character(year)),
                 file.path(r9_dir, "validation", "sensitivity_state_year_completeness.csv"))
print(as.data.frame(elig_doc), right = FALSE)
rm(co); invisible(gc())

sp_fixed <- function(mult) {
  sp <- primary$hospitalisation_H2$sp
  i <- grepl("profile9", names(sp), fixed = TRUE); stopifnot(sum(i) == 2)
  sp[i] <- sp[i] * mult; sp
}

runs <- list(
  list(id = "hosp_H0", outcome = "hosp", f = paste(base, "+ s(age_years, k = 10, bs = 'ts')"), data = "full"),
  list(id = "hosp_H2_k5", outcome = "hosp", f = paste(base, "+ s(age_years, k = 10, bs = 'ts') + s(age_years, profile9, bs = 'fs', k = 5, m = 1)"), data = "full"),
  list(id = "hosp_H2_k15", outcome = "hosp", f = paste(base, h2_terms(15)), data = "full"),
  list(id = "hosp_H2_sp_x0.25", outcome = "hosp", f = paste(base, h2_terms(10)), data = "full", sp = sp_fixed(0.25)),
  list(id = "hosp_H2_sp_x4", outcome = "hosp", f = paste(base, h2_terms(10)), data = "full", sp = sp_fixed(4)),
  list(id = "hosp_H2_age15plus", outcome = "hosp", f = paste(base, h2_terms(10)), data = "age15"),
  list(id = "hosp_H2_C1_completeness70", outcome = "hosp", f = paste(base, h2_terms(10)), data = "c1"),
  list(id = "death_fs_original", outcome = "death", f = paste(base, "+ s(age_years, profile9, bs = 'fs', k = 10)"), data = "full"),
  list(id = "death_fs_global", outcome = "death", f = paste(base, h2_terms(10)), data = "full"),
  list(id = "death_H0_k20", outcome = "death", f = paste(base, "+ s(age_years, k = 20, bs = 'ts')"), data = "full")
)
data_for <- function(r) switch(r$data, full = cohorts[[r$outcome]], age15 = hosp15, c1 = hosp_c1)
groups_for <- function(r) if (r$data == "age15") age_levels[-1] else age_levels
prim_id <- c(hosp = "hospitalisation_H2", death = "mortality_H0")

overall_rows <- list(); age_rows <- list(); fit_rows <- list()
for (i in seq_along(runs)) {
  r <- runs[[i]]; d <- data_for(r); grp <- groups_for(r)
  stopifnot(identical(levels(droplevels(d$profile9)), lv))
  log63("fitting %s (n = %d)", r$id, nrow(d))
  fit <- pm_fit(r$f, d, n_threads, sp = r$sp)
  bd <- pm_draw_coefs(fit, B_sens, 6300 + i)
  s <- r9_standardise(fit, d, bd, pv, lv, groups = grp)
  sup <- r9_support(d, pv)
  overall_rows[[r$id]] <- r9_overall_table(s, r$id, r$outcome, sup, ref) |> dplyr::mutate(target = r$data)
  age_rows[[r$id]] <- r9_age_table(s, r$id, r$outcome, ref) |> dplyr::mutate(target = r$data)
  fit_rows[[r$id]] <- tibble::tibble(model_id = r$id, outcome = r$outcome, target = r$data, formula = r$f,
                                     smoothing = ifelse(is.null(r$sp), "estimated (fREML)", "fixed"),
                                     n = nrow(d), events = sum(d$y), aic = stats::AIC(fit),
                                     total_edf = sum(fit$edf), n_warnings = length(fit$audit_warnings),
                                     warnings = paste(unique(fit$audit_warnings), collapse = " | "),
                                     draws = B_sens, draw_seed = 6300 + i, fit_seconds = fit$audit_seconds)
  ## Primary model on the same restricted target (common-target comparison).
  if (r$data != "full") {
    pf <- primary[[prim_id[[r$outcome]]]]
    pbd <- pm_draw_coefs(pf, B_sens, 6350 + i)
    ps <- r9_standardise(pf, d, pbd, pv, lv, groups = grp)
    pid <- paste0(prim_id[[r$outcome]], "_on_", r$data, "_target")
    overall_rows[[pid]] <- r9_overall_table(ps, pid, r$outcome, sup, ref) |> dplyr::mutate(target = r$data)
    age_rows[[pid]] <- r9_age_table(ps, pid, r$outcome, ref) |> dplyr::mutate(target = r$data)
  }
  rm(fit); invisible(gc())
}

## Primary estimates (r9_62, 4,000 draws) as the comparator on the full target.
prim_overall <- readr::read_csv(file.path(r9_dir, "estimates", "overall_profile_estimates_full.csv"), show_col_types = FALSE) |>
  dplyr::rename(profile = profile9) |>
  dplyr::mutate(risk = std_risk_pct / 100, risk_lower = std_risk_lower_pct / 100, risk_upper = std_risk_upper_pct / 100,
                outcome = ifelse(model_id == "hospitalisation_H2", "hosp", "death"), target = "full")
prim_age <- readr::read_csv(file.path(r9_dir, "supplementary", "age_specific_profile_estimates.csv"), show_col_types = FALSE) |>
  dplyr::rename(profile = profile9) |>
  dplyr::mutate(outcome = ifelse(model_id == "hospitalisation_H2", "hosp", "death"), target = "full")

ov_cols <- c("outcome", "model_id", "target", "profile", "n_cases", "n_events", "risk", "risk_lower", "risk_upper",
             "rr", "rr_lower", "rr_upper", "rd_pp", "rd_lower_pp", "rd_upper_pp")
all_overall <- dplyr::bind_rows(dplyr::select(prim_overall, dplyr::all_of(ov_cols)),
                                dplyr::select(dplyr::bind_rows(overall_rows), dplyr::all_of(ov_cols))) |>
  dplyr::mutate(role = ifelse(model_id %in% prim_id, "PRIMARY",
                              ifelse(grepl("_on_", model_id), "primary model on restricted target", "sensitivity")))
comparator <- all_overall |>
  dplyr::filter(role != "sensitivity") |>
  dplyr::transmute(outcome, target, profile, ref_risk = risk, ref_rr = rr)
all_overall <- all_overall |>
  dplyr::left_join(comparator, by = c("outcome", "target", "profile")) |>
  dplyr::mutate(risk_ratio_vs_primary = risk / ref_risk, rr_ratio_vs_primary = rr / ref_rr,
                rr_excludes_1 = rr_lower > 1 | rr_upper < 1, reference_profile = ref)
readr::write_csv(dplyr::rename(all_overall, profile9 = profile),
                 file.path(r9_dir, "supplementary", "primary_vs_alternative_models.csv"))

age_cols <- c("outcome", "model_id", "target", "age_group", "profile", "std_risk_pct", "std_risk_lower_pct",
              "std_risk_upper_pct", "rr", "rr_lower", "rr_upper")
age_support <- prim_age |> dplyr::select(outcome, age_group, profile, n_cases, n_events, support_category)
all_age <- dplyr::bind_rows(dplyr::select(prim_age, dplyr::all_of(age_cols)),
                            dplyr::select(dplyr::bind_rows(age_rows), dplyr::all_of(age_cols))) |>
  dplyr::left_join(age_support, by = c("outcome", "age_group", "profile"))
age_cmp <- all_age |>
  dplyr::filter(model_id %in% prim_id | grepl("_on_", model_id)) |>
  dplyr::transmute(outcome, target, age_group, profile, ref_risk_pct = std_risk_pct, ref_rr = rr)
all_age <- all_age |>
  dplyr::left_join(age_cmp, by = c("outcome", "target", "age_group", "profile")) |>
  dplyr::mutate(rr_ratio_vs_primary = rr / ref_rr, risk_ratio_vs_primary = std_risk_pct / ref_risk_pct)
readr::write_csv(dplyr::rename(all_age, profile9 = profile),
                 file.path(r9_dir, "supplementary", "age_specific_RR_sensitivity.csv"))
readr::write_csv(dplyr::bind_rows(fit_rows), file.path(r9_dir, "validation", "sensitivity_model_fits.csv"))

## Compact summary: per model, how far overall RRs (vs none7) move from the primary model.
sens_summary <- all_overall |>
  dplyr::filter(role == "sensitivity", profile != ref) |>
  dplyr::group_by(outcome, model_id, target) |>
  dplyr::summarise(max_abs_log_rr_diff = max(abs(log(rr_ratio_vs_primary))),
                   profile_max_diff = profile[which.max(abs(log(rr_ratio_vs_primary)))],
                   n_profiles_rr_excludes_1 = sum(rr_excludes_1),
                   other_only_rr = rr[profile == "other_only"], other_only_rr_lower = rr_lower[profile == "other_only"],
                   other_only_rr_upper = rr_upper[profile == "other_only"], .groups = "drop")
readr::write_csv(sens_summary, file.path(r9_dir, "validation", "sensitivity_overall_summary.csv"))
print(as.data.frame(sens_summary), digits = 3)

## Side by side with the original eight-profile sensitivity summary (comparison artefact).
old_path <- file.path(pm_dir, "validation", "sensitivity_overall_summary.csv")
if (file.exists(old_path)) {
  old <- readr::read_csv(old_path, show_col_types = FALSE) |>
    dplyr::rename_with(~ paste0("eight_profile_", .x), -c(outcome, model_id, target))
  readr::write_csv(dplyr::left_join(dplyr::rename_with(sens_summary, ~ paste0("nine_profile_", .x), -c(outcome, model_id, target)),
                                    old, by = c("outcome", "model_id", "target")),
                   file.path(r9_dir, "comparison", "sensitivity_summary_eight_vs_nine_profiles.csv"))
}
log63("done in %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
