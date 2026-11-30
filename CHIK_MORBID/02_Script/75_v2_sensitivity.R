# ---------------------------------------------------------------------------
# 75_v2_sensitivity.R
#
# Revised primary analysis (v2) - Phase 4 sensitivity analyses (approved at
# checkpoint 1, D5). All use the same covariates, g-computation (seven age
# groups) and shared-draw framework as the primary analysis (script 74).
#
# Mortality (age scale stated for every model):
#   2 x 2  endpoint (84-day / unrestricted) x age scale (age / log(1 + age)),
#          4,000 draws each:
#            M_84d_log    = PRIMARY (script 74)
#            M_84d_lin    84-day, s(age, k = 10)
#            M_unr_log    unrestricted, s(log(1 + age), k = 10)
#            M_unr_lin    unrestricted, s(age, k = 10) = ORIGINAL validated H0
#                         (reconstructed, original draws)
#   M_unr_log_identical  unrestricted endpoint on the 84-day cohort (invalid-
#          date record excluded from both endpoints), 4,000 draws
#   M_84d_log_k20         s(log(1 + age), k = 20)                      1,000 draws
#   M_84d_log_fs_global   s(log_age) + s(log_age, profile, fs, m = 1)  1,000 draws
#   M_84d_log_fs_original s(log_age, profile, fs, k = 10) (no common smooth) 1,000
#   M_84d_log_excl1day    refit excluding ages coded exactly 1 day      1,000
#   M_84d_log_age1plus    refit excluding infants (< 1 year)            1,000
# Hospitalisation:
#   H_H2_log              H2 on log(1 + age) (common + profile deviations), 4,000
#   H_H2_excl1day         refit excluding ages coded exactly 1 day      1,000
#   H_H2_age1plus         refit excluding infants                       1,000
# Restricted-target refits are compared with the PRIMARY model standardised
# to the same restricted target (first 1,000 primary draws).
# Existing hospitalisation sensitivities (script 63) are unaffected and kept
# in 03_Output/primary_models_H2_H0_final/.
#
# Writes: 03_Output/primary_analysis_v2_84d/sensitivity/ (models/ git-ignored)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(readr); library(purrr)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
sen_dir <- file.path(pm2_dir, "sensitivity"); smod_dir <- file.path(sen_dir, "models"); val_dir <- file.path(pm2_dir, "validation")
for (d in c(sen_dir, smod_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
diag_cache <- "03_Output/cache/v2_diagnostic_fits"
n_threads <- max(1, min(8, parallel::detectCores() - 2))
log75 <- function(...) pm_log("75", ...)
grp <- age_schemes$B$levels; cutB <- function(a) cut_age_scheme(a, "B")
B_full <- 4000; B_sens <- 1000

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "75", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}

## ============================================================
## Cohorts and restricted targets
## ============================================================
co <- pm_build_cohorts(data_path, extra = TRUE)
el <- co$eligible
one_day <- pm_one_day_flag(data_path)
hosp_rows <- el$hospitalised %in% c("no", "yes"); d84_rows <- !is.na(el$died_from_chik_84d); d_rows <- !is.na(el$died_from_chik)
hosp <- co$hosp; death84 <- co$death84; death_unr <- co$death
death_unr_ident <- co$death[d84_rows[d_rows], ]
add_check("0 cohorts", "Identical cohort: unrestricted endpoint on the 84-day cohort rows", "983946,1049",
          paste(nrow(death_unr_ident), sum(death_unr_ident$y), sep = ","))
add_check("0 cohorts", "Identical cohort rows = 84-day cohort rows", TRUE,
          identical(death_unr_ident$age_years, death84$age_years) && identical(death_unr_ident$core_profile, death84$core_profile))
od_h <- one_day[hosp_rows]; od_d <- one_day[d84_rows]
add_check("0 cohorts", "Records coded exactly 1 day (eligible / hosp / 84-day)", "2645,1809",
          paste(sum(one_day), sum(od_h), sep = ","))
rm(co, el); invisible(gc())
targets <- list(
  hosp_full = hosp, hosp_excl1day = hosp[!od_h, ], hosp_age1plus = dplyr::filter(hosp, age_years >= 1),
  d84_full = death84, d84_excl1day = death84[!od_d, ], d84_age1plus = dplyr::filter(death84, age_years >= 1),
  unr_full = death_unr, unr_identical = death_unr_ident)
groups_for <- function(t) if (grepl("age1plus", t)) grp[-1] else grp

## ============================================================
## Model registry
## ============================================================
base <- "y ~ core_profile + sex + year + s(uf_residence, bs = 're')"
f_lin <- primary_models$mortality_H0$formula
f_log <- primary_models_v2$mortality_H0_84d$formula
f_h2 <- primary_models$hospitalisation_H2$formula
f_h2_log <- paste(base, "+ s(log_age, k = 10, bs = 'ts') + s(log_age, core_profile, bs = 'fs', k = 10, m = 1)")
runs <- list(
  list(id = "M_84d_lin", outcome = "death84", data = "d84_full", f = f_lin, scale = "age", B = B_full, cache = "H0_84d_diagnostic.rds"),
  list(id = "M_unr_log", outcome = "death_unrestricted", data = "unr_full", f = f_log, scale = "log(1 + age)", B = B_full),
  list(id = "M_unr_log_identical", outcome = "death_unrestricted", data = "unr_identical", f = f_log, scale = "log(1 + age)", B = B_full),
  list(id = "M_84d_log_k20", outcome = "death84", data = "d84_full", scale = "log(1 + age)", B = B_sens,
       f = paste(base, "+ s(log_age, k = 20, bs = 'ts')")),
  list(id = "M_84d_log_fs_global", outcome = "death84", data = "d84_full", scale = "log(1 + age)", B = B_sens,
       f = paste(base, "+ s(log_age, k = 10, bs = 'ts') + s(log_age, core_profile, bs = 'fs', k = 10, m = 1)")),
  list(id = "M_84d_log_fs_original", outcome = "death84", data = "d84_full", scale = "log(1 + age)", B = B_sens,
       f = paste(base, "+ s(log_age, core_profile, bs = 'fs', k = 10)")),
  list(id = "M_84d_log_excl1day", outcome = "death84", data = "d84_excl1day", f = f_log, scale = "log(1 + age)", B = B_sens),
  list(id = "M_84d_log_age1plus", outcome = "death84", data = "d84_age1plus", f = f_log, scale = "log(1 + age)", B = B_sens),
  list(id = "H_H2_log", outcome = "hosp", data = "hosp_full", f = f_h2_log, scale = "log(1 + age)", B = B_full,
       cache = "H2_logage_diagnostic.rds"),
  list(id = "H_H2_excl1day", outcome = "hosp", data = "hosp_excl1day", f = f_h2, scale = "age", B = B_sens,
       cache = "H2_excl_1day_diagnostic.rds"),
  list(id = "H_H2_age1plus", outcome = "hosp", data = "hosp_age1plus", f = f_h2, scale = "age", B = B_sens))

## ============================================================
## Primary and original models (comparators)
## ============================================================
std_primary <- readRDS(file.path(pm2_dir, "estimates", "primary_v2_standardised_risk_draws.rds"))
fit_m <- readRDS(file.path(pm2_dir, "models", "mortality_H0_84d_primary.rds"))
dm <- readRDS(file.path(pm2_dir, "estimates", "coefficient_draws_mortality_84d.rds"))$beta_draws
h2 <- readRDS("03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds")
dh <- sweep(readRDS(file.path(pm_dir, "estimates", "coefficient_draws_hospitalisation.rds"))$beta_draws, 2,
            h2$basis_sign_alignment, `*`)
h0 <- readRDS("03_Output/cache/primary_models_reconstructed/mortality_H0_reconstructed.rds")
d0 <- readRDS(file.path(pm_dir, "estimates", "coefficient_draws_mortality.rds"))
add_check("1 comparators", "Original H0 draws: names match reconstructed model; no sign flips", TRUE,
          identical(d0$coef_names, names(coef(h0))) && all(h0$basis_sign_alignment == 1))
d0 <- d0$beta_draws

res <- list()   # id -> list(s, target, outcome, B, fit summary)
add_res <- function(id, s, target, outcome, scale, f, B, fit, role, comparator) {
  res[[id]] <<- list(s = s, target = target, outcome = outcome, scale = scale, formula = f, B = B, role = role,
                     comparator = comparator,
                     fit = tibble::tibble(model_id = id, outcome = outcome, target = target, age_scale = scale, formula = f,
                                          n = nrow(fit$model), events = sum(fit$y), aic = stats::AIC(fit),
                                          total_edf = sum(fit$edf), converged = isTRUE(fit$converged),
                                          n_warnings = length(fit$audit_warnings), draws = B))
}
add_res("PRIMARY_mortality_H0_84d", std_primary$mortality_H0_84d, "d84_full", "death84", "log(1 + age)", f_log, 4000, fit_m,
        "primary", NA)
add_res("PRIMARY_hospitalisation_H2", std_primary$hospitalisation_H2, "hosp_full", "hosp", "age", f_h2, 4000, h2, "primary", NA)
log75("original H0 (unrestricted, linear age) on scheme B")
add_res("M_unr_lin", pm_standardise(h0, targets$unr_full, d0, groups = grp, cut_fun = cutB), "unr_full", "death_unrestricted",
        "age", f_lin, 4000, h0, "2x2: original validated H0", "PRIMARY_mortality_H0_84d")
rm(d0); invisible(gc())

## ============================================================
## Sensitivity fits
## ============================================================
fit_rows <- list()
for (i in seq_along(runs)) {
  r <- runs[[i]]; d <- targets[[r$data]]
  cf <- if (!is.null(r$cache)) file.path(diag_cache, r$cache) else NA
  if (!is.na(cf) && file.exists(cf)) {
    fit <- readRDS(cf)
    add_check("2 fits", paste("Cached fit matches its target data:", r$id), TRUE,
              nrow(fit$model) == nrow(d) && identical(as.integer(fit$y), d$y) &&
                identical(paste(deparse(formula(fit), width.cutoff = 500L), collapse = ""),
                          paste(deparse(stats::as.formula(r$f), width.cutoff = 500L), collapse = "")))
  } else {
    log75("fitting %s (n = %d)", r$id, nrow(d))
    fit <- pm_fit(r$f, d, n_threads)
  }
  if (r$outcome != "hosp") saveRDS(fit, file.path(smod_dir, paste0(r$id, ".rds")))
  bd <- pm_draw_coefs(fit, r$B, 7300 + i)
  log75("standardising %s (B = %d)", r$id, r$B)
  s <- pm_standardise(fit, d, bd, groups = groups_for(r$data), cut_fun = cutB)
  comp <- if (r$data %in% c("d84_full", "unr_full", "unr_identical")) "PRIMARY_mortality_H0_84d" else
    if (r$data == "hosp_full") "PRIMARY_hospitalisation_H2" else paste0("PRIMARY_on_", r$data)
  add_res(r$id, s, r$data, r$outcome, r$scale, r$f, r$B, fit, "sensitivity", comp)
  rm(fit, bd, s); invisible(gc())
}
## Primary models standardised to the restricted targets (first 1,000 primary draws).
for (t in c("d84_excl1day", "d84_age1plus", "hosp_excl1day", "hosp_age1plus")) {
  log75("primary model on restricted target %s", t)
  if (grepl("^hosp", t)) {
    s <- pm_standardise(h2, targets[[t]], dh[seq_len(B_sens), ], groups = groups_for(t), cut_fun = cutB)
    add_res(paste0("PRIMARY_on_", t), s, t, "hosp", "age", f_h2, B_sens, h2, "primary on restricted target", NA)
  } else {
    s <- pm_standardise(fit_m, targets[[t]], dm[seq_len(B_sens), ], groups = groups_for(t), cut_fun = cutB)
    add_res(paste0("PRIMARY_on_", t), s, t, "death84", "log(1 + age)", f_log, B_sens, fit_m, "primary on restricted target", NA)
  }
}
saveRDS(lapply(res, function(x) x$s), file.path(sen_dir, "sensitivity_standardised_risk_draws.rds"))

## ============================================================
## Tables
## ============================================================
log75("tables")
sup_for <- function(t) pm_support(targets[[t]])
age_sup_for <- function(t) pm_age_support(dplyr::mutate(targets[[t]], age_group = factor(as.character(cutB(age_years)),
                                                                                      levels = groups_for(t))))
meta <- dplyr::bind_rows(lapply(res, function(x) x$fit)) |>
  dplyr::mutate(role = vapply(res, `[[`, character(1), "role"),
                comparator = vapply(res, function(x) as.character(x$comparator), character(1)))
readr::write_csv(meta, file.path(sen_dir, "sensitivity_model_registry.csv"))
overall <- purrr::imap_dfr(res, function(x, id) pm_overall_table(x$s, id, x$outcome, sup_for(x$target)) |>
                             dplyr::mutate(target = x$target, age_scale = x$scale, role = x$role, comparator = x$comparator))
age_tab <- purrr::imap_dfr(res, function(x, id) pm_age_table(x$s, id, x$outcome) |>
                             dplyr::left_join(age_sup_for(x$target), by = c("age_group", "core_profile")) |>
                             dplyr::mutate(target = x$target, age_scale = x$scale, role = x$role, comparator = x$comparator))
contr <- purrr::imap_dfr(res, function(x, id) pm_contrasts(x$s, id, x$outcome, sup_for(x$target)) |>
                           dplyr::mutate(target = x$target, age_scale = x$scale, role = x$role))
## Ratio to the comparator (same target).
ref_o <- dplyr::select(overall, comparator = model_id, core_profile, ref_risk = risk, ref_rr = rr, ref_rd = rd_vs_none_pp)
overall <- overall |> dplyr::left_join(ref_o, by = c("comparator", "core_profile")) |>
  dplyr::mutate(risk_ratio_vs_comparator = risk / ref_risk, rr_ratio_vs_comparator = rr / ref_rr,
                rd_diff_vs_comparator_pp = rd_vs_none_pp - ref_rd, rr_excludes_1 = rr_lower > 1 | rr_upper < 1)
ref_a <- dplyr::select(age_tab, comparator = model_id, age_group, core_profile, ref_risk_pct = std_risk_pct, ref_rr = rr)
age_tab <- age_tab |> dplyr::left_join(ref_a, by = c("comparator", "age_group", "core_profile")) |>
  dplyr::mutate(risk_ratio_vs_comparator = std_risk_pct / ref_risk_pct, rr_ratio_vs_comparator = rr / ref_rr)
readr::write_csv(overall, file.path(sen_dir, "sensitivity_overall_estimates.csv"))
readr::write_csv(age_tab, file.path(sen_dir, "sensitivity_age_specific_estimates.csv"))
readr::write_csv(contr, file.path(sen_dir, "sensitivity_within_count_contrasts.csv"))
summ <- overall |> dplyr::filter(role == "sensitivity" | model_id == "M_unr_lin", core_profile != "None") |>
  dplyr::group_by(model_id, outcome, target, age_scale) |>
  dplyr::summarise(comparator = comparator[1],
                   max_abs_rr_change_pct = 100 * max(abs(rr_ratio_vs_comparator - 1)),
                   profile_max_rr_change = core_profile[which.max(abs(rr_ratio_vs_comparator - 1))],
                   max_abs_rr_change_pct_excl_sparse = 100 * max(abs(rr_ratio_vs_comparator[n_events >= 10] - 1)),
                   n_profiles_rr_excludes_1 = sum(rr_excludes_1)) |>
  dplyr::ungroup()
readr::write_csv(summ, file.path(sen_dir, "sensitivity_summary.csv"))

## 2 x 2 mortality comparison (overall RR, risk, RD per profile).
cells <- c(`84-day x log(1 + age) [PRIMARY]` = "PRIMARY_mortality_H0_84d", `84-day x age` = "M_84d_lin",
           `Unrestricted x log(1 + age)` = "M_unr_log", `Unrestricted x age [ORIGINAL]` = "M_unr_lin")
two <- overall |> dplyr::filter(model_id %in% cells) |>
  dplyr::mutate(cell = names(cells)[match(model_id, cells)],
                endpoint = ifelse(grepl("^84", cell), "84-day", "Unrestricted"),
                age_scale_cell = ifelse(grepl("log", cell), "log(1 + age)", "age")) |>
  dplyr::select(cell, endpoint, age_scale_cell, core_profile, n_cases, n_events, risk, risk_lower, risk_upper,
                rr, rr_lower, rr_upper, rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp)
readr::write_csv(two, file.path(sen_dir, "mortality_2x2_overall.csv"))
two_w <- two |> dplyr::select(core_profile, cell, rr) |> tidyr::pivot_wider(names_from = cell, values_from = rr) |>
  dplyr::mutate(endpoint_effect_at_log_scale_pct = 100 * (`84-day x log(1 + age) [PRIMARY]` / `Unrestricted x log(1 + age)` - 1),
                endpoint_effect_at_age_scale_pct = 100 * (`84-day x age` / `Unrestricted x age [ORIGINAL]` - 1),
                scale_effect_84d_pct = 100 * (`84-day x log(1 + age) [PRIMARY]` / `84-day x age` - 1),
                scale_effect_unrestricted_pct = 100 * (`Unrestricted x log(1 + age)` / `Unrestricted x age [ORIGINAL]` - 1),
                total_change_vs_original_pct = 100 * (`84-day x log(1 + age) [PRIMARY]` / `Unrestricted x age [ORIGINAL]` - 1))
readr::write_csv(two_w, file.path(sen_dir, "mortality_2x2_RR_decomposition.csv"))
two_age <- age_tab |> dplyr::filter(model_id %in% cells) |>
  dplyr::mutate(cell = names(cells)[match(model_id, cells)]) |>
  dplyr::select(cell, age_group, core_profile, n_cases, n_events, support_category, std_risk_pct, std_risk_lower_pct,
                std_risk_upper_pct, rr, rr_lower, rr_upper)
readr::write_csv(two_age, file.path(sen_dir, "mortality_2x2_age_specific.csv"))

## Identity checks for every sensitivity standardisation (point and every draw).
idc <- purrr::imap_dfr(res, function(x, id) {
  s <- x$s; wa <- s$n_age / s$n_target
  tibble::tibble(model_id = id,
                 max_point = max(abs(s$point - colSums(s$point_age * wa))),
                 max_draw = max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa)))),
                 probs_ok = all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1),
                 target_ok = s$n_target == nrow(targets[[x$target]]))
})
readr::write_csv(idc, file.path(val_dir, "75_sensitivity_identity_checks.csv"))
add_check("3 identities", "Overall = weighted age-specific for every sensitivity model (point and every draw, < 1e-12)", TRUE,
          max(c(idc$max_point, idc$max_draw)) < 1e-12)
add_check("3 identities", "All sensitivity probabilities in (0, 1) and targets complete", TRUE, all(idc$probs_ok) && all(idc$target_ok))
add_check("3 identities", "Original H0 (unrestricted, age) on scheme B reproduces canonical overall CIs (rel. < 1e-9)", TRUE, {
  cr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE) |>
    dplyr::filter(model_id == "mortality_H0")
  o <- dplyr::filter(overall, model_id == "M_unr_lin"); o <- o[match(cr$core_profile, o$core_profile), ]
  max(abs(c(o$risk_lower / cr$risk_lower, o$risk_upper / cr$risk_upper) - 1)) < 1e-9
})

val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "75_sensitivity_validation.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_75.txt"))
print(as.data.frame(summ), digits = 3)
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
if (!all(val$pass)) stop("Script 75 checks failed - see 75_sensitivity_validation.csv")
log75("done: %d checks passed", nrow(val))
