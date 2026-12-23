# ---------------------------------------------------------------------------
# ref7_9profiles/r9_62_fit_standardise.R   (adapted from script 62)
#
# Nine-profile refit of the harmonised primary models, with the original
# reference None split into none7 / other_only (see r9_functions.R).
#   1  cohort reconstruction from individual records, original benchmarks,
#      old-by-new profile audit (stop on any failed count or mapping check)
#   2  fits, from individual records, of
#        A  eight profiles, original cohort          (comparator)
#        B  eight profiles, nine-profile records     (comparator)
#        C  nine profiles, nine-profile records      (candidate main analysis)
#      each: hospitalisation H2 and chikungunya-attributed death H0,
#      mgcv::bam(binomial logit, fREML, discrete = TRUE)
#   3  4,000 shared coefficient draws per outcome (unconditional covariance,
#      seeds 6201 / 6202) and g-computation over the outcome cohort's exact
#      age x sex x year x state distribution; first-1,000-draw Monte Carlo check
#   4  risks, RRs, RDs (overall and five age bands), six within-count contrasts
#   5  identities: overall = weighted age-specific (point and every draw);
#      frequency-weighted = individual-level standardisation
# Writes only to 03_Output/primary_models_H2_H0_ref7_9profiles/. Analysis C goes
# to models/, estimates/, supplementary/, validation/; A and B to comparison/.
# Run from the R project directory (see 02_Script/run_ref7_9profiles.R).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(tibble); library(purrr); library(readr)
})
options(warn = 1)
source("02_Script/ref7_9profiles/r9_functions.R")

B <- 4000
B_mc <- 1000
n_threads <- max(1, min(8, parallel::detectCores() - 2))
tol_identity <- 1e-12
for (d in c("models", "estimates", "validation", "supplementary", "comparison", "logs", "figures", "tables", "legends"))
  dir.create(file.path(r9_dir, d), recursive = TRUE, showWarnings = FALSE)
log62 <- function(...) r9_log("r9-62", ...)
vdir <- file.path(r9_dir, "validation")
t_start <- Sys.time()

## ============================================================
## 1. Cohorts, benchmarks and audit
## ============================================================
data_md5 <- unname(tools::md5sum(r9_data_path))
data_sha256 <- tryCatch(sub(" .*", "", system2("shasum", c("-a", "256", shQuote(r9_data_path)), stdout = TRUE)),
                        error = function(e) NA_character_)
co <- r9_build_cohorts(r9_data_path)
co_orig <- pm_build_cohorts(r9_data_path)          # validated builder, for equivalence
cmp_cols <- c("y", "age_years", "age_group", "sex", "year", "uf_residence", "core_profile")
same_as_validated <- function(a, b) isTRUE(all.equal(as.data.frame(a[, cmp_cols]), as.data.frame(b[, cmp_cols]),
                                                    check.attributes = FALSE))
evo <- co$eligible |> dplyr::count(evolution, died_from_chik)
evo_ok <- all(evo$died_from_chik[evo$evolution %in% "death_chik"] %in% TRUE) &&
  all(evo$died_from_chik[evo$evolution %in% c("cured", "death_other")] %in% FALSE) &&
  all(is.na(evo$died_from_chik[!evo$evolution %in% c("death_chik", "cured", "death_other")]))

chk <- function(check, population, expected, observed, type = "check")
  tibble::tibble(check = check, population = population, expected = as.character(expected),
                 observed = as.character(observed), type = type,
                 pass = if (type == "check") identical(as.character(expected), as.character(observed)) else NA)

## (a) Original eight-profile benchmarks (harmonised pipeline, revision 39046a6).
other_codes <- sort(unique(unlist(lapply(co$eligible[other4_fields], function(x) unique(as.character(x))))),
                    na.last = TRUE)
recon <- dplyr::bind_rows(
  chk("Eligible core-3 population", "eligible", expected_counts$eligible, nrow(co$eligible)),
  chk("Original cohort N", "hosp", expected_counts$hosp_n, nrow(co$hosp)),
  chk("Original cohort events", "hosp", expected_counts$hosp_events, sum(co$hosp$y)),
  chk("Original cohort N", "death", expected_counts$death_n, nrow(co$death)),
  chk("Original cohort events", "death", expected_counts$death_events, sum(co$death$y)),
  chk("EVOLUCAO mapping (2 = event; 1,3 = non-event; other = excluded)", "death", TRUE, evo_ok),
  chk("Cohort identical to pm_build_cohorts() (rows, outcome, covariates, eight-level profile)", "hosp", TRUE,
      same_as_validated(co$hosp, co_orig$hosp)),
  chk("Cohort identical to pm_build_cohorts() (rows, outcome, covariates, eight-level profile)", "death", TRUE,
      same_as_validated(co$death, co_orig$death)),
  chk("Eligible rows identical to pm_build_cohorts() (eight-level profile, age, sex, year, state)", "eligible", TRUE,
      isTRUE(all.equal(as.data.frame(co$eligible[, cmp_cols[-1]]), as.data.frame(co_orig$eligible[, cmp_cols[-1]]),
                       check.attributes = FALSE))),
  chk("Mutual exclusivity: dm+htn+ckd recode reproduces eight-level profile", "eligible", TRUE,
      all(with(co$eligible, (dm + htn + ckd) == c(0, 1, 1, 1, 2, 2, 2, 3)[as.integer(core_profile)]))),
  chk("Additional-field codes present in the eligible population (expected subset of yes/no/unknown/NA)",
      "eligible", TRUE, all(other_codes %in% c("yes", "no", "unknown", NA))),
  ## Information: alternative death totals in this project.
  chk("Chikungunya-attributed deaths (EVOLUCAO 2) among eligible records = original endpoint events",
      "death", sum(co$eligible$evolution %in% "death_chik"), sum(co$death$y)),
  chk("84-day endpoint cohort N (v2-v4 analyses; NOT used in this run)", "death84",
      expected_counts$death84_n, nrow(co_orig$death84), type = "information"),
  chk("84-day endpoint deaths (v2-v4 analyses; NOT used in this run)", "death84",
      expected_counts$death84_events, sum(co_orig$death84$y), type = "information"),
  chk("Input md5 vs md5 recorded in the original model_provenance.csv (Windows build of the same extract)",
      "input", "f243cff83ead0965518f241f69a1ba31", data_md5, type = "information"))
rm(co_orig); invisible(gc())

## (b) Old-by-new cross-tabulation (overall and by age band), incl. unclassifiable.
status_levels <- c(profile9_levels, "unclassifiable")
pops <- list(eligible = co$eligible, hosp = co$hosp, death = co$death)
xtab_one <- function(d, pop) {
  d <- dplyr::mutate(d, profile9_status = factor(profile9_status, levels = status_levels))
  has_y <- "y" %in% names(d)
  f <- function(dd, age_label) dd |>
    dplyr::group_by(core_profile, profile9_status, .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), events = if (has_y) sum(y) else NA_integer_, .groups = "drop") |>
    dplyr::mutate(population = pop, age_group = age_label, .before = 1)
  dplyr::bind_rows(f(d, "All ages"), purrr::map_dfr(age_levels, function(g) f(d[d$age_group == g, ], g)))
}
xtab <- purrr::imap_dfr(pops, xtab_one) |>
  dplyr::mutate(core_profile = as.character(core_profile), profile9_status = as.character(profile9_status))
readr::write_csv(xtab, file.path(vdir, "crosstab_old_by_new_profile.csv"))
xtab_wide <- xtab |> dplyr::filter(age_group == "All ages") |>
  dplyr::select(population, core_profile, profile9_status, n) |>
  tidyr::pivot_wider(names_from = profile9_status, values_from = n)
readr::write_csv(xtab_wide, file.path(vdir, "crosstab_old_by_new_profile_wide_all_ages.csv"))

## (c) Mapping checks, each population x age stratum, counts and events.
allowed <- xtab |> dplyr::mutate(
  allowed = (core_profile == "None" & profile9_status %in% c("none7", "other_only", "unclassifiable")) |
    (core_profile != "None" & profile9_status == core_profile))
split_chk <- xtab |> dplyr::filter(core_profile == "None") |>
  dplyr::group_by(population, age_group) |>
  dplyr::summarise(parts_n = sum(n[profile9_status %in% c("none7", "other_only", "unclassifiable")]),
                   parts_events = sum(events[profile9_status %in% c("none7", "other_only", "unclassifiable")]),
                   .groups = "drop")
old_counts <- purrr::imap_dfr(pops, function(d, pop) {
  has_y <- "y" %in% names(d)
  f <- function(dd, a) dd |> dplyr::group_by(core_profile, .drop = FALSE) |>
    dplyr::summarise(old_n = dplyr::n(), old_events = if (has_y) sum(y) else NA_integer_, .groups = "drop") |>
    dplyr::mutate(population = pop, age_group = a, core_profile = as.character(core_profile))
  dplyr::bind_rows(f(d, "All ages"), purrr::map_dfr(age_levels, function(g) f(d[d$age_group == g, ], g)))
})
split_chk <- dplyr::left_join(split_chk, dplyr::filter(old_counts, core_profile == "None"),
                              by = c("population", "age_group"))
core_chk <- old_counts |> dplyr::filter(core_profile != "None") |>
  dplyr::left_join(dplyr::filter(xtab, profile9_status == core_profile), by = c("population", "age_group", "core_profile"))
ev_equal <- function(a, b) all((is.na(a) & is.na(b)) | (a == b))
row_level_core <- with(co$eligible, all(profile9_status[core_profile != "None"] ==
                                          as.character(core_profile)[core_profile != "None"]))
recon <- dplyr::bind_rows(
  recon,
  chk("No record outside the allowed old-by-new cells (all populations, all age bands)", "all", 0,
      sum(allowed$n[!allowed$allowed])),
  chk("Old None = none7 + other_only + unclassifiable: counts (every population x age stratum)", "all", TRUE,
      all(split_chk$parts_n == split_chk$old_n)),
  chk("Old None = none7 + other_only + unclassifiable: events (outcome cohorts x age stratum)", "all", TRUE,
      ev_equal(split_chk$parts_events, split_chk$old_events)),
  chk("Seven core-positive profiles: row-level membership unchanged", "eligible", TRUE, row_level_core),
  chk("Seven core-positive profiles: denominators unchanged (every population x age stratum)", "all", TRUE,
      all(core_chk$n == core_chk$old_n)),
  chk("Seven core-positive profiles: events unchanged (outcome cohorts x age stratum)", "all", TRUE,
      ev_equal(core_chk$events, core_chk$old_events)),
  chk("Every eligible record has exactly one status (nine profiles or unclassifiable)", "eligible", TRUE,
      !anyNA(co$eligible$profile9_status) && all(co$eligible$profile9_status %in% status_levels)),
  chk("profile9 is missing only for unclassifiable records", "eligible", TRUE,
      identical(is.na(co$eligible$profile9), co$eligible$profile9_status == "unclassifiable")),
  purrr::map_dfr(c("hosp", "death"), function(o) {
    d9 <- co[[paste0(o, "9")]]
    dplyr::bind_rows(
      chk("Nine-profile cohort = original cohort - unclassifiable", o,
          nrow(co[[o]]) - sum(co[[o]]$profile9_status == "unclassifiable"), nrow(d9)),
      chk("Nine mutually exclusive profiles, none missing", o, 9, dplyr::n_distinct(d9$profile9[!is.na(d9$profile9)])),
      chk("Age groups partition nine-profile cohort", o, nrow(d9), sum(!is.na(d9$age_group))))
  }))
readr::write_csv(recon, file.path(vdir, "cohort_reconciliation.csv"))
readr::write_csv(evo, file.path(vdir, "evolucao_mapping_check.csv"))
print(as.data.frame(recon), right = FALSE)
if (!all(recon$pass[recon$type == "check"])) stop("Cohort / mapping validation failed - see cohort_reconciliation.csv")

## (d) Split of the old None group: unique cases, full denominator.
split_summary <- xtab |> dplyr::filter(core_profile == "None") |>
  dplyr::group_by(population, age_group) |>
  dplyr::summarise(
    old_none_n = sum(n),
    none7_n = n[profile9_status == "none7"], other_only_n = n[profile9_status == "other_only"],
    unclassifiable_n = n[profile9_status == "unclassifiable"],
    old_none_events = sum(events), none7_events = events[profile9_status == "none7"],
    other_only_events = events[profile9_status == "other_only"],
    unclassifiable_events = events[profile9_status == "unclassifiable"], .groups = "drop") |>
  dplyr::mutate(
    other_only_pct_of_old_none = 100 * other_only_n / old_none_n,
    unclassifiable_pct_of_old_none = 100 * unclassifiable_n / old_none_n,
    other_only_pct_of_classifiable = 100 * other_only_n / (none7_n + other_only_n),
    old_none_crude_risk_pct = 100 * old_none_events / old_none_n,
    none7_crude_risk_pct = 100 * none7_events / none7_n,
    other_only_crude_risk_pct = 100 * other_only_events / other_only_n,
    unclassifiable_crude_risk_pct = ifelse(unclassifiable_n > 0, 100 * unclassifiable_events / unclassifiable_n, NA_real_),
    population = factor(population, levels = names(pops)), age_group = factor(age_group, levels = c("All ages", age_levels))) |>
  dplyr::arrange(population, age_group) |>
  dplyr::mutate(population = as.character(population), age_group = as.character(age_group))
readr::write_csv(split_summary, file.path(vdir, "old_none_split_summary.csv"))
print(as.data.frame(split_summary[, c("population", "age_group", "old_none_n", "none7_n", "other_only_n",
                                      "unclassifiable_n", "other_only_pct_of_old_none")]), digits = 4)

## Composition of the additional fields (frequencies, NOT unique cases) and
## how often the four other conditions are recorded inside every profile.
other_comp <- purrr::imap_dfr(pops, function(d, pop) {
  if (!all(other4_fields %in% names(d))) return(NULL)
  dplyr::bind_rows(lapply(other4_fields, function(f) d |> dplyr::filter(profile9_status == "other_only") |>
    dplyr::summarise(population = pop, measure = paste0(f, " = yes (field frequency; a case may count in several)"),
                     n = sum(.data[[f]] %in% "yes"), denominator = dplyr::n())),
    d |> dplyr::filter(profile9_status == "other_only") |> dplyr::count(n_other_yes) |>
      dplyr::transmute(population = pop, measure = paste0("unique cases with ", n_other_yes, " additional condition(s)"),
                       n, denominator = sum(n)))
}) |> dplyr::mutate(pct = 100 * n / denominator)
readr::write_csv(other_comp, file.path(vdir, "other_only_composition_eligible.csv"))
within_prof <- co$eligible |>
  dplyr::mutate(hosp_known = hospitalised %in% c("no", "yes"), death_known = !is.na(died_from_chik),
                any_other_yes = n_other_yes > 0,
                any_other_not_explicit = !dplyr::if_all(dplyr::all_of(other4_fields), ~ .x %in% c("no", "yes")))
within_prof <- dplyr::bind_rows(
  dplyr::mutate(within_prof, population = "eligible"),
  dplyr::mutate(dplyr::filter(within_prof, hosp_known), population = "hosp"),
  dplyr::mutate(dplyr::filter(within_prof, death_known), population = "death")) |>
  dplyr::group_by(population, profile9_status) |>
  dplyr::summarise(n = dplyr::n(), n_with_other_condition = sum(any_other_yes),
                   pct_with_other_condition = 100 * mean(any_other_yes),
                   n_any_additional_field_not_explicit = sum(any_other_not_explicit), .groups = "drop") |>
  dplyr::mutate(profile9_status = factor(profile9_status, levels = status_levels),
                population = factor(population, levels = names(pops))) |>
  dplyr::arrange(population, profile9_status)
readr::write_csv(within_prof, file.path(vdir, "other_conditions_within_profiles.csv"))

## ============================================================
## 2-5. Fits, draws, standardisation, estimates, identities
## ============================================================
cohort_for <- function(an, o) if (an$records == "original") co[[o]] else co[[paste0(o, "9")]]
git_rev <- tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA_character_)
git_branch <- tryCatch(system("git rev-parse --abbrev-ref HEAD", intern = TRUE), error = function(e) NA_character_)

diagnose <- function(fit, m, an, data) {
  V <- stats::vcov(fit, unconditional = TRUE)
  ev <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  set.seed(62)
  kc <- tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL)
  st <- summary(fit)$s.table
  pv <- an$pvar
  X <- stats::model.matrix(fit)
  pcoef <- coef(fit)[paste0(pv, an$levels[-1])]
  fs <- Filter(function(sm) inherits(sm, "fs.interaction"), fit$smooth)
  tibble::tibble(
    analysis = an$id, model_id = m, profile_variable = pv, n = nrow(fit$model), events = sum(fit$y),
    rows_in_cohort = nrow(data), rows_used_equal_cohort = nrow(fit$model) == nrow(data),
    rows_dropped_by_model = length(fit$na.action),
    profile_levels_fitted = paste(levels(fit$model[[pv]]), collapse = " | "),
    profile_levels_ok = identical(levels(fit$model[[pv]]), an$levels),
    reference_level = levels(fit$model[[pv]])[1],
    profile_coefs_present = !anyNA(pcoef) && length(pcoef) == length(an$levels) - 1,
    max_abs_profile_coef = max(abs(pcoef)), max_se_profile_coef = max(sqrt(diag(V))[names(pcoef)]),
    fs_smooth_levels = if (length(fs)) length(fs[[1]]$flev) else NA_integer_,
    design_columns = ncol(X), design_rank = fit$rank, n_coef = length(coef(fit)),
    all_coef_finite = all(is.finite(coef(fit))), max_abs_linear_predictor = max(abs(fit$linear.predictors)),
    fitted_range = sprintf("%.3g - %.3g", min(fit$fitted.values), max(fit$fitted.values)),
    converged = if (is.null(fit$converged)) NA else fit$converged,
    n_warnings = length(fit$audit_warnings), warnings = paste(unique(fit$audit_warnings), collapse = " | "),
    aic = stats::AIC(fit), total_edf = sum(fit$edf), deviance_explained_pct = 100 * summary(fit)$dev.expl,
    vcov_min_eigen = min(ev), vcov_max_eigen = max(ev), vcov_condition = max(ev) / min(ev),
    vcov_positive_definite = min(ev) > 0,
    smooth_terms = paste(rownames(st), collapse = "; "),
    smooth_edf = paste(sprintf("%.2f", st[, "edf"]), collapse = "; "),
    smoothing_parameters = paste(sprintf("%s=%.3g", names(fit$sp), fit$sp), collapse = "; "),
    k_check_terms = if (!is.null(kc)) paste(rownames(kc), collapse = "; ") else NA_character_,
    k_index = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "k-index"]), collapse = "; ") else NA_character_,
    k_check_p = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "p-value"]), collapse = "; ") else NA_character_,
    k_prime_vs_edf = if (!is.null(kc)) paste(sprintf("%g/%.2f", kc[, "k'"], kc[, "edf"]), collapse = "; ") else NA_character_,
    fit_seconds = fit$audit_seconds)
}

run_analysis <- function(an_id) {
  an <- c(r9_analyses[[an_id]], id = an_id); pv <- an$pvar
  out <- list(overall = list(), age = list(), contrasts = list(), support = list(), age_support = list(),
              diag = list(), draw_checks = list(), mc = list(), std = list(), fits = list(), draws = list())
  for (m in names(primary_models)) {
    o <- primary_models[[m]]$outcome; lab <- primary_models[[m]]$outcome_label
    d <- cohort_for(an, o)
    d[[pv]] <- droplevels(d[[pv]]); stopifnot(identical(levels(d[[pv]]), an$levels), !anyNA(d[[pv]]))
    f <- r9_formula(m, pv)
    log62("%s: fitting %s (n = %d, events = %d)", an_id, m, nrow(d), sum(d$y))
    fit <- pm_fit(f, d, n_threads)
    out$diag[[m]] <- diagnose(fit, m, an, d)
    stopifnot(out$diag[[m]]$vcov_positive_definite, out$diag[[m]]$rows_used_equal_cohort,
              out$diag[[m]]$profile_levels_ok, out$diag[[m]]$all_coef_finite)
    bd <- pm_draw_coefs(fit, B, primary_models[[m]]$seed)
    log62("%s: standardising %s (B = %d)", an_id, m, B)
    s <- r9_standardise(fit, d, bd, pv, an$levels)
    sup <- r9_support(d, pv); asup <- r9_age_support(d, pv)
    out$support[[m]] <- dplyr::mutate(sup, outcome = o, model_id = m, .before = 1)
    out$age_support[[m]] <- dplyr::mutate(asup, outcome = o, model_id = m, .before = 1)
    out$overall[[m]] <- r9_overall_table(s, m, lab, sup, an$ref)
    out$age[[m]] <- r9_age_table(s, m, lab, an$ref) |> dplyr::left_join(asup, by = c("age_group", "profile"))
    out$contrasts[[m]] <- r9_contrasts(s, m, lab, sup)

    ## Identities: overall = target-weighted mean of the age-band risks.
    wa <- s$n_age / s$n_target
    pt_diff <- s$point - colSums(s$point_age * wa)
    dr_diff <- s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa))
    lo <- apply(s$draws, 2, qq, 0.025); hi <- apply(s$draws, 2, qq, 0.975)
    log62("%s: individual-level point check %s", an_id, m)
    ip <- r9_individual_point(fit, d, pv, an$levels)
    out$draw_checks[[m]] <- tibble::tibble(
      analysis = an_id, model_id = m, profile = names(s$point), target_n = s$n_target,
      age_weights = paste(sprintf("%.6f", wa), collapse = ";"),
      point_overall_minus_weighted_age = unname(pt_diff),
      max_abs_draw_overall_minus_weighted_age = apply(abs(dr_diff), 2, max),
      reference_rr_all_draws_equal_1 = all(s$draws[, an$ref] / s$draws[, an$ref] == 1),
      all_probabilities_in_0_1 = all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1),
      any_nonfinite = any(!is.finite(s$draws)) || any(!is.finite(s$draws_age)),
      risk_ci_contains_point = unname(s$point >= lo & s$point <= hi),
      individual_level_risk = unname(ip), weighted_risk = unname(s$point[names(ip)])) |>
      dplyr::mutate(rel_diff = weighted_risk / individual_level_risk - 1,
                    identity_pass = abs(point_overall_minus_weighted_age) < tol_identity &
                      max_abs_draw_overall_minus_weighted_age < tol_identity)

    ## Monte Carlo check: all 4,000 draws vs the first 1,000 of the same stream.
    sub <- s; sub$draws <- s$draws[seq_len(B_mc), ]
    a <- out$overall[[m]]; b <- r9_overall_table(sub, m, lab, sup, an$ref)
    out$mc[[m]] <- tibble::tibble(analysis = an_id, model_id = m, profile = a$profile, n_events = a$n_events,
                                  rel_diff_risk_lower = b$risk_lower / a$risk_lower - 1,
                                  rel_diff_risk_upper = b$risk_upper / a$risk_upper - 1,
                                  rel_diff_rr_lower = b$rr_lower / a$rr_lower - 1,
                                  rel_diff_rr_upper = b$rr_upper / a$rr_upper - 1)

    ## Generic standardisation reproduces the validated pm_standardise()
    ## (eight-profile analyses only; first 250 draws).
    if (pv == "core_profile") {
      s0 <- pm_standardise(fit, d, bd[1:250, , drop = FALSE])
      stopifnot(max(abs(s0$point - s$point)) == 0, max(abs(s0$draws - s$draws[1:250, ])) == 0,
                max(abs(s0$draws_age - s$draws_age[1:250, , ])) == 0)
      out$diag[[m]]$generic_equals_pm_standardise <- TRUE
    } else out$diag[[m]]$generic_equals_pm_standardise <- NA
    out$std[[m]] <- s
    if (an_id == "C9_ref7") { out$fits[[m]] <- fit; out$draws[[m]] <- bd }
    rm(fit, bd, s); invisible(gc())
  }
  for (nm in c("overall", "age", "contrasts", "support", "age_support", "diag", "draw_checks", "mc"))
    out[[nm]] <- dplyr::bind_rows(out[[nm]])
  out$an <- an
  out
}

res <- lapply(setNames(names(r9_analyses), names(r9_analyses)), run_analysis)

draw_checks <- dplyr::bind_rows(lapply(res, `[[`, "draw_checks"))
readr::write_csv(draw_checks, file.path(vdir, "draw_level_standardisation_checks.csv"))
print(as.data.frame(draw_checks[, c("analysis", "model_id", "profile", "point_overall_minus_weighted_age",
                                    "max_abs_draw_overall_minus_weighted_age", "rel_diff", "identity_pass")]))
if (!all(draw_checks$identity_pass)) stop("Overall-vs-age standardisation identity failed")
if (max(abs(draw_checks$rel_diff)) > 1e-8) stop("Weighted and individual-level standardisation disagree")
if (!all(draw_checks$all_probabilities_in_0_1) || any(draw_checks$any_nonfinite)) stop("Invalid draw probabilities")
readr::write_csv(dplyr::bind_rows(lapply(res, `[[`, "mc")), file.path(vdir, "monte_carlo_check_4000_vs_1000_draws.csv"))
verif <- dplyr::bind_rows(lapply(res, `[[`, "diag"))
readr::write_csv(verif, file.path(vdir, "primary_model_verification.csv"))
print(as.data.frame(verif[, c("analysis", "model_id", "n", "events", "converged", "n_warnings", "aic", "total_edf",
                              "design_columns", "design_rank", "vcov_condition")]))

## ---- Write estimates: C -> canonical folders; A, B -> comparison/ ----
write_estimates <- function(r, est_dir, supp_dir) {
  pv <- r$an$pvar; ren <- function(d) dplyr::rename(d, !!pv := profile)
  dir.create(est_dir, recursive = TRUE, showWarnings = FALSE); dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
  ov <- r$overall
  readr::write_csv(ren(dplyr::select(ov, outcome, model_id, profile, reference_profile, n_cases, n_events, n_nonevents,
                                     crude_risk_pct, support_category, sparse_lt10_events, risk, risk_lower, risk_upper,
                                     risk_per_10000, risk_per_10000_lower, risk_per_10000_upper)),
                   file.path(est_dir, "overall_standardised_risks.csv"))
  readr::write_csv(ren(dplyr::select(ov, outcome, model_id, profile, reference_profile, is_reference, n_cases, n_events,
                                     rr, rr_lower, rr_upper, rd_pp, rd_lower_pp, rd_upper_pp)),
                   file.path(est_dir, "overall_standardised_RRs.csv"))
  readr::write_csv(ren(dplyr::select(ov, outcome, model_id, profile, reference_profile, is_reference, n_cases, n_events,
                                     n_nonevents, crude_risk_pct, std_risk_pct, std_risk_lower_pct, std_risk_upper_pct,
                                     risk_per_10000, risk_per_10000_lower, risk_per_10000_upper, rr, rr_lower, rr_upper,
                                     rd_pp, rd_lower_pp, rd_upper_pp, support_category, sparse_lt10_events)),
                   file.path(est_dir, "overall_profile_estimates_full.csv"))
  ag <- r$age
  readr::write_csv(ren(dplyr::select(ag, outcome, model_id, age_group, profile, n_cases, n_events, n_nonevents,
                                     support_category, n_target_age, std_risk_pct, std_risk_lower_pct, std_risk_upper_pct)),
                   file.path(est_dir, "age_specific_standardised_risks.csv"))
  readr::write_csv(ren(dplyr::select(ag, outcome, model_id, age_group, profile, reference_profile, n_cases, n_events,
                                     n_nonevents, support_category, rr, rr_lower, rr_upper, rd_pp, rd_lower_pp, rd_upper_pp)),
                   file.path(est_dir, "age_specific_standardised_RRs.csv"))
  readr::write_csv(r$contrasts, file.path(est_dir, "within_count_standardised_RDs.csv"))
  readr::write_csv(ren(r$support), file.path(est_dir, "profile_event_support.csv"))
  readr::write_csv(ren(ag), file.path(supp_dir, "age_specific_profile_estimates.csv"))
  readr::write_csv(ren(r$age_support), file.path(supp_dir, "age_profile_support.csv"))
}
write_estimates(res$C9_ref7, file.path(r9_dir, "estimates"), file.path(r9_dir, "supplementary"))
for (a in c("A8_original_cohort", "B8_same_records"))
  write_estimates(res[[a]], file.path(r9_dir, "comparison", paste0("estimates_", a)),
                  file.path(r9_dir, "comparison", paste0("estimates_", a)))

## ---- Canonical nine-profile model objects, draws, provenance ----
C <- res$C9_ref7
model_file <- c(hospitalisation_H2 = "hospitalisation_H2_profile9_primary.rds",
                mortality_H0 = "mortality_H0_profile9_primary.rds")
draw_file <- c(hospitalisation_H2 = "coefficient_draws_hospitalisation.rds",
               mortality_H0 = "coefficient_draws_mortality.rds")
for (m in names(primary_models)) {
  saveRDS(C$fits[[m]], file.path(r9_dir, "models", model_file[[m]]))   # embeds model frame: git-ignored
  saveRDS(list(beta_draws = C$draws[[m]], seed = primary_models[[m]]$seed, coef_names = names(coef(C$fits[[m]]))),
          file.path(r9_dir, "estimates", draw_file[[m]]))
}
saveRDS(C$std, file.path(r9_dir, "estimates", "primary_standardised_risk_draws.rds"))   # aggregate draws only
saveRDS(lapply(res[c("A8_original_cohort", "B8_same_records")], `[[`, "std"),
        file.path(r9_dir, "comparison", "comparator_standardised_risk_draws.rds"))

provenance <- purrr::map_dfr(names(r9_analyses), function(a) purrr::map_dfr(names(primary_models), function(m) {
  an <- r9_analyses[[a]]; spec <- primary_models[[m]]; dg <- dplyr::filter(res[[a]]$diag, model_id == m)
  tibble::tibble(
    analysis = a, analysis_label = an$label, model_id = m, outcome = spec$outcome_label,
    dataset = r9_data_path, dataset_md5 = data_md5, dataset_sha256 = data_sha256,
    cohort_rule = paste("Confirmed CHIK (CLASSI_FIN 13); event year 2017-2025; age 0-100; sex male/female;",
                        "DM/HTN/renal explicitly yes/no;",
                        ifelse(spec$outcome == "hosp", "hospitalisation status yes/no;",
                               "died_from_chik non-missing (EVOLUCAO 2 vs 1/3);"),
                        ifelse(an$records == "classified",
                               "old-None records with no additional yes and >= 1 additional field not explicitly yes/no excluded",
                               "no further exclusion")),
    formula = r9_formula(m, an$pvar), fitting = "mgcv::bam(family = binomial(logit), method = 'fREML', discrete = TRUE)",
    n = dg$n, events = dg$events,
    covariates = sprintf("%s (%d levels, ref %s), sex, year (factor), uf_residence (random effect), age_years (smooth)",
                         an$pvar, length(an$levels), an$ref),
    coefficient_draws = B, draw_seed = spec$seed, covariance = "vcov(fit, unconditional = TRUE)",
    code_version = paste0("git ", git_rev, " (branch ", git_branch, ") + uncommitted 02_Script/ref7_9profiles/"),
    r_version = R.version.string, mgcv_version = as.character(utils::packageVersion("mgcv")),
    n_threads = n_threads, run_date = format(Sys.time(), "%Y-%m-%d %H:%M"))
}))
readr::write_csv(provenance, file.path(r9_dir, "models", "model_provenance.csv"))

## ---- Cohort inclusion: original vs revised, rows used by each fit ----
inclusion <- purrr::map_dfr(c("hosp", "death"), function(o) {
  m <- names(primary_models)[vapply(primary_models, function(s) s$outcome == o, logical(1))]
  rows <- function(a) dplyr::filter(res[[a]]$diag, model_id == m)
  tibble::tribble(
    ~step, ~n, ~events,
    "Eligible core-3 population (both analyses)", nrow(co$eligible), NA,
    "Outcome status not explicit / unknown (excluded, both analyses)", nrow(co$eligible) - nrow(co[[o]]), NA,
    "Original outcome cohort (eight profiles)", nrow(co[[o]]), sum(co[[o]]$y),
    "Excluded from nine-profile fit: old None, additional-condition status unclassifiable",
      sum(co[[o]]$profile9_status == "unclassifiable"), sum(co[[o]]$y[co[[o]]$profile9_status == "unclassifiable"]),
    "Nine-profile outcome cohort", nrow(co[[paste0(o, "9")]]), sum(co[[paste0(o, "9")]]$y),
    "Rows used by fit A (eight profiles, original cohort)", rows("A8_original_cohort")$n, rows("A8_original_cohort")$events,
    "Rows used by fit B (eight profiles, nine-profile records)", rows("B8_same_records")$n, rows("B8_same_records")$events,
    "Rows used by fit C (nine profiles)", rows("C9_ref7")$n, rows("C9_ref7")$events,
    "Rows dropped by the model for missing predictors (A / B / C)",
      sum(rows("A8_original_cohort")$rows_dropped_by_model, rows("B8_same_records")$rows_dropped_by_model,
          rows("C9_ref7")$rows_dropped_by_model), NA) |>
    dplyr::mutate(outcome = o, model_id = m, .before = 1)
})
readr::write_csv(inclusion, file.path(vdir, "cohort_inclusion_original_vs_revised.csv"))
print(as.data.frame(inclusion), right = FALSE)

sink(file.path(vdir, "sessionInfo_r9_62.txt")); print(utils::sessionInfo()); sink()
log62("done in %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
