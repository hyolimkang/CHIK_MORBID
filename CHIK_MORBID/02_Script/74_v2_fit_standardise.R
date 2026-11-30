# ---------------------------------------------------------------------------
# 74_v2_fit_standardise.R
#
# Revised primary analysis (v2) - Phase 2.3 and Phase 3 (approved at
# checkpoint 1, 2026-11-30).
#   Hospitalisation: validated H2, reused (reconstructed object, script 67)
#     with its ORIGINAL 4,000 coefficient draws after basis-sign alignment.
#   Mortality: H0 structure on the 84-day endpoint with s(log(1 + age), k = 10)
#     - fitted here; 4,000 new draws (seed 7202).
# Steps: cohorts -> verification of the checkpoint-1 AIC/calibration
# comparisons (identical cohorts, comparable likelihoods) -> final fit and
# diagnostics -> draws -> g-computation (overall and seven age groups,
# scheme B) -> RRs, RDs, within-count contrasts -> identity checks (point and
# every draw) -> Monte Carlo and individual-level checks -> original vs
# revised comparison.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds
#         03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds
#         03_Output/cache/v2_diagnostic_fits/*.rds (checkpoint-1 diagnostic fits)
#         03_Output/primary_models_H2_H0_final/estimates/* (read only)
# Writes: 03_Output/primary_analysis_v2_84d/{models,estimates,diagnostics,validation}/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tidyr); library(readr); library(purrr)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
B <- 4000; B_mc <- 1000; tol_identity <- 1e-12
n_threads <- max(1, min(8, parallel::detectCores() - 2))
mod_dir <- file.path(pm2_dir, "models"); est_dir <- file.path(pm2_dir, "estimates")
dg_dir <- file.path(pm2_dir, "diagnostics"); val_dir <- file.path(pm2_dir, "validation")
for (d in c(mod_dir, est_dir, dg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
diag_cache <- "03_Output/cache/v2_diagnostic_fits"
log74 <- function(...) pm_log("74", ...)
SCHEME <- "B"; grp <- age_schemes[[SCHEME]]$levels; cutB <- function(a) cut_age_scheme(a, SCHEME)
min_events <- 10
ids <- c(hosp = "hospitalisation_H2", death84 = "mortality_H0_84d")
lab <- c(hospitalisation_H2 = "Hospitalisation", mortality_H0_84d = "Chikungunya-attributed death within 84 days")

checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "74", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}
lt <- function(x, tol) isTRUE(x < tol)

## ============================================================
## 1. Cohorts
## ============================================================
co <- pm_build_cohorts(data_path)
cohorts <- list(hosp = co$hosp, death84 = co$death84)
add_check("1 cohorts", "Hospitalisation N / events", paste(expected_counts$hosp_n, expected_counts$hosp_events),
          paste(nrow(cohorts$hosp), sum(cohorts$hosp$y)))
add_check("1 cohorts", "84-day mortality N / events", paste(expected_counts$death84_n, expected_counts$death84_events),
          paste(nrow(cohorts$death84), sum(cohorts$death84$y)))
add_check("1 cohorts", "log_age = log1p(age_years) in both cohorts", TRUE,
          identical(cohorts$hosp$log_age, log1p(cohorts$hosp$age_years)) &&
            identical(cohorts$death84$log_age, log1p(cohorts$death84$age_years)))
rm(co); invisible(gc())

## ============================================================
## 2. Checkpoint-1 comparisons: identical cohorts, comparable likelihoods
## ============================================================
log74("verifying checkpoint-1 AIC comparisons")
h2 <- readRDS("03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds")
dfits <- list(H0_84d = readRDS(file.path(diag_cache, "H0_84d_diagnostic.rds")),
              H0_84d_k20 = readRDS(file.path(diag_cache, "H0_84d_k20_diagnostic.rds")),
              H0_84d_logage = readRDS(file.path(diag_cache, "H0_84d_logage_diagnostic.rds")),
              hospitalisation_H2 = h2,
              H2_logage = readRDS(file.path(diag_cache, "H2_logage_diagnostic.rds")))
cmp_group <- c(H0_84d = "death84", H0_84d_k20 = "death84", H0_84d_logage = "death84", hospitalisation_H2 = "hosp", H2_logage = "hosp")
ll_manual <- function(f) sum(stats::dbinom(as.integer(f$y), 1, as.numeric(fitted(f)), log = TRUE))
aic_cmp <- purrr::imap_dfr(dfits, function(f, m) {
  o <- cmp_group[[m]]; ll <- stats::logLik(f)
  tibble::tibble(model = m, cohort = o, n = nrow(f$model), events = sum(f$y),
                 identical_outcome_vector = identical(as.integer(f$y), cohorts[[o]]$y),
                 family = f$family$family, link = f$family$link, method = f$method,
                 all_prior_weights_1 = all(f$prior.weights == 1), offset_none = is.null(f$offset) || all(f$offset == 0),
                 loglik_mgcv = as.numeric(ll), loglik_recomputed = ll_manual(f), df = attr(ll, "df"),
                 aic_mgcv = stats::AIC(f), aic_recomputed = -2 * as.numeric(ll) + 2 * attr(ll, "df"))
}) |>
  dplyr::group_by(cohort) |> dplyr::mutate(delta_aic = aic_mgcv - aic_mgcv[1]) |> dplyr::ungroup()
readr::write_csv(aic_cmp, file.path(dg_dir, "2_3a_aic_comparability_checks.csv"))
add_check("2 comparability", "All compared fits use their full cohort with the identical outcome vector", TRUE,
          all(aic_cmp$identical_outcome_vector))
add_check("2 comparability", "Same family/link/method/unit weights/no offset across compared fits", TRUE,
          dplyr::n_distinct(paste(aic_cmp$family, aic_cmp$link, aic_cmp$method)) == 1 &&
            all(aic_cmp$all_prior_weights_1) && all(aic_cmp$offset_none))
add_check("2 comparability", "mgcv log-likelihood = Bernoulli log-likelihood recomputed from fitted values (abs diff < 1e-6)",
          TRUE, lt(max(abs(aic_cmp$loglik_mgcv - aic_cmp$loglik_recomputed)), 1e-6))
add_check("2 comparability", "AIC = -2 logLik + 2 EDF for every fit (abs diff < 1e-6)", TRUE,
          lt(max(abs(aic_cmp$aic_mgcv - aic_cmp$aic_recomputed)), 1e-6))

## ============================================================
## 3. Final models
## ============================================================
log74("fitting mortality_H0_84d (log-age)")
fit_m <- pm_fit(primary_models_v2$mortality_H0_84d$formula, cohorts$death84, n_threads)
saveRDS(fit_m, file.path(mod_dir, "mortality_H0_84d_primary.rds"))
add_check("3 models", "Final mortality fit reproduces the checkpoint-1 log-age diagnostic fit (max |coef diff| < 1e-8)", TRUE,
          lt(max(abs(coef(fit_m) - coef(dfits$H0_84d_logage))), 1e-8))
fits <- list(hospitalisation_H2 = h2, mortality_H0_84d = fit_m)
rm(dfits); invisible(gc())

## Hospitalisation: original draws, basis-sign aligned (script 67).
dh <- readRDS(file.path(pm_dir, "estimates", "coefficient_draws_hospitalisation.rds"))
add_check("3 models", "H2 original draws: 4,000 x coefficient names identical", TRUE,
          nrow(dh$beta_draws) == 4000 && identical(dh$coef_names, names(coef(h2))))
draws <- list(hospitalisation_H2 = sweep(dh$beta_draws, 2, h2$basis_sign_alignment, `*`))
rm(dh)
draws$mortality_H0_84d <- pm_draw_coefs(fit_m, B, primary_models_v2$mortality_H0_84d$seed)
saveRDS(list(beta_draws = draws$mortality_H0_84d, seed = primary_models_v2$mortality_H0_84d$seed,
             coef_names = names(coef(fit_m)), model_id = "mortality_H0_84d",
             covariance = "vcov(fit, unconditional = TRUE)"),
        file.path(est_dir, "coefficient_draws_mortality_84d.rds"))

## Diagnostics.
git_rev <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA_character_)
verif <- purrr::imap_dfr(fits, function(fit, m) {
  V <- stats::vcov(fit, unconditional = TRUE); ev <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  set.seed(74); kc <- tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL)
  st <- summary(fit)$s.table
  tibble::tibble(
    model_id = m, outcome = lab[[m]], formula = paste(deparse(formula(fit), width.cutoff = 500L), collapse = ""),
    age_scale = primary_models_v2[[m]]$age_scale, n = nrow(fit$model), events = sum(fit$y),
    converged = isTRUE(fit$converged), n_warnings = length(fit$audit_warnings),
    warnings = paste(unique(fit$audit_warnings), collapse = " | "),
    aic = stats::AIC(fit), total_edf = sum(fit$edf), deviance_explained_pct = 100 * summary(fit)$dev.expl,
    n_coef = length(coef(fit)), vcov_positive_definite = min(ev) > 0, vcov_condition = max(ev) / min(ev),
    smooth_terms = paste(rownames(st), collapse = "; "), smooth_edf = paste(sprintf("%.2f", st[, "edf"]), collapse = "; "),
    smoothing_parameters = paste(sprintf("%s=%.3g", names(fit$sp), fit$sp), collapse = "; "),
    k_index = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "k-index"]), collapse = "; ") else NA,
    k_check_p = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "p-value"]), collapse = "; ") else NA,
    k_prime_vs_edf = if (!is.null(kc)) paste(sprintf("%g/%.2f", kc[, "k'"], kc[, "edf"]), collapse = "; ") else NA,
    reused_or_fitted = ifelse(m == "hospitalisation_H2", "reused (validated script-62 model, reconstructed by script 67)",
                              "fitted by script 74"))
})
readr::write_csv(verif, file.path(dg_dir, "2_3b_final_model_diagnostics.csv"))
add_check("3 models", "Both models converged with positive-definite covariance", TRUE,
          all(verif$converged) && all(verif$vcov_positive_definite))
## Calibration of the final mortality model (same tabulation as script 73).
oe <- function(d, by) d |> dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
  dplyr::summarise(n = dplyr::n(), observed = sum(y), expected = sum(p)) |> dplyr::ungroup() |>
  dplyr::mutate(o_e_ratio = observed / expected,
                o_e_lo95 = ifelse(observed > 0, stats::qgamma(0.025, observed) / expected, 0),
                o_e_hi95 = stats::qgamma(0.975, observed + 1) / expected)
cal_final <- purrr::imap_dfr(fits, function(f, m) {
  o <- names(ids)[ids == m]
  d <- tibble::tibble(y = cohorts[[o]]$y, p = as.numeric(fitted(f)), age_group = cutB(cohorts[[o]]$age_years),
                      core_profile = cohorts[[o]]$core_profile)
  dplyr::bind_rows(oe(d, "age_group") |> dplyr::mutate(by = "Age group"),
                   oe(d, "core_profile") |> dplyr::mutate(by = "Profile")) |>
    dplyr::mutate(model_id = m, age_group = as.character(age_group), core_profile = as.character(core_profile), .before = 1)
})
readr::write_csv(cal_final, file.path(dg_dir, "2_3c_final_model_calibration.csv"))

provenance <- purrr::imap_dfr(primary_models_v2, function(spec, m) tibble::tibble(
  model_id = m, outcome = lab[[m]], role = "PRIMARY (v2)",
  cohort_rule = paste("Confirmed CHIK; event year >= 2017; age 0-100; sex male/female; DM/HTN/renal explicitly yes/no;",
                      ifelse(m == "hospitalisation_H2", "hospitalisation status yes/no (HOSPITALIZ 1/2); no time restriction",
                             "EVOLUCAO 1/3 non-event; EVOLUCAO 2 with onset-to-death 0-84 d event, > 84 d non-event; invalid timing and EVOLUCAO 4/9/blank excluded")),
  formula = spec$formula, age_scale = spec$age_scale,
  fitting = "mgcv::bam(family = binomial(logit), method = 'fREML', discrete = TRUE)",
  n = nrow(fits[[m]]$model), events = sum(fits[[m]]$y), coefficient_draws = B,
  draw_seed = spec$seed, covariance = "vcov(fit, unconditional = TRUE)",
  draws_source = ifelse(m == "hospitalisation_H2", "original script-62 draws (seed 6201), basis-sign aligned (script 67)",
                        "new draws, script 74"),
  model_object = ifelse(m == "hospitalisation_H2", "03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds",
                        file.path(mod_dir, "mortality_H0_84d_primary.rds")),
  dataset_md5 = unname(tools::md5sum(data_path)), code_version = paste0("git ", git_rev, " + uncommitted v2 scripts"),
  r_version = R.version.string, mgcv_version = as.character(utils::packageVersion("mgcv")),
  run_date = format(Sys.time(), "%Y-%m-%d %H:%M")))
readr::write_csv(provenance, file.path(mod_dir, "model_provenance_primary_v2.csv"))

## ============================================================
## 4. G-computation (overall and seven age groups, shared draws)
## ============================================================
std <- list()
for (m in names(fits)) {
  o <- names(ids)[ids == m]
  log74("standardising %s (B = %d)", m, nrow(draws[[m]]))
  std[[m]] <- pm_standardise(fits[[m]], cohorts[[o]], draws[[m]], groups = grp, cut_fun = cutB)
}
saveRDS(std, file.path(est_dir, "primary_v2_standardised_risk_draws.rds"))

support <- lapply(cohorts, pm_support)
age_support <- lapply(cohorts, function(d) pm_age_support(dplyr::mutate(d, age_group = cutB(age_years))))
infant_flag <- "Infant comorbidity profile: not displayed in Figure 2; comorbidity recording at <1 year may be inaccurate (possible maternal-condition recording or age-coding anomalies); limited interpretability"
overall <- dplyr::bind_rows(purrr::imap(std, function(s, m) pm_overall_table(s, m, lab[[m]], support[[names(ids)[ids == m]]])))
age_est <- dplyr::bind_rows(purrr::imap(std, function(s, m) {
  pm_age_table(s, m, lab[[m]]) |> dplyr::left_join(age_support[[names(ids)[ids == m]]], by = c("age_group", "core_profile"))
})) |>
  dplyr::mutate(meets_event_support = core_profile == "None" | (n_events >= min_events & n_nonevents >= min_events),
                infant_comorbidity_profile = age_group == "<1" & core_profile != "None",
                displayed_in_figure2 = meets_event_support & !infant_comorbidity_profile,
                display_note = dplyr::case_when(
                  infant_comorbidity_profile ~ infant_flag,
                  !meets_event_support ~ "Not displayed: fewer than 10 events or 10 non-events (model-based estimate with limited empirical support)",
                  TRUE ~ "Displayed"))
contrasts <- dplyr::bind_rows(purrr::imap(std, function(s, m) pm_contrasts(s, m, lab[[m]], support[[names(ids)[ids == m]]])))

readr::write_csv(dplyr::select(overall, outcome, model_id, core_profile, n_cases, n_events, n_nonevents,
                               risk, risk_lower, risk_upper),
                 file.path(est_dir, "overall_marginal_risks.csv"))
readr::write_csv(dplyr::select(overall, outcome, model_id, core_profile, n_cases, n_events, rr, rr_lower, rr_upper,
                               rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp),
                 file.path(est_dir, "overall_marginal_RR_RD.csv"))
readr::write_csv(age_est, file.path(est_dir, "age_specific_marginal_estimates.csv"))
readr::write_csv(contrasts, file.path(est_dir, "within_count_marginal_RDs.csv"))
readr::write_csv(dplyr::bind_rows(purrr::imap(support, ~ dplyr::mutate(.x, cohort = .y, .before = 1))),
                 file.path(est_dir, "profile_event_support.csv"))

## ============================================================
## 5. Identity and numerical checks
## ============================================================
log74("identity checks")
idc <- purrr::imap_dfr(std, function(s, m) {
  wa <- s$n_age / s$n_target
  pt_diff <- s$point - colSums(s$point_age * wa)
  dr_diff <- s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa))
  lo <- apply(s$draws, 2, qq, 0.025); hi <- apply(s$draws, 2, qq, 0.975)
  tibble::tibble(model_id = m, core_profile = names(s$point), target_n = s$n_target,
                 age_weights = paste(sprintf("%.6f", wa), collapse = ";"),
                 point_overall_minus_weighted_age = unname(pt_diff),
                 max_abs_draw_overall_minus_weighted_age = apply(abs(dr_diff), 2, max),
                 all_probabilities_in_0_1 = all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1) &&
                   all(s$point > 0 & s$point < 1) && all(s$point_age > 0 & s$point_age < 1),
                 any_nonfinite = any(!is.finite(s$draws)) || any(!is.finite(s$draws_age)),
                 point_within_ci = s$point >= lo & s$point <= hi)
})
indiv <- purrr::imap_dfr(fits, function(fit, m) {
  o <- names(ids)[ids == m]
  ip <- pm_individual_point(fit, cohorts[[o]])
  tibble::tibble(model_id = m, core_profile = names(ip), individual_level_risk = unname(ip))
})
idc <- dplyr::left_join(idc, indiv, by = c("model_id", "core_profile")) |>
  dplyr::mutate(weighted_risk = purrr::map2_dbl(model_id, core_profile, ~ std[[.x]]$point[[.y]]),
                rel_diff_individual = weighted_risk / individual_level_risk - 1)
readr::write_csv(idc, file.path(val_dir, "74_draw_level_identity_checks.csv"))
add_check("5 identities", "Overall = weighted age-specific, point estimates (max abs < 1e-12)", TRUE,
          lt(max(abs(idc$point_overall_minus_weighted_age)), tol_identity))
add_check("5 identities", "Overall = weighted age-specific, every one of 4,000 draws (max abs < 1e-12)", TRUE,
          lt(max(idc$max_abs_draw_overall_minus_weighted_age), tol_identity))
add_check("5 identities", "All probabilities in (0, 1); no non-finite draws", TRUE,
          all(idc$all_probabilities_in_0_1) && !any(idc$any_nonfinite))
add_check("5 identities", "Frequency-weighted = individual-level standardisation (rel. diff < 1e-8)", TRUE,
          lt(max(abs(idc$rel_diff_individual)), 1e-8))
add_check("5 identities", "Overall point estimate inside its 95% CI (all 16)", 16, sum(idc$point_within_ci))
## RR / RD identities from the written tables.
chk_rr <- overall |> dplyr::group_by(model_id) |>
  dplyr::mutate(rr_chk = risk / risk[core_profile == "None"], rd_chk = 100 * (risk - risk[core_profile == "None"])) |>
  dplyr::ungroup()
add_check("5 identities", "Overall RR = risk / risk(None) and RD = 100 x (risk - risk(None)) (< 1e-12)", TRUE,
          lt(max(abs(c(chk_rr$rr - chk_rr$rr_chk, chk_rr$rd_vs_none_pp - chk_rr$rd_chk))), tol_identity))
chk_age <- age_est |> dplyr::group_by(model_id, age_group) |>
  dplyr::mutate(rr_chk = std_risk_pct / std_risk_pct[core_profile == "None"],
                rd_chk = std_risk_pct - std_risk_pct[core_profile == "None"]) |> dplyr::ungroup()
add_check("5 identities", "Age-specific RR = ratio and RD = difference of age-specific risks (< 1e-10)", TRUE,
          lt(max(abs(c(chk_age$rr - chk_age$rr_chk, chk_age$rd_pp - chk_age$rd_chk))), 1e-10))
chk_con <- contrasts |>
  dplyr::left_join(dplyr::transmute(overall, model_id, profile_a = core_profile, ra = 100 * risk), by = c("model_id", "profile_a")) |>
  dplyr::left_join(dplyr::transmute(overall, model_id, profile_b = core_profile, rb = 100 * risk), by = c("model_id", "profile_b"))
add_check("5 identities", "Within-count RD = difference of overall marginal risks (pp, < 1e-10)", TRUE,
          lt(max(abs(chk_con$rd_pp - (chk_con$ra - chk_con$rb))), 1e-10))
add_check("5 identities", "Simultaneous (Bonferroni) intervals contain pointwise intervals", TRUE,
          all(contrasts$rd_lower_simult_pp <= contrasts$rd_lower_pp & contrasts$rd_upper_simult_pp >= contrasts$rd_upper_pp))
add_check("5 identities", "Age groups: target sizes sum to cohort N (both models)", "776072,983946",
          paste(vapply(std, function(s) sum(s$n_age), numeric(1)), collapse = ","))

## Hospitalisation: reused model + original draws reproduce the canonical overall estimates.
canon_r <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE) |>
  dplyr::filter(model_id == "hospitalisation_H2")
canon_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE) |>
  dplyr::filter(model_id == "hospitalisation_H2")
hv <- dplyr::filter(overall, model_id == "hospitalisation_H2")
hv <- hv[match(canon_r$core_profile, hv$core_profile), ]
add_check("5 hospitalisation", "H2 overall risk CI equal to canonical (rel. diff < 1e-9)", TRUE,
          lt(max(abs(c(hv$risk_lower / canon_r$risk_lower, hv$risk_upper / canon_r$risk_upper) - 1)), 1e-9))
add_check("5 hospitalisation", "H2 overall RR CI equal to canonical (rel. diff < 1e-9)", TRUE,
          lt(max(abs(c(hv$rr_lower / canon_rr$rr_lower, hv$rr_upper / canon_rr$rr_upper) - 1)), 1e-9))
add_check("5 hospitalisation", "H2 overall risk point equal to canonical (rel. diff < 1e-6)", TRUE,
          lt(max(abs(hv$risk / canon_r$risk - 1)), 1e-6))

## Monte Carlo: 4,000 vs first 1,000 draws.
mc <- purrr::imap_dfr(std, function(s, m) {
  sub <- s; sub$draws <- s$draws[seq_len(B_mc), ]
  a <- pm_overall_table(s, m, m, support[[names(ids)[ids == m]]]); b <- pm_overall_table(sub, m, m, support[[names(ids)[ids == m]]])
  tibble::tibble(model_id = m, core_profile = a$core_profile,
                 rel_diff_risk_lower = b$risk_lower / a$risk_lower - 1, rel_diff_risk_upper = b$risk_upper / a$risk_upper - 1,
                 rel_diff_rr_lower = b$rr_lower / a$rr_lower - 1, rel_diff_rr_upper = b$rr_upper / a$rr_upper - 1)
})
readr::write_csv(mc, file.path(val_dir, "74_monte_carlo_4000_vs_1000_draws.csv"))

## ============================================================
## 6. Original (validated) vs revised primary analysis
## ============================================================
log74("original vs revised comparison")
orig_r <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
orig_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
orig <- dplyr::inner_join(orig_r, dplyr::select(orig_rr, model_id, core_profile, rr, rr_lower, rr_upper, rd_vs_none_pp,
                                                rd_vs_none_lower_pp, rd_vs_none_upper_pp), by = c("model_id", "core_profile")) |>
  dplyr::mutate(outcome_key = ifelse(model_id == "hospitalisation_H2", "Hospitalisation", "Death"))
rev <- overall |> dplyr::mutate(outcome_key = ifelse(model_id == "hospitalisation_H2", "Hospitalisation", "Death"))
cmp <- dplyr::inner_join(
  dplyr::select(orig, outcome_key, core_profile, orig_model = model_id, orig_n = n_cases, orig_events = n_events,
                orig_risk = risk, orig_risk_lower = risk_lower, orig_risk_upper = risk_upper, orig_rr = rr,
                orig_rr_lower = rr_lower, orig_rr_upper = rr_upper, orig_rd = rd_vs_none_pp, orig_rd_lower = rd_vs_none_lower_pp,
                orig_rd_upper = rd_vs_none_upper_pp),
  dplyr::select(rev, outcome_key, core_profile, rev_model = model_id, rev_n = n_cases, rev_events = n_events,
                rev_risk = risk, rev_risk_lower = risk_lower, rev_risk_upper = risk_upper, rev_rr = rr,
                rev_rr_lower = rr_lower, rev_rr_upper = rr_upper, rev_rd = rd_vs_none_pp, rev_rd_lower = rd_vs_none_lower_pp,
                rev_rd_upper = rd_vs_none_upper_pp),
  by = c("outcome_key", "core_profile")) |>
  dplyr::group_by(outcome_key) |>
  dplyr::mutate(risk_pct_change = 100 * (rev_risk / orig_risk - 1), rr_pct_change = 100 * (rev_rr / orig_rr - 1),
                rd_diff_pp = rev_rd - orig_rd,
                rr_ci_width_pct_change = 100 * ((rev_rr_upper - rev_rr_lower) / (orig_rr_upper - orig_rr_lower) - 1),
                orig_rank_rr = rank(-orig_rr), rev_rank_rr = rank(-rev_rr),
                orig_rr_excludes_1 = orig_rr_lower > 1 | orig_rr_upper < 1, rev_rr_excludes_1 = rev_rr_lower > 1 | rev_rr_upper < 1) |>
  dplyr::ungroup()
readr::write_csv(cmp, file.path(est_dir, "original_vs_revised_overall.csv"))
orig_con <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE) |>
  dplyr::mutate(outcome_key = ifelse(model_id == "hospitalisation_H2", "Hospitalisation", "Death"))
cmp_con <- dplyr::inner_join(
  dplyr::select(orig_con, outcome_key, contrast, orig_rd = rd_pp, orig_lo = rd_lower_pp, orig_hi = rd_upper_pp,
                orig_lo_s = rd_lower_simult_pp, orig_hi_s = rd_upper_simult_pp),
  contrasts |> dplyr::mutate(outcome_key = ifelse(model_id == "hospitalisation_H2", "Hospitalisation", "Death")) |>
    dplyr::select(outcome_key, contrast, rev_rd = rd_pp, rev_lo = rd_lower_pp, rev_hi = rd_upper_pp,
                  rev_lo_s = rd_lower_simult_pp, rev_hi_s = rd_upper_simult_pp, sparse),
  by = c("outcome_key", "contrast")) |>
  dplyr::mutate(rd_diff_pp = rev_rd - orig_rd, orig_excludes_0 = orig_lo > 0 | orig_hi < 0,
                rev_excludes_0 = rev_lo > 0 | rev_hi < 0, orig_simult_excludes_0 = orig_lo_s > 0 | orig_hi_s < 0,
                rev_simult_excludes_0 = rev_lo_s > 0 | rev_hi_s < 0)
readr::write_csv(cmp_con, file.path(est_dir, "original_vs_revised_within_count.csv"))
add_check("6 comparison", "Hospitalisation estimates unchanged vs original (max |RR change| < 1e-6 %)", TRUE,
          lt(max(abs(cmp$rr_pct_change[cmp$outcome_key == "Hospitalisation"]), na.rm = TRUE), 1e-6))

val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "74_fit_standardise_validation.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(val_dir, "sessionInfo_74.txt"))
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
if (!all(val$pass)) stop("Script 74 checks failed - see 74_fit_standardise_validation.csv")
log74("done: %d checks passed", nrow(val))
