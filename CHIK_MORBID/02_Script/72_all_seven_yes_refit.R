# ---------------------------------------------------------------------------
# 72_all_seven_yes_refit.R
#
# Data-quality sensitivity analysis (post hoc), step 2: refit the primary
# models (hospitalisation H2, mortality H0) WITHOUT any change to formula,
# covariates or fitting method, after excluding only the all-seven-"yes"
# records, and compare three sets of estimates:
#
#   A  primary model, primary (full-cohort) target  = canonical manuscript
#      estimates (read from the primary draws; recomputed and checked)
#   B  primary model, RESTRICTED target  -> B vs A isolates the change of
#      standardisation target (primary saved coefficient draws, seeds 6201/6202)
#   C  restricted model, RESTRICTED target -> C vs B isolates the change in the
#      fitted model, holding the target fixed; C vs A is the overall sensitivity
#
# Estimands (each of A, B, C): eight standardised risks, RR and RD vs None,
# six within-count contrasts (RD, contrast RR with draw-based CIs, Bonferroni
# RD intervals), and age-specific risks / RR / RD for the five primary age
# groups - all from pm_standardise() (same predictions and draws for overall
# and age-specific estimates). Plus: diagnostics, smooth comparison,
# standardised single-year age curves (section 8 of the plan), rank
# probabilities and Monte Carlo error.
#
# Reads primary models/draws read-only. Writes 03_Output/all_seven_yes_restricted_sensitivity/
# {models (git-ignored), estimates, validation}. Runtime: ~15-20 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS)
  library(mgcv)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(readr)
})
options(warn = 1)
source("02_Script/all_seven_yes_functions.R")
B <- 4000; B_curve <- 1000
seeds <- c(hosp = 7211, death = 7212, kcheck = 72)
if (nzchar(Sys.getenv("DQ_SMOKE_TEST"))) { B <- 60; B_curve <- 30; message("[72] SMOKE TEST: outputs not final") }
n_threads <- max(1, min(8, parallel::detectCores() - 2))
for (d in c("models", "estimates", "validation")) dir.create(file.path(dq_dir, d), recursive = TRUE, showWarnings = FALSE)
log72 <- function(...) nc_log("72", ...)
est <- function(...) file.path(dq_dir, "estimates", ...)
val <- function(...) file.path(dq_dir, "validation", ...)
t0 <- Sys.time()
oc <- c("hosp", "death"); pid <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
rid <- c(hosp = "H2_restricted_all7", death = "H0_restricted_all7")
olab <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")

## ============================================================
## 1. Cohorts (stop unless every reconciliation target is met)
## ============================================================
prim_fit <- list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
                 death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
co <- dq_build(prim_fit)
readr::write_csv(co$recon, val("cohort_reconciliation_72.csv"))
if (!all(co$recon$pass)) stop("Reconciliation failed - models not fitted")
log72("reconciliation: %d / %d passed", sum(co$recon$pass), nrow(co$recon))
full <- list(hosp = co$hosp, death = co$death)
rc <- lapply(full, function(d) d[!d$all_seven_yes, ])
co$eligible <- NULL; invisible(gc())

## ============================================================
## 2. Refit (identical formula and fitting conventions)
## ============================================================
fit_r <- list()
for (o in oc) {
  log72("fitting %s (n = %d, events = %d)", rid[[o]], nrow(rc[[o]]), sum(rc[[o]]$y))
  fit_r[[o]] <- pm_fit(primary_models[[pid[[o]]]]$formula, rc[[o]], n_threads)
  saveRDS(fit_r[[o]], file.path(dq_dir, "models", paste0(rid[[o]], ".rds")))
}
dep <- function(f) paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = "")
sm <- function(f) vapply(f$smooth, function(s) paste(class(s)[1], s$label, s$bs.dim, sep = "|"), "")
param <- purrr::map_dfr(oc, function(o) {
  a <- prim_fit[[o]]; b <- fit_r[[o]]
  tibble::tibble(
    outcome = o,
    check = c("Formula identical to primary", "Coefficient names/order identical", "core_profile levels identical (8, ref None)",
              "sex levels identical", "year levels identical", "state levels identical", "Smooth classes, labels, basis dims identical",
              "binomial-logit bam, fREML, discrete", "No non-core covariates in model"),
    pass = c(identical(dep(formula(b)), dep(formula(a))) && identical(dep(formula(b)), dep(primary_models[[pid[[o]]]]$formula)),
             identical(names(coef(a)), names(coef(b))),
             identical(levels(a$model$core_profile), levels(b$model$core_profile)) && identical(levels(b$model$core_profile), core_profile_levels),
             identical(levels(a$model$sex), levels(b$model$sex)), identical(levels(a$model$year), levels(b$model$year)),
             identical(levels(a$model$uf_residence), levels(b$model$uf_residence)), identical(sm(a), sm(b)),
             inherits(b, "bam") && b$family$family == "binomial" && b$family$link == "logit" && b$method == "fREML" && isTRUE(b$call$discrete),
             !any(noncore_vars %in% all.vars(formula(b)))))
})
readr::write_csv(param, val("parameterisation_checks.csv")); print(as.data.frame(param))
stopifnot(all(param$pass))

## Diagnostics: restricted models (recomputed) and primary (from script 62's verification file).
diag_r <- purrr::map_dfr(oc, function(o) dq_fit_diag(fit_r[[o]], rid[[o]], primary_models[[pid[[o]]]]$formula, seeds[["kcheck"]]))
diag_p <- readr::read_csv(file.path(pm_dir, "validation", "primary_model_verification.csv"), show_col_types = FALSE) |>
  dplyr::mutate(formula = unname(sapply(model_id, function(m) primary_models[[m]]$formula)))
diag_all <- dplyr::bind_rows(dplyr::mutate(diag_p, analysis = "Primary (script 62)", k_index = as.character(k_index),
                                           k_check_p = as.character(k_check_p)),
                             dplyr::mutate(diag_r, analysis = "Restricted (all-seven-yes excluded)"))
readr::write_csv(diag_all, val("model_diagnostics_primary_vs_restricted.csv"))
print(as.data.frame(diag_all[, c("analysis", "model_id", "n", "events", "converged", "n_warnings", "aic", "total_edf",
                                 "vcov_positive_definite", "smooth_edf")]), right = FALSE)
stopifnot(all(diag_r$vcov_positive_definite), !any(diag_r$any_coef_na))
## Smooth-by-smooth comparison (EDF and smoothing parameters).
smooth_cmp <- purrr::map_dfr(oc, function(o) {
  sa <- summary(prim_fit[[o]])$s.table; sb <- summary(fit_r[[o]])$s.table
  dplyr::bind_rows(
    tibble::tibble(outcome = o, quantity = "EDF", term = rownames(sa), primary = sa[, "edf"], restricted = sb[rownames(sa), "edf"]),
    tibble::tibble(outcome = o, quantity = "smoothing parameter", term = names(prim_fit[[o]]$sp),
                   primary = unname(prim_fit[[o]]$sp), restricted = unname(fit_r[[o]]$sp[names(prim_fit[[o]]$sp)]))) |>
    dplyr::mutate(ratio_restricted_vs_primary = restricted / primary)
})
## Parametric coefficients: primary vs restricted.
coef_cmp <- purrr::map_dfr(oc, function(o) {
  a <- prim_fit[[o]]; b <- fit_r[[o]]; k <- seq_len(a$nsdf)
  sea <- sqrt(diag(vcov(a, unconditional = TRUE)))[k]; seb <- sqrt(diag(vcov(b, unconditional = TRUE)))[k]
  tibble::tibble(outcome = o, term = names(coef(a))[k], estimate_primary = coef(a)[k], se_primary = sea,
                 estimate_restricted = coef(b)[k], se_restricted = seb,
                 change_in_se_primary_units = (coef(b)[k] - coef(a)[k]) / sea)
})
readr::write_csv(smooth_cmp, val("smooth_comparison_primary_vs_restricted.csv"))
readr::write_csv(coef_cmp, val("parametric_coefficients_primary_vs_restricted.csv"))

## ============================================================
## 3. Draws and standardisation: A, B, C
## ============================================================
prim_std <- readRDS(file.path(pm_dir, "estimates", "primary_standardised_risk_draws.rds"))
prim_draws <- list(hosp = readRDS(file.path(pm_dir, "estimates", "coefficient_draws_hospitalisation.rds")),
                   death = readRDS(file.path(pm_dir, "estimates", "coefficient_draws_mortality.rds")))
draw_prov <- purrr::map_dfr(oc, function(o) tibble::tibble(
  outcome = o, source = "primary saved draws (script 62)", n_draws = nrow(prim_draws[[o]]$beta_draws), seed = prim_draws[[o]]$seed,
  names_match_primary_fit = identical(prim_draws[[o]]$coef_names, names(coef(prim_fit[[o]])))))
stopifnot(all(draw_prov$names_match_primary_fit))
std <- list(); new_draws <- list()
for (o in oc) {
  std[[paste0(o, "_A")]] <- prim_std[[pid[[o]]]]
  bd_p <- prim_draws[[o]]$beta_draws; colnames(bd_p) <- prim_draws[[o]]$coef_names
  if (B < nrow(bd_p)) bd_p <- bd_p[seq_len(B), , drop = FALSE]
  log72("standardising B (primary model, restricted target) %s", o)
  std[[paste0(o, "_B")]] <- pm_standardise(prim_fit[[o]], rc[[o]], bd_p)
  new_draws[[o]] <- pm_draw_coefs(fit_r[[o]], B, seeds[[o]])
  saveRDS(list(beta_draws = new_draws[[o]], seed = seeds[[o]], coef_names = names(coef(fit_r[[o]]))),
          file.path(dq_dir, "models", paste0("coefficient_draws_", rid[[o]], ".rds")))
  log72("standardising C (restricted model, restricted target) %s", o)
  std[[paste0(o, "_C")]] <- pm_standardise(fit_r[[o]], rc[[o]], new_draws[[o]])
}
draw_prov <- dplyr::bind_rows(draw_prov, purrr::map_dfr(oc, function(o) tibble::tibble(
  outcome = o, source = "restricted model (script 72)", n_draws = B, seed = seeds[[o]], names_match_primary_fit = TRUE)))
readr::write_csv(draw_prov, val("coefficient_draw_provenance.csv"))
saveRDS(std, file.path(dq_dir, "models", "standardised_risk_draws_ABC.rds"))   # aggregate draws (kept local; regenerable)

## ============================================================
## 4. Estimates for A, B, C
## ============================================================
sup <- list(full = lapply(full, pm_support), r = lapply(rc, pm_support))
asup <- list(full = lapply(full, pm_age_support), r = lapply(rc, pm_age_support))
lab <- c(A = "A: primary model, primary target", B = "B: primary model, restricted target", C = "C: restricted model, restricted target")
spec <- tidyr::expand_grid(o = oc, k = c("A", "B", "C"))
s_of <- function(k) if (k == "A") "full" else "r"
overall <- purrr::pmap_dfr(spec, function(o, k) pm_overall_table(std[[paste0(o, "_", k)]], k, olab[[o]], sup[[s_of(k)]][[o]]) |>
                             dplyr::mutate(outcome_code = o, comparison = lab[[k]], .after = model_id))
age_est <- purrr::pmap_dfr(spec, function(o, k) pm_age_table(std[[paste0(o, "_", k)]], k, olab[[o]]) |>
                             dplyr::left_join(asup[[s_of(k)]][[o]], by = c("age_group", "core_profile")) |>
                             dplyr::mutate(outcome_code = o, comparison = lab[[k]], .after = model_id))
contr <- purrr::pmap_dfr(spec, function(o, k) nc_contrasts(std[[paste0(o, "_", k)]], k, olab[[o]], sup[[s_of(k)]][[o]]) |>
                           dplyr::mutate(outcome_code = o, comparison = lab[[k]], .after = model_id))
readr::write_csv(overall, est("overall_risks_RRs_ABC.csv"))
readr::write_csv(age_est, est("age_specific_risks_RRs_ABC.csv"))
readr::write_csv(contr, est("within_count_contrasts_ABC.csv"))

## A recomputed from the primary draws must equal the canonical primary CSVs.
pr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
prr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
page <- readr::read_csv(file.path(pm_dir, "supplementary", "age_specific_profile_estimates.csv"), show_col_types = FALSE)
prd <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE)
jA <- overall |> dplyr::filter(model_id == "A") |> dplyr::inner_join(pr, by = c("outcome", "core_profile"), suffix = c("", "_p")) |>
  dplyr::inner_join(prr, by = c("outcome", "core_profile"), suffix = c("", "_q"))
jAa <- age_est |> dplyr::filter(model_id == "A") |> dplyr::inner_join(page, by = c("outcome", "age_group", "core_profile"), suffix = c("", "_p"))
jAc <- contr |> dplyr::filter(model_id == "A") |> dplyr::inner_join(prd, by = c("outcome", "profile_a", "profile_b"), suffix = c("", "_p"))
a_chk <- tibble::tibble(
  check = c("A overall risks/CIs = primary CSV", "A overall RRs/CIs = primary CSV", "A age-specific risks/RRs = primary CSV",
            "A within-count RD/CI = primary CSV", "A support counts = primary"),
  n = c(nrow(jA), nrow(jA), nrow(jAa), nrow(jAc), nrow(jA)),
  max_abs_diff = c(max(abs(c(jA$risk - jA$risk_p, jA$risk_lower - jA$risk_lower_p, jA$risk_upper - jA$risk_upper_p))),
                   max(abs(c(jA$rr - jA$rr_q, jA$rr_lower - jA$rr_lower_q, jA$rr_upper - jA$rr_upper_q))),
                   max(abs(c(jAa$std_risk_pct - jAa$std_risk_pct_p, jAa$std_risk_lower_pct - jAa$std_risk_lower_pct_p,
                             jAa$rr_upper - jAa$rr_upper_p))),
                   max(abs(c(jAc$rd_pp - jAc$rd_pp_p, jAc$rd_lower_pp - jAc$rd_lower_pp_p, jAc$rd_upper_simult_pp - jAc$rd_upper_simult_pp_p))),
                   max(abs(jA$n_events - jA$n_events_p)))) |>
  dplyr::mutate(pass = max_abs_diff < 1e-10 & n == c(16, 16, 80, 12, 16))
readr::write_csv(a_chk, val("A_equals_canonical_primary.csv")); print(a_chk)
stopifnot(all(a_chk$pass))

## Standardisation identities and validity for B and C (point and every draw).
id_chk <- purrr::pmap_dfr(spec[spec$k != "A", ], function(o, k) {
  s <- std[[paste0(o, "_", k)]]; wa <- s$n_age / s$n_target
  tibble::tibble(outcome = o, model = k, n_target = s$n_target, n_restricted_cohort = nrow(rc[[o]]),
                 max_abs_point_overall_minus_weighted_age = max(abs(s$point - colSums(s$point_age * wa))),
                 max_abs_draw_overall_minus_weighted_age = max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa)))),
                 all_in_0_1 = all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1),
                 any_nonfinite = any(!is.finite(s$draws)) || any(!is.finite(s$draws_age)),
                 age_groups_partition_target = sum(s$n_age) == s$n_target)
})
ind_pt <- purrr::map_dfr(oc, function(o) {
  ip <- pm_individual_point(fit_r[[o]], rc[[o]])
  tibble::tibble(outcome = o, max_rel_diff_weighted_vs_individual_C = max(abs(std[[paste0(o, "_C")]]$point / ip - 1)))
})
id_chk <- dplyr::left_join(id_chk, ind_pt, by = "outcome") |>
  dplyr::mutate(same_target_B_C = NA)
for (o in oc) id_chk$same_target_B_C[id_chk$outcome == o] <-
  std[[paste0(o, "_B")]]$n_target == std[[paste0(o, "_C")]]$n_target &&
  identical(std[[paste0(o, "_B")]]$n_age, std[[paste0(o, "_C")]]$n_age) && std[[paste0(o, "_B")]]$n_combos == std[[paste0(o, "_C")]]$n_combos
readr::write_csv(id_chk, val("standardisation_identities_B_C.csv")); print(as.data.frame(id_chk))
stopifnot(all(id_chk$max_abs_point_overall_minus_weighted_age < 1e-12), all(id_chk$max_abs_draw_overall_minus_weighted_age < 1e-12),
          all(id_chk$all_in_0_1), !any(id_chk$any_nonfinite), all(id_chk$age_groups_partition_target),
          all(id_chk$max_rel_diff_weighted_vs_individual_C < 1e-8), all(id_chk$same_target_B_C), all(id_chk$n_target == id_chk$n_restricted_cohort))

## ============================================================
## 5. Comparisons (descriptive; no intervals for between-model changes)
## ============================================================
wide <- function(df, keys, vals) df |> dplyr::select(dplyr::all_of(c(keys, "model_id", vals))) |>
  tidyr::pivot_wider(names_from = model_id, values_from = dplyr::all_of(vals), names_glue = "{.value}_{model_id}")
ov_w <- wide(overall, c("outcome_code", "outcome", "core_profile"),
             c("n_cases", "n_events", "risk", "risk_lower", "risk_upper", "rr", "rr_lower", "rr_upper",
               "rd_vs_none_pp", "rd_vs_none_lower_pp", "rd_vs_none_upper_pp")) |>
  dplyr::mutate(risk_diff_pp_C_minus_A = 100 * (risk_C - risk_A), risk_diff_pp_B_minus_A = 100 * (risk_B - risk_A),
                risk_diff_pp_C_minus_B = 100 * (risk_C - risk_B),
                risk_pct_change_C_vs_A = 100 * (risk_C / risk_A - 1),
                rr_pct_change_C_vs_A_overall = 100 * (rr_C / rr_A - 1), rr_pct_change_B_vs_A_target = 100 * (rr_B / rr_A - 1),
                rr_pct_change_C_vs_B_refit = 100 * (rr_C / rr_B - 1),
                log_rr_shift_C_vs_B_in_sd_units = NA_real_)
for (o in oc) {
  sdB <- apply(log(std[[paste0(o, "_B")]]$draws / std[[paste0(o, "_B")]]$draws[, "None"]), 2, stats::sd)
  i <- which(ov_w$outcome_code == o & ov_w$core_profile != "None")
  ov_w$log_rr_shift_C_vs_B_in_sd_units[i] <- (log(ov_w$rr_C[i]) - log(ov_w$rr_B[i])) / sdB[ov_w$core_profile[i]]
}
age_w <- wide(age_est, c("outcome_code", "outcome", "age_group", "core_profile"),
              c("n_cases", "n_events", "n_nonevents", "support_category", "std_risk_pct", "std_risk_lower_pct", "std_risk_upper_pct",
                "rr", "rr_lower", "rr_upper", "rd_pp", "rd_lower_pp", "rd_upper_pp")) |>
  dplyr::mutate(risk_diff_pp_C_minus_A = std_risk_pct_C - std_risk_pct_A, risk_diff_pp_B_minus_A = std_risk_pct_B - std_risk_pct_A,
                risk_diff_pp_C_minus_B = std_risk_pct_C - std_risk_pct_B, risk_pct_change_C_vs_A = 100 * (std_risk_pct_C / std_risk_pct_A - 1),
                rr_pct_change_C_vs_A = 100 * (rr_C / rr_A - 1), support_changed = support_category_A != support_category_C)
con_w <- wide(contr, c("outcome_code", "outcome", "group", "profile_a", "profile_b", "contrast"),
              c("n_events_a", "n_events_b", "sparse", "risk_a_pct", "risk_b_pct", "rd_pp", "rd_lower_pp", "rd_upper_pp",
                "rd_lower_simult_pp", "rd_upper_simult_pp", "rr_contrast", "rr_contrast_lower", "rr_contrast_upper", "prop_draws_rd_gt0")) |>
  dplyr::mutate(rd_change_pp_C_minus_A = rd_pp_C - rd_pp_A, rd_change_pp_B_minus_A = rd_pp_B - rd_pp_A,
                rd_change_pp_C_minus_B = rd_pp_C - rd_pp_B, same_sign_A_C = sign(rd_pp_A) == sign(rd_pp_C))
readr::write_csv(ov_w, est("comparison_overall_ABC.csv")); readr::write_csv(age_w, est("comparison_age_specific_ABC.csv"))
readr::write_csv(con_w, est("comparison_within_count_ABC.csv"))
print(as.data.frame(ov_w[, c("outcome_code", "core_profile", "n_events_C", "rr_A", "rr_B", "rr_C", "rr_pct_change_B_vs_A_target",
                             "rr_pct_change_C_vs_B_refit", "rr_pct_change_C_vs_A_overall", "risk_diff_pp_C_minus_A")]), digits = 3)

## Rank probabilities and robustness metrics within each model.
metrics <- purrr::pmap_dfr(spec, function(o, k) {
  m <- dq_find_metrics(std[[paste0(o, "_", k)]]); tibble::tibble(outcome_code = o, model_id = k, metric = names(m), value = unname(m))
}) |> tidyr::pivot_wider(names_from = model_id, values_from = value)
readr::write_csv(metrics, est("robustness_metrics_ABC.csv")); print(as.data.frame(metrics))

## Monte Carlo error of the 4,000-draw C intervals (batch means, 4 x 1,000).
mcse <- purrr::map_dfr(oc, function(o) {
  s <- std[[paste0(o, "_C")]]; nb <- 4; bt <- rep(seq_len(nb), each = nrow(s$draws) / nb)
  qs <- function(x) sapply(c(0.025, 0.975), function(p) stats::sd(tapply(x, bt, qq, p)) / sqrt(nb))
  rr_d <- s$draws / s$draws[, "None"]; sp <- sup$r[[o]]
  dplyr::bind_rows(
    purrr::map_dfr(core_profile_levels, function(p) tibble::tibble(outcome = o, quantity = "risk", item = p,
      n_events = sp$n_events[sp$core_profile == p], mcse_rel_width = max(qs(s$draws[, p])) / diff(quantile(s$draws[, p], c(0.025, 0.975))))),
    purrr::map_dfr(setdiff(core_profile_levels, "None"), function(p) tibble::tibble(outcome = o, quantity = "RR", item = p,
      n_events = sp$n_events[sp$core_profile == p], mcse_rel_width = max(qs(rr_d[, p])) / diff(quantile(rr_d[, p], c(0.025, 0.975))))),
    purrr::map_dfr(seq_len(nrow(contrast_defs)), function(i) {
      a <- contrast_defs$profile_a[i]; b <- contrast_defs$profile_b[i]; x <- 100 * (s$draws[, a] - s$draws[, b])
      tibble::tibble(outcome = o, quantity = "RD", item = paste(a, "vs", b), n_events = min(sp$n_events[sp$core_profile %in% c(a, b)]),
                     mcse_rel_width = max(qs(x)) / diff(quantile(x, c(0.025, 0.975))))
    }))
})
readr::write_csv(mcse, val("monte_carlo_error_C_batch_means.csv"))

## ============================================================
## 6. Section 8: standardised single-year age curves (primary vs restricted fit)
## ============================================================
## Both fits are standardised over the same sex x year x state distribution of
## the restricted cohort; 1,000 draws each (first 1,000 of the respective sets).
log72("age curves")
curves <- purrr::map_dfr(oc, function(o) {
  bd_p <- prim_draws[[o]]$beta_draws[seq_len(B_curve), , drop = FALSE]; colnames(bd_p) <- prim_draws[[o]]$coef_names
  dplyr::bind_rows(
    dq_age_curves(prim_fit[[o]], rc[[o]], bd_p) |> dplyr::mutate(fit = "primary"),
    dq_age_curves(fit_r[[o]], rc[[o]], new_draws[[o]][seq_len(B_curve), , drop = FALSE]) |> dplyr::mutate(fit = "restricted")) |>
    dplyr::mutate(outcome_code = o, .before = 1)
})
## Support of each single-year age (restricted cohort): events and cases in the 10-year band.
band <- function(a) cut(a, c(seq(0, 90, 10), 101), right = FALSE, labels = c(paste0(seq(0, 80, 10), "-", seq(9, 89, 10)), "90-100"))
band_sup <- purrr::map_dfr(oc, function(o) rc[[o]] |> dplyr::mutate(age_band = band(age_years)) |>
  dplyr::group_by(age_band, core_profile, .drop = FALSE) |> dplyr::summarise(n_band = dplyr::n(), events_band = sum(y), .groups = "drop") |>
  dplyr::mutate(outcome_code = o, age_band = as.character(age_band), core_profile = as.character(core_profile)))
curves <- curves |> dplyr::mutate(age_band = as.character(band(age_years))) |>
  dplyr::left_join(band_sup, by = c("outcome_code", "age_band", "core_profile")) |>
  dplyr::mutate(band_support = dplyr::case_when(events_band >= 10 & (n_band - events_band) >= 10 ~ "adequate",
                                                events_band >= 1 ~ "sparse", TRUE ~ "no events"),
                curve_draws = B_curve)
readr::write_csv(curves, est("age_curves_primary_vs_restricted_fit.csv"))

## Provenance.
git_rev <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA_character_)
pk <- c("mgcv", "MASS", "dplyr", "tidyr", "purrr", "readr")
prov <- purrr::map_dfr(oc, function(o) tibble::tibble(
  model_id = rid[[o]], outcome = olab[[o]], formula = primary_models[[pid[[o]]]]$formula,
  restriction = "Primary outcome cohort excluding records with all seven underlying-condition fields = 'yes'",
  n = nrow(fit_r[[o]]$model), events = sum(fit_r[[o]]$y), coefficient_draws = B, draw_seed = seeds[[o]],
  comparison_B_draws = paste("primary saved draws, seed", prim_draws[[o]]$seed), curve_draws = B_curve,
  dataset_md5 = unname(tools::md5sum(nc_data_path)), code_version = paste0("git ", git_rev, " + uncommitted scripts 71-74"),
  r_version = R.version.string,
  package_versions = paste(sprintf("%s %s", pk, sapply(pk, function(p) as.character(utils::packageVersion(p)))), collapse = "; "),
  run_date = format(Sys.time(), "%Y-%m-%d %H:%M"), runtime_minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)))
readr::write_csv(prov, val("model_provenance_restricted.csv"))
sink(val("sessionInfo_72.txt")); print(utils::sessionInfo()); sink()
log72("done (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins")))
