# ---------------------------------------------------------------------------
# 67_noncore_adjustment_sensitivity.R
#
# Non-core comorbidity sensitivity analysis, step 2: adjustment models.
#
# For each outcome, on the complete-case sample (all four non-core conditions
# recorded as yes or no):
#   Model A  the primary specification (hospitalisation H2 / mortality H0),
#            refitted unchanged on the complete-case sample;
#   Model B  the primary specification + hepatopathy + hematologic +
#            peptic_ulcer + autoimmune (binary factors, reference "no";
#            main effects only).
# A and B use the same patients, outcome, profile definition, age/sex/year/
# state terms and standardisation target. Risks are g-computed over the
# observed joint distribution of exact age, sex, year, state and the four
# non-core conditions in the complete-case sample (nc_standardise()), with
# 4,000 parametric coefficient draws per model.
#
# Two comparisons are kept separate throughout:
#   selection effect   primary model (full cohort)  vs Model A (complete cases)
#   adjustment effect  Model A                      vs Model B (same sample)
#
# Additional analyses (all separately labelled, none replaces A or B):
#   - bounding analysis for the few records with an unrecorded non-core value
#     (Model B on the full cohort with unrecorded values set to no / yes /
#     outcome-dependent extremes);
#   - leave-one-covariate-out stability of Model B (point estimates);
#   - EXPLORATORY (post hoc, prompted by audit section D): Models A and B
#     refitted after excluding records with all four non-core conditions
#     recorded as "yes", standardised to that restricted sample;
#   - Monte Carlo check (first 1,000 vs all 4,000 draws).
#
# Reads: cleaned SINAN file; primary model objects/estimates (read-only);
#        audit outputs of script 66.
# Writes: 03_Output/noncore_adjustment_sensitivity/{models,estimates,validation}/
#         (models/ holds patient-level model frames and is git-ignored).
# Runtime: ~20 min (18 min on the reference workstation).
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
source("02_Script/noncore_adjustment_functions.R")

B <- 4000            # final draws per Model A / B (same as primary)
B_mc <- 1000         # Monte Carlo check: first 1,000 of the same draws
B_diag <- 1000       # bounding analysis
B_excl <- 2000       # exploratory all-"yes"-excluded refits (rank probabilities depend on it)
if (nzchar(Sys.getenv("NC_SMOKE_TEST"))) {   # code check only; final outputs need a normal run
  B <- 60; B_mc <- 30; B_diag <- 30; B_excl <- 30
  message("[67] SMOKE TEST: reduced draws - outputs are not final")
}
n_chk <- min(500, B)  # draws used for the pm_standardise() equivalence check
n_threads <- max(1, min(8, parallel::detectCores() - 2))
seeds <- c(hosp_A = 6711, hosp_B = 6712, death_A = 6721, death_B = 6722,
           bound = 6730, excl = 6740, kcheck = 67)
tol_identity <- 1e-12
for (d in c("models", "estimates", "validation")) dir.create(file.path(nc_dir, d), recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Patient-level model objects and targets: never commit.", "*.rds"), file.path(nc_dir, "models", ".gitignore"))
log67 <- function(...) nc_log("67", ...)
est <- function(...) file.path(nc_dir, "estimates", ...)
val <- function(...) file.path(nc_dir, "validation", ...)
t_start <- Sys.time()

## ============================================================
## 1. Cohorts, reconciliation (stop on failure), complete cases
## ============================================================
log67("reconstructing cohorts")
co <- nc_build_cohorts()
primary_fits <- list(
  hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
  death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
recon <- nc_reconcile(co, primary_fits)
readr::write_csv(recon, val("cohort_reconciliation_67.csv"))
if (!all(recon$pass)) stop("Cohort reconciliation failed - model comparisons not run")
log67("reconciliation: %d / %d checks passed", sum(recon$pass), nrow(recon))
co$context <- NULL; co$eligible <- NULL; invisible(gc())

cc <- list(hosp = dplyr::filter(co$hosp, nc_complete), death = dplyr::filter(co$death, nc_complete))
aud_cc <- readr::read_csv(file.path(nc_dir, "audit", "C_complete_case_retention_by_profile.csv"), show_col_types = FALSE)
for (o in names(cc)) {
  stopifnot(!anyNA(as.data.frame(cc[[o]])[, noncore_vars]),
            all(sapply(noncore_vars, function(v) identical(levels(cc[[o]][[v]]), c("no", "yes")) &&
                         all(table(cc[[o]][[v]]) > 0))),
            nrow(cc[[o]]) == aud_cc$n_complete_case[aud_cc$outcome == o & aud_cc$core_profile == "All profiles"],
            sum(cc[[o]]$y) == aud_cc$events_complete_case[aud_cc$outcome == o & aud_cc$core_profile == "All profiles"])
  cc[[o]]$all_four_yes <- rowSums(sapply(noncore_vars, function(v) cc[[o]][[v]] == "yes")) == 4
}
support_cc <- lapply(cc, pm_support)
support_full <- lapply(co[c("hosp", "death")], pm_support)

## ============================================================
## 2. Model specifications
## ============================================================
specs <- list()
for (o in c("hosp", "death")) {
  pid <- outcome_ids[[o]]
  short <- ifelse(o == "hosp", "H2", "H0")
  specs[[paste0(o, "_A")]] <- list(outcome = o, model = "A", primary_id = pid,
    model_id = paste0(short, "_A_complete_case"),
    label = "Model A: primary specification, complete cases",
    formula = primary_models[[pid]]$formula, seed = seeds[[paste0(o, "_A")]])
  specs[[paste0(o, "_B")]] <- list(outcome = o, model = "B", primary_id = pid,
    model_id = paste0(short, "_B_noncore_adjusted"),
    label = "Model B: primary specification + four non-core conditions, complete cases",
    formula = paste(primary_models[[pid]]$formula, noncore_terms), seed = seeds[[paste0(o, "_B")]])
}
## The adjusted formulas are exactly those specified in the analysis plan.
stopifnot(identical(specs$hosp_B$formula,
                    paste(primary_models$hospitalisation_H2$formula, "+ hepatopathy + hematologic + peptic_ulcer + autoimmune")),
          identical(specs$death_B$formula,
                    paste(primary_models$mortality_H0$formula, "+ hepatopathy + hematologic + peptic_ulcer + autoimmune")))

## ============================================================
## 3. Fit Models A and B
## ============================================================
fits <- list()
for (k in names(specs)) {
  s <- specs[[k]]
  log67("fitting %s (n = %d, events = %d)", s$model_id, nrow(cc[[s$outcome]]), sum(cc[[s$outcome]]$y))
  fits[[k]] <- pm_fit(s$formula, cc[[s$outcome]], n_threads)
  saveRDS(fits[[k]], file.path(nc_dir, "models", paste0(s$model_id, ".rds")))
}

## Same patients in A and B (row by row), equal to the complete-case sample.
same_rows <- purrr::map_dfr(c("hosp", "death"), function(o) {
  a <- fits[[paste0(o, "_A")]]$model; b <- fits[[paste0(o, "_B")]]$model; d <- cc[[o]]
  cols <- c("y", "core_profile", "sex", "year", "uf_residence", "age_years")
  tibble::tibble(outcome = o,
                 n_A = nrow(a), n_B = nrow(b), n_complete_case = nrow(d),
                 events_A = sum(a$y), events_B = sum(b$y), events_complete_case = sum(d$y),
                 rows_identical_A_B = all(sapply(cols, function(v) identical(as.character(a[[v]]), as.character(b[[v]])))),
                 rows_identical_A_cc = all(sapply(cols, function(v) identical(as.character(a[[v]]), as.character(d[[v]])))),
                 noncore_identical_B_cc = all(sapply(noncore_vars, function(v) identical(as.character(b[[v]]), as.character(d[[v]])))))
})
readr::write_csv(same_rows, val("model_A_B_identical_samples.csv"))
print(as.data.frame(same_rows))
stopifnot(all(same_rows$rows_identical_A_B), all(same_rows$rows_identical_A_cc), all(same_rows$noncore_identical_B_cc))

## ============================================================
## 4. Model diagnostics
## ============================================================
fit_diag <- function(fit, s, kcheck = TRUE) {
  V <- stats::vcov(fit, unconditional = TRUE)
  ev <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  set.seed(seeds[["kcheck"]])
  kc <- if (kcheck) tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL) else NULL
  st <- summary(fit)$s.table
  tibble::tibble(
    model_id = s$model_id, outcome = s$outcome, model = s$model, formula = s$formula,
    n = nrow(fit$model), events = sum(fit$y), family = fit$family$family, link = fit$family$link,
    method = fit$method, discrete = isTRUE(fit$call$discrete),
    converged = if (is.null(fit$converged)) NA else fit$converged,
    n_warnings = length(fit$audit_warnings), warnings = paste(unique(fit$audit_warnings), collapse = " | "),
    aic = stats::AIC(fit), total_edf = sum(fit$edf), deviance_explained_pct = 100 * summary(fit)$dev.expl,
    n_coef = length(coef(fit)), any_coef_na = anyNA(coef(fit)),
    vcov_min_eigen = min(ev), vcov_max_eigen = max(ev), vcov_condition = max(ev) / min(ev),
    vcov_positive_definite = min(ev) > 0,
    smooth_terms = paste(rownames(st), collapse = "; "),
    smooth_edf = paste(sprintf("%.2f", st[, "edf"]), collapse = "; "),
    smoothing_parameters = paste(sprintf("%s=%.3g", names(fit$sp), fit$sp), collapse = "; "),
    k_index = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "k-index"]), collapse = "; ") else NA_character_,
    k_check_p = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "p-value"]), collapse = "; ") else NA_character_,
    k_prime_vs_edf = if (!is.null(kc)) paste(sprintf("%g/%.2f", kc[, "k'"], kc[, "edf"]), collapse = "; ") else NA_character_,
    fit_seconds = fit$audit_seconds)
}
diag <- purrr::imap_dfr(fits, function(fit, k) fit_diag(fit, specs[[k]]))
readr::write_csv(diag, val("model_diagnostics.csv"))
print(as.data.frame(diag[, c("model_id", "n", "events", "converged", "n_warnings", "warnings", "aic", "total_edf",
                             "vcov_positive_definite", "vcov_condition")]), right = FALSE)
stopifnot(all(diag$vcov_positive_definite), !any(diag$any_coef_na))

## Adjusted log-odds ratios for the four non-core conditions (Model B).
coef_tab <- function(fit, s, terms) {
  b <- coef(fit); se <- sqrt(diag(stats::vcov(fit, unconditional = TRUE)))
  tibble::tibble(model_id = s$model_id, outcome = s$outcome, term = terms, estimate_logodds = unname(b[terms]),
                 se = unname(se[terms]), odds_ratio = exp(estimate_logodds),
                 or_lower = exp(estimate_logodds - 1.96 * se), or_upper = exp(estimate_logodds + 1.96 * se))
}
nc_terms <- paste0(noncore_vars, "yes")
nc_coefs <- purrr::map_dfr(c("hosp", "death"), function(o) {
  k <- paste0(o, "_B"); d <- cc[[o]]
  coef_tab(fits[[k]], specs[[k]], nc_terms) |>
    dplyr::mutate(condition = noncore_vars,
                  n_with_condition = sapply(noncore_vars, function(v) sum(d[[v]] == "yes")),
                  events_with_condition = sapply(noncore_vars, function(v) sum(d$y[d[[v]] == "yes"])),
                  fewer_than_10_events_with_condition = events_with_condition < 10)
})
readr::write_csv(nc_coefs, est("noncore_covariate_coefficients_model_B.csv"))
print(as.data.frame(nc_coefs[, c("outcome", "condition", "odds_ratio", "or_lower", "or_upper", "events_with_condition")]), digits = 3)

## Coefficient stability: shared parametric coefficients, Model A vs Model B.
coef_stab <- purrr::map_dfr(c("hosp", "death"), function(o) {
  fa <- fits[[paste0(o, "_A")]]; fb <- fits[[paste0(o, "_B")]]
  terms <- intersect(names(coef(fa))[seq_len(fa$nsdf)], names(coef(fb))[seq_len(fb$nsdf)])
  a <- coef_tab(fa, specs[[paste0(o, "_A")]], terms); b <- coef_tab(fb, specs[[paste0(o, "_B")]], terms)
  tibble::tibble(outcome = o, term = terms,
                 term_group = dplyr::case_when(grepl("^core_profile", terms) ~ "core profile",
                                               grepl("^sex", terms) ~ "sex", grepl("^year", terms) ~ "year",
                                               TRUE ~ "intercept"),
                 estimate_A = a$estimate_logodds, se_A = a$se, estimate_B = b$estimate_logodds, se_B = b$se,
                 change_logodds = estimate_B - estimate_A, change_in_se_A_units = (estimate_B - estimate_A) / se_A,
                 se_ratio_B_vs_A = se_B / se_A)
})
readr::write_csv(coef_stab, val("coefficient_stability_A_vs_B.csv"))

## ============================================================
## 5. Coefficient draws and standardisation (same target for A and B)
## ============================================================
draws <- list(); std <- list()
for (k in names(specs)) {
  s <- specs[[k]]
  draws[[k]] <- pm_draw_coefs(fits[[k]], B, s$seed)
  saveRDS(list(beta_draws = draws[[k]], seed = s$seed, coef_names = names(coef(fits[[k]]))),
          file.path(nc_dir, "models", paste0("coefficient_draws_", s$model_id, ".rds")))
  log67("standardising %s (B = %d)", s$model_id, B)
  std[[k]] <- nc_standardise(fits[[k]], cc[[s$outcome]], draws[[k]])
  std[[k]]$model_id <- s$model_id; std[[k]]$seed <- s$seed
}
saveRDS(std, est("noncore_standardised_risk_draws.rds"))

## ============================================================
## 6. Standardisation checks
## ============================================================
log67("standardisation checks")
std_chk <- purrr::map_dfr(c("hosp", "death"), function(o) {
  ka <- paste0(o, "_A"); kb <- paste0(o, "_B"); sa <- std[[ka]]; sb <- std[[kb]]
  ## (i) extended helper vs existing pm_standardise() for Model A (first 500 draws)
  pmA <- pm_standardise(fits[[ka]], cc[[o]], draws[[ka]][seq_len(n_chk), , drop = FALSE])
  ## (ii) frequency-weighted vs individual-level averaging (point)
  ia <- nc_individual_point(fits[[ka]], cc[[o]]); ib <- nc_individual_point(fits[[kb]], cc[[o]])
  tibble::tibble(
    outcome = o,
    same_target_digest_A_B = identical(sa$target_digest, sb$target_digest),
    target_digest = sa$target_digest,
    n_target_A = sa$n_target, n_target_B = sb$n_target, n_complete_case = nrow(cc[[o]]),
    n_target_combinations = sa$n_combos,
    max_abs_diff_A_point_vs_pm_standardise = max(abs(sa$point - pmA$point)),
    max_abs_diff_A_draws_vs_pm_standardise = max(abs(sa$draws[seq_len(n_chk), ] - pmA$draws)),
    max_rel_diff_weighted_vs_individual_A = max(abs(sa$point / ia - 1)),
    max_rel_diff_weighted_vs_individual_B = max(abs(sb$point / ib - 1)),
    all_draw_risks_in_0_1 = all(sa$draws > 0 & sa$draws < 1) && all(sb$draws > 0 & sb$draws < 1),
    any_nonfinite = any(!is.finite(sa$draws)) || any(!is.finite(sb$draws)),
    min_cell_probability = min(sa$min_cell_prob, sb$min_cell_prob),
    max_cell_probability = max(sa$max_cell_prob, sb$max_cell_prob),
    none_rr_equals_1_all_draws = all(sa$draws[, "None"] / sa$draws[, "None"] == 1) &&
      all(sb$draws[, "None"] / sb$draws[, "None"] == 1))
})
readr::write_csv(std_chk, val("standardisation_checks.csv"))
print(as.data.frame(t(std_chk)))
stopifnot(all(std_chk$same_target_digest_A_B), all(std_chk$n_target_A == std_chk$n_complete_case),
          all(std_chk$n_target_B == std_chk$n_complete_case),
          max(std_chk$max_abs_diff_A_point_vs_pm_standardise) < tol_identity,
          max(std_chk$max_abs_diff_A_draws_vs_pm_standardise) < tol_identity,
          max(std_chk$max_rel_diff_weighted_vs_individual_A) < 1e-8,
          max(std_chk$max_rel_diff_weighted_vs_individual_B) < 1e-8,
          all(std_chk$all_draw_risks_in_0_1), !any(std_chk$any_nonfinite))

## ============================================================
## 7. Estimates for Models A and B
## ============================================================
overall <- purrr::imap_dfr(std, function(s, k) {
  sp <- specs[[k]]
  pm_overall_table(s, sp$model_id, outcome_labels[[sp$outcome]], support_cc[[sp$outcome]]) |>
    dplyr::mutate(outcome_code = sp$outcome, model = sp$model, model_label = sp$label,
                  sample = "Complete cases (all four non-core conditions recorded)",
                  standardisation_target = "Complete-case cohort: exact age x sex x year x state x four non-core conditions",
                  n_draws = nrow(s$draws), draw_seed = sp$seed,
                  sparse_lt10_events = n_events < 10, .after = model_id)
})
contrasts <- purrr::imap_dfr(std, function(s, k) {
  sp <- specs[[k]]
  nc_contrasts(s, sp$model_id, outcome_labels[[sp$outcome]], support_cc[[sp$outcome]]) |>
    dplyr::mutate(outcome_code = sp$outcome, model = sp$model, .after = model_id)
})
readr::write_csv(overall, est("noncore_overall_standardised_risks_RRs.csv"))
readr::write_csv(contrasts, est("noncore_within_count_RDs.csv"))

## ============================================================
## 8. Selection effect: primary (full cohort) vs Model A (complete cases)
## ============================================================
prim_r <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
prim_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
prim_rd <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE)
prim_std <- readRDS(file.path(pm_dir, "estimates", "primary_standardised_risk_draws.rds"))
prim <- dplyr::inner_join(prim_r, dplyr::select(prim_rr, model_id, core_profile, rr, rr_lower, rr_upper,
                                                rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp),
                          by = c("model_id", "core_profile")) |>
  dplyr::mutate(outcome_code = ifelse(model_id == outcome_ids[["hosp"]], "hosp", "death"))
stopifnot(nrow(prim) == 16)
## Primary fitted model standardised to the complete-case target (point only),
## to split the selection effect into target change and refit change.
prim_on_cc <- purrr::map_dfr(c("hosp", "death"), function(o) {
  s <- nc_standardise(primary_fits[[o]], cc[[o]], NULL)
  tibble::tibble(outcome_code = o, core_profile = names(s$point), risk_primary_model_cc_target = unname(s$point),
                 rr_primary_model_cc_target = unname(s$point / s$point[["None"]]))
})
rm(primary_fits); invisible(gc())
selection <- prim |>
  dplyr::transmute(outcome_code, outcome, core_profile, n_cases_full = n_cases, n_events_full = n_events,
                   risk_primary = risk, risk_primary_lower = risk_lower, risk_primary_upper = risk_upper,
                   rr_primary = rr, rr_primary_lower = rr_lower, rr_primary_upper = rr_upper) |>
  dplyr::left_join(prim_on_cc, by = c("outcome_code", "core_profile")) |>
  dplyr::left_join(overall |> dplyr::filter(model == "A") |>
                     dplyr::transmute(outcome_code, core_profile, n_cases_cc = n_cases, n_events_cc = n_events,
                                      risk_A = risk, risk_A_lower = risk_lower, risk_A_upper = risk_upper,
                                      rr_A = rr, rr_A_lower = rr_lower, rr_A_upper = rr_upper),
                   by = c("outcome_code", "core_profile")) |>
  dplyr::mutate(comparison = "Selection effect: primary (full cohort, full target) vs Model A (complete cases, complete-case target)",
                n_excluded = n_cases_full - n_cases_cc, events_excluded = n_events_full - n_events_cc,
                risk_diff_A_minus_primary_pp = 100 * (risk_A - risk_primary),
                rr_pct_change_A_vs_primary = 100 * (rr_A / rr_primary - 1),
                rr_pct_change_target_only = 100 * (rr_primary_model_cc_target / rr_primary - 1),
                rr_pct_change_refit_only = 100 * (rr_A / rr_primary_model_cc_target - 1),
                core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(dplyr::desc(outcome_code), core_profile) |>
  dplyr::mutate(core_profile = as.character(core_profile))
readr::write_csv(selection, est("selection_effect_primary_vs_model_A.csv"))

## ============================================================
## 9. Adjustment effect: Model A vs Model B (same sample, same target)
## ============================================================
sd_log_rr <- function(s) apply(log(s$draws / s$draws[, "None"]), 2, stats::sd)
adjust <- purrr::map_dfr(c("hosp", "death"), function(o) {
  a <- dplyr::filter(overall, outcome_code == o, model == "A"); b <- dplyr::filter(overall, outcome_code == o, model == "B")
  stopifnot(identical(a$core_profile, b$core_profile))
  sdA <- sd_log_rr(std[[paste0(o, "_A")]])[a$core_profile]
  tibble::tibble(
    outcome_code = o, outcome = a$outcome, core_profile = a$core_profile,
    comparison = "Adjustment effect: Model A vs Model B (identical complete-case sample and target)",
    n_cases = a$n_cases, n_events = a$n_events, sparse_lt10_events = a$n_events < 10,
    risk_A = a$risk, risk_A_lower = a$risk_lower, risk_A_upper = a$risk_upper,
    risk_B = b$risk, risk_B_lower = b$risk_lower, risk_B_upper = b$risk_upper,
    rr_A = a$rr, rr_A_lower = a$rr_lower, rr_A_upper = a$rr_upper,
    rr_B = b$rr, rr_B_lower = b$rr_lower, rr_B_upper = b$rr_upper,
    rd_vs_none_A_pp = a$rd_vs_none_pp, rd_vs_none_A_lower_pp = a$rd_vs_none_lower_pp, rd_vs_none_A_upper_pp = a$rd_vs_none_upper_pp,
    rd_vs_none_B_pp = b$rd_vs_none_pp, rd_vs_none_B_lower_pp = b$rd_vs_none_lower_pp, rd_vs_none_B_upper_pp = b$rd_vs_none_upper_pp,
    risk_diff_B_minus_A_pp = 100 * (b$risk - a$risk),
    risk_pct_change_B_vs_A = 100 * (b$risk / a$risk - 1),
    rr_pct_change_B_vs_A = 100 * (b$rr / a$rr - 1),
    ## Descriptive scale: shift in log RR relative to the Model A draw SD of log RR (not a test, no interval).
    sd_log_rr_A = unname(sdA),
    log_rr_shift_in_sd_A_units = ifelse(a$core_profile == "None", NA_real_, (log(b$rr) - log(a$rr)) / unname(sdA)),
    ci_width_ratio_B_vs_A = ifelse(a$core_profile == "None", NA_real_, (b$rr_upper / b$rr_lower) / (a$rr_upper / a$rr_lower)),
    rank_rr_A = ifelse(a$core_profile == "None", NA_real_, rank(-replace(a$rr, a$core_profile == "None", -Inf))),
    rank_rr_B = ifelse(b$core_profile == "None", NA_real_, rank(-replace(b$rr, b$core_profile == "None", -Inf))))
})
readr::write_csv(adjust, est("adjustment_effect_model_A_vs_B.csv"))
print(as.data.frame(adjust[, c("outcome_code", "core_profile", "n_events", "rr_A", "rr_B", "rr_pct_change_B_vs_A",
                               "log_rr_shift_in_sd_A_units", "rank_rr_A", "rank_rr_B")]), digits = 3)

adjust_rd <- contrasts |>
  dplyr::select(outcome_code, outcome, model, group, profile_a, profile_b, contrast, rd_pp, rd_lower_pp, rd_upper_pp,
                rd_lower_simult_pp, rd_upper_simult_pp, rr_contrast, rr_contrast_lower, rr_contrast_upper,
                prop_draws_rd_gt0, n_events_a, n_events_b, sparse) |>
  tidyr::pivot_wider(names_from = model, values_from = c(rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp,
                                                          rd_upper_simult_pp, rr_contrast, rr_contrast_lower,
                                                          rr_contrast_upper, prop_draws_rd_gt0)) |>
  dplyr::left_join(prim_rd |> dplyr::transmute(outcome, profile_a, profile_b, rd_pp_primary = rd_pp,
                                               rd_lower_pp_primary = rd_lower_pp, rd_upper_pp_primary = rd_upper_pp),
                   by = c("outcome", "profile_a", "profile_b")) |>
  dplyr::mutate(rd_change_B_minus_A_pp = rd_pp_B - rd_pp_A, rd_change_A_minus_primary_pp = rd_pp_A - rd_pp_primary,
                same_sign_A_B = sign(rd_pp_A) == sign(rd_pp_B))
readr::write_csv(adjust_rd, est("adjustment_effect_within_count_RDs.csv"))

## Ranking probabilities (within-model, from the joint draws).
nonref <- setdiff(core_profile_levels, "None")
rank_prob <- function(s, model_id, outcome_code) {
  rr_d <- s$draws[, nonref] / s$draws[, "None"]
  top <- nonref[apply(rr_d, 1, which.max)]
  tibble::tibble(outcome_code = outcome_code, model_id = model_id, core_profile = nonref,
                 rr_point = unname((s$point / s$point[["None"]])[nonref]),
                 rank_point = rank(-rr_point),
                 prob_highest_rr = as.numeric(table(factor(top, levels = nonref))) / nrow(rr_d),
                 n_draws = nrow(rr_d))
}
ranks <- dplyr::bind_rows(
  rank_prob(prim_std$hospitalisation_H2, "hospitalisation_H2 (primary)", "hosp"),
  rank_prob(prim_std$mortality_H0, "mortality_H0 (primary)", "death"),
  purrr::imap_dfr(std, function(s, k) rank_prob(s, specs[[k]]$model_id, specs[[k]]$outcome)))
readr::write_csv(ranks, est("rr_ranking_probabilities.csv"))

## ============================================================
## 10. Bounding analysis for unrecorded non-core values
## ============================================================
## Not an imputation model: Model B refitted on the FULL outcome cohort with the
## few unrecorded values set to deterministic extremes, standardised to the
## full cohort; spans the possible influence of these records.
log67("bounding analysis")
bound <- purrr::map_dfr(c("hosp", "death"), function(o) {
  d <- co[[o]]; inc <- !d$nc_complete
  scen <- list(unrecorded_set_no = rep("no", sum(inc)), unrecorded_set_yes = rep("yes", sum(inc)),
               yes_if_event_else_no = ifelse(d$y[inc] == 1, "yes", "no"),
               no_if_event_else_yes = ifelse(d$y[inc] == 1, "no", "yes"))
  scen <- scen[!duplicated(lapply(scen, paste, collapse = ""))]
  purrr::imap_dfr(scen, function(val_inc, sid) {
    dd <- d
    for (v in noncore_vars) {
      x <- as.character(dd[[v]]); fill <- is.na(x) & inc
      x[fill] <- val_inc[which(fill[inc])]
      dd[[v]] <- factor(x, levels = c("no", "yes"))
    }
    stopifnot(!anyNA(as.data.frame(dd)[, noncore_vars]))
    fit <- pm_fit(specs[[paste0(o, "_B")]]$formula, dd, n_threads)
    bd <- pm_draw_coefs(fit, B_diag, seeds[["bound"]] + match(sid, names(scen)) + ifelse(o == "hosp", 0, 10))
    s <- nc_standardise(fit, dd, bd)
    pm_overall_table(s, paste0(specs[[paste0(o, "_B")]]$model_id, "_bound_", sid), outcome_labels[[o]], support_full[[o]]) |>
      dplyr::mutate(outcome_code = o, scenario = sid, n_records_filled = sum(inc), events_in_filled_records = sum(d$y[inc]),
                    n_warnings = length(fit$audit_warnings), .after = model_id)
  })
}) |>
  dplyr::left_join(dplyr::filter(overall, model == "B") |> dplyr::transmute(outcome_code, core_profile, rr_B_complete_case = rr),
                   by = c("outcome_code", "core_profile")) |>
  dplyr::mutate(rr_pct_diff_vs_B_complete_case = 100 * (rr / rr_B_complete_case - 1))
readr::write_csv(bound, est("bounding_unrecorded_noncore_values.csv"))

## ============================================================
## 11. Leave-one-covariate-out stability of Model B (point estimates)
## ============================================================
log67("leave-one-covariate-out fits")
loco <- purrr::map_dfr(c("hosp", "death"), function(o) {
  pid <- outcome_ids[[o]]
  purrr::map_dfr(noncore_vars, function(v) {
    f <- paste(primary_models[[pid]]$formula, "+", paste(setdiff(noncore_vars, v), collapse = " + "))
    fit <- pm_fit(f, cc[[o]], n_threads)
    s <- nc_standardise(fit, cc[[o]], NULL)
    tibble::tibble(outcome_code = o, omitted_covariate = v, formula = f, core_profile = names(s$point),
                   risk = unname(s$point), rr = unname(s$point / s$point[["None"]]), n_warnings = length(fit$audit_warnings))
  })
}) |>
  dplyr::left_join(dplyr::select(adjust, outcome_code, core_profile, rr_A, rr_B), by = c("outcome_code", "core_profile")) |>
  dplyr::mutate(rr_pct_diff_vs_B = 100 * (rr / rr_B - 1), rr_pct_diff_vs_A = 100 * (rr / rr_A - 1))
readr::write_csv(loco, est("loco_model_B_stability.csv"))

## ============================================================
## 12. EXPLORATORY: exclude records with all four non-core = "yes"
## ============================================================
## Post hoc diagnostic prompted by audit section D. Changes the analytic
## population, so all three estimates below are standardised to the same
## restricted target (complete cases without the all-"yes" pattern):
##   A_full_on_restricted  Model A (fitted to all complete cases), restricted target
##   A_restricted          primary specification refitted without the pattern
##   B_restricted          Model B refitted without the pattern
log67("exploratory all-yes-excluded refits")
excl_std <- list(); excl_fit_info <- list(); excl_coefs <- list()
for (o in c("hosp", "death")) {
  dx <- dplyr::filter(cc[[o]], !all_four_yes)
  ka <- paste0(o, "_A")
  excl_std[[paste0(o, "_A_full_on_restricted")]] <- nc_standardise(fits[[ka]], dx, draws[[ka]][seq_len(B_excl), , drop = FALSE])
  for (m in c("A", "B")) {
    sp <- specs[[paste0(o, "_", m)]]
    fit <- pm_fit(sp$formula, dx, n_threads)
    bd <- pm_draw_coefs(fit, B_excl, seeds[["excl"]] + ifelse(m == "A", 1, 2) + ifelse(o == "hosp", 0, 10))
    excl_std[[paste0(o, "_", m, "_restricted")]] <- nc_standardise(fit, dx, bd)
    excl_fit_info[[paste0(o, "_", m)]] <- fit_diag(fit, modifyList(sp, list(model_id = paste0(sp$model_id, "_excl_all_yes"))), kcheck = FALSE)
    if (m == "B") excl_coefs[[o]] <- coef_tab(fit, modifyList(sp, list(model_id = paste0(sp$model_id, "_excl_all_yes"))), nc_terms) |>
      dplyr::mutate(condition = noncore_vars,
                    n_with_condition = sapply(noncore_vars, function(v) sum(dx[[v]] == "yes")),
                    events_with_condition = sapply(noncore_vars, function(v) sum(dx$y[dx[[v]] == "yes"])))
    rm(fit); invisible(gc())
  }
  excl_std[[paste0(o, "_support")]] <- pm_support(dx)
}
saveRDS(excl_std, est("exploratory_all_yes_excluded_draws.rds"))
excl <- purrr::map_dfr(c("hosp", "death"), function(o) {
  sup <- excl_std[[paste0(o, "_support")]]
  purrr::map_dfr(c("A_full_on_restricted", "A_restricted", "B_restricted"), function(v) {
    pm_overall_table(excl_std[[paste0(o, "_", v)]], v, outcome_labels[[o]], sup) |>
      dplyr::mutate(outcome_code = o, analysis = v, n_draws = nrow(excl_std[[paste0(o, "_", v)]]$draws), .after = model_id)
  })
})
excl_wide <- excl |>
  dplyr::select(outcome_code, outcome, core_profile, n_cases, n_events, analysis, risk, rr, rr_lower, rr_upper) |>
  tidyr::pivot_wider(names_from = analysis, values_from = c(risk, rr, rr_lower, rr_upper)) |>
  dplyr::left_join(dplyr::select(adjust, outcome_code, core_profile, rr_A, rr_B), by = c("outcome_code", "core_profile")) |>
  dplyr::mutate(pct_change_adjustment_restricted = 100 * (rr_B_restricted / rr_A_restricted - 1),
                pct_change_pattern_exclusion_refit = 100 * (rr_A_restricted / rr_A_full_on_restricted - 1),
                pct_change_adjustment_full_cc = 100 * (rr_B / rr_A - 1))
excl_rd <- purrr::map_dfr(c("hosp", "death"), function(o) purrr::map_dfr(c("A_full_on_restricted", "A_restricted", "B_restricted"),
  function(v) nc_contrasts(excl_std[[paste0(o, "_", v)]], v, outcome_labels[[o]], excl_std[[paste0(o, "_support")]]) |>
    dplyr::mutate(outcome_code = o, analysis = v, .after = model_id)))
readr::write_csv(excl, est("exploratory_all_yes_excluded_estimates.csv"))
readr::write_csv(excl_wide, est("exploratory_all_yes_excluded_comparison.csv"))
readr::write_csv(excl_rd, est("exploratory_all_yes_excluded_within_count_RDs.csv"))
readr::write_csv(dplyr::bind_rows(excl_fit_info), val("exploratory_all_yes_excluded_model_diagnostics.csv"))
readr::write_csv(dplyr::bind_rows(excl_coefs), est("exploratory_all_yes_excluded_noncore_coefficients.csv"))
print(as.data.frame(excl_wide[, c("outcome_code", "core_profile", "n_events", "rr_A", "rr_B", "rr_A_full_on_restricted",
                                  "rr_A_restricted", "rr_B_restricted", "pct_change_adjustment_restricted")]), digits = 3)

## ============================================================
## 13. Monte Carlo check: first 1,000 vs all 4,000 draws
## ============================================================
mc <- purrr::imap_dfr(std, function(s, k) {
  sp <- specs[[k]]; sub <- s; sub$draws <- s$draws[seq_len(B_mc), ]
  a <- pm_overall_table(s, sp$model_id, sp$outcome, support_cc[[sp$outcome]])
  b <- pm_overall_table(sub, sp$model_id, sp$outcome, support_cc[[sp$outcome]])
  ca <- nc_contrasts(s, sp$model_id, sp$outcome, support_cc[[sp$outcome]])
  cb <- nc_contrasts(sub, sp$model_id, sp$outcome, support_cc[[sp$outcome]])
  dplyr::bind_rows(
    tibble::tibble(model_id = sp$model_id, outcome_code = sp$outcome, quantity = "profile", item = a$core_profile,
                   n_events_min = a$n_events,
                   rel_diff_risk_lower = b$risk_lower / a$risk_lower - 1, rel_diff_risk_upper = b$risk_upper / a$risk_upper - 1,
                   rel_diff_rr_lower = b$rr_lower / a$rr_lower - 1, rel_diff_rr_upper = b$rr_upper / a$rr_upper - 1),
    tibble::tibble(model_id = sp$model_id, outcome_code = sp$outcome, quantity = "within-count RD", item = ca$contrast,
                   n_events_min = pmin(ca$n_events_a, ca$n_events_b),
                   abs_diff_rd_lower_pp = cb$rd_lower_pp - ca$rd_lower_pp, abs_diff_rd_upper_pp = cb$rd_upper_pp - ca$rd_upper_pp,
                   rel_diff_rd_ci_width = (cb$rd_upper_pp - cb$rd_lower_pp) / (ca$rd_upper_pp - ca$rd_lower_pp) - 1))
}) |> dplyr::mutate(rel_diff_rr_lower = ifelse(item == "None", 0, rel_diff_rr_lower),
                    rel_diff_rr_upper = ifelse(item == "None", 0, rel_diff_rr_upper))
readr::write_csv(mc, val("monte_carlo_check_1000_vs_4000_draws.csv"))

## ============================================================
## 14. Are the main findings supported? (metrics per model)
## ============================================================
ckd_pairs <- list(c("CKD", "DM"), c("CKD", "HTN"), c("DM+CKD", "DM+HTN"), c("HTN+CKD", "DM+HTN"))
find_metrics <- function(s, o) {
  p <- s$point; d <- s$draws
  rr <- p / p[["None"]]; rr_d <- d / d[, "None"]
  lo <- apply(rr_d, 2, qq, 0.025); hi <- apply(rr_d, 2, qq, 0.975)
  rd <- sapply(seq_len(nrow(contrast_defs)), function(i) 100 * (p[[contrast_defs$profile_a[i]]] - p[[contrast_defs$profile_b[i]]]))
  rd_d <- sapply(seq_len(nrow(contrast_defs)), function(i) 100 * (d[, contrast_defs$profile_a[i]] - d[, contrast_defs$profile_b[i]]))
  rd_lo <- apply(rd_d, 2, qq, 0.025); rd_hi <- apply(rd_d, 2, qq, 0.975)
  top <- nonref[apply(rr_d[, nonref], 1, which.max)]
  ckd_gt <- sapply(ckd_pairs, function(pr) p[[pr[1]]] > p[[pr[2]]])
  ckd_prob <- sapply(ckd_pairs, function(pr) mean(d[, pr[1]] > d[, pr[2]]))
  m <- list(
    F1_ratio_highest_to_lowest_nonref_rr = max(rr[nonref]) / min(rr[nonref]),
    F1_within_count_rd_ci_excludes_0_of6 = sum(rd_lo > 0 | rd_hi < 0),
    F1_nonref_rr_ci_excludes_1_of7 = sum(lo[nonref] > 1 | hi[nonref] < 1),
    F2_ckd_pairs_with_higher_point_risk_of4 = sum(ckd_gt),
    F2_min_prob_draws_ckd_profile_higher = min(ckd_prob),
    F2_min_rr_ckd_containing = min(rr[ckd_profiles]),
    F2_max_rr_non_ckd_with_condition = max(rr[c("DM", "HTN", "DM+HTN")]),
    F3F4_profile_highest_point_rr = names(which.max(rr[nonref])),
    F3_rank_htn_ckd = rank(-rr[nonref])[["HTN+CKD"]],
    F3_prob_htn_ckd_highest = mean(top == "HTN+CKD"),
    F4_rank_dm_htn_ckd = rank(-rr[nonref])[["DM+HTN+CKD"]],
    F4_prob_dm_htn_ckd_highest = mean(top == "DM+HTN+CKD"),
    F5_max_abs_within_count_rd_pp = max(abs(rd)),
    F5_contrasts_same_sign_as_primary_of6 = NA_real_)
  attr(m, "rd") <- rd
  m
}
prim_key <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
findings <- purrr::map_dfr(c("hosp", "death"), function(o) {
  sets <- list(Primary_full_cohort = prim_std[[prim_key[[o]]]], Model_A = std[[paste0(o, "_A")]],
               Model_B = std[[paste0(o, "_B")]],
               Exploratory_A_restricted = excl_std[[paste0(o, "_A_restricted")]],
               Exploratory_B_restricted = excl_std[[paste0(o, "_B_restricted")]])
  ms <- lapply(sets, find_metrics, o = o)
  rd_prim <- attr(ms$Primary_full_cohort, "rd")
  for (nm in names(ms)) ms[[nm]]$F5_contrasts_same_sign_as_primary_of6 <- sum(sign(attr(ms[[nm]], "rd")) == sign(rd_prim))
  metrics <- names(ms[[1]])
  tibble::tibble(outcome_code = o, metric = metrics,
                 !!!lapply(ms, function(m) vapply(metrics, function(x) as.character(
                   if (is.numeric(m[[x]])) signif(m[[x]], 6) else m[[x]]), character(1))))
}) |>
  dplyr::mutate(finding = dplyr::case_when(
    grepl("^F1", metric) ~ "1. Severity risks differ between specific profiles",
    grepl("^F2", metric) ~ "2. CKD-containing profiles generally show higher risks",
    grepl("^F3F4", metric) ~ "3/4. Profile with the highest point-estimated RR",
    grepl("^F3", metric) ~ "3. HTN+CKD has the highest point-estimated hospitalisation RR",
    grepl("^F4", metric) ~ "4. DM+HTN+CKD has the highest point-estimated mortality RR",
    grepl("^F5", metric) ~ "5. Within-count contrasts remain clinically relevant"), .before = 1)
readr::write_csv(findings, est("findings_robustness_metrics.csv"))
print(as.data.frame(findings[, -1]), right = FALSE)

## ============================================================
## 15. Provenance
## ============================================================
git_rev <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA_character_)
pk <- c("mgcv", "MASS", "dplyr", "tidyr", "purrr", "readr", "digest")
prov <- purrr::imap_dfr(specs, function(s, k) tibble::tibble(
  model_id = s$model_id, outcome = outcome_labels[[s$outcome]], model = s$label, formula = s$formula,
  fitting = "mgcv::bam(family = binomial(logit), method = 'fREML', discrete = TRUE) via pm_fit()",
  sample = "Primary outcome cohort restricted to all four non-core conditions recorded yes/no",
  n = nrow(fits[[k]]$model), events = sum(fits[[k]]$y),
  noncore_coding = "factor(levels = c('no', 'yes')); unknown (code 9) and blank = not recorded (excluded), never 'no'",
  standardisation = "g-computation over complete-case joint distribution of exact age, sex, year, state, four non-core conditions",
  coefficient_draws = B, draw_seed = s$seed, covariance = "vcov(fit, unconditional = TRUE)",
  dataset = nc_data_path, dataset_md5 = unname(tools::md5sum(nc_data_path)),
  code_version = paste0("git ", git_rev, " + uncommitted scripts 66-69"),
  r_version = R.version.string,
  package_versions = paste(sprintf("%s %s", pk, sapply(pk, function(p) as.character(utils::packageVersion(p)))), collapse = "; "),
  other_seeds = paste(sprintf("%s=%s", names(seeds), seeds), collapse = "; "),
  run_date = format(Sys.time(), "%Y-%m-%d %H:%M"),
  runtime_minutes_script = round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)))
readr::write_csv(prov, file.path(nc_dir, "models", "model_provenance_noncore.csv"))
readr::write_csv(prov, val("model_provenance_noncore.csv"))
sink(val("sessionInfo_67.txt")); print(utils::sessionInfo()); sink()
log67("done (%.1f min)", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
