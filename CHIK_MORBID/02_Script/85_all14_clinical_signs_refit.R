# ---------------------------------------------------------------------------
# 85_all14_clinical_signs_refit.R
#
# All-fourteen-positive clinical-sign sensitivity analysis (post hoc), step 2:
# refit the primary models (hospitalisation H2, mortality H0) WITHOUT any change
# to formula, covariates or fitting method under four scenarios:
#
#   A  primary analysis (no additional exclusion)   canonical objects, reused
#   B  exclude all-seven-positive comorbidity records   verified objects of
#      scripts 71-72, reused (model, draws seeds 7211/7212, standardisation)
#   C  exclude all-fourteen-positive clinical-sign records   refitted here
#   D  exclude records that are all-seven OR all-fourteen positive   refitted
#
# C and D are each built directly from the original primary cohorts (never
# from another scenario); an overlapping record is one row and is removed once.
#
# Estimate sets (model M standardised over the cohort of scenario T):
#   A_TA, B_TB, C_TC, D_TD   scenario estimates (own target)
#   A_TB, A_TC, A_TD         primary model on each restricted target
#                            (isolates the change of standardisation target)
#   B_TA, C_TA, D_TA         every model on the common primary target
#                            (isolates the change of fitted sample)
# For each: eight standardised risks, RR and RD vs None, age-specific risks /
# RR / RD (five manuscript age groups, support counts), six within-count
# contrasts with draw-based RD and contrast-RR intervals. 4,000 coefficient
# draws per model.
#
# Reads primary / all-seven objects read-only. Writes only to
# 03_Output/all14_clinical_signs_sensitivity/{models (git-ignored), estimates,
# validation}. Runtime ~30-40 min.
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
source("02_Script/all14_clinical_signs_functions.R")
B <- 4000
seeds <- c(C_hosp = 8521, C_death = 8522, D_hosp = 8531, D_death = 8532, kcheck = 85)
smoke <- nzchar(Sys.getenv("A14_SMOKE_TEST"))
if (smoke) { B <- 60; message("[85] SMOKE TEST: outputs not final") }
n_threads <- max(1, min(8, parallel::detectCores() - 2))
for (d in c("models", "estimates", "validation")) dir.create(file.path(a14_dir, d), recursive = TRUE, showWarnings = FALSE)
log85 <- function(...) nc_log("85", ...)
est <- function(...) file.path(a14_dir, "estimates", ...)
val <- function(...) file.path(a14_dir, "validation", ...)
mdl <- function(...) file.path(a14_dir, "models", ...)
t0 <- Sys.time()
oc <- c("hosp", "death"); pid <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
olab <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")
mtag <- c(hosp = "H2", death = "H0")
model_id <- function(s, o) switch(s, A = paste0(mtag[[o]], "_primary"), B = paste0(mtag[[o]], "_restricted_all7"),
                                  C = paste0(mtag[[o]], "_C_all14_excluded"), D = paste0(mtag[[o]], "_D_all7_or_all14_excluded"))
scen <- c("A", "B", "C", "D")

## ============================================================
## 1. Cohorts (stop unless every reconciliation check passes)
## ============================================================
prim_fit <- list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
                 death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
co <- a14_build(prim_fit)
full <- list(hosp = co$hosp, death = co$death)
co$eligible <- NULL; invisible(gc())
coh <- lapply(setNames(scen, scen), function(s) lapply(full, function(d) d[!a14_excl(d, s), ]))
scen_counts <- purrr::map_dfr(scen, function(s) purrr::map_dfr(oc, function(o) {
  d <- full[[o]]; ex <- a14_excl(d, s)
  tibble::tibble(scenario = s, scenario_label = a14_scen[[s]], outcome = o, n_original = nrow(d), events_original = sum(d$y),
                 n_removed = sum(ex), events_removed = sum(d$y[ex]), n_retained = nrow(coh[[s]][[o]]), events_retained = sum(coh[[s]][[o]]$y),
                 n_all7 = sum(d$all7_yes), n_all14 = sum(d$all14_yes), n_both = sum(d$all7_yes & d$all14_yes))
}))
readr::write_csv(scen_counts, val("scenario_cohort_counts.csv")); print(as.data.frame(scen_counts))
ck <- function(check, outcome, expected, observed) nc_chk(check, outcome, expected, observed)
scen_recon <- purrr::map_dfr(oc, function(o) {
  d <- full[[o]]; sc <- scen_counts[scen_counts$outcome == o, ]
  dplyr::bind_rows(
    ck("A: no record removed", o, nrow(d), nrow(coh$A[[o]])),
    ck("B: retained N = all-seven analysis (script 71)", o, dq_expected[[paste0(o, "_n")]], nrow(coh$B[[o]])),
    ck("B: retained events = all-seven analysis (script 71)", o, dq_expected[[paste0(o, "_events")]], sum(coh$B[[o]]$y)),
    ck("C: removed = all-fourteen-positive records", o, sum(d$all14_yes), sc$n_removed[sc$scenario == "C"]),
    ck("D: removed = all7 + all14 - both (overlap counted once)", o, sum(d$all7_yes) + sum(d$all14_yes) - sum(d$all7_yes & d$all14_yes),
       sc$n_removed[sc$scenario == "D"]),
    ck("D cohort = rows retained by both B and C, row by row", o, TRUE,
       identical(!a14_excl(d, "D"), !a14_excl(d, "B") & !a14_excl(d, "C"))),
    ck("Retained + removed = original (every scenario)", o, TRUE, all(sc$n_retained + sc$n_removed == sc$n_original) &&
         all(sc$events_retained + sc$events_removed == sc$events_original)),
    ck("Eight profiles present in every scenario cohort", o, TRUE,
       all(sapply(scen, function(s) dplyr::n_distinct(coh[[s]][[o]]$core_profile) == 8))))
})
recon <- dplyr::bind_rows(co$recon, scen_recon)
readr::write_csv(recon, val("cohort_reconciliation_85.csv"))
print(as.data.frame(recon[, c("check", "outcome", "expected", "observed", "pass")]), right = FALSE)
if (!all(recon$pass)) stop("Cohort reconstruction / reconciliation failed - models not fitted")
log85("reconciliation: %d / %d checks passed", sum(recon$pass), nrow(recon))

## ============================================================
## 2. Models: A, B reused; C, D refitted (identical formula and conventions)
## ============================================================
fits <- list(A = prim_fit,
             B = list(hosp = readRDS(file.path(dq_dir, "models", "H2_restricted_all7.rds")),
                      death = readRDS(file.path(dq_dir, "models", "H0_restricted_all7.rds"))))
for (s in c("C", "D")) {
  fits[[s]] <- list()
  for (o in oc) {
    log85("fitting %s (n = %d, events = %d)", model_id(s, o), nrow(coh[[s]][[o]]), sum(coh[[s]][[o]]$y))
    fits[[s]][[o]] <- pm_fit(primary_models[[pid[[o]]]]$formula, coh[[s]][[o]], n_threads)
    saveRDS(fits[[s]][[o]], mdl(paste0(model_id(s, o), ".rds")))
  }
}
dep <- function(f) paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = "")
sm <- function(f) vapply(f$smooth, function(s) paste(class(s)[1], s$label, s$bs.dim, sep = "|"), "")
frame_same <- function(fit, d) nrow(fit$model) == nrow(d) &&
  all(sapply(c("y", "core_profile", "age_years", "sex", "year", "uf_residence"),
             function(v) identical(as.character(fit$model[[v]]), as.character(d[[v]]))))
allowed_vars <- c("y", "core_profile", "sex", "year", "uf_residence", "age_years")
param <- purrr::map_dfr(c("B", "C", "D"), function(s) purrr::map_dfr(oc, function(o) {
  a <- prim_fit[[o]]; b <- fits[[s]][[o]]
  tibble::tibble(
    scenario = s, outcome = o, model_id = model_id(s, o),
    check = c("Model frame = scenario cohort, row by row (y, profile, age, sex, year, state)",
              "Formula identical to primary (and to primary_models definition)", "Coefficient names/order identical to primary",
              "core_profile levels identical (8, reference None)", "sex, year and state levels identical",
              "Smooth classes, labels and basis dimensions identical", "binomial-logit bam, fREML, discrete = TRUE",
              "Only primary covariates (no clinical-sign, no non-core variable)",
              if (o == "hosp") "Age-by-profile factor-smooth interaction retained (H2)" else "No age-by-profile interaction (H0)"),
    pass = c(frame_same(b, coh[[s]][[o]]),
             identical(dep(formula(b)), dep(formula(a))) && identical(dep(formula(b)), dep(primary_models[[pid[[o]]]]$formula)),
             identical(names(coef(a)), names(coef(b))),
             identical(levels(b$model$core_profile), core_profile_levels) && identical(levels(a$model$core_profile), levels(b$model$core_profile)),
             identical(levels(a$model$sex), levels(b$model$sex)) && identical(levels(a$model$year), levels(b$model$year)) &&
               identical(levels(a$model$uf_residence), levels(b$model$uf_residence)),
             identical(sm(a), sm(b)),
             inherits(b, "bam") && b$family$family == "binomial" && b$family$link == "logit" && b$method == "fREML" && isTRUE(b$call$discrete),
             setequal(all.vars(formula(b)), allowed_vars) && !any(c(noncore_vars, tolower(names(a14_signs)), names(a14_signs),
                                                                  "all14_yes", "all7_yes") %in% all.vars(formula(b))),
             if (o == "hosp") any(grepl("s\\(age_years,core_profile\\)", sm(b))) else !any(grepl("core_profile", sm(b)))))
}))
readr::write_csv(param, val("parameterisation_checks.csv")); print(as.data.frame(param[, c("scenario", "outcome", "check", "pass")]), right = FALSE)
stopifnot(all(param$pass))

## Diagnostics: C and D recomputed; A from script 62; B from script 72.
diag_new <- purrr::map_dfr(c("C", "D"), function(s) purrr::map_dfr(oc, function(o)
  dq_fit_diag(fits[[s]][[o]], model_id(s, o), primary_models[[pid[[o]]]]$formula, seeds[["kcheck"]]) |>
    dplyr::mutate(scenario = s, outcome = o, .before = 1)))
diag_a <- readr::read_csv(file.path(pm_dir, "validation", "primary_model_verification.csv"), show_col_types = FALSE)
diag_b <- readr::read_csv(file.path(dq_dir, "validation", "model_diagnostics_primary_vs_restricted.csv"), show_col_types = FALSE) |>
  dplyr::filter(grepl("^Restricted", analysis))
diag_all <- dplyr::bind_rows(
  diag_a |> dplyr::mutate(scenario = "A", outcome = ifelse(grepl("^hosp", model_id), "hosp", "death"), k_index = as.character(k_index),
                          k_check_p = as.character(k_check_p), source = "script 62 (primary)"),
  diag_b |> dplyr::mutate(scenario = "B", outcome = ifelse(grepl("^H2", model_id), "hosp", "death"), k_index = as.character(k_index),
                          k_check_p = as.character(k_check_p), source = "script 72 (all-seven analysis)"),
  diag_new |> dplyr::mutate(source = "script 85")) |>
  dplyr::mutate(scenario_label = a14_scen[scenario], .after = outcome)
readr::write_csv(diag_all, val("model_diagnostics_all_scenarios.csv"))
print(as.data.frame(diag_all[, c("scenario", "outcome", "model_id", "n", "events", "converged", "n_warnings", "total_edf",
                                 "vcov_positive_definite")]), right = FALSE)
stopifnot(all(diag_new$vcov_positive_definite), !any(diag_new$any_coef_na), all(diag_new$converged %in% TRUE))
smooth_cmp <- purrr::map_dfr(c("B", "C", "D"), function(s) purrr::map_dfr(oc, function(o) {
  sa <- summary(prim_fit[[o]])$s.table; sb <- summary(fits[[s]][[o]])$s.table
  dplyr::bind_rows(
    tibble::tibble(quantity = "EDF", term = rownames(sa), primary = sa[, "edf"], scenario_value = sb[rownames(sa), "edf"]),
    tibble::tibble(quantity = "smoothing parameter", term = names(prim_fit[[o]]$sp), primary = unname(prim_fit[[o]]$sp),
                   scenario_value = unname(fits[[s]][[o]]$sp[names(prim_fit[[o]]$sp)]))) |>
    dplyr::mutate(scenario = s, outcome = o, ratio_scenario_vs_primary = scenario_value / primary, .before = 1)
}))
coef_cmp <- purrr::map_dfr(c("B", "C", "D"), function(s) purrr::map_dfr(oc, function(o) {
  a <- prim_fit[[o]]; b <- fits[[s]][[o]]; k <- seq_len(a$nsdf)
  sea <- sqrt(diag(vcov(a, unconditional = TRUE)))[k]; seb <- sqrt(diag(vcov(b, unconditional = TRUE)))[k]
  tibble::tibble(scenario = s, outcome = o, term = names(coef(a))[k], estimate_primary = coef(a)[k], se_primary = sea,
                 estimate_scenario = coef(b)[k], se_scenario = seb, change_in_primary_se_units = (coef(b)[k] - coef(a)[k]) / sea)
}))
readr::write_csv(smooth_cmp, val("smooth_comparison_vs_primary.csv"))
readr::write_csv(coef_cmp, val("parametric_coefficients_vs_primary.csv"))

## ============================================================
## 3. Coefficient draws
## ============================================================
rd_draws <- function(path) { p <- readRDS(path); m <- p$beta_draws; colnames(m) <- p$coef_names; list(m = m, seed = p$seed) }
dr <- list(A = list(), B = list(), C = list(), D = list()); prov_d <- list()
for (o in oc) {
  a <- rd_draws(file.path(pm_dir, "estimates", paste0("coefficient_draws_", c(hosp = "hospitalisation", death = "mortality")[[o]], ".rds")))
  b <- rd_draws(file.path(dq_dir, "models", paste0("coefficient_draws_", model_id("B", o), ".rds")))
  dr$A[[o]] <- a$m[seq_len(min(B, nrow(a$m))), , drop = FALSE]; dr$B[[o]] <- b$m[seq_len(min(B, nrow(b$m))), , drop = FALSE]
  prov_d[[length(prov_d) + 1]] <- tibble::tibble(scenario = c("A", "B"), outcome = o, source = c("primary saved draws (script 62)", "all-seven saved draws (script 72)"),
                                                 n_draws = c(nrow(dr$A[[o]]), nrow(dr$B[[o]])), seed = c(a$seed, b$seed))
  for (s in c("C", "D")) {
    sdv <- seeds[[paste0(s, "_", o)]]
    dr[[s]][[o]] <- pm_draw_coefs(fits[[s]][[o]], B, sdv)
    saveRDS(list(beta_draws = dr[[s]][[o]], seed = sdv, coef_names = names(coef(fits[[s]][[o]]))),
            mdl(paste0("coefficient_draws_", model_id(s, o), ".rds")))
    prov_d[[length(prov_d) + 1]] <- tibble::tibble(scenario = s, outcome = o, source = "script 85", n_draws = B, seed = sdv)
  }
}
draw_prov <- dplyr::bind_rows(prov_d) |>
  dplyr::mutate(names_match_fit = purrr::map2_lgl(scenario, outcome, ~ identical(colnames(dr[[.x]][[.y]]), names(coef(fits[[.x]][[.y]])))))
readr::write_csv(draw_prov, val("coefficient_draw_provenance.csv")); print(as.data.frame(draw_prov))
stopifnot(all(draw_prov$names_match_fit), smoke || all(draw_prov$n_draws == 4000))

## ============================================================
## 4. Standardisation (10 estimate sets per outcome)
## ============================================================
prim_std <- readRDS(file.path(pm_dir, "estimates", "primary_standardised_risk_draws.rds"))
dq_std <- readRDS(file.path(dq_dir, "models", "standardised_risk_draws_ABC.rds"))
tgt <- function(t, o) coh[[sub("^T", "", t)]][[o]]
std <- list(hosp = list(), death = list())
for (o in oc) {
  std[[o]]$A_TA <- prim_std[[pid[[o]]]]     # canonical (checked below)
  std[[o]]$B_TB <- dq_std[[paste0(o, "_C")]] # all-seven analysis: restricted model, restricted target
  std[[o]]$A_TB <- dq_std[[paste0(o, "_B")]] # all-seven analysis: primary model, restricted target
  for (k in c("C_TC", "A_TC", "D_TD", "A_TD", "B_TA", "C_TA", "D_TA")) {
    m <- substr(k, 1, 1); t <- sub("^._", "", k)
    log85("standardising %s %s (model %s over target %s, n = %d)", o, k, model_id(m, o), t, nrow(tgt(t, o)))
    std[[o]][[k]] <- pm_standardise(fits[[m]][[o]], tgt(t, o), dr[[m]][[o]])
  }
}
saveRDS(std, mdl("standardised_risk_draws_all_sets.rds"))   # aggregate draws (kept local; regenerable)

## Reused objects correspond to the reconstructed cohorts and saved models: recompute their point estimates.
reuse_chk <- purrr::map_dfr(oc, function(o) {
  pt <- function(m, t) pm_standardise(fits[[m]][[o]], tgt(t, o), dr[[m]][[o]][1:2, , drop = FALSE])
  pB <- pt("B", "TB"); pAB <- pt("A", "TB"); pAA <- pt("A", "TA")
  tibble::tibble(outcome = o, check = c("A_TA point (canonical draws object) = recomputed from primary model and cohort",
                                        "B_TB point (all-seven object) = recomputed from all-seven model and scenario-B cohort",
                                        "A_TB point (all-seven object) = recomputed from primary model and scenario-B cohort",
                                        "B_TB and A_TB age-specific points = recomputed"),
                 max_abs_diff = c(max(abs(std[[o]]$A_TA$point - pAA$point)), max(abs(std[[o]]$B_TB$point - pB$point)),
                                  max(abs(std[[o]]$A_TB$point - pAB$point)),
                                  max(abs(c(std[[o]]$B_TB$point_age - pB$point_age, std[[o]]$A_TB$point_age - pAB$point_age)))))
}) |> dplyr::mutate(pass = max_abs_diff < 1e-10)
readr::write_csv(reuse_chk, val("reused_objects_recomputed.csv")); print(reuse_chk)
stopifnot(all(reuse_chk$pass))

## ============================================================
## 5. Estimates
## ============================================================
set_meta <- a14_sets |> dplyr::mutate(model_label = a14_scen[model], target_label = a14_target_label[target])
fit_sup <- lapply(setNames(scen, scen), function(s) lapply(coh[[s]], pm_support))
fit_asup <- lapply(setNames(scen, scen), function(s) lapply(coh[[s]], pm_age_support))
lab_cols <- function(df, o, k) {
  mt <- set_meta[set_meta$set_id == k, ]; m <- mt$model; t <- mt$target
  df |> dplyr::mutate(outcome_code = o, set_id = k, model_scenario = m, model_label = mt$model_label, model_id = model_id(m, o),
                      model_fit_n = nrow(coh[[m]][[o]]), model_fit_events = sum(coh[[m]][[o]]$y), target_population = t,
                      target_label = mt$target_label, target_n = std[[o]][[k]]$n_target, set_role = mt$role, .after = outcome)
}
grid <- tidyr::expand_grid(o = oc, k = a14_sets$set_id)
overall <- purrr::pmap_dfr(grid, function(o, k) {
  m <- substr(k, 1, 1)
  pm_overall_table(std[[o]][[k]], k, olab[[o]], fit_sup[[m]][[o]]) |> dplyr::select(-model_id) |> lab_cols(o, k) |>
    dplyr::rename(fit_n_cases = n_cases, fit_n_events = n_events, fit_n_nonevents = n_nonevents)
})
age_est <- purrr::pmap_dfr(grid, function(o, k) {
  m <- substr(k, 1, 1)
  pm_age_table(std[[o]][[k]], k, olab[[o]]) |> dplyr::select(-model_id) |>
    dplyr::left_join(fit_asup[[m]][[o]], by = c("age_group", "core_profile")) |> lab_cols(o, k) |>
    dplyr::rename(fit_n_cases = n_cases, fit_n_events = n_events, fit_n_nonevents = n_nonevents, fit_support_category = support_category)
})
contr <- purrr::pmap_dfr(grid, function(o, k) {
  m <- substr(k, 1, 1)
  nc_contrasts(std[[o]][[k]], k, olab[[o]], fit_sup[[m]][[o]]) |> dplyr::select(-model_id) |> lab_cols(o, k) |>
    dplyr::rename(fit_n_cases_a = n_cases_a, fit_n_events_a = n_events_a, fit_n_cases_b = n_cases_b, fit_n_events_b = n_events_b,
                  fit_sparse = sparse)
})
readr::write_csv(overall, est("overall_estimates_all_sets.csv"))
readr::write_csv(age_est, est("age_specific_estimates_all_sets.csv"))
readr::write_csv(contr, est("within_count_contrasts_all_sets.csv"))

## A_TA must equal the canonical primary CSVs; B_TB / A_TB must equal the all-seven estimate CSVs.
pr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
prr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
page <- readr::read_csv(file.path(pm_dir, "supplementary", "age_specific_profile_estimates.csv"), show_col_types = FALSE)
prd <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE)
dq_ov <- readr::read_csv(file.path(dq_dir, "estimates", "overall_risks_RRs_ABC.csv"), show_col_types = FALSE)
dq_ag <- readr::read_csv(file.path(dq_dir, "estimates", "age_specific_risks_RRs_ABC.csv"), show_col_types = FALSE)
dq_cn <- readr::read_csv(file.path(dq_dir, "estimates", "within_count_contrasts_ABC.csv"), show_col_types = FALSE)
jA <- overall |> dplyr::filter(set_id == "A_TA") |> dplyr::inner_join(pr, by = c("outcome", "core_profile"), suffix = c("", "_p")) |>
  dplyr::inner_join(prr, by = c("outcome", "core_profile"), suffix = c("", "_q"))
jAa <- age_est |> dplyr::filter(set_id == "A_TA") |> dplyr::inner_join(page, by = c("outcome", "age_group", "core_profile"), suffix = c("", "_p"))
jAc <- contr |> dplyr::filter(set_id == "A_TA") |> dplyr::inner_join(prd, by = c("outcome", "profile_a", "profile_b"), suffix = c("", "_p"))
cmp_dq <- function(k, dqm) {
  a <- overall |> dplyr::filter(set_id == k) |> dplyr::inner_join(dq_ov |> dplyr::filter(model_id == dqm), by = c("outcome_code", "core_profile"), suffix = c("", "_d"))
  g <- age_est |> dplyr::filter(set_id == k) |> dplyr::inner_join(dq_ag |> dplyr::filter(model_id == dqm), by = c("outcome_code", "age_group", "core_profile"), suffix = c("", "_d"))
  cc <- contr |> dplyr::filter(set_id == k) |> dplyr::inner_join(dq_cn |> dplyr::filter(model_id == dqm), by = c("outcome_code", "profile_a", "profile_b"), suffix = c("", "_d"))
  c(n = nrow(a) + nrow(g) + nrow(cc),
    d = max(abs(c(a$risk - a$risk_d, a$risk_lower - a$risk_lower_d, a$rr_upper - a$rr_upper_d, g$std_risk_pct - g$std_risk_pct_d,
                  g$rr_lower - g$rr_lower_d, cc$rd_pp - cc$rd_pp_d, cc$rr_contrast_upper - cc$rr_contrast_upper_d))))
}
cB <- cmp_dq("B_TB", "C"); cAB <- cmp_dq("A_TB", "B")
canon <- tibble::tibble(
  check = c("A_TA overall risks/CIs = primary CSV", "A_TA overall RRs/CIs = primary CSV", "A_TA age-specific risks/RRs = primary CSV",
            "A_TA within-count RD/CI = primary CSV", "A_TA support counts = primary", "B_TB = all-seven analysis C (overall, age, contrasts)",
            "A_TB = all-seven analysis B (overall, age, contrasts)"),
  n = c(nrow(jA), nrow(jA), nrow(jAa), nrow(jAc), nrow(jA), cB[["n"]], cAB[["n"]]),
  max_abs_diff = c(max(abs(c(jA$risk - jA$risk_p, jA$risk_lower - jA$risk_lower_p, jA$risk_upper - jA$risk_upper_p))),
                   max(abs(c(jA$rr - jA$rr_q, jA$rr_lower - jA$rr_lower_q, jA$rr_upper - jA$rr_upper_q))),
                   max(abs(c(jAa$std_risk_pct - jAa$std_risk_pct_p, jAa$std_risk_lower_pct - jAa$std_risk_lower_pct_p, jAa$rr_upper - jAa$rr_upper_p))),
                   max(abs(c(jAc$rd_pp - jAc$rd_pp_p, jAc$rd_lower_pp - jAc$rd_lower_pp_p, jAc$rd_upper_simult_pp - jAc$rd_upper_simult_pp_p))),
                   max(abs(jA$fit_n_events - jA$n_events)), cB[["d"]], cAB[["d"]])) |>
  dplyr::mutate(pass = max_abs_diff < 1e-10 & n == c(16, 16, 80, 12, 16, 16 + 80 + 12, 16 + 80 + 12))
readr::write_csv(canon, val("reused_estimates_equal_source.csv")); print(canon)
stopifnot(all(canon$pass))

## Standardisation identities and validity for every set (point and every draw).
id_chk <- purrr::pmap_dfr(grid, function(o, k) {
  s <- std[[o]][[k]]; wa <- s$n_age / s$n_target; t <- sub("^._", "", k)
  tibble::tibble(outcome = o, set_id = k, n_draws = nrow(s$draws), n_target = s$n_target, n_target_cohort = nrow(tgt(t, o)),
                 max_abs_point_overall_minus_weighted_age = max(abs(s$point - colSums(s$point_age * wa))),
                 max_abs_draw_overall_minus_weighted_age = max(abs(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa)))),
                 all_in_0_1 = all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1) && all(s$point > 0 & s$point < 1),
                 any_nonfinite = any(!is.finite(s$draws)) || any(!is.finite(s$draws_age)),
                 age_groups_partition_target = sum(s$n_age) == s$n_target, n_combos = s$n_combos)
})
same_t <- id_chk |> dplyr::mutate(target = sub("^._", "", set_id)) |> dplyr::group_by(outcome, target) |>
  dplyr::summarise(sets = paste(set_id, collapse = ","), identical_target = dplyr::n_distinct(n_target) == 1 & dplyr::n_distinct(n_combos) == 1,
                   .groups = "drop")
ind_pt <- purrr::map_dfr(oc, function(o) purrr::map_dfr(c("C", "D"), function(s) {
  ip <- pm_individual_point(fits[[s]][[o]], coh[[s]][[o]])
  tibble::tibble(outcome = o, set_id = paste0(s, "_T", s), max_rel_diff_weighted_vs_individual = max(abs(std[[o]][[paste0(s, "_T", s)]]$point / ip - 1)))
}))
id_chk <- dplyr::left_join(id_chk, ind_pt, by = c("outcome", "set_id"))
readr::write_csv(id_chk, val("standardisation_identities.csv")); readr::write_csv(same_t, val("shared_targets.csv"))
print(as.data.frame(id_chk), digits = 3); print(same_t)
stopifnot(all(id_chk$max_abs_point_overall_minus_weighted_age < 1e-12), all(id_chk$max_abs_draw_overall_minus_weighted_age < 1e-12),
          all(id_chk$all_in_0_1), !any(id_chk$any_nonfinite), all(id_chk$age_groups_partition_target),
          all(id_chk$n_target == id_chk$n_target_cohort), all(same_t$identical_target),
          all(ind_pt$max_rel_diff_weighted_vs_individual < 1e-8))

## ============================================================
## 6. Comparisons (descriptive; no intervals for between-model changes)
## ============================================================
own <- c(A = "A_TA", B = "B_TB", C = "C_TC", D = "D_TD")
wide_by_set <- function(df, keys, vals) df |> dplyr::select(dplyr::all_of(c(keys, "set_id", vals))) |>
  tidyr::pivot_wider(names_from = set_id, values_from = dplyr::all_of(vals), names_glue = "{.value}__{set_id}")
ov_w <- wide_by_set(overall, c("outcome_code", "outcome", "core_profile"),
                    c("fit_n_cases", "fit_n_events", "risk", "risk_lower", "risk_upper", "rr", "rr_lower", "rr_upper",
                      "rd_vs_none_pp", "rd_vs_none_lower_pp", "rd_vs_none_upper_pp"))
for (k in a14_sets$set_id) {
  ov_w[[paste0("rank_rr__", k)]] <- NA_integer_
  for (o in oc) { i <- which(ov_w$outcome_code == o & ov_w$core_profile != "None")
    ov_w[[paste0("rank_rr__", k)]][i] <- as.integer(rank(-ov_w[[paste0("rr__", k)]][i], ties.method = "min")) }
}
for (m in c("B", "C", "D")) {
  g <- function(v, k) ov_w[[paste0(v, "__", k)]]
  ov_w[[paste0("rr_pct_change_total_", m, "_vs_A")]] <- 100 * (g("rr", own[[m]]) / g("rr", "A_TA") - 1)
  ov_w[[paste0("rr_pct_change_target_only_", m)]] <- 100 * (g("rr", paste0("A_T", m)) / g("rr", "A_TA") - 1)
  ov_w[[paste0("rr_pct_change_refit_own_target_", m)]] <- 100 * (g("rr", own[[m]]) / g("rr", paste0("A_T", m)) - 1)
  ov_w[[paste0("rr_pct_change_common_target_", m, "_vs_A")]] <- 100 * (g("rr", paste0(m, "_TA")) / g("rr", "A_TA") - 1)
  ov_w[[paste0("risk_diff_pp_total_", m, "_minus_A")]] <- 100 * (g("risk", own[[m]]) - g("risk", "A_TA"))
  ov_w[[paste0("risk_diff_pp_common_target_", m, "_minus_A")]] <- 100 * (g("risk", paste0(m, "_TA")) - g("risk", "A_TA"))
  ov_w[[paste0("risk_pct_change_total_", m, "_vs_A")]] <- 100 * (g("risk", own[[m]]) / g("risk", "A_TA") - 1)
  ov_w[[paste0("rank_change_total_", m, "_vs_A")]] <- g("rank_rr", own[[m]]) - g("rank_rr", "A_TA")
}
for (m in c("C", "D")) {
  ov_w[[paste0("rr_pct_change_", m, "_vs_B")]] <- 100 * (ov_w[[paste0("rr__", own[[m]])]] / ov_w[["rr__B_TB"]] - 1)
  ov_w[[paste0("risk_diff_pp_", m, "_minus_B")]] <- 100 * (ov_w[[paste0("risk__", own[[m]])]] - ov_w[["risk__B_TB"]])
}
readr::write_csv(ov_w, est("comparison_overall.csv"))
print(as.data.frame(ov_w[, c("outcome_code", "core_profile", "rr__A_TA", "rr__B_TB", "rr__C_TC", "rr__D_TD",
                             "rr_pct_change_total_C_vs_A", "rr_pct_change_common_target_C_vs_A", "rr_pct_change_total_D_vs_A",
                             "rr_pct_change_D_vs_B")]), digits = 3)

age_w <- wide_by_set(age_est, c("outcome_code", "outcome", "age_group", "core_profile"),
                     c("fit_n_cases", "fit_n_events", "fit_n_nonevents", "fit_support_category", "std_risk_pct", "std_risk_lower_pct",
                       "std_risk_upper_pct", "rr", "rr_lower", "rr_upper", "rd_pp", "rd_lower_pp", "rd_upper_pp"))
for (m in c("B", "C", "D")) {
  g <- function(v, k) age_w[[paste0(v, "__", k)]]
  age_w[[paste0("risk_diff_pp_total_", m, "_minus_A")]] <- g("std_risk_pct", own[[m]]) - g("std_risk_pct", "A_TA")
  age_w[[paste0("risk_pct_change_total_", m, "_vs_A")]] <- 100 * (g("std_risk_pct", own[[m]]) / g("std_risk_pct", "A_TA") - 1)
  age_w[[paste0("risk_diff_pp_common_target_", m, "_minus_A")]] <- g("std_risk_pct", paste0(m, "_TA")) - g("std_risk_pct", "A_TA")
  age_w[[paste0("rr_pct_change_total_", m, "_vs_A")]] <- 100 * (g("rr", own[[m]]) / g("rr", "A_TA") - 1)
  age_w[[paste0("support_changed_", m, "_vs_A")]] <- g("fit_support_category", own[[m]]) != g("fit_support_category", "A_TA")
}
readr::write_csv(age_w, est("comparison_age_specific.csv"))

con_w <- wide_by_set(contr, c("outcome_code", "outcome", "group", "profile_a", "profile_b", "contrast"),
                     c("fit_n_events_a", "fit_n_events_b", "fit_sparse", "risk_a_pct", "risk_b_pct", "rd_pp", "rd_lower_pp", "rd_upper_pp",
                       "rd_lower_simult_pp", "rd_upper_simult_pp", "rr_contrast", "rr_contrast_lower", "rr_contrast_upper", "prop_draws_rd_gt0"))
for (m in c("B", "C", "D")) {
  g <- function(v, k) con_w[[paste0(v, "__", k)]]
  con_w[[paste0("rd_change_pp_total_", m, "_minus_A")]] <- g("rd_pp", own[[m]]) - g("rd_pp", "A_TA")
  con_w[[paste0("rd_change_pp_common_target_", m, "_minus_A")]] <- g("rd_pp", paste0(m, "_TA")) - g("rd_pp", "A_TA")
  con_w[[paste0("same_sign_", m, "_vs_A")]] <- sign(g("rd_pp", own[[m]])) == sign(g("rd_pp", "A_TA"))
  con_w[[paste0("ci_excludes_0__", own[[m]])]] <- g("rd_lower_pp", own[[m]]) > 0 | g("rd_upper_pp", own[[m]]) < 0
}
con_w[["ci_excludes_0__A_TA"]] <- con_w[["rd_lower_pp__A_TA"]] > 0 | con_w[["rd_upper_pp__A_TA"]] < 0
readr::write_csv(con_w, est("comparison_within_count.csv"))

metrics <- purrr::pmap_dfr(grid, function(o, k) {
  mt <- dq_find_metrics(std[[o]][[k]]); tibble::tibble(outcome_code = o, metric = names(mt), set_id = k, value = unname(mt))
}) |> tidyr::pivot_wider(names_from = set_id, values_from = value)
readr::write_csv(metrics, est("robustness_metrics_all_sets.csv")); print(as.data.frame(metrics[, c("outcome_code", "metric", own)]))

## Monte Carlo error of the new 4,000-draw interval limits: order-statistic (binomial) method. The
## approximate 95% range of the order statistic estimating the p-quantile is x[(np -/+ 1.96 sqrt(np(1-p)))];
## MCSE = half that range / 1.96. Reported relative to the 95% interval width.
os_mcse <- function(x, p) {
  n <- length(x); xs <- sort(x); h <- 1.959964 * sqrt(n * p * (1 - p))
  (xs[min(n, ceiling(n * p + h))] - xs[max(1, floor(n * p - h))]) / (2 * 1.959964)
}
mcse <- purrr::map_dfr(oc, function(o) purrr::map_dfr(c("C_TC", "D_TD"), function(k) {
  s <- std[[o]][[k]]; rr_d <- s$draws / s$draws[, "None"]
  one <- function(x, quantity, item) { w <- diff(stats::quantile(x, c(0.025, 0.975), names = FALSE))
    tibble::tibble(quantity = quantity, item = item, mcse_lower_rel_width = os_mcse(x, 0.025) / w, mcse_upper_rel_width = os_mcse(x, 0.975) / w) }
  dplyr::bind_rows(purrr::map_dfr(core_profile_levels, function(p) one(s$draws[, p], "risk", p)),
                   purrr::map_dfr(setdiff(core_profile_levels, "None"), function(p) one(rr_d[, p], "RR", p))) |>
    dplyr::mutate(outcome = o, set_id = k, n_draws = nrow(s$draws), .before = 1)
}))
readr::write_csv(mcse, val("monte_carlo_error_C_D_order_statistic.csv"))
if (file.exists(val("monte_carlo_error_C_D_batch_means.csv"))) file.remove(val("monte_carlo_error_C_D_batch_means.csv"))   # superseded (own output)

## Key to the estimate-set suffixes used in the wide comparison, robustness and table CSVs (e.g. rr__C_TC).
readr::write_csv(set_meta |> dplyr::mutate(column_suffix = paste0("__", set_id), model_cohort = a14_scen[model],
                                           fitted_n_hosp = sapply(model, function(m) nrow(coh[[m]]$hosp)),
                                           fitted_n_death = sapply(model, function(m) nrow(coh[[m]]$death)),
                                           target_n_hosp = sapply(target, function(t) nrow(tgt(t, "hosp"))),
                                           target_n_death = sapply(target, function(t) nrow(tgt(t, "death")))),
                 est("estimate_set_key.csv"))

## Provenance.
git_rev <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA_character_)
pk <- c("mgcv", "MASS", "dplyr", "tidyr", "purrr", "readr")
prov <- purrr::map_dfr(c("C", "D"), function(s) purrr::map_dfr(oc, function(o) tibble::tibble(
  model_id = model_id(s, o), scenario = s, scenario_label = a14_scen[[s]], outcome = olab[[o]], formula = primary_models[[pid[[o]]]]$formula,
  n = nrow(fits[[s]][[o]]$model), events = sum(fits[[s]][[o]]$y), coefficient_draws = B, draw_seed = seeds[[paste0(s, "_", o)]],
  dataset_md5 = unname(tools::md5sum(nc_data_path)), flags_md5 = unname(tools::md5sum(a14_flags_path)),
  code_version = paste0("git ", git_rev, " + uncommitted scripts 84-87"), r_version = R.version.string,
  package_versions = paste(sprintf("%s %s", pk, sapply(pk, function(p) as.character(utils::packageVersion(p)))), collapse = "; "),
  run_date = format(Sys.time(), "%Y-%m-%d %H:%M"), runtime_minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))))
readr::write_csv(prov, val("model_provenance_C_D.csv"))
sink(val("sessionInfo_85.txt")); print(utils::sessionInfo()); sink()
log85("done (%.1f min)", as.numeric(difftime(Sys.time(), t0, units = "mins")))
