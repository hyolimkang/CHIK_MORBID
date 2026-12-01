# ---------------------------------------------------------------------------
# 95_v3_sensitivity_population_models.R
#
# v3 Phase 4.1 and 4.4.
# 4.1 2 x 2 population / exclusion comparison, same endpoint and model
#     specification per outcome (H2 on age; H0 on log(1 + age), 84-day):
#       A all ages, all-seven retained   = v2 primary (models and draws reused
#                                          after verifying cohort, formula and
#                                          endpoint)
#       B all ages, all-seven excluded   = refitted
#       C >= 1 year, all-seven retained  = v2 infant-exclusion models reused
#                                          after the same verification; draws
#                                          1-1,000 regenerated from the v2
#                                          seed, 1,001-4,000 new
#       D >= 1 year, all-seven excluded  = v3 primary (script 93)
#     Estimate sets: each model on its own cohort (A_TA, B_TB, C_TC, D_TD) and
#     on the common Scenario D target (A_TD, B_TD, C_TD). The change A_TA ->
#     D_TD is split into target change (A_TA -> A_TD), refit without infants
#     (A_TD -> C_TD) and refit without all-seven records (C_TD -> D_TD).
#     DM+HTN+CKD: which age strata drive the change (support in each).
# 4.4 Endpoint and specification sensitivities within the v3 population:
#     mortality unrestricted endpoint; identical-cohort endpoint comparison;
#     age (years) vs log(1 + age); log-age k = 20; two age x profile
#     interaction models; hospitalisation H2 on log(1 + age); script-63
#     hospitalisation specifications (H0, k = 5 / 15, profile-deviation
#     smoothing x 1/4 and x 4, >= 15 years, state-years with >= 70%
#     hospitalisation recording). Not repeated: exactly-1-day-code exclusion
#     (no infants remain); 168-day endpoint (not performed).
# Writes: sensitivity/ (models/ git-ignored; *_draws.rds git-ignored), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(MASS); library(mgcv); library(dplyr); library(tidyr); library(purrr) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
mod_dir <- file.path(pm3_dir, "models"); est_dir <- file.path(pm3_dir, "estimates")
sen_dir <- file.path(pm3_dir, "sensitivity"); smod_dir <- file.path(sen_dir, "models")
for (d in c(sen_dir, smod_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log95 <- function(...) v3_log("95", ...)
ck <- v3_checker("95")
t0 <- Sys.time()
B_sens <- 1000
lab <- c(hosp = "Hospitalisation", death84 = "Death within 84 days", death = "Death, unrestricted")

co <- v3_cohorts()
coh <- function(o, s) co[[o]][v3_keep(co[[o]], s), ]
C <- list()
for (o in c("hosp", "death84")) for (s in c("A", "B", "C", "D")) C[[paste0(o, "_", s)]] <- coh(o, s)
C$death_D <- coh("death", "D")
C$death_D_identical <- C$death_D[C$death_D$cleaned_row %in% C$death84_D$cleaned_row, ]
eligD <- coh("eligible", "D")
rm(co); invisible(gc())
ck$add("0 cohorts", "Scenario cohorts (hosp A-D N)", "776072 775451 769720 769108",
       paste(nrow(C$hosp_A), nrow(C$hosp_B), nrow(C$hosp_C), nrow(C$hosp_D)))
ck$add("0 cohorts", "Scenario cohorts (84-day mortality A-D N)", "983946 983150 976225 975439",
       paste(nrow(C$death84_A), nrow(C$death84_B), nrow(C$death84_C), nrow(C$death84_D)))
ck$add("0 cohorts", "Identical cohort: unrestricted endpoint on the v3 84-day rows (N, deaths = 992 + 16)", "975439 1008",
       paste(nrow(C$death_D_identical), sum(C$death_D_identical$y)))
ck$add("0 cohorts", "Identical cohort rows in the same order as the 84-day cohort", TRUE,
       identical(C$death_D_identical$cleaned_row, C$death84_D$cleaned_row))

## ============================================================
## Models and draws for the 2 x 2
## ============================================================
f_h <- v3_formulas$hosp_H2; f_d <- v3_formulas$death_H0_log
verify <- function(fit, d, f, id) {
  age_ok <- if ("age_years" %in% names(fit$model)) isTRUE(all.equal(as.numeric(fit$model$age_years), d$age_years, tolerance = 0)) else
    isTRUE(all.equal(as.numeric(fit$model$log_age), log1p(d$age_years), tolerance = 0))
  ok <- nrow(fit$model) == nrow(d) && identical(as.integer(fit$y), d$y) && age_ok &&
    identical(as.character(fit$model$core_profile), as.character(d$core_profile)) && v3_same_formula(fit, f)
  ck$add("1 reuse", paste(id, ": reused model matches the scenario cohort row by row (N, outcome, age, profile) and the formula"), TRUE, ok)
  if (!ok) stop("Reused model ", id, " is not compatible with its scenario cohort")
}
prov <- readr::read_csv(file.path(pm2_dir, "MODEL_PROVENANCE.csv"), show_col_types = FALSE)
seed_of <- function(id) prov$draw_seed[prov$model_id == id]
M <- list()
## A: v2 primary models and draws.
h2A <- readRDS("03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds")
verify(h2A, C$hosp_A, f_h, "hosp_A (v2 H2, reconstructed)")
dA_h <- sweep(readRDS(file.path(pm_dir, "estimates", "coefficient_draws_hospitalisation.rds"))$beta_draws, 2, h2A$basis_sign_alignment, `*`)
M$hosp_A <- list(fit = h2A, draws = dA_h, source = "v2 primary H2 (reconstructed) with original 4,000 draws (seed 6201, basis-sign aligned)")
mA <- readRDS(file.path(pm2_dir, "models", "mortality_H0_84d_primary.rds"))
verify(mA, C$death84_A, f_d, "death84_A (v2 mortality_H0_84d)")
M$death84_A <- list(fit = mA, draws = readRDS(file.path(pm2_dir, "estimates", "coefficient_draws_mortality_84d.rds"))$beta_draws,
                    source = "v2 primary mortality_H0_84d with its 4,000 draws (seed 7202)")
ck$add("1 reuse", "A draws: 4,000 each, column count = coefficients", TRUE,
       nrow(M$hosp_A$draws) == 4000 && ncol(M$hosp_A$draws) == length(coef(h2A)) && nrow(M$death84_A$draws) == 4000 &&
         ncol(M$death84_A$draws) == length(coef(mA)))
## A reproduces the v2 published estimates exactly.
v2std <- readRDS(file.path(pm2_dir, "estimates", "primary_v2_standardised_risk_draws.rds"))
## C: v2 infant-exclusion models.
v2sens <- readRDS(file.path(pm2_dir, "sensitivity", "sensitivity_standardised_risk_draws.rds"))
for (x in list(list(o = "hosp", id = "H_H2_age1plus", f = f_h, new_seed = 9513), list(o = "death84", id = "M_84d_log_age1plus", f = f_d, new_seed = 9514))) {
  fit <- readRDS(file.path(pm2_dir, "sensitivity", "models", paste0(x$id, ".rds")))
  verify(fit, C[[paste0(x$o, "_C")]], x$f, paste0(x$o, "_C (v2 ", x$id, ")"))
  d1 <- pm_draw_coefs(fit, B_sens, seed_of(x$id)); d2 <- pm_draw_coefs(fit, 3000, x$new_seed)
  s1 <- v3_std(fit, C[[paste0(x$o, "_C")]], d1)
  ck$add("1 reuse", paste(x$id, ": first 1,000 draws (v2 seed", seed_of(x$id), ") reproduce the v2 standardised draws (max abs < 1e-10)"), TRUE,
         max(abs(s1$draws - v2sens[[x$id]]$draws)) < 1e-10 && max(abs(s1$point - v2sens[[x$id]]$point)) < 1e-12)
  M[[paste0(x$o, "_C")]] <- list(fit = fit, draws = rbind(d1, d2),
                                  source = sprintf("v2 %s (reused); draws 1-1,000 seed %d (v2), 1,001-4,000 seed %d", x$id, seed_of(x$id), x$new_seed))
}
## B: refits.
for (x in list(list(o = "hosp", f = f_h, seed = 9501), list(o = "death84", f = f_d, seed = 9502))) {
  log95("fitting %s_B", x$o)
  fit <- pm_fit(x$f, C[[paste0(x$o, "_B")]], v3_n_threads)
  saveRDS(fit, file.path(smod_dir, paste0(x$o, "_B.rds")))
  M[[paste0(x$o, "_B")]] <- list(fit = fit, draws = pm_draw_coefs(fit, v3_B, x$seed), source = sprintf("refitted (v3); 4,000 draws seed %d", x$seed))
}
## D: v3 primary.
M$hosp_D <- list(fit = readRDS(file.path(mod_dir, "hospitalisation_H2_v3.rds")),
                 draws = readRDS(file.path(est_dir, "coefficient_draws_hospitalisation_v3.rds"))$beta_draws, source = "v3 primary (script 93), seed 9301")
M$death84_D <- list(fit = readRDS(file.path(mod_dir, "mortality_H0_84d_v3.rds")),
                    draws = readRDS(file.path(est_dir, "coefficient_draws_mortality_84d_v3.rds"))$beta_draws, source = "v3 primary (script 93), seed 9302")
for (o in c("hosp", "death84")) verify(M[[paste0(o, "_D")]]$fit, C[[paste0(o, "_D")]], if (o == "hosp") f_h else f_d, paste0(o, "_D (v3 primary)"))

## ============================================================
## Standardisation: own targets and the common Scenario D target
## ============================================================
S <- list()
for (o in c("hosp", "death84")) for (m in c("A", "B", "C", "D")) for (t in unique(c(m, "D"))) {
  id <- paste0(o, "_", m, "_T", t)
  log95("standardising %s", id)
  S[[id]] <- v3_std(M[[paste0(o, "_", m)]]$fit, C[[paste0(o, "_", t)]], M[[paste0(o, "_", m)]]$draws)
}
saveRDS(S, file.path(sen_dir, "scenario_2x2_standardised_risk_draws.rds"))   # git-ignored
for (o in c("hosp", "death84")) {
  v2m <- if (o == "hosp") "hospitalisation_H2" else "mortality_H0_84d"
  ck$add("2 2x2", paste(o, ": A_TA reproduces the v2 published overall estimates and draws exactly"), TRUE,
         max(abs(S[[paste0(o, "_A_TA")]]$point - v2std[[v2m]]$point)) < 1e-12 && max(abs(S[[paste0(o, "_A_TA")]]$draws - v2std[[v2m]]$draws)) < 1e-12)
  v3s <- readRDS(file.path(est_dir, "primary_v3_standardised_risk_draws.rds"))[[if (o == "hosp") "hospitalisation_H2_v3" else "mortality_H0_84d_v3"]]
  ck$add("2 2x2", paste(o, ": D_TD reproduces the v3 primary estimates exactly"), TRUE, max(abs(S[[paste0(o, "_D_TD")]]$draws - v3s$draws)) < 1e-12)
}
idc <- purrr::imap_dfr(S, function(s, id) { x <- v3_identity(s); tibble::tibble(set = id, max_point = x[["max_point"]], max_draw = x[["max_draw"]], probs_ok = x[["probs_ok"]]) })
ck$add("2 2x2", "All 2x2 sets: overall = weighted age-specific (point and draw < 1e-12); probabilities valid", TRUE,
       max(c(idc$max_point, idc$max_draw)) < 1e-12 && all(idc$probs_ok == 1))

set_meta <- function(id) { p <- strsplit(id, "_")[[1]]; list(outcome = p[1], model = p[2], target = sub("^T", "", p[3])) }
ov2 <- purrr::imap_dfr(S, function(s, id) {
  m <- set_meta(id)
  pm_overall_table(s, id, lab[[m$outcome]], pm_support(C[[paste0(m$outcome, "_", m$target)]])) |>
    dplyr::mutate(outcome_id = m$outcome, model = m$model, target = m$target, .before = 1)
})
readr::write_csv(ov2, file.path(sen_dir, "scenario_2x2_overall.csv"))
## Decomposition of the change in RR, A_TA -> D_TD.
dec <- ov2 |> dplyr::filter(core_profile != "None") |> dplyr::select(outcome_id, core_profile, model, target, rr) |>
  dplyr::mutate(set = paste0(model, "_T", target)) |> dplyr::select(-model, -target) |>
  tidyr::pivot_wider(names_from = set, values_from = rr) |>
  dplyr::mutate(total_change_pct = 100 * (D_TD / A_TA - 1), target_change_pct = 100 * (A_TD / A_TA - 1),
                refit_without_infants_pct = 100 * (C_TD / A_TD - 1), refit_without_all7_given_age1_pct = 100 * (D_TD / C_TD - 1),
                refit_without_all7_all_ages_pct = 100 * (B_TD / A_TD - 1), refit_without_infants_given_no_all7_pct = 100 * (D_TD / B_TD - 1))
readr::write_csv(dec, file.path(sen_dir, "scenario_2x2_RR_decomposition.csv"))
ck$add("2 2x2", "Decomposition multiplies out: target x infant refit x all-seven refit = total (all profiles)", TRUE,
       max(abs((1 + dec$target_change_pct / 100) * (1 + dec$refit_without_infants_pct / 100) * (1 + dec$refit_without_all7_given_age1_pct / 100) -
                 (1 + dec$total_change_pct / 100))) < 1e-12)
## Age-specific estimates on the common target (six groups), with D and C support.
supD <- lapply(c(hosp = "hosp", death84 = "death84"), function(o) pm_age_support(dplyr::mutate(C[[paste0(o, "_D")]], age_group = age_group_v3)))
supC <- lapply(c(hosp = "hosp", death84 = "death84"), function(o) pm_age_support(dplyr::mutate(C[[paste0(o, "_C")]], age_group = age_group_v3)))
age2 <- purrr::imap_dfr(S[grepl("_TD$", names(S))], function(s, id) {
  m <- set_meta(id)
  pm_age_table(s, id, lab[[m$outcome]]) |> dplyr::mutate(outcome_id = m$outcome, model = m$model, .before = 1) |>
    dplyr::left_join(supD[[m$outcome]] |> dplyr::select(age_group, core_profile, n_cases_D = n_cases, n_events_D = n_events, n_nonevents_D = n_nonevents),
                     by = c("age_group", "core_profile")) |>
    dplyr::left_join(supC[[m$outcome]] |> dplyr::select(age_group, core_profile, n_cases_C = n_cases, n_events_C = n_events),
                     by = c("age_group", "core_profile")) |>
    dplyr::mutate(support_D = v3_support_class(n_events_D, n_nonevents_D))
})
readr::write_csv(age2, file.path(sen_dir, "scenario_2x2_age_specific_common_target.csv"))
## DM+HTN+CKD: which age strata drive C_TD -> D_TD (contribution to the change in overall risk).
w_D <- lapply(c(hosp = "hosp", death84 = "death84"), function(o) S[[paste0(o, "_D_TD")]]$n_age / S[[paste0(o, "_D_TD")]]$n_target)
drv <- age2 |> dplyr::filter(core_profile == "DM+HTN+CKD", model %in% c("C", "D")) |>
  dplyr::select(outcome_id, model, age_group, std_risk_pct, std_risk_lower_pct, std_risk_upper_pct, n_cases_D, n_events_D, n_cases_C, n_events_C, support_D) |>
  tidyr::pivot_wider(names_from = model, values_from = c(std_risk_pct, std_risk_lower_pct, std_risk_upper_pct)) |>
  dplyr::mutate(target_weight = purrr::map2_dbl(outcome_id, age_group, function(o, g) w_D[[o]][[g]]),
                change_pp = std_risk_pct_D - std_risk_pct_C, contribution_pp = target_weight * change_pp) |>
  dplyr::group_by(outcome_id) |> dplyr::mutate(share_of_overall_change = contribution_pp / sum(contribution_pp)) |> dplyr::ungroup()
readr::write_csv(drv, file.path(sen_dir, "triple_profile_change_by_age_C_vs_D.csv"))
drv_sum <- drv |> dplyr::group_by(outcome_id) |>
  dplyr::summarise(overall_change_pp = sum(contribution_pp),
                   share_from_adequate_strata = sum(share_of_overall_change[support_D == "adequate"]),
                   share_from_sparse_or_empty_strata = sum(share_of_overall_change[support_D != "adequate"]),
                   share_from_ages_under_40 = sum(share_of_overall_change[age_group %in% c("1-4", "5-14", "15-39")])) |> dplyr::ungroup()
readr::write_csv(drv_sum, file.path(sen_dir, "triple_profile_change_by_age_summary.csv"))
## Rankings and within-count contrasts per set.
rk2 <- purrr::imap_dfr(S, function(s, id) v3_rank_metrics(s) |> dplyr::mutate(set = id, .before = 1))
readr::write_csv(rk2, file.path(sen_dir, "scenario_2x2_rankings.csv"))
cn2 <- purrr::imap_dfr(S, function(s, id) { m <- set_meta(id); pm_contrasts(s, id, lab[[m$outcome]], pm_support(C[[paste0(m$outcome, "_", m$target)]])) })
readr::write_csv(cn2, file.path(sen_dir, "scenario_2x2_within_count.csv"))
reg2 <- tibble::tibble(model = names(M), source = vapply(M, `[[`, character(1), "source"),
                       fit_n = vapply(M, function(x) nrow(x$fit$model), numeric(1)), fit_events = vapply(M, function(x) sum(x$fit$y), numeric(1)),
                       aic = vapply(M, function(x) stats::AIC(x$fit), numeric(1)), draws = vapply(M, function(x) nrow(x$draws), numeric(1)))
readr::write_csv(reg2, file.path(sen_dir, "scenario_2x2_model_registry.csv"))
rm(S); invisible(gc())

## ============================================================
## 4.4 Endpoint and specification sensitivities (v3 population)
## ============================================================
base <- v3_base_f
h2_terms <- function(k) sprintf("+ s(age_years, k = 10, bs = 'ts') + s(age_years, core_profile, bs = 'fs', k = %d, m = 1)", k)
prim_h <- M$hosp_D; prim_d <- M$death84_D
sp_fixed <- function(mult) { sp <- prim_h$fit$sp; i <- grepl("core_profile", names(sp), fixed = TRUE); sp[i] <- sp[i] * mult; sp }
## Restricted hospitalisation targets.
hosp15 <- dplyr::filter(C$hosp_D, age_years >= 15)
compl <- eligD |> dplyr::group_by(uf_residence, year) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_known = sum(hospitalised %in% c("no", "yes"))) |> dplyr::ungroup() |>
  dplyr::filter(n_eligible >= 100, n_known / n_eligible >= 0.70)
hosp_c1 <- C$hosp_D |> dplyr::semi_join(compl, by = c("uf_residence", "year"))
T4 <- list(hosp_D = C$hosp_D, hosp_15 = hosp15, hosp_c1 = hosp_c1, death84_D = C$death84_D, death_D = C$death_D,
           death_D_identical = C$death_D_identical)
g15 <- c("15-39", "40-59", "60-74", "75+"); cut15 <- function(a) cut(a, c(15, 40, 60, 75, 101), labels = g15, right = FALSE, include.lowest = TRUE)
std_t <- function(fit, t, draws) if (t == "hosp_15") v3_std_vars(fit, T4[[t]], draws, groups = g15, cut_fun = cut15) else v3_std(fit, T4[[t]], draws)
runs <- list(
  list(id = "M_unr_log", o = "death", t = "death_D", f = f_d, B = v3_B, seed = 9521, label = "Unrestricted chikungunya death (log(1 + age))"),
  list(id = "M_unr_log_identical", o = "death", t = "death_D_identical", f = f_d, B = v3_B, seed = 9522,
       label = "Unrestricted endpoint on the 84-day cohort records (identical cohort)"),
  list(id = "M_84d_age", o = "death84", t = "death84_D", f = v3_formulas$death_H0_age, B = v3_B, seed = 9523,
       fit_file = file.path(mod_dir, "mortality_H0_84d_age_v3.rds"), label = "84-day, s(age, k = 10) (original age scale)"),
  list(id = "M_84d_log_k20", o = "death84", t = "death84_D", f = paste(base, "+ s(log_age, k = 20, bs = 'ts')"), B = B_sens, seed = 9524,
       label = "84-day, s(log(1 + age), k = 20)"),
  list(id = "M_84d_log_fs_global", o = "death84", t = "death84_D", B = B_sens, seed = 9525,
       f = paste(base, "+ s(log_age, k = 10, bs = 'ts') + s(log_age, core_profile, bs = 'fs', k = 10, m = 1)"),
       label = "84-day, common log-age smooth + profile-specific deviations (interaction)"),
  list(id = "M_84d_log_fs_original", o = "death84", t = "death84_D", B = B_sens, seed = 9526,
       f = paste(base, "+ s(log_age, core_profile, bs = 'fs', k = 10)"), label = "84-day, profile-specific log-age smooths (interaction)"),
  list(id = "H_H2_log", o = "hosp", t = "hosp_D", f = v3_formulas$hosp_H2_log, B = v3_B, seed = 9531,
       fit_file = file.path(mod_dir, "hospitalisation_H2_log_v3.rds"), label = "H2 on log(1 + age)"),
  list(id = "H_H0", o = "hosp", t = "hosp_D", f = paste(base, "+ s(age_years, k = 10, bs = 'ts')"), B = B_sens, seed = 9532,
       label = "H0: no profile-specific age deviations"),
  list(id = "H_H2_k5", o = "hosp", t = "hosp_D", f = paste(base, h2_terms(5)), B = B_sens, seed = 9533, label = "H2, profile deviations k = 5"),
  list(id = "H_H2_k15", o = "hosp", t = "hosp_D", f = paste(base, "+ s(age_years, k = 15, bs = 'ts') + s(age_years, core_profile, bs = 'fs', k = 15, m = 1)"),
       B = B_sens, seed = 9534, label = "H2, k = 15"),
  list(id = "H_H2_sp_x0.25", o = "hosp", t = "hosp_D", f = f_h, B = B_sens, seed = 9535, sp = sp_fixed(0.25),
       label = "H2, profile-deviation smoothing x 1/4 (less smooth)"),
  list(id = "H_H2_sp_x4", o = "hosp", t = "hosp_D", f = f_h, B = B_sens, seed = 9536, sp = sp_fixed(4), label = "H2, profile-deviation smoothing x 4"),
  list(id = "H_H2_age15plus", o = "hosp", t = "hosp_15", f = f_h, B = B_sens, seed = 9537, label = "H2 refitted on ages >= 15"),
  list(id = "H_H2_C1", o = "hosp", t = "hosp_c1", f = f_h, B = B_sens, seed = 9538,
       label = "H2 refitted in state-years with >= 70% hospitalisation recording"))
res <- list(); reg <- list()
for (r in runs) {
  d <- T4[[r$t]]
  if (!is.null(r$fit_file)) { fit <- readRDS(r$fit_file); verify(fit, d, r$f, r$id) } else {
    log95("fitting %s (n = %d)", r$id, nrow(d))
    fit <- pm_fit(r$f, d, v3_n_threads, sp = r$sp)
    saveRDS(fit, file.path(smod_dir, paste0(r$id, ".rds")))
  }
  bd <- pm_draw_coefs(fit, r$B, r$seed)
  log95("standardising %s (B = %d)", r$id, r$B)
  s <- std_t(fit, r$t, bd)
  comparator <- if (r$t %in% c("hosp_D", "death84_D", "death_D", "death_D_identical")) (if (r$o == "hosp") "PRIMARY_hosp" else "PRIMARY_death84") else paste0("PRIMARY_on_", r$t)
  res[[r$id]] <- list(s = s, t = r$t, o = r$o, comparator = comparator, label = r$label)
  dg <- v3_fit_diag(fit, r$id)
  reg[[r$id]] <- tibble::tibble(model_id = r$id, label = r$label, outcome = r$o, target = r$t, formula = r$f, fit_n = nrow(fit$model),
                                fit_events = sum(fit$y), target_n = s$n_target, aic = stats::AIC(fit), total_edf = sum(fit$edf),
                                converged = isTRUE(fit$converged), draws = r$B, draw_seed = r$seed, sp_fixed = !is.null(r$sp),
                                k_check_p = dg$k_check_p, comparator = comparator)
  rm(fit, bd, s); invisible(gc())
}
res$PRIMARY_hosp <- list(s = readRDS(file.path(est_dir, "primary_v3_standardised_risk_draws.rds"))$hospitalisation_H2_v3, t = "hosp_D", o = "hosp",
                         comparator = NA, label = "v3 primary H2")
res$PRIMARY_death84 <- list(s = readRDS(file.path(est_dir, "primary_v3_standardised_risk_draws.rds"))$mortality_H0_84d_v3, t = "death84_D",
                            o = "death84", comparator = NA, label = "v3 primary H0 log(1 + age)")
for (t in c("hosp_15", "hosp_c1")) res[[paste0("PRIMARY_on_", t)]] <- list(s = std_t(prim_h$fit, t, prim_h$draws[seq_len(B_sens), ]), t = t, o = "hosp",
                                                                           comparator = NA, label = paste("v3 primary H2 on target", t))
saveRDS(lapply(res, `[[`, "s"), file.path(sen_dir, "sensitivity_standardised_risk_draws.rds"))   # git-ignored
reg <- dplyr::bind_rows(reg)
readr::write_csv(reg, file.path(sen_dir, "sensitivity_model_registry.csv"))
idc4 <- purrr::imap_dfr(res, function(x, id) { v <- v3_identity(x$s); tibble::tibble(model_id = id, max_point = v[["max_point"]], max_draw = v[["max_draw"]],
                                                                                    probs_ok = v[["probs_ok"]], target_ok = x$s$n_target == nrow(T4[[x$t]])) })
ck$add("4.4 sensitivity", "All sensitivity sets: identities < 1e-12, probabilities valid, target complete", TRUE,
       max(c(idc4$max_point, idc4$max_draw)) < 1e-12 && all(idc4$probs_ok == 1) && all(idc4$target_ok))
ck$add("4.4 sensitivity", "All sensitivity fits converged", TRUE, all(reg$converged))
ov4 <- purrr::imap_dfr(res, function(x, id) pm_overall_table(x$s, id, lab[[x$o]], pm_support(T4[[x$t]])) |>
                         dplyr::mutate(target = x$t, label = x$label, comparator = x$comparator))
ref <- dplyr::select(ov4, comparator = model_id, core_profile, ref_risk = risk, ref_rr = rr, ref_rd = rd_vs_none_pp)
ov4 <- ov4 |> dplyr::left_join(ref, by = c("comparator", "core_profile")) |>
  dplyr::mutate(rr_ratio_vs_comparator = rr / ref_rr, risk_ratio_vs_comparator = risk / ref_risk, rd_diff_vs_comparator_pp = rd_vs_none_pp - ref_rd,
                rr_excludes_1 = rr_lower > 1 | rr_upper < 1)
readr::write_csv(ov4, file.path(sen_dir, "sensitivity_overall_estimates.csv"))
age4 <- purrr::imap_dfr(res, function(x, id) pm_age_table(x$s, id, lab[[x$o]]) |> dplyr::mutate(target = x$t, comparator = x$comparator))
ref_a <- dplyr::select(age4, comparator = model_id, age_group, core_profile, ref_risk_pct = std_risk_pct, ref_rr = rr)
age4 <- age4 |> dplyr::left_join(ref_a, by = c("comparator", "age_group", "core_profile")) |>
  dplyr::mutate(risk_ratio_vs_comparator = std_risk_pct / ref_risk_pct, rr_ratio_vs_comparator = rr / ref_rr)
readr::write_csv(age4, file.path(sen_dir, "sensitivity_age_specific_estimates.csv"))
cn4 <- purrr::imap_dfr(res, function(x, id) pm_contrasts(x$s, id, lab[[x$o]], pm_support(T4[[x$t]])) |> dplyr::mutate(target = x$t))
readr::write_csv(cn4, file.path(sen_dir, "sensitivity_within_count_contrasts.csv"))
rk4 <- purrr::imap_dfr(res, function(x, id) v3_rank_metrics(x$s) |> dplyr::mutate(model_id = id, .before = 1))
readr::write_csv(rk4, file.path(sen_dir, "sensitivity_rankings.csv"))
summ <- ov4 |> dplyr::filter(!is.na(comparator), core_profile != "None") |> dplyr::group_by(model_id, label, target, comparator) |>
  dplyr::summarise(max_abs_rr_change_pct = 100 * max(abs(rr_ratio_vs_comparator - 1)),
                   profile_max_rr_change = core_profile[which.max(abs(rr_ratio_vs_comparator - 1))],
                   max_abs_rr_change_pct_excl_sparse = 100 * max(abs(rr_ratio_vs_comparator[n_events >= 10] - 1)),
                   dm_htn_ckd_rr = rr[core_profile == "DM+HTN+CKD"], dm_htn_ckd_rr_change_pct = 100 * (rr_ratio_vs_comparator[core_profile == "DM+HTN+CKD"] - 1),
                   n_profiles_rr_excludes_1 = sum(rr_excludes_1)) |> dplyr::ungroup() |>
  dplyr::left_join(rk4 |> dplyr::group_by(model_id) |> dplyr::summarise(top_profile = core_profile[which.max(prob_highest)],
                                                                         prob_top = max(prob_highest)), by = "model_id") |>
  dplyr::left_join(dplyr::select(reg, model_id, aic, fit_n, fit_events), by = "model_id")
readr::write_csv(summ, file.path(sen_dir, "sensitivity_summary.csv"))
## AIC on identical data (same rows and outcome).
aic_tab <- reg |> dplyr::filter(target %in% c("hosp_D", "death84_D")) |>
  dplyr::bind_rows(tibble::tibble(model_id = c("PRIMARY_hosp", "PRIMARY_death84"), outcome = c("hosp", "death84"), target = c("hosp_D", "death84_D"),
                                  aic = c(stats::AIC(prim_h$fit), stats::AIC(prim_d$fit)))) |>
  dplyr::group_by(target) |> dplyr::mutate(delta_aic_vs_primary = aic - aic[grepl("^PRIMARY", model_id)]) |> dplyr::ungroup() |>
  dplyr::select(model_id, outcome, target, aic, delta_aic_vs_primary, total_edf)
readr::write_csv(aic_tab, file.path(sen_dir, "sensitivity_aic_identical_data.csv"))

options(width = 220)
print(as.data.frame(dec), digits = 3); print(as.data.frame(drv_sum), digits = 3)
print(as.data.frame(drv[, c("outcome_id", "age_group", "n_cases_C", "n_events_C", "n_cases_D", "n_events_D", "std_risk_pct_C", "std_risk_pct_D",
                            "target_weight", "share_of_overall_change", "support_D")]), digits = 3)
print(as.data.frame(summ), digits = 3); print(as.data.frame(aic_tab), digits = 6)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_95.txt"))
ck$write()
log95("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
