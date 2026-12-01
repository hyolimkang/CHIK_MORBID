# ---------------------------------------------------------------------------
# 96_v3_sensitivity_all14_noncore_mc.R
#
# v3 Phase 4.2, 4.3 and 4.5 (within the v3 primary population, Scenario D).
# 4.2 All-fourteen-positive clinical findings: records with all fourteen
#     raw sign fields = 1 (script 90) additionally excluded; both models
#     refitted (4,000 draws) and compared with the primary model standardised
#     to the same restricted target. Removed cases/events reconciled with the
#     records already excluded by the infant and all-seven restrictions.
# 4.3 Non-core adjustment: hepatopathy, haematological disease, peptic ulcer
#     disease and autoimmune disease. Recording completeness; identical
#     complete-case samples (all four recorded yes/no); Model A = primary
#     specification, Model B = primary + the four binary main effects; both
#     standardised to the same complete-case target over exact age, sex,
#     year, state AND the four observed non-core conditions. The change from
#     the primary estimate is split into target change, complete-case refit
#     and additional adjustment. Acute clinical findings are not adjusted for.
# 4.5 Monte Carlo assessment: 16,000 additional draws from the fitted primary
#     models (no refit) -> 20,000; order-statistic Monte Carlo bounds of the
#     4,000-draw limits; 4,000 vs 20,000 limits (overall RRs/RDs, within-count
#     RD/RR pointwise and Bonferroni). The 4,000-draw primary set is retained
#     whatever the result.
# Writes: sensitivity/ (models git-ignored; *_draws.rds git-ignored), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(MASS); library(mgcv); library(dplyr); library(tidyr); library(purrr) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
mod_dir <- file.path(pm3_dir, "models"); est_dir <- file.path(pm3_dir, "estimates")
sen_dir <- file.path(pm3_dir, "sensitivity"); smod_dir <- file.path(sen_dir, "models"); mc_dir <- file.path(sen_dir, "monte_carlo")
for (d in c(sen_dir, smod_dir, mc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log96 <- function(...) v3_log("96", ...)
ck <- v3_checker("96")
t0 <- Sys.time()
lab <- c(hosp = "Hospitalisation", death84 = "Death within 84 days")

co <- v3_cohorts()
el <- co$eligible
D <- list(hosp = co$hosp[v3_keep(co$hosp, "D"), ], death84 = co$death84[v3_keep(co$death84, "D"), ])
full <- list(hosp = co$hosp, death84 = co$death84)
rm(co); invisible(gc())
P <- list(hosp = list(fit = readRDS(file.path(mod_dir, "hospitalisation_H2_v3.rds")),
                      draws = readRDS(file.path(est_dir, "coefficient_draws_hospitalisation_v3.rds"))$beta_draws, f = v3_formulas$hosp_H2),
          death84 = list(fit = readRDS(file.path(mod_dir, "mortality_H0_84d_v3.rds")),
                         draws = readRDS(file.path(est_dir, "coefficient_draws_mortality_84d_v3.rds"))$beta_draws, f = v3_formulas$death_H0_log))
std_p <- readRDS(file.path(est_dir, "primary_v3_standardised_risk_draws.rds"))
names(std_p) <- c("hosp", "death84")[match(names(std_p), c("hospitalisation_H2_v3", "mortality_H0_84d_v3"))]
for (o in names(P)) ck$add("0 inputs", paste(o, ": primary model fitted to the v3 cohort"), TRUE,
                           identical(attr(P[[o]]$fit, "v3_cohort_digest"), v3_cohort_digest(D[[o]])))
## v3_std_vars() reproduces pm_standardise() exactly when no extra variables are used.
chk <- v3_std_vars(P$death84$fit, D$death84, P$death84$draws[1:200, ])
ck$add("0 inputs", "v3_std_vars() without extra variables = pm_standardise() (point and draws, exact)", TRUE,
       max(abs(chk$point - std_p$death84$point)) < 1e-14 && max(abs(chk$draws - std_p$death84$draws[1:200, ])) < 1e-14)

summ_set <- function(s, id, o, target_d, extra = list()) pm_overall_table(s, id, lab[[o]], pm_support(target_d)) |>
  dplyr::mutate(outcome_id = o, .before = 1) |> dplyr::mutate(!!!extra)

## ============================================================
## 4.2 All-fourteen-positive exclusion within Scenario D
## ============================================================
log96("4.2 all-fourteen")
rec14 <- purrr::imap_dfr(list(eligible = el, hosp = full$hosp, death84 = full$death84), function(d, nm) {
  y <- if ("y" %in% names(d)) d$y else rep(NA_integer_, nrow(d))
  dplyr::tibble(restriction = d$restriction, a14 = d$all14_yes, y = y) |> dplyr::group_by(restriction, .drop = FALSE) |>
    dplyr::summarise(n = dplyr::n(), n_all14 = sum(a14), events_all14 = sum(y[a14]), events = sum(y)) |> dplyr::ungroup() |>
    dplyr::mutate(cohort = nm, .before = 1, restriction = as.character(restriction),
                  status_of_all14_records = ifelse(restriction == v3_restriction_levels[1], "additionally removed by the all-14 sensitivity",
                                                   "already excluded by the primary restrictions"))
})
readr::write_csv(rec14, file.path(sen_dir, "all14_reconciliation_by_restriction.csv"))
E <- lapply(D, function(d) d[!d$all14_yes, ])
for (o in names(E)) ck$add("4.2 all-14", paste(o, ": removed by the all-14 sensitivity = all-14 records in the v3 cohort (N, events)"),
                           paste(sum(D[[o]]$all14_yes), sum(D[[o]]$y[D[[o]]$all14_yes])),
                           paste(nrow(D[[o]]) - nrow(E[[o]]), sum(D[[o]]$y) - sum(E[[o]]$y)))
ck$add("4.2 all-14", "All-14 records in the eligible cohort = retained + already excluded (848)", 848L, sum(rec14$n_all14[rec14$cohort == "eligible"]))
A14 <- list(); seeds14 <- c(hosp = 9601, death84 = 9602)
for (o in names(E)) {
  log96("fitting all-14-excluded %s (n = %d)", o, nrow(E[[o]]))
  fit <- pm_fit(P[[o]]$f, E[[o]], v3_n_threads); saveRDS(fit, file.path(smod_dir, paste0("all14_excluded_", o, ".rds")))
  bd <- pm_draw_coefs(fit, v3_B, seeds14[[o]])
  A14[[paste0(o, "_E_TE")]] <- v3_std(fit, E[[o]], bd)
  A14[[paste0(o, "_P_TE")]] <- v3_std(P[[o]]$fit, E[[o]], P[[o]]$draws)
  A14[[paste0(o, "_E_TD")]] <- v3_std(fit, D[[o]], bd)
  A14[[paste0(o, "_dg")]] <- v3_fit_diag(fit, paste0("all14_excluded_", o))
}
dg14 <- dplyr::bind_rows(A14[grepl("_dg$", names(A14))]); A14 <- A14[!grepl("_dg$", names(A14))]
readr::write_csv(dg14, file.path(sen_dir, "all14_model_diagnostics.csv"))
saveRDS(A14, file.path(sen_dir, "all14_standardised_risk_draws.rds"))
ov14 <- purrr::imap_dfr(A14, function(s, id) { o <- sub("_(E|P)_T(E|D)$", "", id); summ_set(s, id, o, if (grepl("TE$", id)) E[[o]] else D[[o]],
                                                                                              list(set = sub("^.*_(E|P)_", "\\1_", id))) })
cmp14 <- ov14 |> dplyr::filter(set %in% c("E_TE", "P_TE")) |> dplyr::select(outcome_id, core_profile, set, risk, rr, rr_lower, rr_upper, rd_vs_none_pp) |>
  tidyr::pivot_wider(names_from = set, values_from = c(risk, rr, rr_lower, rr_upper, rd_vs_none_pp)) |>
  dplyr::mutate(rr_change_pct = 100 * (rr_E_TE / rr_P_TE - 1), risk_change_pct = 100 * (risk_E_TE / risk_P_TE - 1))
readr::write_csv(ov14, file.path(sen_dir, "all14_overall_estimates.csv"))
readr::write_csv(cmp14, file.path(sen_dir, "all14_vs_primary_same_target.csv"))
readr::write_csv(purrr::imap_dfr(A14[grepl("_TE$", names(A14))], function(s, id) { o <- sub("_(E|P)_TE$", "", id)
  pm_contrasts(s, id, lab[[o]], pm_support(E[[o]])) }), file.path(sen_dir, "all14_within_count.csv"))
readr::write_csv(purrr::imap_dfr(A14[grepl("_TE$", names(A14))], function(s, id) v3_rank_metrics(s) |> dplyr::mutate(set = id, .before = 1)),
                 file.path(sen_dir, "all14_rankings.csv"))
readr::write_csv(purrr::imap_dfr(A14[grepl("_TE$", names(A14))], function(s, id) pm_age_table(s, id, sub("_(E|P)_TE$", "", id))),
                 file.path(sen_dir, "all14_age_specific.csv"))
ck$add("4.2 all-14", "Identities for all-14 sets (< 1e-12; probabilities valid)", TRUE,
       all(vapply(A14, function(s) { v <- v3_identity(s); v[["max_point"]] < 1e-12 && v[["max_draw"]] < 1e-12 && v[["probs_ok"]] == 1 }, logical(1))))

## ============================================================
## 4.3 Non-core adjustment
## ============================================================
log96("4.3 non-core")
compl <- purrr::imap_dfr(D, function(d, o) purrr::map_dfr(v3_noncore, function(v) {
  st <- v3_status(d[[v]])
  tibble::tibble(outcome_id = o, condition = v, n = nrow(d), n_yes = sum(st == "yes"), n_no = sum(st == "no"),
                 n_unknown = sum(st == "unknown"), n_missing = sum(st == "missing"), n_other = sum(st == "other"))
}) |> dplyr::bind_rows(tibble::tibble(outcome_id = o, condition = "All four recorded (yes/no)", n = nrow(d),
                                      n_yes = NA, n_no = NA, n_unknown = NA, n_missing = NA, n_other = NA,
                                      n_all_four_recorded = sum(Reduce(`&`, lapply(v3_noncore, function(v) d[[v]] %in% c("yes", "no")))))))
compl <- compl |> dplyr::mutate(pct_recorded = v3_pct(n_yes + n_no, n), pct_yes_of_recorded = v3_pct(n_yes, n_yes + n_no),
                                pct_all_four_recorded = v3_pct(n_all_four_recorded, n))
readr::write_csv(compl, file.path(sen_dir, "noncore_recording_completeness.csv"))
ck$add("4.3 non-core", "No unexpected codes in the four non-core fields", 0, sum(compl$n_other, na.rm = TRUE))
CC <- lapply(D, function(d) {
  cc <- d[Reduce(`&`, lapply(v3_noncore, function(v) d[[v]] %in% c("yes", "no"))), ]
  for (v in v3_noncore) cc[[v]] <- factor(cc[[v]], levels = c("no", "yes"))
  cc
})
## Complete-case vs excluded: outcome and profile distribution (selection by recording).
cc_sel <- purrr::imap_dfr(D, function(d, o) {
  inc <- Reduce(`&`, lapply(v3_noncore, function(v) d[[v]] %in% c("yes", "no")))
  dplyr::tibble(complete_case = inc, core_profile = d$core_profile, y = d$y) |> dplyr::group_by(complete_case, core_profile) |>
    dplyr::summarise(n = dplyr::n(), events = sum(y)) |> dplyr::ungroup() |> dplyr::mutate(outcome_id = o, crude_risk_pct = v3_pct(events, n))
})
readr::write_csv(cc_sel, file.path(sen_dir, "noncore_complete_case_selection.csv"))
NC <- list(); nc_dg <- list(); nc_coef <- list(); seedsNC <- c(hosp_A = 9611, hosp_B = 9612, death84_A = 9613, death84_B = 9614)
for (o in names(CC)) {
  fA <- P[[o]]$f; fB <- paste(fA, "+ hepatopathy + hematologic + peptic_ulcer + autoimmune")
  for (mm in c("A", "B")) {
    log96("fitting non-core Model %s, %s (complete cases n = %d)", mm, o, nrow(CC[[o]]))
    fit <- pm_fit(if (mm == "A") fA else fB, CC[[o]], v3_n_threads)
    saveRDS(fit, file.path(smod_dir, paste0("noncore_model", mm, "_", o, ".rds")))
    ck$add("4.3 non-core", paste(o, "Model", mm, ": fitted to the identical complete-case sample"), TRUE,
           nrow(fit$model) == nrow(CC[[o]]) && identical(as.integer(fit$y), CC[[o]]$y))
    bd <- pm_draw_coefs(fit, v3_B, seedsNC[[paste0(o, "_", mm)]])
    NC[[paste0(o, "_", mm, "_TCC")]] <- v3_std_vars(fit, CC[[o]], bd, extra_vars = v3_noncore)
    nc_dg[[paste0(o, mm)]] <- v3_fit_diag(fit, paste0("noncore_model", mm, "_", o))
    if (mm == "B") {
      b <- stats::coef(fit); V <- stats::vcov(fit, unconditional = TRUE); i <- grep(paste(v3_noncore, collapse = "|"), names(b))
      nc_coef[[o]] <- tibble::tibble(outcome_id = o, term = names(b)[i], conditional_or = exp(b[i]), or_lo = exp(b[i] - 1.96 * sqrt(diag(V)[i])),
                                     or_hi = exp(b[i] + 1.96 * sqrt(diag(V)[i])))
    }
  }
  NC[[paste0(o, "_P_TCC")]] <- v3_std_vars(P[[o]]$fit, CC[[o]], P[[o]]$draws, extra_vars = v3_noncore)
  NC[[paste0(o, "_P_TD")]] <- std_p[[o]]
  ck$add("4.3 non-core", paste(o, ": Model A standardised with and without the non-core variables in the target gives identical estimates"), TRUE, {
    fa <- readRDS(file.path(smod_dir, paste0("noncore_modelA_", o, ".rds")))
    s0 <- v3_std_vars(fa, CC[[o]], pm_draw_coefs(fa, 50, 1)); s1 <- v3_std_vars(fa, CC[[o]], pm_draw_coefs(fa, 50, 1), extra_vars = v3_noncore)
    max(abs(s0$point - s1$point)) < 1e-12 && max(abs(s0$draws - s1$draws)) < 1e-12
  })
}
readr::write_csv(dplyr::bind_rows(nc_dg), file.path(sen_dir, "noncore_model_diagnostics.csv"))
readr::write_csv(dplyr::bind_rows(nc_coef), file.path(sen_dir, "noncore_modelB_conditional_or.csv"))
saveRDS(NC, file.path(sen_dir, "noncore_standardised_risk_draws.rds"))
ovNC <- purrr::imap_dfr(NC, function(s, id) { o <- sub("_(A|B|P)_T(CC|D)$", "", id)
  summ_set(s, id, o, if (grepl("TCC$", id)) CC[[o]] else D[[o]], list(set = sub("^.*_(A|B|P)_", "\\1_", id))) })
readr::write_csv(ovNC, file.path(sen_dir, "noncore_overall_estimates.csv"))
decNC <- ovNC |> dplyr::filter(core_profile != "None") |> dplyr::select(outcome_id, core_profile, set, rr) |>
  tidyr::pivot_wider(names_from = set, values_from = rr) |>
  dplyr::mutate(target_change_pct = 100 * (P_TCC / P_TD - 1), complete_case_refit_pct = 100 * (A_TCC / P_TCC - 1),
                additional_adjustment_pct = 100 * (B_TCC / A_TCC - 1), total_pct = 100 * (B_TCC / P_TD - 1))
readr::write_csv(decNC, file.path(sen_dir, "noncore_RR_decomposition.csv"))
readr::write_csv(purrr::imap_dfr(NC[grepl("TCC$", names(NC))], function(s, id) { o <- sub("_(A|B|P)_TCC$", "", id)
  pm_contrasts(s, id, lab[[o]], pm_support(CC[[o]])) }), file.path(sen_dir, "noncore_within_count.csv"))
readr::write_csv(purrr::imap_dfr(NC, function(s, id) v3_rank_metrics(s) |> dplyr::mutate(set = id, .before = 1)), file.path(sen_dir, "noncore_rankings.csv"))
ck$add("4.3 non-core", "Identities for non-core sets (< 1e-12; probabilities valid)", TRUE,
       all(vapply(NC, function(s) { v <- v3_identity(s); v[["max_point"]] < 1e-12 && v[["max_draw"]] < 1e-12 && v[["probs_ok"]] == 1 }, logical(1))))

## ============================================================
## 4.5 Monte Carlo assessment
## ============================================================
log96("4.5 Monte Carlo: 16,000 additional draws per primary model")
a_s <- 0.05 / nrow(contrast_defs)
mc_bound <- function(x, q) { B <- length(x); xs <- sort(x); m <- B * q; h <- 1.96 * sqrt(B * q * (1 - q))
  c(lo = xs[max(1, floor(m - h))], hi = xs[min(B, ceiling(m + h))]) }
abind_first <- function(a, b) { out <- array(NA_real_, c(dim(a)[1] + dim(b)[1], dim(a)[2], dim(a)[3]), dimnames = list(NULL, dimnames(a)[[2]], dimnames(a)[[3]]))
  out[seq_len(dim(a)[1]), , ] <- a; out[dim(a)[1] + seq_len(dim(b)[1]), , ] <- b; out }
ext <- list(); seedsMC <- c(hosp = 9621, death84 = 9622)
for (o in names(P)) {
  bd <- pm_draw_coefs(P[[o]]$fit, 16000, seedsMC[[o]])
  s16 <- v3_std(P[[o]]$fit, D[[o]], bd); s4 <- std_p[[o]]
  ext[[o]] <- list(point = s4$point, draws = rbind(s4$draws, s16$draws), point_age = s4$point_age,
                   draws_age = abind_first(s4$draws_age, s16$draws_age), n_target = s4$n_target, n_age = s4$n_age)
  ck$add("4.5 MC", paste(o, ": 20,000-draw set; point estimate identical to primary; identities"), TRUE,
         nrow(ext[[o]]$draws) == 20000 && max(abs(s16$point - s4$point)) < 1e-12 &&
           v3_identity(ext[[o]])[["max_draw"]] < 1e-12)
}
saveRDS(ext, file.path(mc_dir, "extended_20000_standardised_risk_draws.rds"))   # git-ignored
quant_rows <- function(s, o) {
  rows <- list()
  for (i in seq_len(nrow(contrast_defs))) {
    a <- contrast_defs$profile_a[i]; b <- contrast_defs$profile_b[i]
    for (meas in c("RD", "RR")) {
      x <- if (meas == "RD") 100 * (s$draws[, a] - s$draws[, b]) else s$draws[, a] / s$draws[, b]
      for (q in c(0.025, 0.975, a_s / 2, 1 - a_s / 2)) {
        bd <- mc_bound(x, q); pw <- q %in% c(0.025, 0.975)
        rows[[length(rows) + 1]] <- tibble::tibble(outcome_id = o, quantity = paste(a, "vs", b), measure = meas,
          limit = ifelse(pw, "pointwise", "simultaneous"), quantile = q, estimate = qq(x, q), mc_lo = bd[["lo"]], mc_hi = bd[["hi"]],
          ci_width = if (pw) qq(x, 0.975) - qq(x, 0.025) else qq(x, 1 - a_s / 2) - qq(x, a_s / 2))
      }
    }
  }
  for (p in setdiff(core_profile_levels, "None")) for (meas in c("RR vs None", "RD vs None")) {
    x <- if (meas == "RR vs None") s$draws[, p] / s$draws[, "None"] else 100 * (s$draws[, p] - s$draws[, "None"])
    for (q in c(0.025, 0.975)) { bd <- mc_bound(x, q)
      rows[[length(rows) + 1]] <- tibble::tibble(outcome_id = o, quantity = p, measure = meas, limit = "pointwise", quantile = q,
        estimate = qq(x, q), mc_lo = bd[["lo"]], mc_hi = bd[["hi"]], ci_width = qq(x, 0.975) - qq(x, 0.025)) }
  }
  dplyr::bind_rows(rows)
}
mcb <- purrr::imap_dfr(std_p, quant_rows) |>
  dplyr::mutate(mc_range_pct_of_ci_width = 100 * (mc_hi - mc_lo) / ci_width, null_value = ifelse(grepl("^RD", measure), 0, 1),
                mc_range_spans_null = mc_lo < null_value & mc_hi > null_value)
readr::write_csv(mcb, file.path(mc_dir, "E1_order_statistic_monte_carlo_bounds_4000_draws.csv"))
cmp20 <- purrr::imap_dfr(ext, function(s20, o) {
  c4 <- pm_contrasts(std_p[[o]], o, lab[[o]], pm_support(D[[o]])); c20 <- pm_contrasts(s20, o, lab[[o]], pm_support(D[[o]]))
  o4 <- pm_overall_table(std_p[[o]], o, lab[[o]], pm_support(D[[o]])); o20 <- pm_overall_table(s20, o, lab[[o]], pm_support(D[[o]]))
  dplyr::bind_rows(
    tibble::tibble(outcome_id = o, quantity = c4$contrast, measure = "RD (pp)", lo_4000 = c4$rd_lower_pp, hi_4000 = c4$rd_upper_pp,
                   lo_20000 = c20$rd_lower_pp, hi_20000 = c20$rd_upper_pp, simult_lo_4000 = c4$rd_lower_simult_pp, simult_hi_4000 = c4$rd_upper_simult_pp,
                   simult_lo_20000 = c20$rd_lower_simult_pp, simult_hi_20000 = c20$rd_upper_simult_pp, null = 0),
    tibble::tibble(outcome_id = o, quantity = c4$contrast, measure = "RR", lo_4000 = c4$rr_lower, hi_4000 = c4$rr_upper,
                   lo_20000 = c20$rr_lower, hi_20000 = c20$rr_upper, simult_lo_4000 = c4$rr_lower_simult, simult_hi_4000 = c4$rr_upper_simult,
                   simult_lo_20000 = c20$rr_lower_simult, simult_hi_20000 = c20$rr_upper_simult, null = 1),
    tibble::tibble(outcome_id = o, quantity = o4$core_profile, measure = "Overall RR vs None", lo_4000 = o4$rr_lower, hi_4000 = o4$rr_upper,
                   lo_20000 = o20$rr_lower, hi_20000 = o20$rr_upper, simult_lo_4000 = NA, simult_hi_4000 = NA, simult_lo_20000 = NA,
                   simult_hi_20000 = NA, null = 1) |> dplyr::filter(quantity != "None"),
    tibble::tibble(outcome_id = o, quantity = o4$core_profile, measure = "Overall RD vs None (pp)", lo_4000 = o4$rd_vs_none_lower_pp,
                   hi_4000 = o4$rd_vs_none_upper_pp, lo_20000 = o20$rd_vs_none_lower_pp, hi_20000 = o20$rd_vs_none_upper_pp, simult_lo_4000 = NA,
                   simult_hi_4000 = NA, simult_lo_20000 = NA, simult_hi_20000 = NA, null = 0) |> dplyr::filter(quantity != "None"))
}) |>
  dplyr::mutate(max_limit_change_pct_of_ci_width = 100 * pmax(abs(lo_20000 - lo_4000), abs(hi_20000 - hi_4000)) / (hi_4000 - lo_4000),
                max_simult_limit_change_pct_of_width = 100 * pmax(abs(simult_lo_20000 - simult_lo_4000), abs(simult_hi_20000 - simult_hi_4000)) /
                  (simult_hi_4000 - simult_lo_4000),
                pointwise_excludes_null_4000 = lo_4000 > null | hi_4000 < null, pointwise_excludes_null_20000 = lo_20000 > null | hi_20000 < null,
                simult_excludes_null_4000 = simult_lo_4000 > null | simult_hi_4000 < null,
                simult_excludes_null_20000 = simult_lo_20000 > null | simult_hi_20000 < null,
                pointwise_inference_changes = pointwise_excludes_null_4000 != pointwise_excludes_null_20000,
                simult_inference_changes = simult_excludes_null_4000 != simult_excludes_null_20000)
readr::write_csv(cmp20, file.path(mc_dir, "E2_limits_4000_vs_20000_draws.csv"))
mc_flags <- mcb |> dplyr::filter(mc_range_spans_null | mc_range_pct_of_ci_width > 10)
readr::write_csv(mc_flags, file.path(mc_dir, "E3_material_monte_carlo_uncertainty.csv"))

options(width = 220)
print(as.data.frame(rec14), digits = 3); print(as.data.frame(cmp14[, c("outcome_id", "core_profile", "rr_P_TE", "rr_E_TE", "rr_change_pct")]), digits = 3)
print(as.data.frame(compl), digits = 3); print(as.data.frame(decNC), digits = 3); print(as.data.frame(dplyr::bind_rows(nc_coef)), digits = 3)
print(as.data.frame(cmp20 |> dplyr::group_by(outcome_id, measure) |>
                      dplyr::summarise(max_pw = max(max_limit_change_pct_of_ci_width), max_sim = suppressWarnings(max(max_simult_limit_change_pct_of_width, na.rm = TRUE)),
                                       n_pw_change = sum(pointwise_inference_changes), n_sim_change = sum(simult_inference_changes, na.rm = TRUE))), digits = 3)
print(as.data.frame(mc_flags), digits = 4)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_96.txt"))
ck$write()
log96("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
