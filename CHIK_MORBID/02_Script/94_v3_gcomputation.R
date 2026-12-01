# ---------------------------------------------------------------------------
# 94_v3_gcomputation.R
#
# v3 Phase 3: g-computation (marginal standardisation) for the two primary
# v3 models over each outcome cohort's observed joint distribution of exact
# age, sex, event year (onset, else notification) and state of residence,
# with the 4,000 coefficient draws of script 93 shared across profiles.
#   - overall marginal absolute risks, RRs and RDs vs None;
#   - age-specific estimates in the six reporting groups, with empirical
#     support and the established display rule (None always; other profiles
#     with >= 10 events and >= 10 non-events);
#   - the six within-count contrasts with pointwise and Bonferroni-
#     simultaneous (6 per outcome) intervals (corrected pm_contrasts());
#   - identities at point and draw level, independent CI recomputation,
#     individual-level check, valid probabilities;
#   - support of the target: decomposition of every overall marginal risk
#     into age-group contributions by empirical support of the age x profile
#     cell, and target weight in cells without observations;
#   - supplementary estimate standardised to the adequately supported age
#     range (>= 40 years) with the same models and draws (the primary target
#     is unchanged and no age group is omitted from it);
#   - profile ranking metrics; comparison original vs v2 vs v3.
# Writes: estimates/ (std draws git-ignored as *_draws.rds), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(MASS); library(mgcv); library(dplyr); library(tidyr) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
mod_dir <- file.path(pm3_dir, "models"); est_dir <- file.path(pm3_dir, "estimates")
log94 <- function(...) v3_log("94", ...)
ck <- v3_checker("94")
t0 <- Sys.time()

co <- v3_cohorts()
cohorts <- list(hosp = co$hosp[v3_keep(co$hosp, "D"), ], death84 = co$death84[v3_keep(co$death84, "D"), ])
rm(co); invisible(gc())
lab <- c(hospitalisation_H2_v3 = "Hospitalisation", mortality_H0_84d_v3 = "Death within 84 days")
draw_files <- c(hospitalisation_H2_v3 = "coefficient_draws_hospitalisation_v3.rds", mortality_H0_84d_v3 = "coefficient_draws_mortality_84d_v3.rds")
fits <- list(); dr <- list()
for (m in names(v3_primary)) {
  fits[[m]] <- readRDS(file.path(mod_dir, paste0(m, ".rds")))
  x <- readRDS(file.path(est_dir, draw_files[[m]]))
  d <- cohorts[[v3_primary[[m]]$cohort]]
  ck$add("0 inputs", paste(m, ": model and draws belong to the v3 cohort (digest) and to this fit (coef names, seed)"), TRUE,
         identical(attr(fits[[m]], "v3_cohort_digest"), v3_cohort_digest(d)) && identical(x$cohort_digest, v3_cohort_digest(d)) &&
           identical(x$coef_names, names(stats::coef(fits[[m]]))) && x$seed == v3_primary[[m]]$seed && nrow(x$beta_draws) == v3_B)
  dr[[m]] <- x$beta_draws
}

## ============================================================
## Standardisation (primary target = full v3 outcome cohort)
## ============================================================
std <- list()
for (m in names(v3_primary)) {
  log94("standardising %s (B = %d)", m, v3_B)
  std[[m]] <- v3_std(fits[[m]], cohorts[[v3_primary[[m]]$cohort]], dr[[m]])
  ck$add("1 target", paste(m, ": target = full v3 cohort, six age groups"),
         paste(nrow(cohorts[[v3_primary[[m]]$cohort]]), paste(v3_age_levels, collapse = "|")),
         paste(std[[m]]$n_target, paste(names(std[[m]]$n_age), collapse = "|")))
}
saveRDS(std, file.path(est_dir, "primary_v3_standardised_risk_draws.rds"))   # git-ignored (*_draws.rds)

## ============================================================
## Tables
## ============================================================
sup <- lapply(cohorts, pm_support)
sup_age <- lapply(cohorts, function(d) pm_age_support(dplyr::mutate(d, age_group = age_group_v3)))
ovr <- purrr::imap_dfr(std, function(s, m) pm_overall_table(s, m, lab[[m]], sup[[v3_primary[[m]]$cohort]]))
ovr <- ovr |> dplyr::mutate(crude_risk_pct = v3_pct(n_events, n_cases), sparse_lt10_events = n_events < 10)
readr::write_csv(ovr |> dplyr::select(outcome, model_id, core_profile, n_cases, n_events, n_nonevents, risk, risk_lower, risk_upper,
                                      crude_risk_pct), file.path(est_dir, "overall_marginal_risks.csv"))
readr::write_csv(ovr |> dplyr::select(outcome, model_id, core_profile, n_cases, n_events, rr, rr_lower, rr_upper, rd_vs_none_pp,
                                      rd_vs_none_lower_pp, rd_vs_none_upper_pp, sparse_lt10_events), file.path(est_dir, "overall_marginal_RR_RD.csv"))
age <- purrr::imap_dfr(std, function(s, m) pm_age_table(s, m, lab[[m]]) |>
                         dplyr::left_join(sup_age[[v3_primary[[m]]$cohort]], by = c("age_group", "core_profile"))) |>
  dplyr::mutate(support_class = v3_support_class(n_events, n_nonevents),
                displayed_in_figure2 = core_profile == "None" | support_class == "adequate",
                display_note = dplyr::case_when(core_profile == "None" ~ "Displayed (reference)",
                                                support_class == "adequate" ~ "Displayed",
                                                TRUE ~ "Not displayed: < 10 events or < 10 non-events (estimate retained in supplement)"))
readr::write_csv(age, file.path(est_dir, "age_specific_marginal_estimates.csv"))
con <- purrr::imap_dfr(std, function(s, m) pm_contrasts(s, m, lab[[m]], sup[[v3_primary[[m]]$cohort]]))
readr::write_csv(con, file.path(est_dir, "within_count_marginal_RDs.csv"))
readr::write_csv(purrr::imap_dfr(sup, function(s, o) dplyr::mutate(s, outcome = o, .before = 1)), file.path(est_dir, "profile_event_support.csv"))

## ============================================================
## Validation: identities and CIs (independent recomputation)
## ============================================================
for (m in names(std)) {
  s <- std[[m]]; id <- v3_identity(s); o <- ovr[ovr$model_id == m, ]; o <- o[match(core_profile_levels, o$core_profile), ]
  ck$add("2 identities", paste(m, ": overall = weighted age-specific, point and every draw (< 1e-12)"), TRUE,
         id[["max_point"]] < 1e-12 && id[["max_draw"]] < 1e-12)
  ck$add("2 identities", paste(m, ": all probabilities in (0, 1)"), 1, id[["probs_ok"]])
  ck$add("2 identities", paste(m, ": RR = ratio of marginal risks; RD = difference (exact)"), TRUE,
         max(abs(o$rr - s$point / s$point[["None"]])) < 1e-14 && max(abs(o$rd_vs_none_pp - 100 * (s$point - s$point[["None"]]))) < 1e-12)
  rr_d <- s$draws / s$draws[, "None"]; rd_d <- 100 * (s$draws - s$draws[, "None"])
  ck$add("2 CIs", paste(m, ": overall risk / RR / RD limits = quantiles of the paired draw quantities"), TRUE,
         max(abs(c(o$risk_lower - apply(s$draws, 2, quantile, 0.025, names = FALSE), o$risk_upper - apply(s$draws, 2, quantile, 0.975, names = FALSE),
                   o$rr_lower - apply(rr_d, 2, quantile, 0.025, names = FALSE), o$rr_upper - apply(rr_d, 2, quantile, 0.975, names = FALSE),
                   o$rd_vs_none_lower_pp - apply(rd_d, 2, quantile, 0.025, names = FALSE)))) < 1e-12)
  a <- age[age$model_id == m, ]
  ck$add("2 CIs", paste(m, ": age-specific risk limits = draw quantiles (all 48 cells)"), TRUE, {
    ok <- TRUE
    for (g in v3_age_levels) for (p in core_profile_levels) {
      r <- a[a$age_group == g & a$core_profile == p, ]
      ok <- ok && abs(r$std_risk_lower_pct - 100 * quantile(s$draws_age[, g, p], 0.025, names = FALSE)) < 1e-10 &&
        abs(r$rr_upper - quantile(s$draws_age[, g, p] / s$draws_age[, g, "None"], 0.975, names = FALSE)) < 1e-12
    }
    ok
  })
  cc <- con[con$model_id == m, ]
  a_s <- 0.05 / nrow(contrast_defs)
  ck$add("2 contrasts", paste(m, ": contrasts reconcile with the marginal risks (RD and RR, exact)"), TRUE,
         max(abs(cc$rd_pp - 100 * (s$point[cc$profile_a] - s$point[cc$profile_b]))) < 1e-12 &&
           max(abs(cc$rr - s$point[cc$profile_a] / s$point[cc$profile_b])) < 1e-14)
  ck$add("2 contrasts", paste(m, ": contrast RD/RR limits (pointwise and simultaneous) = quantiles of paired draws; RR intervals non-degenerate"), TRUE,
         all(vapply(seq_len(nrow(cc)), function(i) {
           x <- 100 * (s$draws[, cc$profile_a[i]] - s$draws[, cc$profile_b[i]]); r <- s$draws[, cc$profile_a[i]] / s$draws[, cc$profile_b[i]]
           abs(cc$rd_lower_pp[i] - quantile(x, 0.025, names = FALSE)) < 1e-12 && abs(cc$rd_upper_simult_pp[i] - quantile(x, 1 - a_s / 2, names = FALSE)) < 1e-12 &&
             abs(cc$rr_lower[i] - quantile(r, 0.025, names = FALSE)) < 1e-12 && abs(cc$rr_upper_simult[i] - quantile(r, 1 - a_s / 2, names = FALSE)) < 1e-12 &&
             cc$rr_upper[i] - cc$rr_lower[i] > 0
         }, logical(1))))
  log94("individual-level check %s", m)
  ind <- pm_individual_point(fits[[m]], cohorts[[v3_primary[[m]]$cohort]])
  ck$add("2 identities", paste(m, ": frequency-weighted = individual-level standardisation (rel. < 1e-9)"), TRUE,
         max(abs(ind / s$point - 1)) < 1e-9)
}
## Shared draws: recompute draw 1 for two profiles directly from the coefficient draw.
for (m in names(std)) {
  d <- cohorts[[v3_primary[[m]]$cohort]]; combo <- dplyr::count(d, age_years, sex, year, uf_residence, name = "n"); combo$log_age <- log1p(combo$age_years)
  one <- vapply(c("None", "DM+HTN+CKD"), function(p) {
    nd <- combo; nd$core_profile <- factor(p, levels = core_profile_levels)
    nd$uf_residence <- factor(as.character(nd$uf_residence), levels = levels(fits[[m]]$model$uf_residence))
    nd$year <- factor(as.character(nd$year), levels = levels(fits[[m]]$model$year))
    X <- stats::predict(fits[[m]], newdata = nd, type = "lpmatrix")
    sum(stats::plogis(as.numeric(X %*% dr[[m]][1, ])) * combo$n) / sum(combo$n)
  }, numeric(1))
  ck$add("2 shared draws", paste(m, ": draw 1 of None and DM+HTN+CKD uses the same coefficient vector"), TRUE,
         max(abs(one - std[[m]]$draws[1, c("None", "DM+HTN+CKD")])) < 1e-13)
}

## ============================================================
## Support of the g-computation target
## ============================================================
log94("support decomposition")
decomp <- purrr::imap_dfr(std, function(s, m) {
  sa <- sup_age[[v3_primary[[m]]$cohort]]
  w <- s$n_age / s$n_target
  purrr::map_dfr(core_profile_levels, function(p) {
    r <- s$point_age[, p]
    tibble::tibble(model_id = m, outcome = lab[[m]], core_profile = p, age_group = names(w), target_weight = unname(w),
                   age_specific_risk_pct = 100 * unname(r), contribution_pct_points = 100 * unname(w * r),
                   share_of_overall_risk = unname(w * r) / s$point[[p]])
  }) |> dplyr::left_join(sa, by = c("age_group", "core_profile")) |>
    dplyr::mutate(support_class = dplyr::case_when(n_cases == 0 ~ "no cases", TRUE ~ v3_support_class(n_events, n_nonevents)))
})
readr::write_csv(decomp, file.path(est_dir, "support_decomposition_by_age_group.csv"))
decomp_sum <- decomp |> dplyr::group_by(model_id, outcome, core_profile) |>
  dplyr::summarise(overall_risk_pct = sum(contribution_pct_points),
                   share_from_adequate_cells = sum(share_of_overall_risk[support_class == "adequate"]),
                   share_from_sparse_cells = sum(share_of_overall_risk[support_class == "sparse"]),
                   share_from_cells_no_events = sum(share_of_overall_risk[support_class == "no events"]),
                   share_from_cells_no_cases = sum(share_of_overall_risk[support_class == "no cases"]),
                   target_weight_non_adequate_cells = sum(target_weight[support_class != "adequate"]),
                   target_weight_cells_no_events_or_cases = sum(target_weight[support_class %in% c("no events", "no cases")])) |>
  dplyr::ungroup()
readr::write_csv(decomp_sum, file.path(est_dir, "support_decomposition_summary.csv"))
for (m in names(std)) ck$add("3 support", paste(m, ": age contributions sum to the overall risk (all profiles)"), TRUE,
                             max(abs(decomp_sum$overall_risk_pct[decomp_sum$model_id == m] -
                                       100 * std[[m]]$point[decomp_sum$core_profile[decomp_sum$model_id == m]])) < 1e-10)

## Supplementary target: ages >= 40 (adequately supported range), same models and draws.
log94("supplementary >= 40-year target")
g40 <- c("40-59", "60-74", "75+"); cut40 <- function(a) cut(a, c(40, 60, 75, 101), labels = g40, right = FALSE, include.lowest = TRUE)
std40 <- purrr::imap(std, function(s, m) v3_std_vars(fits[[m]], dplyr::filter(cohorts[[v3_primary[[m]]$cohort]], age_years >= 40), dr[[m]],
                                                     groups = g40, cut_fun = cut40))
saveRDS(std40, file.path(est_dir, "supplementary_age40plus_standardised_risk_draws.rds"))
sup40 <- lapply(cohorts, function(d) pm_support(dplyr::filter(d, age_years >= 40)))
o40 <- purrr::imap_dfr(std40, function(s, m) pm_overall_table(s, m, lab[[m]], sup40[[v3_primary[[m]]$cohort]]) |> dplyr::mutate(target = ">= 40 years"))
c40 <- purrr::imap_dfr(std40, function(s, m) pm_contrasts(s, m, lab[[m]], sup40[[v3_primary[[m]]$cohort]]) |> dplyr::mutate(target = ">= 40 years"))
cmp40 <- ovr |> dplyr::select(model_id, core_profile, risk_full = risk, rr_full = rr, rr_lower_full = rr_lower, rr_upper_full = rr_upper,
                              rd_full_pp = rd_vs_none_pp) |>
  dplyr::left_join(o40 |> dplyr::select(model_id, core_profile, risk_40 = risk, rr_40 = rr, rr_lower_40 = rr_lower, rr_upper_40 = rr_upper,
                                        rd_40_pp = rd_vs_none_pp, n_cases_40 = n_cases, n_events_40 = n_events),
                   by = c("model_id", "core_profile")) |>
  dplyr::mutate(rr_ratio_40_vs_full = rr_40 / rr_full)
readr::write_csv(o40, file.path(est_dir, "supplementary_age40plus_overall.csv"))
readr::write_csv(c40, file.path(est_dir, "supplementary_age40plus_within_count.csv"))
readr::write_csv(cmp40, file.path(est_dir, "supplementary_age40plus_vs_full_target.csv"))
for (m in names(std40)) {
  id <- v3_identity(std40[[m]])
  ck$add("3 support", paste(m, ": >= 40 target identities (point/draw < 1e-12; probabilities valid)"), TRUE,
         id[["max_point"]] < 1e-12 && id[["max_draw"]] < 1e-12 && id[["probs_ok"]] == 1)
  ck$add("3 support", paste(m, ": >= 40 age-specific estimates identical to the full-target ones (same cells)"), TRUE,
         max(abs(std40[[m]]$point_age[g40, ] - std[[m]]$point_age[g40, ])) < 1e-12)
}

## ============================================================
## Ranking metrics; comparison original vs v2 vs v3
## ============================================================
rank_tab <- purrr::imap_dfr(std, function(s, m) v3_rank_metrics(s) |> dplyr::mutate(model_id = m, outcome = lab[[m]], .before = 1))
readr::write_csv(rank_tab, file.path(est_dir, "profile_ranking_metrics.csv"))
orig_r <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
orig_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
v2_r <- readr::read_csv(file.path(pm2_dir, "estimates", "overall_marginal_risks.csv"), show_col_types = FALSE)
v2_rr <- readr::read_csv(file.path(pm2_dir, "estimates", "overall_marginal_RR_RD.csv"), show_col_types = FALSE)
pick <- function(r, rr, ver) dplyr::inner_join(r, rr, by = c("outcome", "model_id", "core_profile", "n_cases", "n_events")) |>
  dplyr::transmute(outcome = ifelse(grepl("^hosp", model_id), "Hospitalisation", "Death"), version = ver, model_id, core_profile,
                   n_cases, n_events, risk_pct = 100 * risk, risk_lower_pct = 100 * risk_lower, risk_upper_pct = 100 * risk_upper,
                   rr, rr_lower, rr_upper, rd_pp = rd_vs_none_pp, rd_lower_pp = rd_vs_none_lower_pp, rd_upper_pp = rd_vs_none_upper_pp)
v3o <- ovr |> dplyr::transmute(outcome = ifelse(grepl("^hosp", model_id), "Hospitalisation", "Death"), version = "v3", model_id, core_profile,
                               n_cases, n_events, risk_pct = 100 * risk, risk_lower_pct = 100 * risk_lower, risk_upper_pct = 100 * risk_upper,
                               rr, rr_lower, rr_upper, rd_pp = rd_vs_none_pp, rd_lower_pp = rd_vs_none_lower_pp, rd_upper_pp = rd_vs_none_upper_pp)
cmp <- dplyr::bind_rows(pick(orig_r, orig_rr, "original"), pick(v2_r, v2_rr, "v2"), v3o) |>
  dplyr::mutate(version = factor(version, levels = c("original", "v2", "v3"))) |> dplyr::arrange(outcome, core_profile, version)
readr::write_csv(cmp, file.path(est_dir, "comparison_original_v2_v3_overall.csv"))
cmp_w <- cmp |> dplyr::select(outcome, core_profile, version, rr) |> tidyr::pivot_wider(names_from = version, values_from = rr, names_prefix = "rr_") |>
  dplyr::mutate(change_v3_vs_v2_pct = 100 * (rr_v3 / rr_v2 - 1), change_v3_vs_original_pct = 100 * (rr_v3 / rr_original - 1))
readr::write_csv(cmp_w, file.path(est_dir, "comparison_original_v2_v3_RR_summary.csv"))
## v2 within-count (corrected file) vs v3.
v2c <- readr::read_csv(file.path(pm2_dir, "estimates", "within_count_marginal_RDs.csv"), show_col_types = FALSE)
cmp_c <- dplyr::bind_rows(v2c |> dplyr::mutate(version = "v2"), con |> dplyr::mutate(version = "v3")) |>
  dplyr::mutate(outcome = ifelse(grepl("^Hosp", outcome), "Hospitalisation", "Death")) |>
  dplyr::select(version, outcome, contrast, rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp, rd_upper_simult_pp, rr, rr_lower, rr_upper,
                prop_draws_rd_gt0) |>
  dplyr::mutate(pointwise_excludes_0 = rd_lower_pp > 0 | rd_upper_pp < 0, simult_excludes_0 = rd_lower_simult_pp > 0 | rd_upper_simult_pp < 0)
readr::write_csv(cmp_c, file.path(est_dir, "comparison_v2_v3_within_count.csv"))

options(width = 200)
print(as.data.frame(ovr[, c("model_id", "core_profile", "n_cases", "n_events", "risk", "rr", "rr_lower", "rr_upper", "rd_vs_none_pp")]), digits = 3)
print(as.data.frame(decomp_sum), digits = 3)
print(as.data.frame(cmp40[, c("model_id", "core_profile", "rr_full", "rr_40", "rr_ratio_40_vs_full")]), digits = 3)
print(as.data.frame(cmp_w), digits = 3)
print(as.data.frame(rank_tab), digits = 3)
print(as.data.frame(con[, c("model_id", "contrast", "rd_pp", "rd_lower_pp", "rd_upper_pp", "rd_lower_simult_pp", "rd_upper_simult_pp",
                            "rr", "rr_lower", "rr_upper")]), digits = 3)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_94.txt"))
ck$write()
log94("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
