# ---------------------------------------------------------------------------
# 93_v3_fit_diagnostics.R
#
# v3 Phase 2 (after Checkpoint 1 approval): primary models refitted on the
# v3 cohorts (>= 1 year, all-seven pattern excluded), model adequacy, and
# coefficient draws.
#   2.1 hospitalisation_H2_v3  validated H2 specification (age in years):
#       profile + sex + year + s(state, re) + s(age, k = 10, ts)
#       + s(age, profile, fs, k = 10, m = 1)
#   2.2 mortality_H0_84d_v3    revised H0 on log(1 + age), 84-day endpoint,
#       no age x profile interaction
#   2.3 adequacy re-assessed on the new cohorts: convergence and warnings,
#       EDF, k-check, covariance validity, observed vs fitted (overall, six
#       age groups, fine age bands, profile, profile x age group, sex, year),
#       smooths and profile-specific deviations, sparse-data behaviour and
#       extrapolation (single-year age curves vs observed support);
#       identical-cohort comparators: mortality on age (years), hospitalisation
#       H2 on log(1 + age)
#   2.4 4,000 new coefficient draws per primary model (validated covariance-
#       draw method: MASS::mvrnorm on coef and the unconditional covariance)
# The specification is NOT changed here: the script stops if a primary model
# fails convergence or covariance validity, and writes an adequacy table for
# review; any substantive change needs approval.
# Writes: models/ (git-ignored), estimates/coefficient_draws_*, diagnostics/,
#         figures/ (diagnostic), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(MASS); library(mgcv); library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
mod_dir <- file.path(pm3_dir, "models"); est_dir <- file.path(pm3_dir, "estimates")
dg_dir <- file.path(pm3_dir, "diagnostics"); dgf_dir <- file.path(dg_dir, "figures")
for (d in c(mod_dir, est_dir, dg_dir, dgf_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Fitted GAMs embed the individual-level model frame: never commit.", "*.rds"), file.path(mod_dir, ".gitignore"))
log93 <- function(...) v3_log("93", ...)
ck <- v3_checker("93")
t0 <- Sys.time()

co <- v3_cohorts()
hosp <- co$hosp[v3_keep(co$hosp, "D"), ]; d84 <- co$death84[v3_keep(co$death84, "D"), ]
ck$add("0 cohorts", "v3 hospitalisation cohort N / events", "769108 24134", paste(nrow(hosp), sum(hosp$y)))
ck$add("0 cohorts", "v3 84-day mortality cohort N / deaths", "975439 992", paste(nrow(d84), sum(d84$y)))
ck$add("0 cohorts", "No infant / all-seven record; six age groups complete", "0 0 0",
       paste(sum(hosp$infant) + sum(d84$infant), sum(hosp$all7_yes) + sum(d84$all7_yes),
             sum(is.na(hosp$age_group_v3)) + sum(is.na(d84$age_group_v3))))
ck$add("0 cohorts", "log_age = log1p(age_years) in both cohorts", TRUE,
       isTRUE(all.equal(hosp$log_age, log1p(hosp$age_years), tolerance = 0)) && isTRUE(all.equal(d84$log_age, log1p(d84$age_years), tolerance = 0)))
cohorts <- list(hosp = hosp, death84 = d84)

## ============================================================
## 2.1 / 2.2 Fits (primary) and identical-cohort comparators
## ============================================================
specs <- list(
  hospitalisation_H2_v3 = list(data = "hosp", f = v3_formulas$hosp_H2, role = "primary", scale = "age (years)"),
  mortality_H0_84d_v3 = list(data = "death84", f = v3_formulas$death_H0_log, role = "primary", scale = "log(1 + age)"),
  hospitalisation_H2_log_v3 = list(data = "hosp", f = v3_formulas$hosp_H2_log, role = "comparator (age scale)", scale = "log(1 + age)"),
  mortality_H0_84d_age_v3 = list(data = "death84", f = v3_formulas$death_H0_age, role = "comparator (age scale)", scale = "age (years)"))
fits <- list()
for (m in names(specs)) {
  log93("fitting %s (n = %d)", m, nrow(cohorts[[specs[[m]]$data]]))
  fits[[m]] <- pm_fit(specs[[m]]$f, cohorts[[specs[[m]]$data]], v3_n_threads)
  attr(fits[[m]], "v3_cohort_digest") <- v3_cohort_digest(cohorts[[specs[[m]]$data]])
  saveRDS(fits[[m]], file.path(mod_dir, paste0(m, ".rds")))
  ck$add("2 fits", paste(m, ": fitted to the v3 cohort (N, outcome, age, profile row by row)"), TRUE,
         nrow(fits[[m]]$model) == nrow(cohorts[[specs[[m]]$data]]) && identical(as.integer(fits[[m]]$y), cohorts[[specs[[m]]$data]]$y) &&
           identical(fits[[m]]$model$core_profile, cohorts[[specs[[m]]$data]]$core_profile))
  ck$add("2 fits", paste(m, ": formula as specified"), TRUE, v3_same_formula(fits[[m]], specs[[m]]$f))
}
ck$add("2 fits", "Primary formulas identical to the validated v2 specifications", TRUE,
       identical(v3_formulas$hosp_H2, primary_models$hospitalisation_H2$formula) &&
         identical(v3_formulas$death_H0_log, primary_models_v2$mortality_H0_84d$formula))

## ============================================================
## 2.3 Diagnostics
## ============================================================
log93("diagnostics")
diag <- purrr::imap_dfr(fits, function(f, m) v3_fit_diag(f, m) |>
                          dplyr::mutate(role = specs[[m]]$role, age_scale = specs[[m]]$scale, cohort = specs[[m]]$data))
diag <- diag |> dplyr::group_by(cohort) |> dplyr::mutate(delta_aic_vs_primary = aic - aic[role == "primary"]) |> dplyr::ungroup()
readr::write_csv(diag, file.path(dg_dir, "2_3a_model_diagnostics.csv"))
## Known benign warnings: platform (no OpenMP in this R build: single-threaded
## computation) and, for H2-type models, the intended pairing of a common age
## smooth with factor-smooth profile deviations of the same variable.
benign <- c("openMP not available: single threaded computation only", "model has repeated 1-d smooths of same variable.")
diag$unexpected_warnings <- vapply(fits[diag$model_id], function(f) sum(!(unique(f$audit_warnings) %in% benign)), numeric(1))
readr::write_csv(diag, file.path(dg_dir, "2_3a_model_diagnostics.csv"))
for (m in names(specs)[1:2]) {
  dr <- diag[diag$model_id == m, ]
  ck$add("2.3 adequacy", paste(m, ": converged, no unexpected fitting warnings, all coefficients estimated"), "TRUE 0 FALSE",
         paste(dr$converged, dr$unexpected_warnings, dr$any_coef_na))
  ck$add("2.3 adequacy", paste(m, ": unconditional covariance positive definite"), TRUE, dr$vcov_positive_definite)
}
if (!all(diag$converged[diag$role == "primary"]) || !all(diag$vcov_positive_definite[diag$role == "primary"]))
  stop("A primary model failed convergence or covariance validity - stop and review before any change")
## Comparison with the v2 fits of the same specifications (information).
v2diag <- tryCatch(readr::read_csv(file.path(hist_dirs[["v2"]], "MODEL_PROVENANCE.csv"), show_col_types = FALSE) |>
                     dplyr::filter(model_id %in% c("PRIMARY_hospitalisation_H2", "PRIMARY_mortality_H0_84d")) |>
                     dplyr::select(model_id, fit_n, fit_events, aic, total_edf), error = function(e) NULL)
if (!is.null(v2diag)) readr::write_csv(v2diag, file.path(dg_dir, "2_3a_v2_primary_fit_summary_reference.csv"))

## Smooth-term table (EDF, reference df, p) for every fit.
smooth_tab <- purrr::imap_dfr(fits, function(f, m) {
  st <- summary(f)$s.table
  tibble::tibble(model_id = m, term = rownames(st), edf = st[, "edf"], ref_df = st[, "Ref.df"], p_value = st[, ncol(st)])
})
readr::write_csv(smooth_tab, file.path(dg_dir, "2_3b_smooth_terms.csv"))
## Conditional profile odds ratios (parametric terms) by age scale: does the scale change the profile associations?
coef_cmp <- purrr::imap_dfr(fits, function(f, m) {
  b <- stats::coef(f); V <- stats::vcov(f, unconditional = TRUE); i <- grep("^core_profile", names(b))
  tibble::tibble(model_id = m, term = sub("core_profile", "", names(b)[i]), log_or = b[i], se = sqrt(diag(V)[i]),
                 conditional_or = exp(b[i]), or_lo = exp(b[i] - 1.96 * sqrt(diag(V)[i])), or_hi = exp(b[i] + 1.96 * sqrt(diag(V)[i])))
}) |> dplyr::mutate(outcome = ifelse(grepl("^hosp", model_id), "hosp", "death84")) |>
  dplyr::group_by(outcome, term) |>
  dplyr::mutate(ratio_to_primary = conditional_or / conditional_or[model_id %in% names(specs)[1:2]]) |> dplyr::ungroup()
readr::write_csv(coef_cmp, file.path(dg_dir, "2_3c_conditional_profile_or_by_age_scale.csv"))
## Note: for H2 the parametric profile term is the profile effect at the
## centring of the profile deviation smooths, not an age-averaged effect.

## ---- Calibration --------------------------------------------------------------------
log93("calibration")
cal_in <- purrr::imap(fits, function(f, m) {
  d <- cohorts[[specs[[m]]$data]]
  tibble::tibble(y = d$y, p = as.numeric(stats::fitted(f)), age_group = d$age_group_v3, fine = cut_fine_v3(d$age_years),
                 core_profile = d$core_profile, sex = d$sex, year = d$year)
})
calib <- purrr::imap_dfr(cal_in, function(d, m) dplyr::bind_rows(
  v3_oe_tab(dplyr::mutate(d, all = "All"), "all") |> dplyr::rename(bin = all) |> dplyr::mutate(binning = "Overall"),
  v3_oe_tab(d, "age_group") |> dplyr::rename(bin = age_group) |> dplyr::mutate(binning = "Six age groups"),
  v3_oe_tab(d, "fine") |> dplyr::rename(bin = fine) |> dplyr::mutate(binning = "Fine age bands"),
  v3_oe_tab(d, "core_profile") |> dplyr::rename(bin = core_profile) |> dplyr::mutate(binning = "Profile"),
  v3_oe_tab(d, c("core_profile", "age_group")) |> dplyr::mutate(bin = paste(core_profile, age_group, sep = " | "), binning = "Profile x age group") |>
    dplyr::select(-core_profile, -age_group),
  v3_oe_tab(d, "sex") |> dplyr::rename(bin = sex) |> dplyr::mutate(binning = "Sex"),
  v3_oe_tab(d, "year") |> dplyr::rename(bin = year) |> dplyr::mutate(binning = "Year")) |>
    dplyr::mutate(model_id = m, bin = as.character(bin), .before = 1))
readr::write_csv(calib, file.path(dg_dir, "2_3d_calibration_observed_vs_expected.csv"))
for (m in names(fits))
  ck$add("2.3 calibration", paste(m, ": total observed = total expected (rel. < 1e-6)"), TRUE,
         abs(sum(cal_in[[m]]$y) / sum(cal_in[[m]]$p) - 1) < 1e-6)
## Global tests (Poisson chi-square): fine age bands; profile; profile x age cells with expected >= 5.
gof <- calib |> dplyr::filter(binning %in% c("Fine age bands", "Six age groups", "Profile", "Profile x age group", "Year")) |>
  dplyr::filter(binning != "Profile x age group" | expected >= 5) |>
  dplyr::group_by(model_id, binning) |>
  dplyr::summarise(chi2 = sum((observed - expected)^2 / expected), df = dplyr::n(),
                   min_o_e = min(o_e_ratio), max_o_e = max(o_e_ratio), n_bins_ci_excludes_1 = sum(!o_e_ci_includes_1)) |>
  dplyr::ungroup() |> dplyr::mutate(p_value = stats::pchisq(chi2, df, lower.tail = FALSE))
readr::write_csv(gof, file.path(dg_dir, "2_3e_calibration_global_tests.csv"))

## ---- Smooths and profile-specific deviations ----------------------------------------
log93("smooths and age curves")
ages <- seq(1, 100, by = 0.5)
ref_nd <- function(f, prof) {
  nd <- data.frame(age_years = ages, log_age = log1p(ages), core_profile = factor(prof, levels = core_profile_levels),
                   sex = factor("female", levels = c("female", "male")),
                   year = factor(levels(f$model$year)[1], levels = levels(f$model$year)),
                   uf_residence = factor(levels(f$model$uf_residence)[1], levels = levels(f$model$uf_residence)))
  nd
}
term_curve <- function(f, m, term_pat, prof = "None") {
  nd <- ref_nd(f, prof)
  pr <- stats::predict(f, newdata = nd, type = "terms", se.fit = TRUE)
  j <- grep(term_pat, colnames(pr$fit), fixed = TRUE)
  tibble::tibble(model_id = m, core_profile = prof, age_years = ages, term = colnames(pr$fit)[j],
                 fit = pr$fit[, j], lo = pr$fit[, j] - 1.96 * pr$se.fit[, j], hi = pr$fit[, j] + 1.96 * pr$se.fit[, j])
}
sm <- dplyr::bind_rows(
  purrr::map_dfr(names(fits), function(m) {
    f <- fits[[m]]; tl <- attr(stats::terms(f), "term.labels")
    common <- if (grepl("log_age", specs[[m]]$f)) "s(log_age)" else "s(age_years)"
    out <- term_curve(f, m, common)
    if (grepl("bs = 'fs'", specs[[m]]$f)) {
      fsn <- if (grepl("log_age", specs[[m]]$f)) "s(log_age,core_profile)" else "s(age_years,core_profile)"
      out <- dplyr::bind_rows(out, purrr::map_dfr(core_profile_levels, function(p) term_curve(f, m, fsn, p)))
    }
    out
  }))
readr::write_csv(sm, file.path(dg_dir, "2_3f_smooth_curves.csv"))

## Standardised risk by single year of age, per profile (observed sex x year x
## state distribution of the cohort; 1,000 draws), against observed support:
## shows where the curves are extrapolated into ages without data.
age_curves <- function(f, d, draws, ages = 1:100, block = 250) {
  strata <- dplyr::count(d, sex, year, uf_residence, name = "n"); w <- strata$n / sum(strata$n); ns <- nrow(strata); na <- length(ages)
  grid <- as.data.frame(strata[rep(seq_len(ns), times = na), c("sex", "year", "uf_residence")])
  grid$age_years <- rep(ages, each = ns); grid$log_age <- log1p(grid$age_years)
  grid$uf_residence <- factor(as.character(grid$uf_residence), levels = levels(f$model$uf_residence))
  grid$year <- factor(as.character(grid$year), levels = levels(f$model$year))
  beta <- stats::coef(f); B <- nrow(draws)
  purrr::map_dfr(core_profile_levels, function(p) {
    nd <- grid; nd$core_profile <- factor(p, levels = core_profile_levels)
    X <- stats::predict(f, newdata = nd, type = "lpmatrix")
    pt <- as.numeric(w %*% matrix(stats::plogis(as.numeric(X %*% beta)), nrow = ns))
    dr <- matrix(NA_real_, na, B)
    for (i in seq.int(1, B, by = block)) {
      idx <- i:min(i + block - 1, B)
      P <- stats::plogis(X %*% t(draws[idx, , drop = FALSE]))
      dr[, idx] <- matrix(as.numeric(w %*% matrix(P, nrow = ns)), nrow = na)
    }
    tibble::tibble(core_profile = p, age_years = ages, risk_pct = 100 * pt, lo_pct = 100 * apply(dr, 1, qq, 0.025),
                   hi_pct = 100 * apply(dr, 1, qq, 0.975))
  })
}

## ============================================================
## 2.4 Coefficient draws (4,000 per primary model)
## ============================================================
log93("coefficient draws")
draw_files <- c(hospitalisation_H2_v3 = "coefficient_draws_hospitalisation_v3.rds", mortality_H0_84d_v3 = "coefficient_draws_mortality_84d_v3.rds")
draws <- list()
for (m in names(v3_primary)) {
  bd <- pm_draw_coefs(fits[[m]], v3_B, v3_primary[[m]]$seed)
  colnames(bd) <- names(stats::coef(fits[[m]]))
  draws[[m]] <- bd
  saveRDS(list(beta_draws = bd, coef_names = names(stats::coef(fits[[m]])), seed = v3_primary[[m]]$seed, B = v3_B,
               model_id = m, formula = v3_primary[[m]]$formula, cohort_digest = v3_cohort_digest(cohorts[[v3_primary[[m]]$cohort]]),
               fit_n = nrow(fits[[m]]$model), fit_events = sum(fits[[m]]$y), method = "MASS::mvrnorm(B, coef, vcov(unconditional = TRUE))",
               created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
          file.path(est_dir, draw_files[[m]]))
  ck$add("2.4 draws", paste(m, ": 4,000 draws, finite, names = coefficients"), TRUE,
         nrow(bd) == v3_B && all(is.finite(bd)) && identical(colnames(bd), names(stats::coef(fits[[m]]))))
  ck$add("2.4 draws", paste(m, ": draw mean close to coefficients (max |z| of mean < 0.1)"), TRUE,
         max(abs(colMeans(bd) - stats::coef(fits[[m]])) / sqrt(diag(stats::vcov(fits[[m]], unconditional = TRUE)))) < 0.1)
  ck$add("2.4 draws", paste(m, ": reproducible from the recorded seed (identical regeneration)"), TRUE,
         identical(unname(pm_draw_coefs(fits[[m]], v3_B, v3_primary[[m]]$seed)), unname(bd)))
}
curves <- purrr::map_dfr(names(v3_primary), function(m) {
  age_curves(fits[[m]], cohorts[[v3_primary[[m]]$cohort]], draws[[m]][1:1000, , drop = FALSE]) |> dplyr::mutate(model_id = m, .before = 1)
})
## Observed support by single year (cases and events) for the same profiles.
obs_year <- purrr::imap_dfr(cohorts, function(d, o) d |> dplyr::mutate(age1 = pmin(floor(age_years), 100)) |>
                              dplyr::group_by(core_profile, age1) |> dplyr::summarise(n = dplyr::n(), events = sum(y)) |>
                              dplyr::ungroup() |> dplyr::mutate(cohort = o, core_profile = as.character(core_profile)))
curves <- curves |> dplyr::mutate(cohort = ifelse(grepl("^hosp", model_id), "hosp", "death84")) |>
  dplyr::left_join(dplyr::rename(obs_year, age_years = age1), by = c("cohort", "core_profile", "age_years")) |>
  dplyr::mutate(n = dplyr::coalesce(n, 0L), events = dplyr::coalesce(events, 0L))
readr::write_csv(curves, file.path(dg_dir, "2_3g_age_curves_with_observed_support.csv"))
## Extrapolation summary: target weight in ages where the profile has no / few observations (per single year, +-2 years).
w_age <- purrr::imap_dfr(cohorts, function(d, o) d |> dplyr::mutate(age1 = pmin(floor(age_years), 100)) |> dplyr::count(age1, name = "w") |>
                           dplyr::mutate(cohort = o, w = w / sum(w)))
extrap <- curves |> dplyr::group_by(model_id, cohort, core_profile) |> dplyr::arrange(age_years, .by_group = TRUE) |>
  dplyr::mutate(n_pm2 = as.numeric(stats::filter(n, rep(1, 5), sides = 2))) |> dplyr::ungroup() |>
  dplyr::mutate(n_pm2 = dplyr::coalesce(n_pm2, as.numeric(n))) |>
  dplyr::left_join(dplyr::rename(w_age, age_years = age1), by = c("cohort", "age_years")) |>
  dplyr::group_by(model_id, cohort, core_profile) |>
  dplyr::summarise(target_weight_ages_no_cases_pm2y = sum(w[n_pm2 == 0], na.rm = TRUE),
                   target_weight_ages_lt10_cases_pm2y = sum(w[n_pm2 < 10], na.rm = TRUE),
                   youngest_age_with_case = min(age_years[n > 0]), youngest_age_with_event = suppressWarnings(min(age_years[events > 0]))) |>
  dplyr::ungroup()
readr::write_csv(extrap, file.path(dg_dir, "2_3h_extrapolation_summary.csv"))

## ---- Diagnostic figures ----------------------------------------------------------------
txt <- 9
th <- theme_classic(base_size = txt, base_family = "Arial") +
  theme(plot.title = element_text(face = "bold", size = txt + 1), plot.title.position = "plot",
        strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.title = element_blank(),
        panel.grid.major.y = element_line(colour = "#ECECEC", linewidth = 0.25))
prof_cols <- c(None = "#4D4D4D", DM = "#1B6CA8", HTN = "#C8553D", CKD = "#2A9D8F", `DM+HTN` = "#7B2D8E", `DM+CKD` = "#E9A23B",
               `HTN+CKD` = "#B5838D", `DM+HTN+CKD` = "#111D25")
lab_m <- c(hospitalisation_H2_v3 = "Hospitalisation H2 (age)", hospitalisation_H2_log_v3 = "Hospitalisation H2 (log(1 + age))",
           mortality_H0_84d_v3 = "Death 84 d H0 (log(1 + age))", mortality_H0_84d_age_v3 = "Death 84 d H0 (age)")
cal_plot <- calib |> dplyr::filter(binning == "Fine age bands") |>
  dplyr::mutate(bin = factor(bin, levels = v3_fine_labels), model = factor(lab_m[model_id], levels = lab_m)) |>
  ggplot(aes(bin, o_e_ratio)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "#8C8C8C") +
  geom_pointrange(aes(ymin = o_e_lo95, ymax = o_e_hi95), size = 0.25, colour = "#1B6CA8") +
  facet_wrap(~model, nrow = 1) + scale_y_log10() +
  labs(x = NULL, y = "Observed / expected (95% CI)", title = "A  Calibration by fine age band (v3 cohorts)") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = txt - 2))
cal_prof <- calib |> dplyr::filter(binning == "Profile") |>
  dplyr::mutate(bin = factor(bin, levels = core_profile_levels), model = factor(lab_m[model_id], levels = lab_m)) |>
  ggplot(aes(bin, o_e_ratio)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "#8C8C8C") +
  geom_pointrange(aes(ymin = o_e_lo95, ymax = o_e_hi95), size = 0.25, colour = "#C8553D") +
  facet_wrap(~model, nrow = 1) + scale_y_log10() +
  labs(x = NULL, y = "Observed / expected (95% CI)", title = "B  Calibration by profile") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = txt - 2))
v3_save_figure(cal_plot / cal_prof, dgf_dir, "SF_v3_Model_Calibration", 260, 170)
sm_plot <- sm |> dplyr::filter(model_id %in% names(v3_primary) | model_id == "mortality_H0_84d_age_v3") |>
  dplyr::mutate(kind = ifelse(grepl("core_profile", term), "Profile-specific deviation (H2)", "Common age smooth"),
                model = lab_m[model_id]) |>
  ggplot(aes(age_years, fit, colour = core_profile, fill = core_profile)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.5) +
  facet_wrap(~ model + kind, scales = "free_y", nrow = 1) + scale_colour_manual(values = prof_cols) + scale_fill_manual(values = prof_cols) +
  labs(x = "Age (years)", y = "Partial effect (log-odds)", title = "Age smooths and profile-specific deviations (v3 fits)") + th
v3_save_figure(sm_plot, dgf_dir, "SF_v3_Model_Smooths", 260, 95)
cur_plot <- curves |> dplyr::mutate(model = lab_m[model_id], core_profile = factor(core_profile, levels = core_profile_levels),
                                    supported = n > 0) |>
  ggplot(aes(age_years, risk_pct)) + geom_ribbon(aes(ymin = lo_pct, ymax = hi_pct), fill = "#C9D6DE") +
  geom_line(colour = "#1B6CA8", linewidth = 0.5) +
  geom_rug(data = function(x) dplyr::filter(x, n > 0), sides = "b", colour = "#C8553D", linewidth = 0.3, alpha = 0.7) +
  facet_grid(model ~ core_profile, scales = "free_y") + scale_y_log10() +
  labs(x = "Age (years)", y = "Standardised risk (%, log scale; 95% interval, 1,000 draws)",
       title = "Single-year age curves by profile; rug = ages with at least one observed case") +
  th + theme(axis.text = element_text(size = txt - 2.5))
v3_save_figure(cur_plot, dgf_dir, "SF_v3_Age_Curves_Extrapolation", 280, 120)

## ============================================================
## Provenance and validation
## ============================================================
prov <- purrr::imap_dfr(fits, function(f, m) tibble::tibble(
  model_id = m, role = specs[[m]]$role, outcome = specs[[m]]$data, formula = specs[[m]]$f, age_scale = specs[[m]]$scale,
  fit_n = nrow(f$model), fit_events = sum(f$y), cohort_digest = attr(f, "v3_cohort_digest"),
  draws = if (m %in% names(v3_primary)) v3_B else 0L, draw_seed = if (m %in% names(v3_primary)) v3_primary[[m]]$seed else NA,
  model_object = file.path(mod_dir, paste0(m, ".rds")), git_ignored = TRUE, fit_seconds = f$audit_seconds,
  dataset_md5 = unname(tools::md5sum(v3_data_path)), flags_md5 = unname(tools::md5sum(v3_flags_path)),
  r_version = R.version.string, mgcv_version = as.character(utils::packageVersion("mgcv")), run_date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")))
readr::write_csv(prov, file.path(mod_dir, "model_provenance_93.csv"))
print(as.data.frame(diag[, c("model_id", "converged", "n_warnings", "aic", "total_edf", "smooth_edf", "k_index", "k_check_p",
                             "vcov_positive_definite", "delta_aic_vs_primary")]))
print(as.data.frame(gof), digits = 3)
print(as.data.frame(coef_cmp[, c("model_id", "term", "conditional_or", "ratio_to_primary")]), digits = 3)
print(as.data.frame(extrap), digits = 3)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_93.txt"))
ck$write()
log93("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
