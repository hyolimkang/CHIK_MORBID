# ---------------------------------------------------------------------------
# 67_primary_models_reconstruct.R
#
# Reconstructs the two validated primary GAMs (hospitalisation_H2,
# mortality_H0; script 62) on a machine where the fitted model objects are
# absent (they embed the individual-level model frame and are git-ignored),
# so that the ORIGINAL 4,000 coefficient draws of script 62 can be reused for
# new standardisations without refitting the models in any substantive sense.
#
# Same cohort function, data, formula, family, method and settings as script
# 62. The reconstructed model is accepted only if:
#   (1) AIC, total EDF and smoothing parameters equal the validated values;
#   (2) coefficient names are identical;
#   (3) the original draws, after aligning basis sign conventions (see below),
#       reproduce the canonical overall AND age-specific 95% CIs to < 1e-9
#       (relative), and point estimates agree to < 1e-6 (relative).
#
# Basis sign alignment. Thin-plate bases are built from an eigen-decomposition
# whose eigenvector signs are arbitrary and may differ across platforms/BLAS.
# A sign flip of basis column j (X_new[, j] = -X_old[, j]) leaves every fitted
# value unchanged but flips coefficient j. The alignment vector s (+1/-1) is
# estimated by comparing the reconstructed coefficients with the mean of the
# original draws (factor-smooth columns pooled across levels by within-level
# basis position) and is then CONFIRMED by check (3): with
# draws_aligned = draws_original %*% diag(s), X_new %*% t(draws_aligned) equals
# X_old %*% t(draws_original) for every draw.
#
# Reads : 01_Data/chik_sinan_individual_2015_2025.rds
#         03_Output/primary_models_H2_H0_final/{estimates,validation}/ (read only)
# Writes: 03_Output/cache/primary_models_reconstructed/*.rds (git-ignored; contain
#           individual-level model frames - do not share)
#         03_Output/primary_models_H2_H0_revision1/reconstruction/*.csv
# Runtime: ~4 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(MASS); library(mgcv); library(dplyr); library(tibble); library(purrr); library(readr)
})
options(warn = 1)
source("02_Script/primary_models_functions.R")

rev_dir <- "03_Output/primary_models_H2_H0_revision1"
rec_dir <- file.path(rev_dir, "reconstruction")
cache_dir <- "03_Output/cache/primary_models_reconstructed"
for (d in c(rec_dir, cache_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log67 <- function(...) pm_log("67", ...)
n_threads <- max(1, min(8, parallel::detectCores() - 2))
draw_file <- c(hospitalisation_H2 = "coefficient_draws_hospitalisation.rds",
               mortality_H0 = "coefficient_draws_mortality.rds")
tol_ci <- 1e-9; tol_point <- 1e-6; tol_fit <- 1e-6

## ---- Cohorts (identical to script 62) ----
co <- pm_build_cohorts("01_Data/chik_sinan_individual_2015_2025.rds")
cohorts <- list(hosp = co$hosp, death = co$death); rm(co); invisible(gc())
stopifnot(nrow(cohorts$hosp) == expected_counts$hosp_n, sum(cohorts$hosp$y) == expected_counts$hosp_events,
          nrow(cohorts$death) == expected_counts$death_n, sum(cohorts$death$y) == expected_counts$death_events)

verif62 <- readr::read_csv(file.path(pm_dir, "validation", "primary_model_verification.csv"), show_col_types = FALSE)
canon_risk <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
canon_rr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
canon_age <- readr::read_csv(file.path(pm_dir, "supplementary", "age_specific_profile_estimates.csv"), show_col_types = FALSE)

## ---- Sign alignment ----
align_signs <- function(fit, draws) {
  b <- coef(fit); mu <- colMeans(draws); se <- apply(draws, 2, stats::sd) / sqrt(nrow(draws))
  z_same <- (b - mu) / se; z_flip <- (-b - mu) / se
  s <- rep(1, length(b)); term <- rep("parametric", length(b))
  for (sm in fit$smooth) {
    idx <- sm$first.para:sm$last.para; term[idx] <- sm$label
    if (inherits(sm, "fs.interaction")) {
      nlev <- length(sm$flev); per <- length(idx) / nlev
      stopifnot(per == round(per))
      pos <- rep(seq_len(per), times = nlev)          # columns are ordered level by level
      for (p in seq_len(per)) {
        j <- idx[pos == p]
        if (sum(z_flip[j]^2) < sum(z_same[j]^2)) s[j] <- -1
      }
    } else {
      s[idx] <- ifelse(abs(z_same[idx]) > 4 & z_flip[idx]^2 < z_same[idx]^2, -1, 1)
    }
  }
  tibble::tibble(coef = names(b), term = term, sign = s, reconstructed = unname(b), original_draw_mean = unname(mu),
                 z_unaligned = unname(z_same), z_aligned = unname((s * b - mu) / se))
}

fits <- list(); recon_checks <- list(); align_tabs <- list()
for (m in names(primary_models)) {
  o <- primary_models[[m]]$outcome
  log67("fitting %s", m)
  fit <- pm_fit(primary_models[[m]]$formula, cohorts[[o]], n_threads)
  v <- dplyr::filter(verif62, model_id == m)
  orig_sp <- as.numeric(sub(".*=", "", strsplit(v$smoothing_parameters, "; ")[[1]]))
  d <- readRDS(file.path(pm_dir, "estimates", draw_file[[m]]))
  al <- align_signs(fit, d$beta_draws)
  draws_aligned <- sweep(d$beta_draws, 2, al$sign, `*`)
  log67("standardising %s with aligned original draws", m)
  s <- pm_standardise(fit, cohorts[[o]], draws_aligned)

  ## overall vs canonical
  cr <- dplyr::filter(canon_risk, model_id == m); crr <- dplyr::filter(canon_rr, model_id == m)
  crr <- crr[match(cr$core_profile, crr$core_profile), ]
  ov <- pm_overall_table(s, m, primary_models[[m]]$outcome_label, pm_support(cohorts[[o]]))
  ov <- ov[match(cr$core_profile, ov$core_profile), ]
  rel <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
  ## age-specific vs canonical (original 5 groups)
  ca <- dplyr::filter(canon_age, model_id == m)
  ag <- pm_age_table(s, m, primary_models[[m]]$outcome_label)
  ag <- ag[match(paste(ca$age_group, ca$core_profile), paste(ag$age_group, ag$core_profile)), ]
  nonref <- ca$core_profile != "None"

  recon_checks[[m]] <- tibble::tribble(
    ~check, ~value, ~tolerance,
    "AIC relative difference vs script 62", abs(stats::AIC(fit) / v$aic - 1), tol_fit,
    "Total EDF relative difference vs script 62", abs(sum(fit$edf) / v$total_edf - 1), tol_fit,
    "Smoothing parameters relative difference (3 s.f. as recorded)", max(abs(signif(fit$sp, 3) / orig_sp - 1)), 1e-2,
    "Coefficient names identical (1 = yes)", as.numeric(!identical(names(coef(fit)), d$coef_names)), 0,
    "Parametric coefficients needing sign change (count)", sum(al$sign[al$term == "parametric"] == -1), 0,
    "max |z| reconstructed vs original draw mean, after alignment", max(abs(al$z_aligned)), 4.5,
    "Overall risk point, max relative difference", rel(ov$risk, cr$risk), tol_point,
    "Overall risk 95% CI, max relative difference", rel(c(ov$risk_lower, ov$risk_upper), c(cr$risk_lower, cr$risk_upper)), tol_ci,
    "Overall RR 95% CI, max relative difference", rel(c(ov$rr_lower, ov$rr_upper), c(crr$rr_lower, crr$rr_upper)), tol_ci,
    "Overall RD (vs None) 95% CI, max absolute difference (pp)",
      max(abs(c(ov$rd_vs_none_lower_pp, ov$rd_vs_none_upper_pp) -
                c(crr$rd_vs_none_lower_pp, crr$rd_vs_none_upper_pp))), 1e-10,
    "Age-specific (5 groups) risk point, max relative difference", rel(ag$std_risk_pct, ca$std_risk_pct), tol_point,
    "Age-specific (5 groups) risk 95% CI, max relative difference",
      rel(c(ag$std_risk_lower_pct, ag$std_risk_upper_pct), c(ca$std_risk_lower_pct, ca$std_risk_upper_pct)), tol_ci,
    "Age-specific (5 groups) RR 95% CI, max relative difference",
      rel(c(ag$rr_lower, ag$rr_upper)[c(nonref, nonref)], c(ca$rr_lower, ca$rr_upper)[c(nonref, nonref)]), tol_ci
  ) |>
    dplyr::mutate(model_id = m, pass = value <= tolerance, .before = 1)
  align_tabs[[m]] <- dplyr::mutate(al, model_id = m, .before = 1)
  fits[[m]] <- fit
  rm(s, d, draws_aligned); invisible(gc())
}
checks <- dplyr::bind_rows(recon_checks)
readr::write_csv(checks, file.path(rec_dir, "reconstruction_checks.csv"))
readr::write_csv(dplyr::bind_rows(align_tabs), file.path(rec_dir, "basis_sign_alignment.csv"))
print(as.data.frame(checks), digits = 3)
if (!all(checks$pass)) stop("Reconstruction did not reproduce the validated models - see reconstruction_checks.csv")

for (m in names(fits)) {
  fits[[m]]$basis_sign_alignment <- align_tabs[[m]]$sign
  saveRDS(fits[[m]], file.path(cache_dir, paste0(m, "_reconstructed.rds")))
}
writeLines(c(
  "# Reconstruction provenance",
  "",
  paste("- Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("- R:", R.version.string, "| mgcv", as.character(utils::packageVersion("mgcv")),
        "| MASS", as.character(utils::packageVersion("MASS"))),
  paste("- Data md5:", unname(tools::md5sum("01_Data/chik_sinan_individual_2015_2025.rds"))),
  "- Validated originals: R 4.3.3 (Windows), mgcv 1.9-1 (script 62, 2026-10-26).",
  paste("- Sign-flipped columns:", paste(sprintf("%s: %d", names(align_tabs),
                                                 vapply(align_tabs, function(a) sum(a$sign == -1), integer(1))),
                                         collapse = "; ")),
  "- Reconstructed model objects: 03_Output/cache/primary_models_reconstructed/ (git-ignored).",
  "- Use: draws_aligned <- sweep(original_draws, 2, fit$basis_sign_alignment, `*`)."),
  file.path(rec_dir, "RECONSTRUCTION_PROVENANCE.md"))
log67("done: all %d reconstruction checks passed", nrow(checks))
