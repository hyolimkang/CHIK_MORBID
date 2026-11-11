# ---------------------------------------------------------------------------
# 74_all_seven_yes_verification.R
#
# Independent verification of the all-seven-"yes" data-quality sensitivity
# analysis (scripts 71-73). Cohorts, flag and profiles are re-derived from the
# cleaned file with separate base-R code; every reported estimate is
# recomputed from the saved draws; figures and tables are re-checked against
# the estimate files; protected files are re-hashed.
#
#  1 original cohorts            2-4 exclusion counts and events
#  5 no other record excluded    6 eight-profile assignment
#  7-8 formulas, no added covariates   9 identical targets (B, C)
#  10 valid probabilities        11-12 RR / RD / CI recomputation
#  13 overall = weighted age-specific (point and draws)
#  14 figure = table = estimates 15 seeds and versions  16 protected files
# Output: validation/verification_checks.csv. Stops on any failed required check.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(mgcv)
})
source("02_Script/all_seven_yes_functions.R")
vdir <- file.path(dq_dir, "validation"); res <- list(); tol <- 1e-10
v <- function(n, check, pass, detail = "", required = TRUE)
  res[[length(res) + 1]] <<- tibble::tibble(item = n, check = check, required = required, pass = isTRUE(pass),
                                           detail = paste(as.character(detail), collapse = "; "))
rdc <- function(...) readr::read_csv(file.path(dq_dir, ...), show_col_types = FALSE)
q7 <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE, type = 7))
oc <- c("hosp", "death"); pid <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
rid <- c(hosp = "H2_restricted_all7", death = "H0_restricted_all7")
pfit <- list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
             death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
rfit <- lapply(rid, function(id) readRDS(file.path(dq_dir, "models", paste0(id, ".rds"))))
std <- readRDS(file.path(dq_dir, "models", "standardised_risk_draws_ABC.rds"))

## ---- Independent cohort derivation (base R) ------------------------------------------
ind <- readRDS(nc_data_path)
yr <- as.integer(format(as.Date(ind$event_date), "%Y"))
yn <- function(x) !is.na(x) & x %in% c("no", "yes")
el <- (ind$is_confirmed_chik %in% TRUE) & !is.na(yr) & yr >= 2017 & !is.na(ind$age_years) & ind$age_years >= 0 &
  ind$age_years <= 100 & ind$sex %in% c("male", "female") & yn(ind$diabetes) & yn(ind$hypertension) & yn(ind$renal_disease)
yes_mat <- sapply(seven_vars, function(x) { z <- ind[[x]]; !is.na(z) & z == "yes" })
flag <- rowSums(yes_mat) == 7
lookup <- c(`000` = "None", `100` = "DM", `010` = "HTN", `001` = "CKD", `110` = "DM+HTN", `101` = "DM+CKD", `011` = "HTN+CKD", `111` = "DM+HTN+CKD")
prof <- unname(lookup[paste0(as.integer(ind$diabetes %in% "yes"), as.integer(ind$hypertension %in% "yes"), as.integer(ind$renal_disease %in% "yes"))])
sets <- list(hosp = el & yn(ind$hospitalised), death = el & !is.na(ind$died_from_chik))
yv <- list(hosp = as.integer(ind$hospitalised == "yes"), death = as.integer(ind$died_from_chik %in% TRUE))

v(1, "Core-3 eligible cohort N = 1,074,796", sum(el) == expected_counts$eligible, sum(el))
v(2, "Core-3 eligible all-seven-yes records removed = 875", sum(flag & el) == 875, sum(flag & el))
v(2, "All-seven-yes in cleaned file = 1,540; confirmed = 877", sum(flag) == 1540 && sum(flag & ind$is_confirmed_chik %in% TRUE) == 877,
  paste(sum(flag), sum(flag & ind$is_confirmed_chik %in% TRUE)))
for (o in oc) {
  s <- sets[[o]]; mf <- pfit[[o]]$model; rf <- rfit[[o]]$model; f_o <- flag[s]
  v(1, paste("Primary cohort reconstructed row by row (y, profile, age, sex, year, state):", o),
    nrow(mf) == sum(s) && identical(as.integer(mf$y), yv[[o]][s]) && identical(as.character(mf$core_profile), prof[s]) &&
      identical(as.numeric(mf$age_years), as.numeric(ind$age_years[s])) && identical(as.character(mf$sex), ind$sex[s]) &&
      identical(as.character(mf$year), as.character(yr[s])) && identical(as.character(mf$uf_residence), as.character(ind$uf_residence[s])))
  exp_n <- c(hosp = 621, death = 796)[[o]]; exp_e <- c(hosp = 21, death = 0)[[o]]
  v(3, paste("Records removed:", o, "=", exp_n), sum(f_o) == exp_n, sum(f_o))
  v(4, paste("Events removed and retained:", o), sum(yv[[o]][s][f_o]) == exp_e &&
      sum(rfit[[o]]$y) == c(hosp = 25342, death = 1050)[[o]] && nrow(rf) == c(hosp = 775451, death = 983151)[[o]],
    paste(sum(yv[[o]][s][f_o]), "removed;", nrow(rf), "patients,", sum(rfit[[o]]$y), "events retained"))
  keep <- !f_o
  v(5, paste("Restricted model frame = primary frame minus flagged rows only, row by row:", o),
    nrow(rf) == sum(keep) && all(sapply(c("y", "core_profile", "sex", "year", "uf_residence", "age_years"),
                                        function(x) identical(as.character(rf[[x]]), as.character(mf[[x]][keep])))))
  v(5, paste("Excluded rows are exactly those with all seven fields 'yes' (none with 5-6 'yes' or four non-core only):", o),
    all(rowSums(yes_mat[s, , drop = FALSE])[f_o] == 7) && !any(rowSums(yes_mat[s, , drop = FALSE])[keep] == 7),
    sprintf("retained with 5-6 'yes': %d; retained with all four non-core 'yes': %d",
            sum(rowSums(yes_mat[s, , drop = FALSE])[keep] %in% 5:6), sum(rowSums(yes_mat[s, 4:7, drop = FALSE])[keep] == 4)))
  v(6, paste("Eight profiles, independent derivation = model-frame profile (restricted):", o),
    identical(as.character(rf$core_profile), prof[s][keep]) && identical(levels(rf$core_profile), core_profile_levels) &&
      length(unique(prof[s][keep])) == 8)
  ## 7-8 formulas
  dep <- function(f) paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = "")
  v(8, paste("Restricted formula identical to primary", ifelse(o == "hosp", "H2", "H0"), ":", o),
    identical(dep(formula(rfit[[o]])), dep(primary_models[[pid[[o]]]]$formula)) && identical(dep(formula(rfit[[o]])), dep(formula(pfit[[o]]))))
  v(7, paste("No non-core covariate in restricted model:", o), !any(noncore_vars %in% all.vars(formula(rfit[[o]]))) &&
      identical(names(coef(rfit[[o]])), names(coef(pfit[[o]]))))
  v(8, paste("bam, binomial logit, fREML, discrete; converged; covariance PD:", o),
    inherits(rfit[[o]], "bam") && rfit[[o]]$family$link == "logit" && rfit[[o]]$method == "fREML" && isTRUE(rfit[[o]]$call$discrete) &&
      isTRUE(rfit[[o]]$converged) && min(eigen(vcov(rfit[[o]], unconditional = TRUE), symmetric = TRUE, only.values = TRUE)$values) > 0)
  ## 9 same target for B and C, equal to the restricted cohort
  cb <- dplyr::count(rf, age_years, sex, year, uf_residence)
  sb <- std[[paste0(o, "_B")]]; sc <- std[[paste0(o, "_C")]]
  v(9, paste("B and C standardised over the same target = restricted cohort (N, combinations, age-group sizes):", o),
    sb$n_target == nrow(rf) && sc$n_target == nrow(rf) && sb$n_combos == nrow(cb) && sc$n_combos == nrow(cb) &&
      identical(sb$n_age, sc$n_age) && all(sb$n_age == as.numeric(table(cut_age(rf$age_years)))),
    paste(nrow(cb), "combinations"))
}
v(15, "Restricted-model draws: 4,000, seeds 7211/7212 recorded; B uses primary saved draws (seeds 6201/6202)", {
  dp <- rdc("validation", "coefficient_draw_provenance.csv")
  all(dp$n_draws == 4000) && setequal(dp$seed, c(6201, 6202, 7211, 7212)) &&
    all(sapply(oc, function(o) { d <- readRDS(file.path(dq_dir, "models", paste0("coefficient_draws_", rid[[o]], ".rds")))
      nrow(d$beta_draws) == 4000 && identical(d$coef_names, names(coef(rfit[[o]]))) }))
})
rm(ind, yes_mat); invisible(gc())

## ---- 10-13 estimates from draws -------------------------------------------------
ov <- rdc("estimates", "overall_risks_RRs_ABC.csv"); ag <- rdc("estimates", "age_specific_risks_RRs_ABC.csv")
cn <- rdc("estimates", "within_count_contrasts_ABC.csv")
for (k in names(std)) {
  o <- sub("_[ABC]$", "", k); m <- sub("^.*_", "", k); s <- std[[k]]
  v(10, paste("All standardised risks (overall and age-specific, every draw) finite and in (0, 1):", k),
    all(is.finite(s$draws)) && all(s$draws > 0 & s$draws < 1) && all(is.finite(s$draws_age)) && all(s$draws_age > 0 & s$draws_age < 1))
  e <- ov[ov$outcome_code == o & ov$model_id == m, ]; e <- e[match(names(s$point), e$core_profile), ]
  rr_d <- s$draws / s$draws[, "None"]
  v(11, paste("Risk, RR = risk/risk(None), RD vs None reproduce the draws:", k),
    max(abs(c(e$risk - s$point, e$rr - s$point / s$point[["None"]], e$rd_vs_none_pp - 100 * (s$point - s$point[["None"]])))) < tol)
  v(12, paste("Risk, RR and RD intervals = draw quantiles:", k),
    max(abs(c(e$risk_lower - apply(s$draws, 2, q7, 0.025), e$risk_upper - apply(s$draws, 2, q7, 0.975),
              e$rr_lower - apply(rr_d, 2, q7, 0.025), e$rr_upper - apply(rr_d, 2, q7, 0.975),
              e$rd_vs_none_upper_pp - apply(100 * (s$draws - s$draws[, "None"]), 2, q7, 0.975)))) < tol)
  c_k <- cn[cn$outcome_code == o & cn$model_id == m, ]
  rd_d <- mapply(function(a, b) 100 * (s$draws[, a] - s$draws[, b]), c_k$profile_a, c_k$profile_b)
  rrc <- mapply(function(a, b) s$draws[, a] / s$draws[, b], c_k$profile_a, c_k$profile_b)
  v(12, paste("Within-count RD and contrast-RR intervals from paired draws (RR CI not collapsed):", k),
    max(abs(c(c_k$rd_pp - 100 * (s$point[c_k$profile_a] - s$point[c_k$profile_b]), c_k$rd_lower_pp - apply(rd_d, 2, q7, 0.025),
              c_k$rd_upper_simult_pp - apply(rd_d, 2, q7, 1 - 0.05 / 12), c_k$rr_contrast_lower - apply(rrc, 2, q7, 0.025),
              c_k$rr_contrast_upper - apply(rrc, 2, q7, 0.975)))) < tol && all(c_k$rr_contrast_lower < c_k$rr_contrast) &&
      all(c_k$rr_contrast_upper > c_k$rr_contrast))
  a_k <- ag[ag$outcome_code == o & ag$model_id == m, ]
  v(11, paste("Age-specific risks and RRs reproduce draws:", k),
    max(abs(c(a_k$std_risk_pct - 100 * s$point_age[cbind(a_k$age_group, a_k$core_profile)],
              a_k$rr - (s$point_age[cbind(a_k$age_group, a_k$core_profile)] / s$point_age[cbind(a_k$age_group, "None")]),
              a_k$std_risk_upper_pct - 100 * mapply(function(g, p) q7(s$draws_age[, g, p], 0.975), a_k$age_group, a_k$core_profile)))) < tol)
  wa <- s$n_age / s$n_target
  v(13, paste("Overall = target-weighted mean of age-specific risks (point and all draws):", k),
    max(abs(s$point - colSums(s$point_age * wa))) < 1e-12 && max(abs(s$draws - apply(s$draws_age, c(1, 3), function(z) sum(z * wa)))) < 1e-12)
}
pr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
jA <- dplyr::inner_join(ov[ov$model_id == "A", ], pr, by = c("outcome", "core_profile"), suffix = c("", "_p"))
v(11, "Comparison A equals the canonical primary estimates (RR and CI)", nrow(jA) == 16 &&
    max(abs(c(jA$rr - jA$rr_p, jA$rr_lower - jA$rr_lower_p, jA$rr_upper - jA$rr_upper_p))) < tol)
w <- rdc("estimates", "comparison_overall_ABC.csv")
v(11, "Between-model changes computed with the stated denominators; no interval reported for them",
  max(abs(w$rr_pct_change_C_vs_A_overall - 100 * (w$rr_C / w$rr_A - 1))) < tol &&
    max(abs(w$rr_pct_change_C_vs_B_refit - 100 * (w$rr_C / w$rr_B - 1))) < tol &&
    !any(grepl("(change|diff).*(lower|upper)", names(w))))

## ---- 14 figures = tables = estimates ------------------------------------------------
fd <- file.path(dq_dir, "figures"); td <- file.path(dq_dir, "tables")
f23 <- readr::read_csv(file.path(fd, "DQ_Figure2_3_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(ov |> dplyr::select(outcome_code, model = model_id, core_profile, rr_e = rr, rr_lower_e = rr_lower, risk_e = risk),
                    by = c("outcome_code", "model", "core_profile"))
v(14, "DQ Figures 2-3 values = estimate file (48 points)", nrow(f23) == 48 &&
    max(abs(c(f23$rr - f23$rr_e, f23$rr_lower - f23$rr_lower_e, f23$risk_pct - 100 * f23$risk_e))) < tol)
f4 <- readr::read_csv(file.path(fd, "DQ_Figure4_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(cn |> dplyr::select(outcome_code, model = model_id, profile_a, profile_b, rd_e = rd_pp, rdu_e = rd_upper_pp),
                    by = c("outcome_code", "model", "profile_a", "profile_b"))
v(14, "DQ Figure 4 values = estimate file (24 points)", nrow(f4) == 24 && max(abs(c(f4$rd_pp - f4$rd_e, f4$rd_upper_pp - f4$rdu_e))) < tol)
f5 <- readr::read_csv(file.path(fd, "DQ_Figure5_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(ag |> dplyr::select(outcome_code, model = model_id, age_group, core_profile, r_e = std_risk_pct, l_e = std_risk_lower_pct,
                                        n_e = n_events), by = c("outcome_code", "model", "age_group", "core_profile"))
v(14, "DQ Figure 5 values and support counts = estimate file (160 cells)", nrow(f5) == 160 &&
    max(abs(c(f5$std_risk_pct - f5$r_e, f5$std_risk_lower_pct - f5$l_e))) < tol && all(f5$n_events == f5$n_e))
t2 <- readr::read_csv(file.path(td, "DQ_Table2_overall_risks_RRs.csv"), show_col_types = FALSE)
j2 <- dplyr::inner_join(t2 |> dplyr::select(outcome_code, core_profile, rr_C, risk_A, n_events_C),
                        ov |> dplyr::filter(model_id == "C") |> dplyr::select(outcome_code, core_profile, rr, n_events), by = c("outcome_code", "core_profile"))
v(14, "DQ Table 2 = estimate file", nrow(j2) == 16 && max(abs(j2$rr_C - j2$rr)) < tol && all(j2$n_events_C == j2$n_events))
t3 <- readr::read_csv(file.path(td, "DQ_Table3_within_count_contrasts.csv"), show_col_types = FALSE)
j3 <- dplyr::inner_join(t3 |> dplyr::select(outcome_code, profile_a, profile_b, rd_pp_C, rr_contrast_upper_A),
                        cn |> dplyr::filter(model_id == "C") |> dplyr::select(outcome_code, profile_a, profile_b, rd_pp), by = c("outcome_code", "profile_a", "profile_b"))
v(14, "DQ Table 3 = estimate file", nrow(j3) == 12 && max(abs(j3$rd_pp_C - j3$rd_pp)) < tol)
t4 <- readr::read_csv(file.path(td, "DQ_Table4_age_specific.csv"), show_col_types = FALSE)
v(14, "DQ Table 4 covers 2 outcomes x 5 age groups x 8 profiles", nrow(t4) == 80)
fc <- rdc("validation", "figure_table_consistency.csv")
v(14, "Script 73 figure-table checks passed", all(fc$pass))
stems <- c("DQ_Figure1_cohort_restriction", "DQ_Figure2_overall_RR", "DQ_Figure3_absolute_risk", "DQ_Figure4_within_count_RD",
           "DQ_Figure5_age_specific_risks", "DQ_Figure6_diagnostic_age_curves")
v(14, "Every figure exists as PDF, SVG and PNG", all(file.exists(file.path(fd, paste0(rep(stems, each = 3), c(".pdf", ".svg", ".png"))))))
tabs <- c("DQ_Table1_cohort_restriction", "DQ_Table2_overall_risks_RRs", "DQ_Table3_within_count_contrasts", "DQ_Table4_age_specific",
          "DQ_Table5_model_fit_and_checks")
v(14, "Every table exists as CSV, XLSX and DOCX", all(file.exists(file.path(td, paste0(rep(tabs, each = 3), c(".csv", ".xlsx", ".docx"))))))

## ---- 15 provenance ----------------------------------------------------------------------
pv <- rdc("validation", "model_provenance_restricted.csv")
v(15, "Provenance records formula, seeds, draws, data md5, R and package versions",
  nrow(pv) == 2 && all(pv$coefficient_draws == 4000) && setequal(pv$draw_seed, c(7211, 7212)) &&
    all(pv$dataset_md5 == unname(tools::md5sum(nc_data_path))) && all(nzchar(pv$package_versions)) && all(grepl("R version", pv$r_version)))
dg <- rdc("validation", "model_diagnostics_primary_vs_restricted.csv")
w_r <- unique(unlist(strsplit(dg$warnings[dg$model_id %in% rid & !is.na(dg$warnings)], " | ", fixed = TRUE)))
v(15, "Only the documented H2 warning (repeated 1-d smooths of age); none for H0", all(w_r %in% "model has repeated 1-d smooths of same variable.") &&
    dg$n_warnings[dg$model_id == rid[["death"]]] == 0, paste(w_r, collapse = " | "))

## ---- 16 protected files ---------------------------------------------------------------------
before <- readr::read_csv(file.path(vdir, "protected_files_md5_before.csv"), col_types = readr::cols(.default = "c")) |>
  dplyr::mutate(bytes = as.numeric(bytes))
now <- dq_md5(dq_protected_files()) |> dplyr::mutate(bytes = as.numeric(bytes))
jm <- dplyr::full_join(before, now, by = "file", suffix = c("_b", "_n"))
both <- !is.na(jm$md5_b) & !is.na(jm$md5_n)
same <- ifelse(both, jm$md5_b == jm$md5_n, !is.na(jm$bytes_b) & !is.na(jm$bytes_n) & jm$bytes_b == jm$bytes_n & jm$modified_b == jm$modified_n)
v(16, "Primary outputs/scripts, cleaned data, raw SINAN files and the non-core analysis unchanged since script 71 started",
  all(same), if (all(same)) paste(nrow(jm), "files unchanged", if (any(!both)) paste0("(size+mtime for locked: ", paste(basename(jm$file[!both]), collapse = ", "), ")") else "")
  else paste("CHANGED:", paste(jm$file[!same], collapse = ", ")))
v(16, "No file written into the primary or non-core output folders", {
  b <- before$file; n <- now$file; length(setdiff(n, b)) == 0 })
v(16, "Patient-level models and draws are git-ignored", file.exists(file.path(dq_dir, "models", ".gitignore")) &&
    any(grepl("\\*\\.rds", readLines(file.path(dq_dir, "models", ".gitignore")))))

out <- dplyr::bind_rows(res)
readr::write_csv(out, file.path(vdir, "verification_checks.csv"))
print(as.data.frame(out[, c("item", "check", "pass")]), right = FALSE)
message(sprintf("[74] required checks: %d / %d passed", sum(out$pass[out$required]), sum(out$required)))
if (!all(out$pass[out$required])) stop("Verification failed - see validation/verification_checks.csv")
