# ---------------------------------------------------------------------------
# 69_noncore_adjustment_verification.R
#
# Independent verification of the non-core adjustment sensitivity analysis
# (scripts 66-68). Cohorts are re-derived from the cleaned SINAN file with
# separate base-R code (not nc_build_cohorts()); every reported RR, RD and
# interval is recomputed from the saved draws; figures and tables are
# re-checked against the estimate files; protected files are re-hashed.
#
#   A cohort reconciliation          B core-profile assignment
#   C non-core encoding              D complete-case selection and events
#   E identical samples, A vs B      F identical standardisation targets
#   G H2 / H0 implementation         H probability validity
#   I RR / RD / CI recomputation     J figure = table = estimates
#   K protected primary files        L warnings and sparse-data reliability
#   M informational observations (not pass/fail)
#
# Output: 03_Output/noncore_adjustment_sensitivity/validation/verification_checks.csv
# Stops if any required check fails.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(mgcv)
})
source("02_Script/noncore_adjustment_functions.R")
vdir <- file.path(nc_dir, "validation")
res <- list()
v <- function(section, check, pass, detail = "", required = TRUE)
  res[[length(res) + 1]] <<- tibble::tibble(section = section, check = check, required = required,
                                           pass = isTRUE(pass), detail = paste(as.character(detail), collapse = "; "))
rdc <- function(...) readr::read_csv(file.path(nc_dir, ...), show_col_types = FALSE)
tol <- 1e-10
q7 <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE, type = 7))

## ---- Load saved outputs -------------------------------------------------------
std <- readRDS(file.path(nc_dir, "estimates", "noncore_standardised_risk_draws.rds"))
overall <- rdc("estimates", "noncore_overall_standardised_risks_RRs.csv")
con <- rdc("estimates", "noncore_within_count_RDs.csv")
adjust <- rdc("estimates", "adjustment_effect_model_A_vs_B.csv")
adjust_rd <- rdc("estimates", "adjustment_effect_within_count_RDs.csv")
selection <- rdc("estimates", "selection_effect_primary_vs_model_A.csv")
diag <- rdc("validation", "model_diagnostics.csv")
ccR <- rdc("audit", "C_complete_case_retention_by_profile.csv")
prov <- rdc("validation", "model_provenance_noncore.csv")
ids <- c(hosp_A = "H2_A_complete_case", hosp_B = "H2_B_noncore_adjusted",
         death_A = "H0_A_complete_case", death_B = "H0_B_noncore_adjusted")
fits <- lapply(ids, function(id) readRDS(file.path(nc_dir, "models", paste0(id, ".rds"))))

## ============================================================
## A-D. Cohorts re-derived independently (base R)
## ============================================================
ind <- readRDS(nc_data_path)
yr <- as.integer(format(as.Date(ind$event_date), "%Y"))
yn <- function(x) x %in% c("no", "yes")
keep <- ind$is_confirmed_chik %in% TRUE & !is.na(yr) & yr >= 2017 & !is.na(ind$age_years) &
  ind$age_years >= 0 & ind$age_years <= 100 & ind$sex %in% c("male", "female") &
  yn(ind$diabetes) & yn(ind$hypertension) & yn(ind$renal_disease)
el <- ind[keep, c("age_years", "sex", "uf_residence", "diabetes", "hypertension", "renal_disease", "hospitalised",
                  "died_from_chik", noncore_vars)]
el$year <- yr[keep]
rm(ind); invisible(gc())
code <- paste0(as.integer(el$diabetes == "yes"), as.integer(el$hypertension == "yes"), as.integer(el$renal_disease == "yes"))
lookup <- c(`000` = "None", `100` = "DM", `010` = "HTN", `001` = "CKD", `110` = "DM+HTN", `101` = "DM+CKD",
            `011` = "HTN+CKD", `111` = "DM+HTN+CKD")
el$profile <- unname(lookup[code])
el$cc <- yn(el$hepatopathy) & yn(el$hematologic) & yn(el$peptic_ulcer) & yn(el$autoimmune)
coh <- list(hosp = el[yn(el$hospitalised), ], death = el[!is.na(el$died_from_chik), ])
coh$hosp$y <- as.integer(coh$hosp$hospitalised == "yes"); coh$death$y <- as.integer(coh$death$died_from_chik)

v("A", "Core-3 eligible N = 1,074,796", nrow(el) == expected_counts$eligible, nrow(el))
v("A", "Hospitalisation cohort N = 776,072 and events = 25,363",
  nrow(coh$hosp) == expected_counts$hosp_n && sum(coh$hosp$y) == expected_counts$hosp_events,
  paste(nrow(coh$hosp), sum(coh$hosp$y)))
v("A", "Mortality cohort N = 983,947 and deaths = 1,050",
  nrow(coh$death) == expected_counts$death_n && sum(coh$death$y) == expected_counts$death_events,
  paste(nrow(coh$death), sum(coh$death$y)))
psup <- readr::read_csv(file.path(pm_dir, "estimates", "profile_event_support.csv"), show_col_types = FALSE)
for (o in names(coh)) {
  tb <- table(factor(coh[[o]]$profile, levels = core_profile_levels))
  ev <- tapply(coh[[o]]$y, factor(coh[[o]]$profile, levels = core_profile_levels), sum)
  ps <- psup[psup$outcome == o, ][match(core_profile_levels, psup$core_profile[psup$outcome == o]), ]
  v("A", paste("Profile N and events equal primary profile_event_support.csv:", o),
    all(as.integer(tb) == ps$n_cases) && all(as.integer(ev) == ps$n_events))
}
recon66 <- rdc("validation", "cohort_reconciliation_66.csv"); recon67 <- rdc("validation", "cohort_reconciliation_67.csv")
v("A", "Script 66/67 reconciliation (row-by-row identity with primary model frames) all passed",
  all(recon66$pass) && all(recon67$pass), paste(sum(recon66$pass), "+", sum(recon67$pass), "checks"))
v("B", "Profile labels: exactly 8 mutually exclusive profiles, none missing", !anyNA(el$profile) && length(unique(el$profile)) == 8)

for (o in names(coh)) {
  d <- coh[[o]][coh[[o]]$cc, ]
  ka <- paste0(o, "_A"); kb <- paste0(o, "_B")
  mfa <- fits[[ka]]$model; mfb <- fits[[kb]]$model
  v("B", paste("Core profile in Model A frame = independently derived profile, row by row:", o),
    identical(as.character(mfa$core_profile), d$profile) && identical(levels(mfa$core_profile), core_profile_levels))
  v("C", paste("Non-core factors in Model B frame = raw recorded values, row by row:", o),
    all(sapply(noncore_vars, function(x) identical(as.character(mfb[[x]]), d[[x]]) && identical(levels(mfb[[x]]), c("no", "yes")))))
  v("C", paste("Non-core reference level is 'no' (coefficients are '<condition>yes'):", o),
    all(paste0(noncore_vars, "yes") %in% names(coef(fits[[kb]]))) && !any(paste0(noncore_vars, "no") %in% names(coef(fits[[kb]]))))
  n_unrec <- sum(Reduce(`|`, lapply(noncore_vars, function(x) coh[[o]][[x]] %in% "unknown" | is.na(coh[[o]][[x]]))))
  v("C", paste("Unknown/blank never coded as 'no': no such value enters Model B; excluded = patients with >= 1 unknown/blank:", o),
    all(sapply(noncore_vars, function(x) all(d[[x]] %in% c("no", "yes")))) && sum(!coh[[o]]$cc) == n_unrec &&
      nrow(mfb) == nrow(coh[[o]]) - n_unrec,
    paste(n_unrec, "patients with an unknown/blank value excluded"))
  v("D", paste("Complete-case N and events = model frames = audit table:", o),
    nrow(d) == nrow(mfa) && nrow(d) == nrow(mfb) && sum(d$y) == sum(mfa$y) &&
      nrow(d) == ccR$n_complete_case[ccR$outcome == o & ccR$core_profile == "All profiles"] &&
      sum(d$y) == ccR$events_complete_case[ccR$outcome == o & ccR$core_profile == "All profiles"],
    paste(nrow(d), "patients,", sum(d$y), "events"))
  v("D", paste("Outcome, age, sex, year, state in Model A frame = independent derivation, row by row:", o),
    identical(as.integer(mfa$y), d$y) && identical(as.numeric(mfa$age_years), as.numeric(d$age_years)) &&
      identical(as.character(mfa$sex), d$sex) && identical(as.character(mfa$year), as.character(d$year)) &&
      identical(as.character(mfa$uf_residence), as.character(d$uf_residence)))
  v("D", paste("Profile-specific complete-case events = estimate table counts:", o), {
    ev <- tapply(d$y, factor(d$profile, levels = core_profile_levels), sum)
    ov <- overall[overall$outcome_code == o & overall$model == "A", ]
    all(as.integer(ev) == ov$n_events[match(core_profile_levels, ov$core_profile)])
  })
  ## E. identical samples A vs B
  v("E", paste("Models A and B fitted to identical patients (all shared columns, row by row):", o),
    all(sapply(c("y", "core_profile", "sex", "year", "uf_residence", "age_years"),
               function(x) identical(as.character(mfa[[x]]), as.character(mfb[[x]])))))
  ## F. identical targets
  combo <- nc_target_combos(mfb, c(std_vars, noncore_vars))
  v("F", paste("Standardisation target identical for A and B and equal to the complete-case sample:", o),
    identical(std[[ka]]$target_digest, std[[kb]]$target_digest) && identical(std[[ka]]$target_digest, nc_target_digest(combo)) &&
      std[[ka]]$n_target == nrow(d) && std[[kb]]$n_target == nrow(d) && sum(combo$n) == nrow(d) && std[[ka]]$n_combos == nrow(combo),
    paste(nrow(combo), "combinations; digest", std[[ka]]$target_digest))
}
rm(el, coh); invisible(gc())

## ============================================================
## G. H2 / H0 implementation
## ============================================================
prim <- list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
             death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds")))
dep <- function(f) paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = "")
for (o in c("hosp", "death")) {
  pid <- outcome_ids[[o]]; fa <- fits[[paste0(o, "_A")]]; fb <- fits[[paste0(o, "_B")]]
  v("G", paste("Model A formula = primary formula:", o), identical(dep(formula(fa)), dep(primary_models[[pid]]$formula)))
  v("G", paste("Model B formula = primary formula + four non-core terms:", o),
    identical(dep(formula(fb)), dep(paste(primary_models[[pid]]$formula, "+ hepatopathy + hematologic + peptic_ulcer + autoimmune"))))
  v("G", paste("Model A coefficient structure identical to primary model:", o), identical(names(coef(fa)), names(coef(prim[[o]]))))
  v("G", paste("Model B = Model A coefficients + exactly four non-core coefficients:", o),
    setequal(setdiff(names(coef(fb)), names(coef(fa))), paste0(noncore_vars, "yes")) && all(names(coef(fa)) %in% names(coef(fb))))
  sm <- function(f) vapply(f$smooth, function(s) paste(class(s)[1], s$label, s$bs.dim, sep = "|"), "")
  v("G", paste("Smooth terms (class, label, basis dimension) identical to primary in A and B:", o),
    identical(sm(fa), sm(prim[[o]])) && identical(sm(fb), sm(prim[[o]])), paste(sm(fa), collapse = " ; "))
  v("G", paste("Profile-by-age factor smooth present only for hospitalisation:", o),
    any(grepl("core_profile", sm(fb))) == (o == "hosp"))
  for (k in c("A", "B")) {
    f <- fits[[paste0(o, "_", k)]]
    v("G", paste0("bam, binomial logit, fREML, discrete = TRUE: ", o, "_", k),
      inherits(f, "bam") && f$family$family == "binomial" && f$family$link == "logit" && f$method == "fREML" &&
        isTRUE(f$call$discrete))
  }
}
rm(prim); invisible(gc())
v("G", "All four models converged with positive-definite covariance", all(diag$converged) && all(diag$vcov_positive_definite))

## ============================================================
## H. Probability validity  /  I. RR, RD and CI recomputation
## ============================================================
for (k in names(std)) {
  s <- std[[k]]; mid <- ids[[k]]
  v("H", paste("All draw-level standardised risks finite and in (0, 1):", mid),
    all(is.finite(s$draws)) && all(s$draws > 0 & s$draws < 1) && all(s$point > 0 & s$point < 1) &&
      s$min_cell_prob > 0 && s$max_cell_prob < 1, sprintf("cell range %.2e-%.3f", s$min_cell_prob, s$max_cell_prob))
  ov <- overall[overall$model_id == mid, ]; ov <- ov[match(names(s$point), ov$core_profile), ]
  rr_d <- s$draws / s$draws[, "None"]
  v("I", paste("Risk point and 95% CI = recomputed from draws:", mid),
    max(abs(c(ov$risk - s$point, ov$risk_lower - apply(s$draws, 2, q7, 0.025), ov$risk_upper - apply(s$draws, 2, q7, 0.975)))) < tol)
  v("I", paste("RR = risk / risk(None) and RR CI = quantiles of within-draw ratios:", mid),
    max(abs(c(ov$rr - s$point / s$point[["None"]], ov$rr_lower - apply(rr_d, 2, q7, 0.025), ov$rr_upper - apply(rr_d, 2, q7, 0.975)))) < tol &&
      all(rr_d[, "None"] == 1))
  v("I", paste("RD vs None (pp) and CI recomputed from draws:", mid),
    max(abs(c(ov$rd_vs_none_pp - 100 * (s$point - s$point[["None"]]),
              ov$rd_vs_none_lower_pp - apply(100 * (s$draws - s$draws[, "None"]), 2, q7, 0.025)))) < tol)
  cm <- con[con$model_id == mid, ]
  rd_d <- mapply(function(a, b) 100 * (s$draws[, a] - s$draws[, b]), cm$profile_a, cm$profile_b)
  rrc_d <- mapply(function(a, b) s$draws[, a] / s$draws[, b], cm$profile_a, cm$profile_b)
  v("I", paste("Within-count RD = 100 x [risk(a) - risk(b)], paired-draw CIs:", mid),
    max(abs(c(cm$rd_pp - 100 * (s$point[cm$profile_a] - s$point[cm$profile_b]),
              cm$rd_lower_pp - apply(rd_d, 2, q7, 0.025), cm$rd_upper_pp - apply(rd_d, 2, q7, 0.975)))) < tol)
  v("I", paste("Within-count contrast RR CIs come from draws (not collapsed to the point estimate):", mid),
    max(abs(c(cm$rr_contrast_lower - apply(rrc_d, 2, q7, 0.025), cm$rr_contrast_upper - apply(rrc_d, 2, q7, 0.975)))) < tol &&
      all(cm$rr_contrast_lower < cm$rr_contrast) && all(cm$rr_contrast_upper > cm$rr_contrast))
  v("I", paste("CIs contain point estimates (risk, non-reference RR, RD):", mid),
    all(ov$risk >= ov$risk_lower & ov$risk <= ov$risk_upper) &&
      with(ov[ov$core_profile != "None", ], all(rr >= rr_lower & rr <= rr_upper)) &&
      all(cm$rd_pp >= cm$rd_lower_pp & cm$rd_pp <= cm$rd_upper_pp))
}
v("I", "Adjustment-effect % change = 100 x (RR_B / RR_A - 1), Model A as denominator",
  max(abs(adjust$rr_pct_change_B_vs_A - 100 * (adjust$rr_B / adjust$rr_A - 1))) < tol)
v("I", "Selection-effect % change uses the primary RR as denominator",
  max(abs(selection$rr_pct_change_A_vs_primary - 100 * (selection$rr_A / selection$rr_primary - 1))) < tol)
prr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
js <- dplyr::inner_join(selection, prr, by = c("outcome", "core_profile"))
v("I", "Primary RRs in the selection comparison = unmodified primary estimate file",
  nrow(js) == 16 && max(abs(c(js$rr_primary - js$rr, js$rr_primary_lower - js$rr_lower, js$rr_primary_upper - js$rr_upper))) < tol)
v("I", "No interval is reported for between-model percentage changes",
  !any(grepl("pct_change.*(lower|upper)|(lower|upper).*pct_change", c(names(adjust), names(selection), names(adjust_rd)))))

## ============================================================
## J. Figures = tables = estimates (independent of script 68's own check)
## ============================================================
fdir <- file.path(nc_dir, "figures"); tdir <- file.path(nc_dir, "tables")
rf <- function(d, f) readr::read_csv(file.path(d, f), show_col_types = FALSE)
f2 <- rf(fdir, "FigureS2_plotted_values.csv"); f3 <- rf(fdir, "FigureS3_plotted_values.csv")
f4 <- rf(fdir, "FigureS4_plotted_values.csv"); f1 <- rf(fdir, "FigureS1_plotted_values.csv")
t2 <- rf(tdir, "TableS2_standardised_risks_RRs_sensitivity.csv"); t3 <- rf(tdir, "TableS3_within_count_contrasts_sensitivity.csv")
t1 <- rf(tdir, "TableS1_noncore_recording_prevalence.csv")
oc <- c(Hospitalisation = "hosp", `Chikungunya-attributed death` = "death")
est_m <- function(m, sfx) overall |> dplyr::filter(model == m) |>
  dplyr::select(outcome_code, core_profile, rr, rr_lower, rr_upper, risk, n_events) |>
  dplyr::rename_with(~ paste0(.x, sfx), -c(outcome_code, core_profile))
con_m <- function(m) con |> dplyr::filter(model == m) |>
  dplyr::select(outcome_code, profile_a, profile_b, e_rd = rd_pp, e_lo = rd_lower_pp, e_hi = rd_upper_pp)
j <- f2 |> dplyr::mutate(outcome_code = oc[outcome]) |>
  dplyr::inner_join(dplyr::bind_rows(dplyr::mutate(est_m("A", "_e"), model = "A"), dplyr::mutate(est_m("B", "_e"), model = "B")),
                    by = c("outcome_code", "core_profile", "model"))
v("J", "Figure S2 RRs and CIs = estimate file (32 points)",
  nrow(j) == 32 && max(abs(c(j$rr - j$rr_e, j$rr_lower - j$rr_lower_e, j$rr_upper - j$rr_upper_e))) < tol)
j <- t2 |> dplyr::select(outcome_code, core_profile, n_events, rr_A, rr_A_lower, rr_B, rr_B_upper, risk_A, risk_B) |>
  dplyr::inner_join(est_m("A", "_a"), by = c("outcome_code", "core_profile")) |>
  dplyr::inner_join(est_m("B", "_b"), by = c("outcome_code", "core_profile"))
v("J", "Table S2 RRs, risks and event counts = estimate file",
  nrow(j) == 16 && max(abs(c(j$rr_A - j$rr_a, j$rr_B - j$rr_b, j$rr_A_lower - j$rr_lower_a, j$rr_B_upper - j$rr_upper_b,
                             j$risk_A - j$risk_a, j$risk_B - j$risk_b))) < tol && all(j$n_events == j$n_events_a))
j <- f3 |> dplyr::mutate(outcome_code = oc[outcome]) |> dplyr::select(outcome_code, core_profile, pct_change) |>
  dplyr::inner_join(est_m("A", "_a"), by = c("outcome_code", "core_profile")) |>
  dplyr::inner_join(est_m("B", "_b"), by = c("outcome_code", "core_profile"))
v("J", "Figure S3 % changes = 100 x (RR_B / RR_A - 1) from the estimate file (14 profiles)",
  nrow(j) == 14 && max(abs(j$pct_change - 100 * (j$rr_b / j$rr_a - 1))) < tol)
j <- f4 |> dplyr::mutate(outcome_code = oc[outcome]) |>
  dplyr::inner_join(dplyr::bind_rows(dplyr::mutate(con_m("A"), model = "A"), dplyr::mutate(con_m("B"), model = "B")),
                    by = c("outcome_code", "profile_a", "profile_b", "model"))
v("J", "Figure S4 RDs and CIs = estimate file (24 points)",
  nrow(j) == 24 && max(abs(c(j$rd_pp - j$e_rd, j$rd_lower_pp - j$e_lo, j$rd_upper_pp - j$e_hi))) < tol)
j <- t3 |> dplyr::select(outcome_code, profile_a, profile_b, rd_pp_A, rd_lower_pp_A, rd_pp_B, rd_upper_pp_B) |>
  dplyr::inner_join(con_m("A"), by = c("outcome_code", "profile_a", "profile_b")) |>
  dplyr::inner_join(con_m("B"), by = c("outcome_code", "profile_a", "profile_b"), suffix = c("_a", "_b"))
v("J", "Table S3 RDs = estimate file (12 contrasts x 2 models)",
  nrow(j) == 12 && max(abs(c(j$rd_pp_A - j$e_rd_a, j$rd_pp_B - j$e_rd_b, j$rd_lower_pp_A - j$e_lo_a,
                             j$rd_upper_pp_B - j$e_hi_b))) < tol)
pb <- rdc("audit", "B_noncore_by_core_profile.csv")
j <- f1 |> dplyr::filter(panel == "A", condition %in% noncore_vars) |>
  dplyr::inner_join(pb, by = c("cohort", "condition", "core_profile"), suffix = c("_fig", "_aud"))
v("J", "Figure S1 prevalences = audit table", nrow(j) == 64 && max(abs(j$prevalence_pct - j$prevalence_known_pct)) < tol)
j <- t1 |> dplyr::filter(core_profile != "All profiles") |>
  dplyr::inner_join(dplyr::filter(pb, condition == "hepatopathy"), by = c("cohort", "core_profile"))
v("J", "Table S1 prevalences = audit table", nrow(j) == 16 &&
    max(abs(j$prevalence_known_pct_hepatopathy - j$prevalence_known_pct)) < tol && all(j$n_profile.x == j$n_profile.y))
fc <- rdc("validation", "figure_table_consistency.csv")
v("J", "Script 68 figure-table consistency checks all passed", all(fc$pass))
figs <- list.files(fdir); stems <- unique(sub("\\.(pdf|png|svg)$", "", figs[grepl("\\.(pdf|png|svg)$", figs)]))
v("J", "Each figure exists as PDF, SVG and PNG", length(stems) == 5 &&
    all(sapply(stems, function(s) all(file.exists(file.path(fdir, paste0(s, c(".pdf", ".svg", ".png"))))))), paste(stems, collapse = ", "))
tabs <- unique(sub("\\.(csv|xlsx|docx)$", "", list.files(tdir, pattern = "^TableS[1-5]_.*\\.(docx)$")))
v("J", "Each table exists as CSV, XLSX and DOCX", length(tabs) == 5 &&
    all(sapply(tabs, function(s) all(file.exists(file.path(tdir, paste0(s, c(".csv", ".xlsx", ".docx"))))))), paste(tabs, collapse = ", "))

## ============================================================
## K. Protected files unchanged
## ============================================================
before <- readr::read_csv(file.path(vdir, "protected_files_md5_before.csv"), col_types = readr::cols(.default = "c")) |>
  dplyr::mutate(bytes = as.numeric(bytes))
now <- nc_protected_md5() |> dplyr::mutate(bytes = as.numeric(bytes))
jm <- dplyr::full_join(before, now, by = "file", suffix = c("_before", "_now"))
both_hash <- !is.na(jm$md5_before) & !is.na(jm$md5_now)
## Files without a hash on one side (locked by another process when hashed):
## compared on size and modification time instead, and listed in the detail.
same <- ifelse(both_hash, jm$md5_before == jm$md5_now,
               !is.na(jm$bytes_before) & !is.na(jm$bytes_now) & jm$bytes_before == jm$bytes_now &
                 jm$modified_before == jm$modified_now)
changed <- jm$file[!same]
fallback <- jm$file[!both_hash]
v("K", "Primary outputs, primary/descriptive scripts, theme and cleaned data unchanged since script 66 started",
  length(changed) == 0,
  paste0(if (length(changed)) paste("CHANGED:", paste(changed, collapse = ", ")) else paste(nrow(jm), "files unchanged"),
         if (length(fallback)) paste0(" (size + mtime comparison for files locked when hashed: ", paste(basename(fallback), collapse = ", "), ")") else ""))
sess <- file.path(vdir, "protected_files_md5_session_start.csv")
if (file.exists(sess)) {
  s0 <- readr::read_csv(sess, show_col_types = FALSE)
  js0 <- dplyr::inner_join(s0, now, by = "file", suffix = c("_start", "_now"))
  ch0 <- js0$file[is.na(js0$md5_now) | js0$md5_start != js0$md5_now]
  v("K", "Protected files byte-identical to the analysis-session-start checksums (independent baseline, md5)",
    length(ch0) == 0 && nrow(js0) == nrow(s0),
    if (length(ch0)) paste("not identical or not hashable:", paste(ch0, collapse = ", ")) else paste(nrow(js0), "files identical"))
}
locked_now <- now$file[now$hash_method != "tools::md5sum"]
v("K", "OBSERVATION: protected files locked by another process when re-hashed", TRUE,
  if (length(locked_now)) paste(paste(basename(locked_now), now$hash_method[now$hash_method != "tools::md5sum"]), collapse = "; ") else "none",
  required = FALSE)
new_in_primary <- setdiff(list.files(pm_dir, recursive = TRUE, all.files = TRUE), sub(paste0("^", pm_dir, "/"), "", before$file))
v("K", "No new files written into the primary output folder", length(new_in_primary) == 0, paste(new_in_primary, collapse = ", "))
v("K", "No sensitivity output written outside 03_Output/noncore_adjustment_sensitivity (models folder git-ignored)",
  file.exists(file.path(nc_dir, "models", ".gitignore")) && any(grepl("\\*\\.rds", readLines(file.path(nc_dir, "models", ".gitignore")))))

## ============================================================
## L. Warnings and sparse-data reliability
## ============================================================
known_warn <- "model has repeated 1-d smooths of same variable."
w <- unique(unlist(strsplit(diag$warnings[!is.na(diag$warnings)], " | ", fixed = TRUE)))
v("L", "Only documented model warnings (H2 repeated 1-d smooths of age, as in the primary H2 fit)",
  all(w %in% known_warn) && all(diag$n_warnings[grepl("^H0", diag$model_id)] == 0), paste(w, collapse = " | "))
mc <- rdc("validation", "monte_carlo_check_1000_vs_4000_draws.csv")
mcp <- mc[mc$quantity == "profile", ]
mx <- function(d) max(abs(as.matrix(d[, c("rel_diff_risk_lower", "rel_diff_risk_upper", "rel_diff_rr_lower", "rel_diff_rr_upper")])), na.rm = TRUE)
v("L", "Monte Carlo: 1,000- vs 4,000-draw risk/RR CI limits within 5% (profiles with >= 10 events)",
  mx(mcp[mcp$n_events_min >= 10, ]) < 0.05,
  sprintf("max %.3f; profiles < 10 events max %.3f (reported only)", mx(mcp[mcp$n_events_min >= 10, ]), mx(mcp[mcp$n_events_min < 10, ])))
mcr <- mc[mc$quantity == "within-count RD", ]
mcr_bad <- mcr[mcr$n_events_min >= 10 & abs(mcr$rel_diff_rd_ci_width) >= 0.05, ]
v("L", "Monte Carlo benchmark (reported): within-count RD CI width, 1,000 vs 4,000 draws, within 5% (contrasts with >= 10 events)",
  nrow(mcr_bad) == 0,
  sprintf("NOT MET for %d of %d contrast-model pairs (max %.3f: %s). 1,000 draws are insufficient for RD tails of contrasts involving small CKD profiles; final estimates use 4,000 draws (see batch-means check). Sparse contrasts max %.3f.",
          nrow(mcr_bad), sum(mcr$n_events_min >= 10), max(abs(mcr$rel_diff_rd_ci_width[mcr$n_events_min >= 10])),
          paste(unique(paste(mcr_bad$model_id, mcr_bad$item)), collapse = ", "),
          max(abs(mcr$rel_diff_rd_ci_width[mcr$n_events_min < 10]))), required = FALSE)
## Monte Carlo error of the FINAL 4,000-draw interval limits (batch means:
## 4 batches of 1,000; MCSE = SD of batch quantiles / sqrt(4)), relative to CI width.
mcse <- dplyr::bind_rows(lapply(names(std), function(k) {
  s <- std[[k]]; B <- nrow(s$draws); bt <- rep(1:4, each = B / 4)
  qs <- function(x) sapply(c(0.025, 0.975), function(p) stats::sd(tapply(x, bt, q7, p)) / 2)
  rr_d <- s$draws / s$draws[, "None"]
  sup <- overall[overall$model_id == ids[[k]], ]
  prof <- lapply(setdiff(core_profile_levels, "None"), function(p) {
    x <- rr_d[, p]; tibble::tibble(model_id = ids[[k]], quantity = "RR", item = p,
                                   n_events_min = sup$n_events[sup$core_profile == p],
                                   max_mcse_rel_width = max(qs(x)) / (q7(x, 0.975) - q7(x, 0.025)))
  })
  cons <- lapply(seq_len(nrow(contrast_defs)), function(i) {
    a <- contrast_defs$profile_a[i]; b <- contrast_defs$profile_b[i]; x <- 100 * (s$draws[, a] - s$draws[, b])
    tibble::tibble(model_id = ids[[k]], quantity = "RD", item = paste(a, "vs", b),
                   n_events_min = min(sup$n_events[sup$core_profile %in% c(a, b)]),
                   max_mcse_rel_width = max(qs(x)) / (q7(x, 0.975) - q7(x, 0.025)))
  })
  dplyr::bind_rows(prof, cons)
}))
readr::write_csv(mcse, file.path(vdir, "monte_carlo_error_4000_draws_batch_means.csv"))
v("L", "Monte Carlo error of final 4,000-draw CI limits < 5% of CI width (batch means; RR and RD, >= 10 events)",
  max(mcse$max_mcse_rel_width[mcse$n_events_min >= 10]) < 0.05,
  sprintf("max %.3f (%s); sparse max %.3f (reported only)", max(mcse$max_mcse_rel_width[mcse$n_events_min >= 10]),
          with(mcse[mcse$n_events_min >= 10, ], paste(model_id, item)[which.max(max_mcse_rel_width)]),
          max(mcse$max_mcse_rel_width[mcse$n_events_min < 10])))
for (k in c("death_A", "death_B")) {
  s <- std[[k]]; r <- s$draws[, "DM+CKD"] / s$draws[, "None"]; pt <- s$point[["DM+CKD"]] / s$point[["None"]]
  v("L", paste("DM+CKD mortality (4 deaths): interval reported with asymmetry on the log scale:", ids[[k]]), TRUE,
    sprintf("RR %.2f (%.2f-%.2f); upper/point %.2f vs point/lower %.2f; CI ratio %.1f", pt, q7(r, 0.025), q7(r, 0.975),
            q7(r, 0.975) / pt, pt / q7(r, 0.025), q7(r, 0.975) / q7(r, 0.025)), required = FALSE)
}
nc <- rdc("estimates", "noncore_covariate_coefficients_model_B.csv")
v("L", "Non-core covariates with < 10 events among patients with the condition (documented, retained)", TRUE,
  paste(sprintf("%s %s: %d events, OR %.2f (%.2f-%.2f)", nc$outcome, nc$condition, nc$events_with_condition, nc$odds_ratio,
                nc$or_lower, nc$or_upper)[nc$fewer_than_10_events_with_condition], collapse = "; "), required = FALSE)
bd <- rdc("estimates", "bounding_unrecorded_noncore_values.csv")
v("L", "Bounding: setting the unrecorded values to any extreme changes no Model B RR by more than 1%",
  max(abs(bd$rr_pct_diff_vs_B_complete_case)) < 1, sprintf("max |change| %.3f%%", max(abs(bd$rr_pct_diff_vs_B_complete_case))),
  required = FALSE)

## ============================================================
## M. Informational observations (not pass/fail)
## ============================================================
prd <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE)
v("M", "OBSERVATION (primary pipeline): contrast-RR intervals in primary within_count_standardised_RDs.csv equal the point estimate",
  TRUE, sprintf("%d of %d rows have rr_lower == rr == rr_upper; cause: pm_contrasts() evaluates qq(rr) after the scalar column rr is created inside tibble(). RD intervals (used in Figure 3) are unaffected.",
                sum(prd$rr_lower == prd$rr & prd$rr_upper == prd$rr), nrow(prd)), required = FALSE)
tab2 <- file.path(pm_dir, "tables", "Table2_Joint_Profiles_Validated.csv")
v("M", "OBSERVATION: primary Table2_Joint_Profiles_Validated.csv differs from git HEAD (pre-existing working-copy change, not made by this analysis)",
  TRUE, "Working copy has truncated precision, garbled en-dashes and trailing blank rows (consistent with re-saving in Excel); this analysis reads primary estimates from estimates/*.csv instead.",
  required = FALSE)

out <- dplyr::bind_rows(res)
readr::write_csv(out, file.path(vdir, "verification_checks.csv"))
print(as.data.frame(out[, c("section", "check", "required", "pass")]), right = FALSE)
message(sprintf("[69] required checks: %d / %d passed; informational: %d",
                sum(out$pass[out$required]), sum(out$required), sum(!out$required)))
if (!all(out$pass[out$required])) stop("Verification failed - see validation/verification_checks.csv")
