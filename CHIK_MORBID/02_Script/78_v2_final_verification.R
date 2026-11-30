# ---------------------------------------------------------------------------
# 78_v2_final_verification.R
#
# Revised primary analysis (v2) - Phase 7 independent verification. Every
# check is re-derived from the SAVED files (estimate CSVs, standardised-risk
# draws, figure/table outputs, model objects), not from the objects that
# produced them.
#   A cohorts and outcome classes      B profile and age-group reconciliation
#   C point- and draw-level identities D CIs = quantiles of saved draws (incl.
#     corrected within-count RRs)      E RR/RD identities
#   F sensitivity models: registry, targets, CIs, identities
#   G figures/tables = estimate files  H historical outputs preserved
#   I model objects present locally and reproduce saved point estimates
#   J regression tests
# Writes: VALIDATION_RESULTS.csv (all v2 + audit checks), MODEL_PROVENANCE.csv,
#         validation/78_final_verification.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(mgcv); library(dplyr); library(readr); library(purrr) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/primary_models_functions.R")
data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
P <- function(...) file.path(pm2_dir, ...)
rd <- function(...) readr::read_csv(P(...), show_col_types = FALSE)
log78 <- function(...) pm_log("78", ...)
tol <- 1e-12
res <- list()
chk <- function(section, check, pass, detail = "") res[[length(res) + 1]] <<-
  tibble::tibble(script = "78", section = section, check = check, pass = isTRUE(pass), detail = paste(detail, collapse = " "))
mx <- function(x) max(abs(x), na.rm = TRUE)
grp <- age_schemes$B$levels; cutB <- function(a) cut_age_scheme(a, "B")
ids <- c(hosp = "hospitalisation_H2", death84 = "mortality_H0_84d")

## ---- A. Cohorts and outcome classes ----
log78("A cohorts")
co <- pm_build_cohorts(data_path, extra = TRUE); el <- co$eligible
chk("A cohorts", "Eligible 1,074,796", nrow(el) == 1074796, nrow(el))
chk("A cohorts", "Hospitalisation cohort 776,072 / 25,363", nrow(co$hosp) == 776072 && sum(co$hosp$y) == 25363)
chk("A cohorts", "84-day mortality cohort 983,946 / 1,033", nrow(co$death84) == 983946 && sum(co$death84$y) == 1033)
chk("A cohorts", "Unrestricted mortality cohort 983,947 / 1,050 (sensitivity)", nrow(co$death) == 983947 && sum(co$death$y) == 1050)
chk("A cohorts", "16 late deaths reclassified as non-events; 1 invalid-timing death excluded",
    sum(el$death_timing %in% "after horizon") == 16 && sum(el$died_from_chik_84d[el$death_timing %in% "after horizon"] %in% FALSE) == 16 &&
      sum(el$death_timing %in% c("invalid (death before onset)", "missing interval")) == 1 &&
      all(is.na(el$died_from_chik_84d[el$death_timing %in% "invalid (death before onset)"])))
chk("A cohorts", "EVOLUCAO 4/9/blank excluded; EVOLUCAO 1/3 non-events",
    all(is.na(el$died_from_chik_84d[!el$evolution %in% c("cured", "death_chik", "death_other")])) &&
      all(el$died_from_chik_84d[el$evolution %in% c("cured", "death_other")] %in% FALSE))
flow <- rd("cohorts", "1_3c_flowchart_attrition.csv")
chk("A cohorts", "Flowchart attrition matches cohorts", flow$retained_n[6] == nrow(co$hosp) && flow$retained_n[7] == nrow(co$death) &&
      flow$retained_n[8] == nrow(co$death84) && flow$excluded_n[8] == 1 && grepl("16 chikungunya-attributed deaths", flow$note[8]))
t1 <- rd("tables", "Table1_REVISED_84d_Values.csv")
chk("A cohorts", "Table 1 final N and events", t1$mortality[t1$characteristic == "Final analysis cohort, N"] == "983,946" &&
      grepl("^1,033 ", t1$mortality[grepl("within 84 days", t1$characteristic)]) && t1$hospitalisation[t1$characteristic == "Final analysis cohort, N"] == "776,072")

## ---- B. Profile and age-group reconciliation ----
log78("B reconciliation")
cohorts <- list(hosp = co$hosp, death84 = co$death84)
sup <- rd("estimates", "profile_event_support.csv")
for (o in names(cohorts)) {
  s0 <- pm_support(cohorts[[o]]); s1 <- dplyr::filter(sup, cohort == o)
  chk("B reconciliation", paste("Profile cases/events equal estimate support file:", o),
      identical(as.numeric(s0$n_cases), as.numeric(s1$n_cases)) && identical(as.numeric(s0$n_events), as.numeric(s1$n_events)))
  t1col <- ifelse(o == "hosp", "hospitalisation", "mortality")
  t1n <- as.numeric(gsub(",", "", sub(" .*", "", t1[[t1col]][grepl(", n \\(%\\)$", t1$characteristic) & t1$characteristic %in% paste0(
    c("None", "DM only", "HTN only", "CKD only", "DM + HTN", "DM + CKD", "HTN + CKD", "DM + HTN + CKD"), ", n (%)")])))
  chk("B reconciliation", paste("Table 1 profile counts equal cohort:", o), identical(t1n, as.numeric(s0$n_cases)))
}
age <- rd("estimates", "age_specific_marginal_estimates.csv")
for (o in names(cohorts)) {
  a0 <- cohorts[[o]] |> dplyr::mutate(age_group = as.character(cutB(age_years))) |> dplyr::count(age_group, core_profile = as.character(core_profile), wt = NULL, name = "n") |>
    dplyr::left_join(cohorts[[o]] |> dplyr::mutate(age_group = as.character(cutB(age_years))) |>
                       dplyr::group_by(age_group, core_profile = as.character(core_profile)) |> dplyr::summarise(e = sum(y)), by = c("age_group", "core_profile"))
  a1 <- dplyr::filter(age, model_id == ids[[o]]) |> dplyr::left_join(a0, by = c("age_group", "core_profile"))
  chk("B reconciliation", paste("Age x profile cases/events equal estimates (seven groups):", o),
      all(dplyr::coalesce(a1$n, 0L) == a1$n_cases) && all(dplyr::coalesce(a1$e, 0L) == a1$n_events) && sum(a1$n_cases) == nrow(cohorts[[o]]))
}

## ---- C/D/E. Draw-level identities and CIs from the saved draws ----
log78("C-E draws and CIs")
std <- readRDS(P("estimates", "primary_v2_standardised_risk_draws.rds"))
ov <- rd("estimates", "overall_marginal_risks.csv") |> dplyr::left_join(rd("estimates", "overall_marginal_RR_RD.csv") |>
        dplyr::select(model_id, core_profile, rr, rr_lower, rr_upper, rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp), by = c("model_id", "core_profile"))
con <- rd("estimates", "within_count_marginal_RDs.csv")
a_s <- 0.05 / nrow(contrast_defs)
for (m in names(std)) {
  s <- std[[m]]; wa <- s$n_age / s$n_target
  chk("C identities", paste("Overall = weighted age-specific, point:", m), mx(s$point - colSums(s$point_age * wa)) < tol)
  chk("C identities", paste("Overall = weighted age-specific, every draw:", m),
      mx(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa))) < tol, paste(nrow(s$draws), "draws"))
  chk("C identities", paste("Probabilities in (0, 1), finite:", m), all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1) && all(is.finite(s$draws)))
  o <- dplyr::filter(ov, model_id == m); o <- o[match(names(s$point), o$core_profile), ]
  q <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE))
  chk("D CIs", paste("Overall risk point and CI = saved draws:", m),
      mx(c(o$risk - s$point, o$risk_lower - apply(s$draws, 2, q, 0.025), o$risk_upper - apply(s$draws, 2, q, 0.975))) < tol)
  rrd <- s$draws / s$draws[, "None"]; rdd <- 100 * (s$draws - s$draws[, "None"])
  chk("D CIs", paste("Overall RR and RD CIs = quantiles of paired draws:", m),
      mx(c(o$rr_lower - apply(rrd, 2, q, 0.025), o$rr_upper - apply(rrd, 2, q, 0.975),
           o$rd_vs_none_lower_pp - apply(rdd, 2, q, 0.025), o$rd_vs_none_upper_pp - apply(rdd, 2, q, 0.975))) < tol)
  ag <- dplyr::filter(age, model_id == m)
  ag_chk <- mx(unlist(lapply(seq_len(nrow(ag)), function(i) {
    g <- ag$age_group[i]; p <- ag$core_profile[i]; x <- s$draws_age[, g, p]; r <- x / s$draws_age[, g, "None"]
    c(ag$std_risk_pct[i] - 100 * s$point_age[g, p], ag$std_risk_lower_pct[i] - 100 * q(x, 0.025), ag$std_risk_upper_pct[i] - 100 * q(x, 0.975),
      ag$rr_lower[i] - q(r, 0.025), ag$rr_upper[i] - q(r, 0.975))
  })))
  chk("D CIs", paste("Age-specific risk and RR point/CIs = saved draws (", nrow(ag), "cells):", m), ag_chk < 1e-10)
  cc <- dplyr::filter(con, model_id == m)
  c_chk <- mx(unlist(lapply(seq_len(nrow(cc)), function(i) {
    a <- cc$profile_a[i]; b <- cc$profile_b[i]; r <- s$draws[, a] / s$draws[, b]; d <- 100 * (s$draws[, a] - s$draws[, b])
    c(cc$rd_lower_pp[i] - q(d, 0.025), cc$rd_upper_pp[i] - q(d, 0.975), cc$rd_lower_simult_pp[i] - q(d, a_s / 2), cc$rd_upper_simult_pp[i] - q(d, 1 - a_s / 2),
      cc$rr_lower[i] - q(r, 0.025), cc$rr_upper[i] - q(r, 0.975), cc$rr_lower_simult[i] - q(r, a_s / 2), cc$rr_upper_simult[i] - q(r, 1 - a_s / 2))
  })))
  chk("D CIs", paste("Within-count RD and corrected RR CIs (pointwise and simultaneous) = saved draws:", m), c_chk < tol)
  chk("D CIs", paste("Within-count RR intervals non-degenerate:", m), all(cc$rr_upper > cc$rr_lower))
}
chk("E identities", "Overall RR = risk ratio and RD = risk difference (all 16)", {
  r0 <- ov |> dplyr::group_by(model_id) |> dplyr::mutate(r = risk / risk[core_profile == "None"], d = 100 * (risk - risk[core_profile == "None"]))
  mx(c(r0$rr - r0$r, r0$rd_vs_none_pp - r0$d)) < tol })
chk("E identities", "Age-specific RR/RD = ratio/difference of age-specific risks", {
  r0 <- age |> dplyr::group_by(model_id, age_group) |> dplyr::mutate(r = std_risk_pct / std_risk_pct[core_profile == "None"], d = std_risk_pct - std_risk_pct[core_profile == "None"])
  mx(c(r0$rr - r0$r, r0$rd_pp - r0$d)) < 1e-10 })
chk("E identities", "Within-count RD = difference and RR = ratio of overall marginal risks", {
  j <- con |> dplyr::left_join(dplyr::transmute(ov, model_id, profile_a = core_profile, ra = risk), by = c("model_id", "profile_a")) |>
    dplyr::left_join(dplyr::transmute(ov, model_id, profile_b = core_profile, rb = risk), by = c("model_id", "profile_b"))
  mx(c(j$rd_pp - 100 * (j$ra - j$rb), j$rr - j$ra / j$rb)) < tol })

## ---- F. Sensitivity models ----
log78("F sensitivity")
sd <- readRDS(P("sensitivity", "sensitivity_standardised_risk_draws.rds")); reg <- rd("sensitivity", "sensitivity_model_registry.csv")
so <- rd("sensitivity", "sensitivity_overall_estimates.csv"); sc <- rd("sensitivity", "sensitivity_within_count_contrasts.csv")
one_day <- pm_one_day_flag(data_path)
hr <- el$hospitalised %in% c("no", "yes"); dr84 <- !is.na(el$died_from_chik_84d); dr <- !is.na(el$died_from_chik)
targets <- list(hosp_full = co$hosp, hosp_excl1day = co$hosp[!one_day[hr], ], hosp_age1plus = dplyr::filter(co$hosp, age_years >= 1),
                d84_full = co$death84, d84_excl1day = co$death84[!one_day[dr84], ], d84_age1plus = dplyr::filter(co$death84, age_years >= 1),
                unr_full = co$death, unr_identical = co$death[dr84[dr], ])
chk("F sensitivity", "Registry covers every saved sensitivity draw set", setequal(reg$model_id, names(sd)))
chk("F sensitivity", "Registry target_n = rows of the target population = standardisation n_target (all models)",
    all(reg$target_n == vapply(reg$target, function(t) nrow(targets[[t]]), numeric(1))) &&
      all(reg$target_n == vapply(reg$model_id, function(i) sd[[i]]$n_target, numeric(1))))
chk("F sensitivity", "Model-fitting n distinguished from target n (primary-on-restricted-target rows: fit_n > target_n)",
    all(reg$fit_n[grepl("^PRIMARY_on_", reg$model_id)] > reg$target_n[grepl("^PRIMARY_on_", reg$model_id)]))
chk("F sensitivity", "Every sensitivity model: overall = weighted age-specific (point and every draw)",
    all(vapply(sd, function(s) { wa <- s$n_age / s$n_target
      mx(s$point - colSums(s$point_age * wa)) < tol && mx(s$draws - apply(s$draws_age, c(1, 3), function(v) sum(v * wa))) < tol }, logical(1))))
chk("F sensitivity", "Sensitivity overall RR CIs = quantiles of saved draws (all models)",
    mx(unlist(lapply(names(sd), function(i) { s <- sd[[i]]; o <- dplyr::filter(so, model_id == i); o <- o[match(names(s$point), o$core_profile), ]
      rrd <- s$draws / s$draws[, "None"]; c(o$rr_lower - apply(rrd, 2, quantile, 0.025, names = FALSE), o$rr_upper - apply(rrd, 2, quantile, 0.975, names = FALSE)) }))) < tol)
chk("F sensitivity", "Sensitivity within-count RR intervals non-degenerate (108)", nrow(sc) == 108 && all(sc$rr_upper > sc$rr_lower))
chk("F sensitivity", "Comparators of restricted-target refits use the same target",
    all(vapply(which(grepl("excl1day|age1plus", reg$model_id) & !grepl("^PRIMARY", reg$model_id)), function(i)
      reg$target[reg$model_id == reg$comparator[i]] == reg$target[i], logical(1))))
chk("F sensitivity", "Original-analysis cell (M_unr_lin) reproduces the validated canonical overall CIs (rel. < 1e-9)", {
  cr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE) |> dplyr::filter(model_id == "mortality_H0")
  o <- dplyr::filter(so, model_id == "M_unr_lin"); o <- o[match(cr$core_profile, o$core_profile), ]
  mx(c(o$risk_lower / cr$risk_lower, o$risk_upper / cr$risk_upper) - 1) < 1e-9 })

## ---- G. Figures and tables = estimate files ----
log78("G figures and tables")
f1 <- readr::read_csv(P("figures", "Figure1_FINAL_plotted_values.csv"), show_col_types = FALSE)
f1 <- f1[match(paste(ov$model_id, ov$core_profile), paste(f1$model_id, f1$core_profile)), ]
chk("G cross-output", "Figure 1 values = overall estimate files (risk, RR, RD and CIs)",
    mx(c(f1$marginal_risk - ov$risk, f1$marginal_risk_lower - ov$risk_lower, f1$marginal_rr - ov$rr, f1$marginal_rr_lower - ov$rr_lower,
         f1$marginal_rd_pp - ov$rd_vs_none_pp, f1$marginal_rd_upper_pp - ov$rd_vs_none_upper_pp)) < tol)
fmtk <- function(x, k) { k <- rep_len(k, length(x)); vapply(seq_along(x), function(i) formatC(x[i], format = "f", digits = k[i]), character(1)) }
chk("G cross-output", "Figure 1 displayed text reproduces the estimates rounded to one decimal (death risk and RD per 10,000)", {
  sc <- ifelse(f1$model_id == "hospitalisation_H2", 100, 10000); nr <- f1$core_profile != "None"
  all(sub(" .*", "", f1$displayed_risk) == fmtk(sc * f1$marginal_risk, 1)) &&
    all(sub(" .*", "", f1$displayed_rr[nr]) == fmtk(f1$marginal_rr[nr], 1)) &&
    all(gsub("\u2212", "-", sub(" .*", "", f1$displayed_rd[nr])) == fmtk(f1$marginal_rd_pp[nr] * sc[nr] / 100, 1)) })
f2 <- readr::read_csv(P("figures", "Figure2_FINAL_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::left_join(dplyr::select(age, model_id, age_group, core_profile, e = std_risk_pct, l = std_risk_lower_pct, u = std_risk_upper_pct, displayed_in_figure2),
                   by = c("model_id", "age_group", "core_profile"))
chk("G cross-output", "Figure 2 values = age-specific estimates; only displayed cells drawn; None only at <1",
    mx(c(f2$marginal_risk_pct - f2$e, f2$marginal_risk_lower_pct - f2$l, f2$marginal_risk_upper_pct - f2$u)) < tol && all(f2$displayed_in_figure2) &&
      all(f2$core_profile[f2$age_group == "<1"] == "None"))
chk("G cross-output", "Figure 2: Panels A and B carry identical None estimates", {
  a <- dplyr::filter(f2, panel == "A", core_profile == "None"); b <- dplyr::filter(f2, panel == "B", core_profile == "None")
  nrow(a) == 7 && identical(a$marginal_risk_pct, b$marginal_risk_pct) && identical(a$marginal_risk_upper_pct, b$marginal_risk_upper_pct) })
f3 <- readr::read_csv(P("figures", "Figure3_FINAL_plotted_values.csv"), show_col_types = FALSE)
f3j <- f3 |> dplyr::left_join(dplyr::transmute(f1, model_id, profile_a = core_profile, ra = marginal_risk), by = c("model_id", "profile_a")) |>
  dplyr::left_join(dplyr::transmute(f1, model_id, profile_b = core_profile, rb = marginal_risk), by = c("model_id", "profile_b"))
chk("G cross-output", "Figure 3 RD = difference of Figure 1 marginal absolute risks (exact)", nrow(f3j) == 12 && mx(f3j$rd_pp - 100 * (f3j$ra - f3j$rb)) < 1e-10)
chk("G cross-output", "Figure 3 values = within-count estimate file (RD, CIs, simultaneous CIs, corrected RR CIs)", {
  j <- f3 |> dplyr::inner_join(con, by = c("model_id", "profile_a", "profile_b"), suffix = c("", ".e"))
  nrow(j) == 12 && mx(c(j$rd_pp - j$rd_pp.e, j$rd_lower_pp - j$rd_lower_pp.e, j$rd_upper_simult_pp - j$rd_upper_simult_pp.e, j$rr_upper - j$rr_upper.e)) < tol })
chk("G cross-output", "Figure 3 displayed text = RDs rounded to one decimal (hospitalisation pp; death per 10,000)", {
  sc3 <- ifelse(f3$model_id == "mortality_H0_84d", 100, 1)
  all(sub(" .*", "", f3$displayed_text) == fmtk(f3$rd_pp * sc3, 1)) })
st1 <- readr::read_csv(P("supplementary", "tables", "ST1_Overall_Marginal_Estimates_and_Observed_Counts.csv"), show_col_types = FALSE)
chk("G cross-output", "ST1 = estimates and cohort counts", {
  mid <- ifelse(grepl("^Hosp", st1$outcome), "hospitalisation_H2", "mortality_H0_84d"); o <- ov[match(paste(mid, st1$core_profile), paste(ov$model_id, ov$core_profile)), ]
  mx(c(st1$marginal_absolute_risk_pct - 100 * o$risk, st1$marginal_rr_upper - o$rr_upper, st1$cases - o$n_cases, st1$events - o$n_events)) < 1e-10 })
st2 <- readr::read_csv(P("supplementary", "tables", "ST2_Age_Specific_Marginal_Estimates_and_Support.csv"), show_col_types = FALSE)
chk("G cross-output", "ST2 = complete age-specific estimates (112 cells, all infant profiles retained and flagged)", {
  j <- st2 |> dplyr::inner_join(dplyr::select(age, model_id, age_group, core_profile, e = std_risk_pct, n = n_cases), by = c("model_id", "age_group", "core_profile"))
  nrow(j) == 112 && mx(c(j$marginal_absolute_risk_pct - j$e, j$n_cases - j$n)) < tol && sum(st2$infant_comorbidity_profile) == 14 &&
    all(!st2$displayed_in_figure2[st2$infant_comorbidity_profile]) })
st3 <- readr::read_csv(P("supplementary", "tables", "ST3_Within_Count_Marginal_Contrasts.csv"), show_col_types = FALSE)
chk("G cross-output", "ST3 = corrected within-count estimates", nrow(st3) == 12 && mx(st3$rr_lower - con$rr_lower) < tol && all(st3$rr_upper > st3$rr_lower))
docs <- c(P("figures", c("Figure1_Marginal_Risk_RR_RD_FINAL", "Figure2_Age_Specific_Marginal_Absolute_Risk_FINAL", "Figure3_Within_Count_Marginal_RD_FINAL")))
chk("G cross-output", "Main figures exported as vector PDF and 600-dpi PNG",
    all(file.exists(paste0(rep(docs, each = 2), c(".pdf", ".png")))) &&
      all(vapply(docs, function(d) { w <- dim(png::readPNG(paste0(d, ".png"), native = TRUE))[2]; w >= 4300 }, logical(1))))
chk("G cross-output", "Standalone legends (docx + md) for Figures 1-3",
    all(file.exists(P("legends", paste0(rep(c("Figure1_FINAL", "Figure2_FINAL", "Figure3_FINAL"), each = 2), c("_Title_and_Legend.docx", "_Title_and_Legend.md"))))))
chk("G cross-output", "Table 2 crosswalk: every Table 2 column mapped",
    all(!grepl("see notes", readr::read_csv(P("supplementary", "Table2_to_Figure1_ST1_crosswalk.csv"), show_col_types = FALSE)$new_location)))
chk("G cross-output", "No provisional label in final figure files or legends",
    !any(grepl("PROVISIONAL", c(list.files(P("figures")), readLines(P("legends", "Figure2_FINAL_Title_and_Legend.md"), warn = FALSE)), ignore.case = TRUE)))

## ---- H. Historical outputs preserved ----
log78("H historical outputs")
git_clean <- function(path) {
  st <- system2("git", c("status", "--porcelain", "--", path), stdout = TRUE)
  length(st) == 0
}
for (p in c("03_Output/primary_models_H2_H0_final", "03_Output/primary_models_H2_H0_revision1", "03_Output/tables/table1_updated",
            "03_Output/figures", "03_Output/figure_revision"))
  chk("H preservation", paste("Unchanged vs the committed version:", p), git_clean(p))

## ---- I. Model objects present locally and reproduce saved estimates ----
log78("I model objects")
objs <- c(mortality_H0_84d_primary = P("models", "mortality_H0_84d_primary.rds"),
          hospitalisation_H2_reconstructed = "03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds",
          mortality_H0_original_reconstructed = "03_Output/cache/primary_models_reconstructed/mortality_H0_reconstructed.rds",
          primary_standardised_risk_draws = P("estimates", "primary_v2_standardised_risk_draws.rds"),
          sensitivity_standardised_risk_draws = P("sensitivity", "sensitivity_standardised_risk_draws.rds"),
          extended_20000_draws = P("diagnostics", "draw_adequacy", "extended_20000_standardised_risk_draws.rds"),
          coefficient_draws_mortality_84d = P("estimates", "coefficient_draws_mortality_84d.rds"),
          coefficient_draws_hospitalisation_original = file.path(pm_dir, "estimates", "coefficient_draws_hospitalisation.rds"),
          sensitivity_models_dir = P("sensitivity", "models"))
chk("I objects", "All required model objects and draw files present locally", all(file.exists(objs)), names(objs)[!file.exists(objs)])
fits <- list(hospitalisation_H2 = readRDS(objs[["hospitalisation_H2_reconstructed"]]), mortality_H0_84d = readRDS(objs[["mortality_H0_84d_primary"]]))
cd <- readRDS(objs[["coefficient_draws_mortality_84d"]])
chk("I objects", "Mortality draws: 4,000 x coefficient names of the saved model; seed 7202",
    nrow(cd$beta_draws) == 4000 && identical(cd$coef_names, names(coef(fits$mortality_H0_84d))) && cd$seed == 7202)
for (m in names(fits)) {
  o <- names(ids)[ids == m]
  s2 <- pm_standardise(fits[[m]], cohorts[[o]], matrix(coef(fits[[m]]), nrow = 2, ncol = length(coef(fits[[m]])), byrow = TRUE),
                       groups = grp, cut_fun = cutB)
  chk("I objects", paste("Saved model object reproduces the saved point estimates (overall and age-specific):", m),
      mx(c(s2$point - std[[m]]$point, s2$point_age - std[[m]]$point_age)) < tol)
}

## ---- J. Regression tests ----
tr <- local({ source("02_Script/tests/test_primary_models_functions.R", local = TRUE); test_results })
chk("J tests", paste("Regression tests pass (", nrow(tr), ")"), all(tr$pass))

## ---- MODEL_PROVENANCE.csv ----
prov_p <- rd("models", "model_provenance_primary_v2.csv")
seeds <- c(M_84d_lin = 7301, M_unr_log = 7302, M_unr_log_identical = 7303, M_84d_log_k20 = 7304, M_84d_log_fs_global = 7305,
           M_84d_log_fs_original = 7306, M_84d_log_excl1day = 7307, M_84d_log_age1plus = 7308, H_H2_log = 7309, H_H2_excl1day = 7310,
           H_H2_age1plus = 7311, M_unr_lin = 6202, PRIMARY_mortality_H0_84d = 7202, PRIMARY_hospitalisation_H2 = 6201,
           PRIMARY_on_d84_excl1day = 7202, PRIMARY_on_d84_age1plus = 7202, PRIMARY_on_hosp_excl1day = 6201,
           PRIMARY_on_hosp_age1plus = 6201)   # restricted-target rows reuse the first 1,000 primary draws
obj_path <- function(id) dplyr::case_when(
  id == "PRIMARY_mortality_H0_84d" ~ objs[["mortality_H0_84d_primary"]],
  id %in% c("PRIMARY_hospitalisation_H2") | grepl("^PRIMARY_on_hosp", id) ~ objs[["hospitalisation_H2_reconstructed"]],
  grepl("^PRIMARY_on_d84", id) ~ objs[["mortality_H0_84d_primary"]],
  id == "M_unr_lin" ~ objs[["mortality_H0_original_reconstructed"]],
  id %in% c("H_H2_log") ~ "03_Output/cache/v2_diagnostic_fits/H2_logage_diagnostic.rds",
  id %in% c("H_H2_excl1day") ~ "03_Output/cache/v2_diagnostic_fits/H2_excl_1day_diagnostic.rds",
  id %in% c("M_84d_lin") ~ "03_Output/cache/v2_diagnostic_fits/H0_84d_diagnostic.rds",
  TRUE ~ P("sensitivity", "models", paste0(id, ".rds")))
mp <- reg |> dplyr::transmute(
  model_id, role, outcome, formula, age_scale, fit_n, fit_events, target, target_description, target_n, target_events, draws,
  draw_seed = unname(seeds[model_id]),
  draw_source = dplyr::case_when(grepl("^PRIMARY_on_", model_id) ~ "first 1,000 of the primary draws",
                                 model_id == "M_unr_lin" ~ "original script-62 mortality draws (seed 6202)",
                                 model_id == "PRIMARY_hospitalisation_H2" ~ "original script-62 hospitalisation draws (seed 6201), basis-sign aligned",
                                 TRUE ~ "script 75 (or 74 for the primary mortality model)"),
  aic, total_edf, comparator, model_object = obj_path(model_id),
  model_object_present_locally = file.exists(sub(" .*", "", model_object)) & !grepl("^not saved", model_object),
  git_ignored = TRUE) |>
  dplyr::left_join(prov_p |> dplyr::transmute(model_id = paste0("PRIMARY_", model_id), dataset_md5, code_version, r_version, mgcv_version, run_date),
                   by = "model_id")
readr::write_csv(mp, P("MODEL_PROVENANCE.csv"))
chk("I objects", "MODEL_PROVENANCE: every model has a seed and an object location", all(!is.na(mp$draw_seed)) && all(nzchar(mp$model_object)))
out78 <- dplyr::bind_rows(res)
readr::write_csv(out78, P("validation", "78_final_verification.csv"))
## ---- VALIDATION_RESULTS.csv ----
std_v <- function(f, script) {
  x <- readr::read_csv(f, show_col_types = FALSE)
  tibble::tibble(script = script, section = if ("section" %in% names(x)) as.character(x$section) else "",
                 check = as.character(x$check), pass = as.logical(x$pass),
                 detail = if ("observed" %in% names(x)) paste("expected", x$expected, "| observed", x$observed) else
                   if ("value" %in% names(x)) paste("value", x$value, "| tolerance", x$tolerance) else "")
}
vr <- dplyr::bind_rows(
  std_v(P("validation", "72_cohort_validation.csv"), "72_v2_cohorts_tables"),
  std_v(P("validation", "73_age_calibration_validation.csv"), "73_v2_age_groups_calibration"),
  std_v(P("validation", "74_fit_standardise_validation.csv"), "74_v2_fit_standardise"),
  std_v(P("validation", "75_sensitivity_validation.csv"), "75_v2_sensitivity"),
  std_v(P("validation", "76_corrections_diagnostics_validation.csv"), "76_v2_corrections_diagnostics"),
  std_v(P("validation", "77_figures_tables_validation.csv"), "77_v2_figures_tables"),
  dplyr::mutate(tr, script = "tests/test_primary_models_functions", section = test, detail = detail) |> dplyr::select(script, section, check, pass, detail),
  dplyr::mutate(out78, script = "78_v2_final_verification"),
  std_v("03_Output/mortality_timing_audit/validation/validation_checks.csv", "66_mortality_timing_audit (audit)"),
  std_v("03_Output/hospitalisation_timing_audit/validation/validation_checks.csv", "70_hospitalisation_timing_audit (audit)"))
readr::write_csv(vr, P("VALIDATION_RESULTS.csv"))


print(as.data.frame(out78[, c("section", "check", "pass")]), right = FALSE)
cat(sprintf("VALIDATION_RESULTS: %d checks, %d passed\n", nrow(vr), sum(vr$pass)))
if (!all(out78$pass) || !all(vr$pass)) stop("Final verification failed")
log78("done")
