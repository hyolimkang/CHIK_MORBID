# ---------------------------------------------------------------------------
# ref7_9profiles/r9_65_verification.R   (adapted from script 65)
#
# Independent verification of the nine-profile outputs. Runs in a fresh R
# process and re-derives every check from the STORED files and saved draws,
# not from the objects that created them.
#   A model provenance       B cohort counts and split of the old None group
#   C profile completeness (9 overall rows, 45 age x profile rows per outcome)
#   D overall = target-weighted mean of age-specific risks (point, every draw)
#   E RR = risk / risk(none7); RD = 100 x [risk - risk(none7)]; reference rows
#   F six within-count contrasts   G figure / table agreement
#   H numerical checks (bounds, finiteness, ordered intervals, Monte Carlo,
#     individual-level vs weighted standardisation)
#   I comparison outputs (A, B, C) and sensitivity outputs present and coherent
#   J original eight-profile outputs untouched; no individual records shared
#   K cohort-selection flowchart (attrition arithmetic, agreement with the
#     fitted cohorts and with the original flowchart's upper steps)
# Output: <r9_dir>/validation/final_verification_checks.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(readr); library(mgcv) })
source("02_Script/ref7_9profiles/r9_functions.R")
v <- function(section, check, pass, detail = "")
  tibble::tibble(section = section, check = check, pass = isTRUE(pass), detail = as.character(detail))
f <- function(...) file.path(r9_dir, ...)
rd <- function(...) readr::read_csv(f(...), show_col_types = FALSE)
tol <- 1e-10
res <- list(); add <- function(...) res[[length(res) + 1]] <<- v(...)
q <- function(x, p) as.numeric(quantile(x, p, names = FALSE))

risks <- rd("estimates", "overall_standardised_risks.csv")
rrs <- rd("estimates", "overall_standardised_RRs.csv")
full <- rd("estimates", "overall_profile_estimates_full.csv")
age <- rd("estimates", "age_specific_standardised_risks.csv")
age_rr <- rd("estimates", "age_specific_standardised_RRs.csv")
age_full <- rd("supplementary", "age_specific_profile_estimates.csv")
con <- rd("estimates", "within_count_standardised_RDs.csv")
sup <- rd("estimates", "profile_event_support.csv")
t2 <- rd("tables", "Table2_Joint_Profiles_Validated.csv")
tS <- rd("tables", "TableS_All_Profile_Estimates_Overall_and_Age_ref7.csv")
f1 <- rd("figures", "Figure1_plotted_values.csv")
f2 <- rd("figures", "Figure2_cells_and_display_status.csv")
f3 <- rd("figures", "Figure3_plotted_values.csv")
std <- readRDS(f("estimates", "primary_standardised_risk_draws.rds"))
prov <- rd("models", "model_provenance.csv")
ids <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
ref <- profile9_ref

## A. Provenance
for (nm in c("risks", "rrs", "age", "age_rr", "con", "t2", "f1", "f2", "f3"))
  add("A", paste("Only primary model IDs in", nm), all(get(nm)$model_id %in% ids), paste(unique(get(nm)$model_id), collapse = ", "))
add("A", "Hospitalisation estimates from H2; mortality from H0",
    all(risks$model_id[risks$outcome == "Hospitalisation"] == ids[["hosp"]]) &&
      all(risks$model_id[risks$outcome == "Chikungunya-attributed death"] == ids[["death"]]))
fits <- list(hospitalisation_H2 = readRDS(f("models", "hospitalisation_H2_profile9_primary.rds")),
             mortality_H0 = readRDS(f("models", "mortality_H0_profile9_primary.rds")))
for (m in names(fits)) {
  fo <- paste(deparse(formula(fits[[m]]), width.cutoff = 500L), collapse = "")
  expect <- paste(deparse(stats::as.formula(r9_formula(m, "profile9")), width.cutoff = 500L), collapse = "")
  add("A", paste("Saved model formula = validated formula with profile9:", m), identical(fo, expect), fo)
  add("A", paste("Saved model fitted with bam, binomial logit, fREML, discrete:", m),
      inherits(fits[[m]], "bam") && fits[[m]]$method == "fREML" && fits[[m]]$family$family == "binomial" &&
        fits[[m]]$family$link == "logit" && !is.null(fits[[m]]$dinfo),
      paste(fits[[m]]$method, "; discretised covariates:", !is.null(fits[[m]]$dinfo)))
  add("A", paste("Nine fitted profile levels in order, reference none7:", m),
      identical(levels(fits[[m]]$model$profile9), profile9_levels) && !anyNA(fits[[m]]$model$profile9))
  add("A", paste("Other covariates coded as validated (sex, factor year, state factor, exact age):", m),
      identical(levels(fits[[m]]$model$sex), c("female", "male")) && is.factor(fits[[m]]$model$year) &&
        setequal(levels(fits[[m]]$model$year), as.character(2017:2025)) && nlevels(fits[[m]]$model$uf_residence) == 27 &&
        is.numeric(fits[[m]]$model$age_years),
      sprintf("years %s; %d states", paste(range(as.integer(levels(fits[[m]]$model$year))), collapse = "-"),
              nlevels(fits[[m]]$model$uf_residence)))
  add("A", paste("No extra adjustment covariate (four other conditions not in the model):", m),
      setequal(all.vars(formula(fits[[m]])), c("y", "profile9", "sex", "year", "uf_residence", "age_years")))
  cd <- readRDS(f("estimates", ifelse(m == "hospitalisation_H2", "coefficient_draws_hospitalisation.rds",
                                      "coefficient_draws_mortality.rds")))
  add("A", paste("Coefficient draws match saved model (names, 4,000 draws, seed):", m),
      identical(cd$coef_names, names(coef(fits[[m]]))) && nrow(cd$beta_draws) == 4000 &&
        cd$seed == primary_models[[m]]$seed, paste(nrow(cd$beta_draws), "draws; seed", cd$seed))
  set.seed(cd$seed); re <- MASS::mvrnorm(4000, coef(fits[[m]]), stats::vcov(fits[[m]], unconditional = TRUE))
  add("A", paste("Draws regenerate exactly from the saved model, unconditional covariance and seed:", m),
      max(abs(re - cd$beta_draws)) == 0, sprintf("%.2e", max(abs(re - cd$beta_draws))))
}
add("A", "Provenance lists analyses A, B, C for both models, with input checksum",
    nrow(prov) == 6 && setequal(prov$analysis, names(r9_analyses)) && all(nchar(prov$dataset_md5) == 32) &&
      all(prov$dataset_md5 == unname(tools::md5sum(r9_data_path))), prov$dataset_md5[1])

## B. Cohort counts and the split
cnt <- sup |> group_by(outcome) |> summarise(n = sum(n_cases), e = sum(n_events))
recon <- rd("validation", "cohort_reconciliation.csv")
xt <- rd("validation", "crosstab_old_by_new_profile.csv")
sp <- rd("validation", "old_none_split_summary.csv")
incl <- rd("validation", "cohort_inclusion_original_vs_revised.csv")
uncl <- function(o) xt$n[xt$population == o & xt$age_group == "All ages" & xt$core_profile == "None" &
                           xt$profile9_status == "unclassifiable"]
add("B", "All cohort / mapping reconciliation checks passed (r9_62)", all(recon$pass[recon$type == "check"]),
    paste(sum(recon$pass[recon$type == "check"]), "/", sum(recon$type == "check")))
add("B", "Original benchmarks reproduced: eligible 1,074,796; hosp 776,072 / 25,363; death 983,947 / 1,050",
    all(c("1074796", "776072", "25363", "983947", "1050") %in% recon$observed[recon$type == "check"]))
add("B", "Hospitalisation nine-profile cohort = 776,072 - unclassifiable; events unchanged (25,363)",
    cnt$n[cnt$outcome == "hosp"] == expected_counts$hosp_n - uncl("hosp") && cnt$e[cnt$outcome == "hosp"] == expected_counts$hosp_events,
    sprintf("N = %d; unclassifiable = %d", cnt$n[cnt$outcome == "hosp"], uncl("hosp")))
add("B", "Mortality nine-profile cohort = 983,947 - unclassifiable; deaths unchanged (1,050)",
    cnt$n[cnt$outcome == "death"] == expected_counts$death_n - uncl("death") && cnt$e[cnt$outcome == "death"] == expected_counts$death_events,
    sprintf("N = %d; unclassifiable = %d", cnt$n[cnt$outcome == "death"], uncl("death")))
add("B", "Model objects fitted on exactly these cohorts (rows and events)",
    nrow(fits$hospitalisation_H2$model) == cnt$n[cnt$outcome == "hosp"] && sum(fits$hospitalisation_H2$y) == cnt$e[cnt$outcome == "hosp"] &&
      nrow(fits$mortality_H0$model) == cnt$n[cnt$outcome == "death"] && sum(fits$mortality_H0$y) == cnt$e[cnt$outcome == "death"])
for (o in c("hosp", "death")) {
  ms <- as.data.frame(table(fits[[ids[[o]]]]$model$profile9)); s9 <- sup[sup$outcome == o, ]
  ev <- tapply(fits[[ids[[o]]]]$y, fits[[ids[[o]]]]$model$profile9, sum)
  add("B", paste("Profile counts and events in the model frame = support file:", o),
      all(ms$Freq[match(s9$profile9, ms$Var1)] == s9$n_cases) && all(ev[s9$profile9] == s9$n_events))
}
xa <- xt |> filter(core_profile == "None") |> group_by(population, age_group) |>
  summarise(parts = sum(n[profile9_status %in% c("none7", "other_only", "unclassifiable")]),
            stray = sum(n[!profile9_status %in% c("none7", "other_only", "unclassifiable")]),
            total = sum(n), .groups = "drop")
add("B", "Cross-tab: old None = none7 + other_only + unclassifiable in all 18 population x age strata",
    nrow(xa) == 18 && all(xa$total == xa$parts) && all(xa$stray == 0) &&
      all(xa$total[order(xa$population, xa$age_group)] == sp$old_none_n[order(sp$population, sp$age_group)]))
xc <- xt |> filter(core_profile != "None")
add("B", "Cross-tab: seven core-positive profiles map only to themselves (counts off the diagonal = 0)",
    sum(xc$n[xc$profile9_status != xc$core_profile]) == 0 && all(xc$n[xc$profile9_status == xc$core_profile] >= 0))
t1o <- utils::read.csv("03_Output/tables/table1_updated/Table1_Updated_Values.csv", check.names = FALSE)
t1n <- function(lab, col) as.numeric(gsub(",", "", sub(" .*", "", t1o[[col]][t1o$characteristic == lab])))
lab7 <- c(DM = "DM only, n (%)", HTN = "HTN only, n (%)", CKD = "CKD only, n (%)", `DM+HTN` = "DM + HTN, n (%)",
          `DM+CKD` = "DM + CKD, n (%)", `HTN+CKD` = "HTN + CKD, n (%)", `DM+HTN+CKD` = "DM + HTN + CKD, n (%)")
osup <- readr::read_csv(file.path(pm_dir, "estimates", "profile_event_support.csv"), show_col_types = FALSE)
for (o in c("hosp", "death")) {
  s9 <- sup[sup$outcome == o, ]; s8 <- osup[osup$outcome == o, ]
  col <- ifelse(o == "hosp", "hospitalisation", "mortality")
  add("B", paste("Seven shared profiles: N and events = ORIGINAL stored support file and original Table 1:", o),
      all(s9$n_cases[match(names(lab7), s9$profile9)] == s8$n_cases[match(names(lab7), s8$core_profile)]) &&
        all(s9$n_events[match(names(lab7), s9$profile9)] == s8$n_events[match(names(lab7), s8$core_profile)]) &&
        all(s9$n_cases[match(names(lab7), s9$profile9)] == vapply(lab7, t1n, numeric(1), col = col)))
  add("B", paste("none7 + other_only + unclassifiable = ORIGINAL stored None (N and events):", o),
      sum(s9$n_cases[s9$profile9 %in% c("none7", "other_only")]) + uncl(o) == s8$n_cases[s8$core_profile == "None"] &&
        sum(s9$n_events[s9$profile9 %in% c("none7", "other_only")]) +
          xt$events[xt$population == o & xt$age_group == "All ages" & xt$core_profile == "None" & xt$profile9_status == "unclassifiable"] ==
          s8$n_events[s8$core_profile == "None"])
}
add("B", "Split summary: percentages recompute from counts (full denominator and classifiable denominator)",
    max(abs(sp$other_only_pct_of_old_none - 100 * sp$other_only_n / sp$old_none_n)) < tol &&
      max(abs(sp$other_only_pct_of_classifiable - 100 * sp$other_only_n / (sp$none7_n + sp$other_only_n))) < tol &&
      all(sp$old_none_n == sp$none7_n + sp$other_only_n + sp$unclassifiable_n) && nrow(sp) == 18)
add("B", "No rows dropped by any fit for missing predictors; rows used = cohort rows (A, B, C)",
    all(incl$n[grepl("Rows dropped", incl$step)] == 0) &&
      all(incl$n[grepl("fit C", incl$step)] == incl$n[incl$step == "Nine-profile outcome cohort"]))

## C. Profile completeness
for (m in ids) {
  r <- risks[risks$model_id == m, ]; a <- age_full[age_full$model_id == m, ]
  add("C", paste("Nine unique overall profile rows incl. none7 and other_only:", m),
      nrow(r) == 9 && identical(r$profile9, profile9_levels) && !anyDuplicated(r$profile9))
  add("C", paste("45 age x profile rows before any display filter, sparse cells retained and flagged:", m),
      nrow(a) == 45 && nrow(distinct(a, age_group, profile9)) == 45 && setequal(a$age_group, age_levels) &&
        !anyNA(a$support_category) && all(a$n_cases > 0),
      paste(names(table(a$support_category)), table(a$support_category), collapse = "; "))
  add("C", paste("Age x profile counts and events sum to the overall profile counts:", m),
      all((a |> group_by(profile9) |> summarise(n = sum(n_cases), e = sum(n_events)) |>
             inner_join(r, by = "profile9") |> mutate(ok = n == n_cases & e == n_events))$ok))
  add("C", paste("Support flags follow the existing rule (>=10 events and >=10 non-events = adequate):", m),
      identical(a$support_category, r9_support_category(a$n_events, a$n_nonevents)))
}
add("C", "Explicit reference key = none7 in every estimate file",
    all(c(risks$reference_profile, rrs$reference_profile, age_rr$reference_profile, t2$reference_profile) == ref))

## D. Overall = weighted age-specific, point and draw level
for (m in ids) {
  s <- std[[m]]; wa <- s$n_age / s$n_target
  pt <- max(abs(s$point - colSums(s$point_age * wa)))
  dr <- max(abs(s$draws - apply(s$draws_age, c(1, 3), function(x) sum(x * wa))))
  add("D", paste("Overall = target-weighted mean of age-specific risks (point, 9 profiles):", m), pt < 1e-12, sprintf("%.2e", pt))
  add("D", paste("Overall = target-weighted mean of age-specific risks (all 4,000 draws x 9 profiles):", m),
      dr < 1e-12 && all(dim(s$draws) == c(4000, 9)) && all(dim(s$draws_age) == c(4000, 5, 9)), sprintf("%.2e", dr))
  a <- age[age$model_id == m, ]
  wcsv <- a |> group_by(profile9) |> summarise(w = sum(std_risk_pct * n_target_age) / sum(n_target_age))
  o <- risks[risks$model_id == m, ] |> inner_join(wcsv, by = "profile9")
  add("D", paste("Identity holds in the published CSVs:", m), nrow(o) == 9 && max(abs(100 * o$risk - o$w)) < 1e-9,
      sprintf("%.2e", max(abs(100 * o$risk - o$w))))
  add("D", paste("Age groups partition the target; target = fitted cohort (same target for every profile):", m),
      sum(s$n_age) == s$n_target && s$n_target == nrow(fits[[m]]$model) &&
        all(s$n_age == as.numeric(table(cut_age(fits[[m]]$model$age_years)))))
}

## E. RR / RD consistency (point and limits recomputed from the stored draws)
for (m in ids) {
  s <- std[[m]]; r <- rrs[rrs$model_id == m, ]; r <- r[match(names(s$point), r$profile9), ]
  ri <- risks[risks$model_id == m, ]; ri <- ri[match(names(s$point), ri$profile9), ]
  rr_d <- s$draws / s$draws[, ref]; rd_d <- s$draws - s$draws[, ref]
  add("E", paste("Stored point risks = stored draws object (9 profiles):", m), max(abs(ri$risk - s$point)) < tol)
  add("E", paste("Risk limits = 2.5th / 97.5th percentiles of draws:", m),
      max(abs(c(ri$risk_lower - apply(s$draws, 2, q, 0.025), ri$risk_upper - apply(s$draws, 2, q, 0.975)))) < tol)
  add("E", paste("RR = risk / risk(none7), unrounded:", m), max(abs(r$rr - ri$risk / ri$risk[ri$profile9 == ref])) < tol)
  add("E", paste("RR limits = percentiles of within-draw ratios (not ratios of limits):", m),
      max(abs(c(r$rr_lower - apply(rr_d, 2, q, 0.025), r$rr_upper - apply(rr_d, 2, q, 0.975)))) < tol)
  add("E", paste("RD = 100 x [risk - risk(none7)], percentage points, unrounded:", m),
      max(abs(r$rd_pp - 100 * (ri$risk - ri$risk[ri$profile9 == ref]))) < tol)
  add("E", paste("RD limits = percentiles of within-draw differences:", m),
      max(abs(c(r$rd_lower_pp - 100 * apply(rd_d, 2, q, 0.025), r$rd_upper_pp - 100 * apply(rd_d, 2, q, 0.975)))) < tol)
  add("E", paste("Reference: RR = 1 and RD = 0 in the table and in every draw:", m),
      all(rr_d[, ref] == 1) && all(rd_d[, ref] == 0) &&
        with(r[r$profile9 == ref, ], rr == 1 && rr_lower == 1 && rr_upper == 1 && rd_pp == 0 && rd_lower_pp == 0 && rd_upper_pp == 0))
  add("E", paste("Risk per 10,000 = 1e4 x risk; crude risk = events / N:", m),
      max(abs(ri$risk_per_10000 - 1e4 * ri$risk)) < 1e-9 && max(abs(ri$crude_risk_pct - 100 * ri$n_events / ri$n_cases)) < tol)
  a <- age_full[age_full$model_id == m, ]
  chk <- sapply(seq_len(nrow(a)), function(i) {
    g <- a$age_group[i]; p <- a$profile9[i]; d <- s$draws_age[, g, p]; d0 <- s$draws_age[, g, ref]
    max(abs(c(a$std_risk_pct[i] - 100 * s$point_age[g, p], a$rr[i] - s$point_age[g, p] / s$point_age[g, ref],
              a$rd_pp[i] - 100 * (s$point_age[g, p] - s$point_age[g, ref]),
              a$std_risk_lower_pct[i] - 100 * q(d, 0.025), a$std_risk_upper_pct[i] - 100 * q(d, 0.975),
              a$rr_lower[i] - q(d / d0, 0.025), a$rr_upper[i] - q(d / d0, 0.975),
              a$rd_lower_pp[i] - 100 * q(d - d0, 0.025), a$rd_upper_pp[i] - 100 * q(d - d0, 0.975))))
  })
  add("E", paste("Age-specific risks, RRs, RDs and limits recompute from draws (45 cells; age-matched reference):", m),
      max(chk) < tol, sprintf("%.2e", max(chk)))
  add("E", paste("Age-specific reference rows: RR = 1, RD = 0:", m),
      with(a[a$profile9 == ref, ], all(rr == 1 & rr_lower == 1 & rr_upper == 1 & rd_pp == 0 & rd_lower_pp == 0 & rd_upper_pp == 0)))
}

## F. Within-count contrasts
for (m in ids) {
  s <- std[[m]]; cm <- con[con$model_id == m, ]
  rdp <- 100 * (s$point[cm$profile_a] - s$point[cm$profile_b])
  lim <- function(p) mapply(function(a, b) q(100 * (s$draws[, a] - s$draws[, b]), p), cm$profile_a, cm$profile_b)
  add("F", paste("The original six contrasts, same order and direction; no zero-core-condition profile:", m),
      nrow(cm) == 6 && identical(cm$profile_a, contrast_defs$profile_a) && identical(cm$profile_b, contrast_defs$profile_b) &&
        identical(cm$group, contrast_defs$group) && !any(c(cm$profile_a, cm$profile_b) %in% c("none7", "other_only")))
  add("F", paste("RD = 100 x [risk(a) - risk(b)], unrounded:", m), max(abs(cm$rd_pp - rdp)) < tol)
  add("F", paste("RD pointwise limits from paired draws:", m),
      max(abs(c(cm$rd_lower_pp - lim(0.025), cm$rd_upper_pp - lim(0.975)))) < tol)
  add("F", paste("Bonferroni-simultaneous limits at 1 - 0.05/6 (original multiplicity adjustment):", m),
      max(abs(c(cm$rd_lower_simult_pp - lim(0.05 / 12), cm$rd_upper_simult_pp - lim(1 - 0.05 / 12)))) < tol)
  add("F", paste("Sparse flag = either profile < 10 events; counts match support file:", m),
      identical(cm$sparse, pmin(cm$n_events_a, cm$n_events_b) < 10) &&
        all(cm$n_events_a == sup$n_events[sup$outcome == names(ids)[ids == m]][match(cm$profile_a, sup$profile9[sup$outcome == names(ids)[ids == m]])]))
}

## G. Figure-table consistency
j <- inner_join(f1, t2, by = c("model_id", "profile9"), suffix = c("_f1", "_t2"))
add("G", "Figure 1 = Table 2 (risks, RRs, CIs; 18 rows)", nrow(j) == 18 &&
      max(abs(c(100 * j$risk - j$std_risk_pct, 100 * j$risk_lower - j$std_risk_lower_pct,
                100 * j$risk_upper - j$std_risk_upper_pct, j$rr_f1 - j$rr_t2, j$rr_lower_f1 - j$rr_lower_t2,
                j$rr_upper_f1 - j$rr_upper_t2))) < tol)
jt <- inner_join(t2, rrs, by = c("model_id", "profile9"), suffix = c("", "_c")) |> inner_join(risks, by = c("model_id", "profile9"), suffix = c("", "_r"))
add("G", "Table 2 = canonical estimates (risk, RR, RD, counts)", nrow(jt) == 18 &&
      max(abs(c(jt$std_risk_pct - 100 * jt$risk, jt$rr - jt$rr_c, jt$rd_pp - jt$rd_pp_c, jt$n_cases - jt$n_cases_r, jt$n_events - jt$n_events_r))) < tol)
t2txt <- sprintf("%.2f (%.2f–%.2f)", t2$std_risk_pct, t2$std_risk_lower_pct, t2$std_risk_upper_pct)
add("G", "Table 2 displayed strings = rounded canonical values; reference row shown as reference",
    identical(t2txt, t2$risk_display) && all(t2$rr_display[t2$profile9 == ref] == "1.00 (reference)") &&
      identical(sprintf("%.2f (%.2f–%.2f)", t2$rr, t2$rr_lower, t2$rr_upper)[t2$profile9 != ref], t2$rr_display[t2$profile9 != ref]))
f3j <- f3 |> left_join(transmute(t2, model_id, profile_a = profile9, ta = std_risk_pct), by = c("model_id", "profile_a")) |>
  left_join(transmute(t2, model_id, profile_b = profile9, tb = std_risk_pct), by = c("model_id", "profile_b"))
add("G", "Figure 3: six comparisons per outcome; RDs = differences of Table 2 risks", nrow(f3j) == 12 &&
      all(table(f3j$model_id) == 6) && max(abs(f3j$rd_pp - (f3j$ta - f3j$tb))) < tol)
f2j <- inner_join(f2, age, by = c("model_id", "age_group", "profile9"), suffix = c("", "_c"))
add("G", "Figure 2 cells = canonical age-specific estimates (90 cells before display filter)",
    nrow(f2) == 90 && nrow(f2j) == 90 && max(abs(c(f2j$std_risk_pct - f2j$std_risk_pct_c, f2j$std_risk_lower_pct - f2j$std_risk_lower_pct_c,
                                                   f2j$std_risk_upper_pct - f2j$std_risk_upper_pct_c))) < tol)
add("G", "Figure 2 display rule: reference always shown; others only with >= 10 events and >= 10 non-events",
    identical(f2$shown, f2$profile9 == ref | (f2$n_events >= 10 & f2$n_nonevents >= 10)),
    paste("shown:", paste(names(table(f2$panel[f2$shown])), table(f2$panel[f2$shown]), collapse = ", ")))
add("G", "Figure 1 sparse flag = < 10 events (open markers)", identical(f1$sparse, f1$n_events < 10))
tj <- tS |> filter(age_group != "All ages") |> inner_join(age_full, by = c("model_id", "age_group", "profile9"), suffix = c("", "_c"))
add("G", "Supplementary full table (108 rows) = canonical overall and age-specific estimates",
    nrow(tS) == 108 && nrow(tj) == 90 && max(abs(c(tj$std_risk_pct - tj$std_risk_pct_c, tj$rr - tj$rr_c, tj$rd_pp - tj$rd_pp_c))) < tol &&
      max(abs((tS |> filter(age_group == "All ages") |> inner_join(full, by = c("model_id", "profile9"), suffix = c("", "_c")) |>
                 mutate(d = abs(std_risk_pct - std_risk_pct_c) + abs(rr - rr_c) + abs(rd_pp - rd_pp_c)))$d)) < tol)
cross <- rd("validation", "cross_figure_consistency.csv")
add("G", "r9_64 cross-figure checks all passed", all(cross$pass), paste(sum(cross$pass), "/", nrow(cross)))
outs <- c(file.path("figures", paste0(rep(c("Figure1_Overall_RR_ref7", "Figure2_Age_Specific_Risks_ref7", "Figure3_Within_Count_RD_ref7"), each = 3),
                                      c(".pdf", ".png", ".svg"))),
          file.path("legends", c(paste0("Figure", 1:3, "_Title_and_Legend.docx"), "Figure_and_table_legends_ref7.md")),
          file.path("tables", c("Table1_Study_Population_ref7.docx", "Table1_Study_Population_ref7.png", "Table1_ref7_Values.csv",
                                "Table2_Joint_Profiles_ref7.docx", "Table2_Joint_Profiles_ref7.png")),
          file.path("supplementary", c("Supp_hospital_age_specific_RR_H2.pdf", "Supp_hospital_age_specific_RR_H2.png",
                                       "Supp_mortality_age_specific_RR_H0.pdf", "Supp_mortality_age_specific_RR_H0.png")))
add("G", "All figure, table and legend files present and non-empty (original formats: PDF, PNG, SVG, DOCX)",
    all(file.exists(f(outs))) && all(file.size(f(outs)) > 0), paste(sum(file.exists(f(outs))), "/", length(outs)))
leg <- paste(readLines(f("legends", "Figure_and_table_legends_ref7.md"), warn = FALSE), collapse = " ")
t1note <- paste(readLines(f("tables", "Table1_ref7_note.md"), warn = FALSE), collapse = " ")
add("G", "Legends: reference label, all-seven-fields footnote, other-conditions-allowed statement; no 'healthy'",
    grepl("no recorded underlying conditions", leg, ignore.case = TRUE) && grepl("all seven", leg) &&
      lengths(regmatches(leg, gregexpr("may also have", leg))) >= 5 && !grepl("healthy", paste(leg, t1note), ignore.case = TRUE) &&
      grepl("may also have", t1note) && grepl("explicitly recorded as absent", t1note))
nfmt <- function(x) format(x, big.mark = ",", trim = TRUE)
add("G", "Legends quote the revised denominators (N and events of both nine-profile cohorts)",
    all(sapply(c(nfmt(cnt$n), nfmt(cnt$e)), grepl, x = leg, fixed = TRUE)) &&
      !grepl("776,072", leg, fixed = TRUE) && !grepl("983,947", leg, fixed = TRUE), paste(nfmt(cnt$n), collapse = "; "))
t1 <- utils::read.csv(f("tables", "Table1_ref7_Values.csv"), check.names = FALSE)
t1v <- function(lab, col) as.numeric(gsub(",", "", sub(" .*", "", t1[[col]][grepl(lab, t1$characteristic, fixed = TRUE)])))
add("G", "Table 1 (nine profiles) = model support counts; all Table 1 checks passed",
    all(utils::read.csv(f("tables", "Table1_ref7_checks.csv"))$pass) &&
      t1v("Final analysis cohort", "hospitalisation") == cnt$n[cnt$outcome == "hosp"] &&
      t1v("Final analysis cohort", "mortality") == cnt$n[cnt$outcome == "death"] &&
      t1v("Other conditions only", "hospitalisation") == sup$n_cases[sup$outcome == "hosp" & sup$profile9 == "other_only"] &&
      t1v("No recorded underlying conditions", "mortality") == sup$n_cases[sup$outcome == "death" & sup$profile9 == "none7"])

## H. Numerical checks
for (m in ids) {
  s <- std[[m]]
  add("H", paste("All draw probabilities in (0, 1) and finite, overall and by age:", m),
      all(is.finite(s$draws)) && all(s$draws > 0 & s$draws < 1) && all(is.finite(s$draws_age)) && all(s$draws_age > 0 & s$draws_age < 1))
}
ord <- function(lo, x, hi) all(lo <= x & x <= hi)
add("H", "Overall risk intervals ordered and contain point estimates", ord(risks$risk_lower, risks$risk, risks$risk_upper))
add("H", "Overall RR / RD intervals ordered and contain point estimates",
    ord(rrs$rr_lower, rrs$rr, rrs$rr_upper) && ord(rrs$rd_lower_pp, rrs$rd_pp, rrs$rd_upper_pp))
exc <- sum(!(age$std_risk_lower_pct <= age$std_risk_pct & age$std_risk_pct <= age$std_risk_upper_pct))
add("H", "Age-specific risk intervals ordered and contain point estimates", exc == 0, paste(exc, "exceptions"))
add("H", "Age-specific RR / RD intervals ordered and contain point estimates",
    ord(age_rr$rr_lower, age_rr$rr, age_rr$rr_upper) && ord(age_rr$rd_lower_pp, age_rr$rd_pp, age_rr$rd_upper_pp))
add("H", "Within-count RD / RR intervals ordered; simultaneous intervals contain pointwise intervals",
    ord(con$rd_lower_pp, con$rd_pp, con$rd_upper_pp) && ord(con$rr_lower, con$rr, con$rr_upper) &&
      all(con$rd_lower_simult_pp <= con$rd_lower_pp & con$rd_upper_simult_pp >= con$rd_upper_pp))
add("H", "No missing / infinite values in reported estimates; risks within [0, 100]%",
    all(sapply(list(risks, rrs, age, age_rr, con), function(x) all(is.finite(as.matrix(x[sapply(x, is.numeric)]))))) &&
      all(age$std_risk_upper_pct < 100 & age$std_risk_lower_pct > 0) && all(risks$risk_upper < 1 & risks$risk_lower > 0))
mc <- rd("validation", "monte_carlo_check_4000_vs_1000_draws.csv") |> filter(analysis == "C9_ref7")
mc_max <- function(d) max(abs(as.matrix(d[, grep("rel_diff", names(d))])), na.rm = TRUE)
add("H", "Monte Carlo: first-1,000- vs 4,000-draw CI limits within 5% (profiles with >= 10 events)",
    nrow(mc) == 18 && mc_max(mc[mc$n_events >= 10, ]) < 0.05,
    sprintf("max %.3f; sparse profiles max %.3f (reported only)", mc_max(mc[mc$n_events >= 10, ]), mc_max(mc[mc$n_events < 10, ])))
dc <- rd("validation", "draw_level_standardisation_checks.csv")
add("H", "Frequency-weighted = individual-level standardisation (rel. diff < 1e-8; A, B, C)",
    nrow(dc) == 2 * (8 + 8 + 9) && max(abs(dc$rel_diff)) < 1e-8 && all(dc$identity_pass), sprintf("%.2e", max(abs(dc$rel_diff))))
## Independent re-standardisation of the reference and other_only from the saved model (point; individual level).
for (m in ids) {
  fit <- fits[[m]]; nd <- fit$model[, c("age_years", "sex", "year", "uf_residence")]
  pt <- sapply(c("none7", "other_only", "DM+HTN+CKD"), function(p) {
    nd$profile9 <- factor(p, levels = profile9_levels); mean(stats::predict(fit, newdata = nd, type = "response")) })
  r <- risks[risks$model_id == m, ]
  add("H", paste("Independent g-computation from the saved model reproduces stored risks (3 profiles):", m),
      max(abs(pt / r$risk[match(names(pt), r$profile9)] - 1)) < 1e-8,
      sprintf("%.2e", max(abs(pt / r$risk[match(names(pt), r$profile9)] - 1))))
}
ver <- rd("validation", "primary_model_verification.csv")
add("H", "Fits: converged, full-rank design, finite coefficients, positive-definite covariance (A, B, C)",
    all(ver$converged) && all(ver$design_rank == ver$design_columns) && all(ver$all_coef_finite) && all(ver$vcov_positive_definite) &&
      all(ver$rows_used_equal_cohort) && all(ver$profile_levels_ok))
add("H", "Fit warnings limited to the known benign mgcv messages",
    all(unlist(strsplit(ver$warnings[!is.na(ver$warnings)], " | ", fixed = TRUE)) %in%
          c("openMP not available: single threaded computation only", "model has repeated 1-d smooths of same variable.")),
    paste(unique(unlist(strsplit(ver$warnings[!is.na(ver$warnings)], " | ", fixed = TRUE))), collapse = " | "))

## I. Comparison and sensitivity outputs
cmp <- rd("comparison", "comparison_eight_vs_nine_profiles.csv")
refr <- rd("comparison", "reference_risks_old_none_vs_none7_and_other_only.csv")
shr <- rd("comparison", "shared_profiles_eight_vs_nine.csv")
add("I", "Comparison CSV covers overall, age-specific and within-count quantities for A, B and C",
    all(c("overall", "age-specific", "within-count contrast") %in% cmp$quantity) &&
      all(c("A_est", "B_est", "C_est", "A_denominator", "B_denominator", "C_denominator") %in% names(cmp)) &&
      !anyNA(cmp$C_est) && all(is.na(cmp$B_est) == (cmp$item == "other_only")))
add("I", "Comparison C columns = canonical nine-profile estimates; C - B recomputes",
    max(abs((cmp |> filter(quantity == "overall", metric == "RR vs reference", item %in% core_positive_levels) |>
               inner_join(rrs, by = c("model_id", "item" = "profile9")) |> mutate(d = C_est - rr))$d)) < tol &&
      max(abs(cmp$C_minus_B - (cmp$C_est - cmp$B_est)), na.rm = TRUE) < tol)
add("I", "Shared profiles: N and events identical under the eight- and nine-profile definitions (B vs C)",
    all(shr$counts_identical_B_C) && nrow(shr) == 2 * 6 * 7 * 3)
add("I", "Reference-risk table: old None, none7 and other_only shown separately, overall and 5 age bands, both outcomes",
    nrow(refr) == 12 && !anyNA(refr[, c("B_old_none_risk_pct", "C_none7_risk_pct", "C_other_only_risk_pct")]) &&
      all(refr$B_old_none_n == refr$C_none7_n + refr$C_other_only_n))
rep <- rd("comparison", "A_refit_vs_stored_original_estimates.csv")
pt_rows <- grepl(", point", rep$check, fixed = TRUE); ct_rows <- grepl("Counts", rep$check)
add("I", "Analysis A reproduces the stored original point estimates (rel. diff < 1e-6) and counts",
    all(rep$max_abs_relative_difference[pt_rows] < 1e-6) && all(rep$max_abs_relative_difference[ct_rows] == 0),
    sprintf("max point rel. diff %.2e; CI limits (Monte Carlo, platform-specific draws) max rel. diff %.3f",
            max(rep$max_abs_relative_difference[pt_rows]),
            max(rep$max_abs_relative_difference[grepl("95% limits$|limits \\(non-reference\\)$", rep$check)])))
sf <- rd("validation", "sensitivity_model_fits.csv"); sa <- rd("supplementary", "primary_vs_alternative_models.csv")
ss <- rd("validation", "sensitivity_overall_summary.csv")
add("I", "Sensitivity: the ten script-63 refits present, 1,000 draws each, nine profiles each, no fit warnings beyond benign",
    nrow(sf) == 10 && all(sf$draws == 1000) && identical(sf$draw_seed, 6300 + 1:10) &&
      all((sa |> group_by(model_id) |> summarise(n = n_distinct(profile9)))$n == 9) && nrow(ss) == 10 &&
      all(unlist(strsplit(sf$warnings[!is.na(sf$warnings)], " | ", fixed = TRUE)) %in%
            c("openMP not available: single threaded computation only", "model has repeated 1-d smooths of same variable.")))
add("I", "Sensitivity: primary rows in the sensitivity file = canonical estimates; reference RR = 1 in every model",
    max(abs((sa |> filter(role == "PRIMARY") |> inner_join(rrs, by = c("model_id", "profile9"), suffix = c("", "_c")) |>
               mutate(d = rr - rr_c))$d)) < tol && all(sa$rr[sa$profile9 == ref] == 1))
el <- rd("validation", "sensitivity_eligibility_changes.csv")
add("I", "Sensitivity: state-year completeness from the original source population; qualifying set documented",
    el$value[grepl("Qualifying sets identical", el$item)] == 1, paste(el$value[2], "qualifying state-years"))

## J. Original outputs untouched; nothing individual-level in shareable outputs
gs <- tryCatch(system("git status --porcelain -- 03_Output/primary_models_H2_H0_final 02_Script/primary_models_functions.R 02_Script/62_primary_models_fit_standardise.R 02_Script/63_primary_models_sensitivity.R 02_Script/64_primary_models_figures_tables.R 02_Script/65_primary_models_verification.R 02_Script/figure_revision_theme.R",
                      intern = TRUE), error = function(e) "git unavailable")
add("J", "Original eight-profile outputs and scripts 62-65 unmodified (git status clean for those paths)", length(gs) == 0,
    paste(gs, collapse = " | "))
csvs <- list.files(r9_dir, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
big <- csvs[vapply(csvs, function(p) length(readLines(p, warn = FALSE)), integer(1)) > 2000]
add("J", "No CSV in the output folder is record-level (all aggregate tables, <= 2,000 lines)", length(big) == 0,
    paste(length(csvs), "CSV files;", paste(basename(big), collapse = ", ")))
rds_files <- list.files(r9_dir, pattern = "\\.rds$", recursive = TRUE)
ign <- tryCatch(system2("git", c("check-ignore", shQuote(file.path(r9_dir, rds_files[grepl("^models/", rds_files)]))), stdout = TRUE),
                error = function(e) character())
add("J", "Fitted model objects (embed the model frame) are confined to models/ and git-ignored",
    sum(grepl("^models/", rds_files)) == 2 && length(ign) == 2 &&
      all(grepl("^(models/|estimates/coefficient_draws_|estimates/primary_standardised_risk_draws|comparison/comparator_standardised_risk_draws)", rds_files)),
    paste(rds_files, collapse = "; "))

## K. Cohort-selection flowchart
fa <- rd("figures", "SuppFigure_Cohort_Flowchart_ref7_attrition.csv")
orig_fa <- readr::read_csv("03_Output/tables/figure_cohort_flow_attrition.csv", show_col_types = FALSE)
inc <- rd("validation", "cohort_inclusion_original_vs_revised.csv")
fa_row <- function(pat) fa[grepl(pat, fa$step, fixed = TRUE), ]
add("K", "Flowchart attrition arithmetic: excluded = parent - retained; sequential chain; both outcome cohorts start from the classified population",
    nrow(fa) == 8 && all(fa$excluded_n[-1] == fa$parent_n[-1] - fa$retained_n[-1]) &&
      all(fa$parent_n[2:6] == fa$retained_n[1:5]) && all(fa$parent_n[7:8] == fa$retained_n[6]))
add("K", "Flowchart upper steps (records to core-3 population) identical to the original flowchart (22_figure_cohort_flow.R)",
    identical(as.numeric(fa$retained_n[1:5]), as.numeric(orig_fa$retained_n[1:5])) &&
      identical(as.numeric(fa$excluded_n[2:5]), as.numeric(orig_fa$excluded_n[2:5])),
    paste(format(fa$retained_n[1:5], big.mark = ","), collapse = " -> "))
add("K", "Flowchart outcome-status exclusions identical to the original flowchart (unclassifiable cases all have known outcomes)",
    fa_row("Hospitalisation cohort")$excluded_n == orig_fa$excluded_n[6] && fa_row("Mortality cohort")$excluded_n == orig_fa$excluded_n[7] &&
      orig_fa$retained_n[6] - fa_row("Hospitalisation cohort")$retained_n == fa_row("Classified")$excluded_n &&
      orig_fa$retained_n[7] - fa_row("Mortality cohort")$retained_n == fa_row("Classified")$excluded_n)
fsum <- sup |> group_by(outcome) |> summarise(n = sum(n_cases), e = sum(n_events), .groups = "drop")
add("K", "Flowchart final cohorts (N, events) = sums over the nine profiles in the support table and the stage-62 inclusion table",
    fa_row("Hospitalisation cohort")$retained_n == fsum$n[fsum$outcome == "hosp"] &&
      fa_row("Hospitalisation cohort")$events == fsum$e[fsum$outcome == "hosp"] &&
      fa_row("Mortality cohort")$retained_n == fsum$n[fsum$outcome == "death"] &&
      fa_row("Mortality cohort")$events == fsum$e[fsum$outcome == "death"] &&
      fa_row("Hospitalisation cohort")$retained_n == inc$n[inc$outcome == "hosp" & inc$step == "Nine-profile outcome cohort"] &&
      fa_row("Mortality cohort")$retained_n == inc$n[inc$outcome == "death" & inc$step == "Nine-profile outcome cohort"] &&
      all(fa_row("Classified")$excluded_n == inc$n[grepl("^Excluded from nine-profile fit", inc$step)]),
    sprintf("hosp %s (%s events); death %s (%s events); unclassifiable %s",
            format(fa_row("Hospitalisation cohort")$retained_n, big.mark = ","), format(fa_row("Hospitalisation cohort")$events, big.mark = ","),
            format(fa_row("Mortality cohort")$retained_n, big.mark = ","), format(fa_row("Mortality cohort")$events, big.mark = ","),
            fa_row("Classified")$excluded_n))
fl_files <- c(f("figures", paste0("SuppFigure_Cohort_Flowchart_ref7.", c("pdf", "svg", "png"))),
              f("legends", paste0("SF_Cohort_Flowchart_ref7_Title_and_Legend.", c("docx", "md"))))
fl_leg <- paste(readLines(fl_files[5], warn = FALSE), collapse = " ")
add("K", "Flowchart figure (PDF, SVG, PNG) and legend (DOCX, Markdown) present; legend Ns match the attrition table",
    all(file.exists(fl_files)) && all(file.size(fl_files) > 0) &&
      all(vapply(format(c(fa$retained_n[5:8], fa_row("Hospitalisation cohort")$events, fa_row("Mortality cohort")$events), big.mark = ",", trim = TRUE),
                 function(x) grepl(x, fl_leg, fixed = TRUE), logical(1))))

out <- dplyr::bind_rows(res)
readr::write_csv(out, f("validation", "final_verification_checks.csv"))
print(as.data.frame(out), right = FALSE)
message(sprintf("[r9-65] %d / %d checks passed", sum(out$pass), nrow(out)))
if (!all(out$pass)) stop("Verification failed")
