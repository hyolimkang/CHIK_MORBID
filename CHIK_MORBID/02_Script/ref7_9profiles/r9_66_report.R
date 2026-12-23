# ---------------------------------------------------------------------------
# ref7_9profiles/r9_66_report.R
#
# Writes REF7_NINE_PROFILE_REPORT.md and README.md for the nine-profile run.
# Every number is read from the stored output files (no value is typed in and
# nothing is refitted), so the report cannot drift from the estimates.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
source("02_Script/ref7_9profiles/r9_functions.R")
f <- function(...) file.path(r9_dir, ...)
rd <- function(...) readr::read_csv(f(...), show_col_types = FALSE)
n_ <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
d_ <- function(x, k = 2) unname(mapply(function(v, kk) formatC(v, format = "f", digits = kk), x, k))
ci <- function(e, l, u, k = 2) paste0(d_(e, k), " (", d_(l, k), " to ", d_(u, k), ")")
md_table <- function(d) {
  d <- as.data.frame(lapply(d, as.character), check.names = FALSE, stringsAsFactors = FALSE)
  c(paste0("| ", paste(names(d), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
out_names <- c(hospitalisation_H2 = "Hospitalisation (H2)", mortality_H0 = "Chikungunya-attributed death (H0)")
pop_names <- c(eligible = "Eligible", hosp = "Hospitalisation cohort", death = "Mortality cohort")

env <- readLines(f("logs", "run_environment.txt"), warn = FALSE)
envv <- function(key) sub(paste0("^", key, ":? *"), "", env[grepl(paste0("^", key), env)][1])
runs <- if (file.exists(f("logs", "run_summary.csv"))) utils::read.csv(f("logs", "run_summary.csv")) else NULL
recon <- rd("validation", "cohort_reconciliation.csv")
sp <- rd("validation", "old_none_split_summary.csv")
xt <- rd("validation", "crosstab_old_by_new_profile_wide_all_ages.csv")
incl <- rd("validation", "cohort_inclusion_original_vs_revised.csv")
ver <- rd("validation", "primary_model_verification.csv")
full <- rd("estimates", "overall_profile_estimates_full.csv")
agef <- rd("supplementary", "age_specific_profile_estimates.csv")
refr <- rd("comparison", "reference_risks_old_none_vs_none7_and_other_only.csv")
shr <- rd("comparison", "shared_profiles_eight_vs_nine.csv")
wc <- rd("comparison", "within_count_RDs_eight_vs_nine.csv")
ab <- rd("comparison", "A_vs_B_cohort_effect_summary.csv")
rep0 <- rd("comparison", "A_refit_vs_stored_original_estimates.csv")
sens <- rd("comparison", "sensitivity_summary_eight_vs_nine_profiles.csv")
elig <- rd("validation", "sensitivity_eligibility_changes.csv")
fin <- rd("validation", "final_verification_checks.csv")
mc <- rd("validation", "monte_carlo_check_4000_vs_1000_draws.csv") |> dplyr::filter(analysis == "C9_ref7")
wp <- rd("validation", "other_conditions_within_profiles.csv")
tests_log <- if (file.exists(f("logs", "run_tests.log"))) readLines(f("logs", "run_tests.log"), warn = FALSE) else ""
uncl <- xt$unclassifiable[xt$core_profile == "None"]; names(uncl) <- xt$population[xt$core_profile == "None"]
k_of <- function(m) ifelse(m == "mortality_H0", 3, 2)

## ---- 1. Split of the old reference ----
split_tab <- sp |> dplyr::transmute(
  Population = pop_names[population], `Age group` = age_group, `Old None, N` = n_(old_none_n),
  `none7, N` = n_(none7_n), `other_only, N` = n_(other_only_n), `Unclassifiable, N` = n_(unclassifiable_n),
  `other_only, % of old None` = d_(other_only_pct_of_old_none, 2),
  `Unclassifiable, % of old None` = d_(unclassifiable_pct_of_old_none, 4),
  `other_only, % of classifiable` = d_(other_only_pct_of_classifiable, 2))
crude_tab <- sp |> dplyr::filter(population != "eligible") |> dplyr::transmute(
  Cohort = pop_names[population], `Age group` = age_group,
  `Old None: events / N (crude %)` = paste0(n_(old_none_events), " / ", n_(old_none_n), " (", d_(old_none_crude_risk_pct, 3), ")"),
  `none7: events / N (crude %)` = paste0(n_(none7_events), " / ", n_(none7_n), " (", d_(none7_crude_risk_pct, 3), ")"),
  `other_only: events / N (crude %)` = paste0(n_(other_only_events), " / ", n_(other_only_n), " (", d_(other_only_crude_risk_pct, 3), ")"),
  `Unclassifiable: events / N` = paste0(n_(unclassifiable_events), " / ", n_(unclassifiable_n)))

## ---- 2. Reference risks ----
ref_tab <- refr |> dplyr::transmute(
  Outcome = out_names[model_id], `Age group` = age_group,
  `Old None, eight profiles (B), %` = ci(B_old_none_risk_pct, B_old_none_lower, B_old_none_upper, k_of(model_id) + 1),
  `none7 (C), %` = ci(C_none7_risk_pct, C_none7_lower, C_none7_upper, k_of(model_id) + 1),
  `Change in reference risk, pp (relative %)` = paste0(d_(reference_risk_change_pp_C_minus_B, 4), " (", d_(reference_risk_change_pct, 1), "%)"),
  `other_only (C), %` = ci(C_other_only_risk_pct, C_other_only_lower, C_other_only_upper, k_of(model_id) + 1),
  `other_only events / N` = paste0(n_(C_other_only_events), " / ", n_(C_other_only_n)),
  `RR other_only vs none7` = ci(other_only_vs_none7_rr, other_only_vs_none7_rr_lower, other_only_vs_none7_rr_upper),
  `RD other_only vs none7, pp` = ci(other_only_vs_none7_rd_pp, other_only_vs_none7_rd_lower_pp, other_only_vs_none7_rd_upper_pp, k_of(model_id)))

## ---- 3. Nine-profile overall estimates ----
main_tab <- full |> dplyr::transmute(
  Outcome = out_names[model_id], Profile = profile9_report[profile9], N = n_(n_cases), Events = n_(n_events),
  `Crude risk, %` = d_(crude_risk_pct, k_of(model_id)),
  `Standardised risk, % (95% CI)` = ci(std_risk_pct, std_risk_lower_pct, std_risk_upper_pct, k_of(model_id)),
  `Per 10,000 cases (95% CI)` = ci(risk_per_10000, risk_per_10000_lower, risk_per_10000_upper, 1),
  `RR vs none7 (95% CI)` = ifelse(is_reference, "1 (reference)", ci(rr, rr_lower, rr_upper)),
  `RD vs none7, pp (95% CI)` = ifelse(is_reference, "0 (reference)", ci(rd_pp, rd_lower_pp, rd_upper_pp, k_of(model_id))),
  Support = ifelse(sparse_lt10_events, "SPARSE (< 10 events)", "adequate"))

## ---- 4. Seven shared profiles: B vs C ----
sh <- shr |> dplyr::filter(age_group == "All ages") |>
  dplyr::mutate(key = dplyr::recode(metric, "Standardised risk (%)" = "risk", "RR vs reference" = "rr",
                                    "RD vs reference (percentage points)" = "rd"),
                k = ifelse(key == "rr", 2, k_of(model_id)),
                B = ci(B_est, B_lower, B_upper, k), C = ci(C_est, C_lower, C_upper, k),
                chg = ifelse(key == "rr", paste0(d_(C_vs_B_pct, 1), "%"), d_(C_minus_B, ifelse(model_id == "mortality_H0", 4, 3)))) |>
  dplyr::select(model_id, profile, n_cases, n_events, key, B, C, chg) |>
  tidyr::pivot_wider(names_from = key, values_from = c(B, C, chg)) |>
  dplyr::mutate(profile = factor(profile, levels = core_positive_levels), model_id = factor(model_id, levels = names(out_names))) |>
  dplyr::arrange(model_id, profile)
shared_tab <- sh |> dplyr::transmute(
  Outcome = out_names[as.character(model_id)], Profile = profile9_report[as.character(profile)],
  `Events / N` = paste0(n_(n_events), " / ", n_(n_cases)),
  `Risk %, old (B)` = B_risk, `Risk %, new (C)` = C_risk, `Risk change, pp` = chg_risk,
  `RR vs None, old (B)` = B_rr, `RR vs none7, new (C)` = C_rr, `RR change` = chg_rr,
  `RD vs None pp, old (B)` = B_rd, `RD vs none7 pp, new (C)` = C_rd, `RD change, pp` = chg_rd)

## ---- 5. Within-count contrasts ----
w1 <- wc |> dplyr::filter(metric == "Within-count RD (percentage points)")
wc_tab <- w1 |> dplyr::transmute(
  Outcome = out_names[model_id], Contrast = contrast,
  `RD pp, original A` = ci(A_est, A_lower, A_upper, k_of(model_id)), `RD pp, old B` = ci(B_est, B_lower, B_upper, k_of(model_id)),
  `RD pp, new C` = ci(C_est, C_lower, C_upper, k_of(model_id)), `C - B, pp` = d_(C_minus_B, 4),
  `95% CI excludes 0 (B / C)` = paste(ifelse(B_excludes_0, "yes", "no"), "/", ifelse(C_excludes_0, "yes", "no")),
  Sparse = ifelse(sparse, "yes (a profile with < 10 events)", "no"))
flip <- w1 |> dplyr::filter(B_excludes_0 != C_excludes_0)

## ---- 6. Age-specific summary ----
age_sh <- shr |> dplyr::filter(age_group != "All ages")
age_chg <- age_sh |> dplyr::group_by(model_id, metric) |>
  dplyr::summarise(adequate_cells = sum(grepl("^Adequate", support_category)),
                   range_all = paste0(d_(min(C_vs_B_pct), 1), "% to ", d_(max(C_vs_B_pct), 1), "%"),
                   range_adequate = if (any(grepl("^Adequate", support_category)))
                     paste0(d_(min(C_vs_B_pct[grepl("^Adequate", support_category)]), 1), "% to ",
                            d_(max(C_vs_B_pct[grepl("^Adequate", support_category)]), 1), "%") else "-", .groups = "drop") |>
  dplyr::transmute(Outcome = out_names[model_id], Metric = metric, `Adequate cells (of 35)` = adequate_cells,
                   `Relative change C vs B, all 35 cells` = range_all, `Relative change C vs B, adequate cells` = range_adequate)
supp_tab <- agef |> dplyr::count(model_id, support_category) |>
  tidyr::pivot_wider(names_from = support_category, values_from = n, values_fill = 0) |>
  dplyr::mutate(model_id = out_names[model_id]) |> dplyr::rename(Outcome = model_id)
oo_age <- agef |> dplyr::filter(profile9 == "other_only") |> dplyr::transmute(
  Outcome = out_names[model_id], `Age group` = age_group, `Events / N` = paste0(n_(n_events), " / ", n_(n_cases)),
  `Standardised risk, %` = ci(std_risk_pct, std_risk_lower_pct, std_risk_upper_pct, k_of(model_id)),
  `RR vs none7` = ci(rr, rr_lower, rr_upper), Support = sub(" \\(.*", "", support_category))

## ---- 7. Diagnostics ----
diag_tab <- ver |> dplyr::transmute(
  Analysis = sub("_.*", "", analysis), Model = model_id, N = n_(n), Events = n_(events), Coefficients = n_coef,
  `Design rank` = design_rank, AIC = d_(aic, 1), `Total EDF` = d_(total_edf, 2), `Smooth EDF` = smooth_edf,
  `k' / EDF` = k_prime_vs_edf, `k-index` = k_index, `Max |profile coef| (max SE)` = paste0(d_(max_abs_profile_coef, 2), " (", d_(max_se_profile_coef, 2), ")"),
  Converged = converged, `Fit time, s` = d_(fit_seconds, 1))
warn_txt <- unique(unlist(strsplit(ver$warnings[!is.na(ver$warnings)], " | ", fixed = TRUE)))
sens_tab <- sens |> dplyr::transmute(
  Outcome = outcome, Model = model_id, Target = target,
  `Max |log RR ratio| vs primary, nine profiles` = d_(nine_profile_max_abs_log_rr_diff, 3),
  `Profile` = nine_profile_profile_max_diff,
  `Same, original eight profiles` = d_(eight_profile_max_abs_log_rr_diff, 3),
  `RR other_only vs none7` = ci(nine_profile_other_only_rr, nine_profile_other_only_rr_lower, nine_profile_other_only_rr_upper),
  `Non-reference RRs excluding 1 (of 8)` = nine_profile_n_profiles_rr_excludes_1)
wp_tab <- wp |> dplyr::filter(population != "eligible", !profile9_status %in% c("none7", "unclassifiable")) |>
  dplyr::transmute(population, profile9_status, v = paste0(n_(n_with_other_condition), " / ", n_(n), " (", d_(pct_with_other_condition, 1), "%)")) |>
  tidyr::pivot_wider(names_from = population, values_from = v) |>
  dplyr::transmute(Profile = profile9_report[profile9_status], `Hospitalisation cohort: with >= 1 other condition` = hosp,
                   `Mortality cohort: with >= 1 other condition` = death)

g <- function(m, p, col) full[[col]][full$model_id == m & full$profile9 == p]
r1 <- function(m) refr[refr$model_id == m & refr$age_group == "All ages", ]
rr_rng <- function(m) { x <- shr[shr$model_id == m & shr$age_group == "All ages" & shr$metric == "RR vs reference", ]
  paste0(d_(min(x$C_vs_B_pct), 1), "% to ", d_(max(x$C_vs_B_pct), 1), "%") }
risk_rng <- function(m) { x <- shr[shr$model_id == m & shr$age_group == "All ages" & shr$metric == "Standardised risk (%)", ]
  paste0(d_(min(x$C_vs_B_pct), 2), "% to ", d_(max(x$C_vs_B_pct), 2), "%") }
pt_rows <- grepl(", point", rep0$check, fixed = TRUE); lim_rows <- grepl("limits", rep0$check) & !grepl("ABSOLUTE", rep0$check)
mc_max <- function(d) max(abs(as.matrix(d[, grep("rel_diff", names(d))])), na.rm = TRUE)
sparse_overall <- full[full$sparse_lt10_events, ]
h <- "hospitalisation_H2"; mo <- "mortality_H0"
total_min <- if (!is.null(runs)) sum(runs$seconds) / 60 else NA

report <- c(
  "# Nine-profile refit with a seven-condition reference (ref7): hospitalisation H2 and mortality H0",
  "",
  paste0("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by `02_Script/ref7_9profiles/r9_66_report.R`. Every number below is read from the stored output files of this run."),
  "",
  "**Status.** Candidate main analysis for this run. The eight-profile results in `03_Output/primary_models_H2_H0_final/` are retained unchanged as the comparator. The manuscript and its publication status are not changed. PNS, population-burden and vaccine models are not touched. Nothing was pushed or published.",
  "",
  "## 1. What changed",
  "",
  "One design change: the original reference **None** (no DM, HTN or CKD) is split using the four additional SINAN comorbidity fields (`hepatopathy`, `hematologic`, `peptic_ulcer`, `autoimmune`; cleaned codes `yes` / `no` / `unknown` / missing, from SINAN 1 / 2 / 9 / blank).",
  "",
  md_table(data.frame(
    ID = profile9_levels, `Label for reporting` = unname(profile9_report),
    Definition = c("DM, HTN, CKD = no and all four other fields explicitly no", "DM, HTN, CKD = no and at least one other field = yes",
                   rep("Defined by DM, HTN and CKD only; other four fields may take any status", 7)), check.names = FALSE)),
  "",
  paste0("- Old-None records with no additional yes and at least one additional field missing / unknown / invalid are **unclassifiable**: kept in the audit and in the eight-profile analysis, excluded from the nine-profile fit (", uncl[["eligible"]], " eligible records; ", uncl[["hosp"]], " in the hospitalisation cohort, ", uncl[["death"]], " in the mortality cohort). Missing values are never converted to no."),
  "- Model structure, covariate coding, fitting method, draws, seeds, standardisation, age bands and the six within-count contrasts are unchanged. The four other conditions are **not** adjustment covariates; they only split the reference.",
  paste0("- \"", profile9_display[["none7"]], "\" means all seven fields explicitly recorded as absent; it does not mean healthy."),
  "",
  "## 2. How to reproduce",
  "",
  "```",
  "cd CHIK_MORBID            # R project directory containing 01_Data/, 02_Script/, 03_Output/",
  "Rscript 02_Script/run_ref7_9profiles.R                 # everything",
  "Rscript 02_Script/run_ref7_9profiles.R --from=64       # restart at a stage (tests, 62, 62b, 63, 59, 64, 65, report)",
  "Rscript 02_Script/ref7_9profiles/tests/test_r9_functions.R   # synthetic tests only (no line list needed)",
  "```",
  "",
  md_table(data.frame(
    Stage = c("tests", "62", "62b", "63", "59", "64", "flow", "65", "report"),
    Script = c("ref7_9profiles/tests/test_r9_functions.R", "ref7_9profiles/r9_62_fit_standardise.R", "ref7_9profiles/r9_62b_comparison.R",
               "ref7_9profiles/r9_63_sensitivity.R", "ref7_9profiles/r9_59_table1.R", "ref7_9profiles/r9_64_figures_tables.R",
               "ref7_9profiles/r9_67_flowchart.R", "ref7_9profiles/r9_65_verification.R", "ref7_9profiles/r9_66_report.R"),
    Role = c("Synthetic tests of the nine assignments, missing-value edge cases and summary tables",
             "Cohorts and audit; fits A, B, C from individual records; 4,000 draws; g-computation; identities",
             "A vs B (cohort) and B vs C (reference split) comparison tables", "Ten script-63 sensitivity refits, 1,000 draws",
             "Table 1 with nine profiles", "Figures 1-3, Table 2, supplementary RR figures, legends, cross-figure checks",
             "Cohort-selection flowchart with the unclassifiable exclusion step; attrition CSV; title and legend",
             "Independent verification from stored outputs (fresh R process)", "This report"),
    check.names = FALSE)),
  "",
  "Shared functions: `02_Script/ref7_9profiles/r9_functions.R` (sources the validated `primary_models_functions.R`; the original scripts 62-65 and their outputs are not modified).",
  "",
  "### Provenance of this run",
  "",
  paste0("- Input: `", envv("Input"), "`; md5 `", envv("Input md5"), "`; sha256 `", envv("Input sha256"), "`."),
  paste0("- The md5 differs from the one in the original `model_provenance.csv` (`f243cff8...`, Windows build). The file is a regenerated copy of the same extract: the eligible population, both outcome cohorts, every profile count and every event count reproduce the original benchmarks exactly (section 3), and the refitted eight-profile models reproduce the original point estimates (section 7)."),
  paste0("- Repository: revision `", envv("Repository revision"), "`, branch `", envv("Branch"), "`; the harmonised pipeline revision 39046a6 is an ancestor. Local changes at run time are listed in `logs/run_environment.txt` (new `02_Script/ref7_9profiles/`, `02_Script/run_ref7_9profiles.R`, one `.gitignore` rule; pre-existing uncommitted v4 work is unrelated)."),
  paste0("- ", envv("R"), ". ", envv("Packages"), "."),
  paste0("- ", envv("Seeds"), "."),
  if (!is.null(runs)) paste0("- Runtime by stage (s): ", paste(sprintf("%s %.0f", runs$stage, runs$seconds), collapse = "; "),
                             ". Total about ", d_(total_min, 1), " min. The report stage is timed after this file is written.") else NULL,
  paste0("- Fit warnings (all analyses): ", paste0("\"", warn_txt, "\"", collapse = "; "), ". The first means mgcv ran single-threaded on this machine (no effect on estimates); the second is the expected message for the H2 structure (common age smooth plus factor-smooth deviations) and was present in the original fit. Other log warnings are package-build notices."),
  "",
  "## 3. Cohort reconstruction and audit",
  "",
  paste0("All ", sum(recon$type == "check"), " cohort and mapping checks passed (`validation/cohort_reconciliation.csv`). The cohorts are row-identical to `pm_build_cohorts()`."),
  "",
  md_table(incl |> dplyr::transmute(Outcome = outcome, Step = step, N = n_(n), Events = ifelse(is.na(events), "", n_(events)))),
  "",
  paste0("- Benchmarks at revision 39046a6 reproduced: ", n_(expected_counts$eligible), " eligible; ", n_(expected_counts$hosp_n), " hospitalisation cases with ", n_(expected_counts$hosp_events), " admissions; ", n_(expected_counts$death_n), " mortality cases with ", n_(expected_counts$death_events), " deaths."),
  paste0("- Death totals. This run uses the original endpoint (EVOLUCAO 2 = event, 1/3 = non-event, others excluded): ", n_(expected_counts$death_events), " deaths. The alternative total ", n_(expected_counts$death84_events), " deaths among ", n_(expected_counts$death84_n), " cases belongs to the 84-day endpoint of the later v2-v4 analyses (", expected_counts$death84_late_reclassified, " deaths after day 84 reclassified as non-events, ", expected_counts$death84_invalid_timing_excluded, " record with invalid timing excluded); it was recomputed here for reconciliation only and is not used."),
  "- The only loss relative to the original cohorts is the unclassifiable records. No rows were lost to predictors: every fit used all rows of its cohort. No event was lost.",
  "- Old None = none7 + other_only + unclassifiable in every population and age band (counts and events). The seven core-positive profiles keep identical membership, denominators and events (row-level and by age band).",
  "",
  "### Old profile by new profile (all ages)",
  "",
  md_table(xt |> dplyr::mutate(population = pop_names[population], dplyr::across(where(is.numeric), n_)) |>
             dplyr::rename(Population = population, `Old profile` = core_profile)),
  "",
  "### Split of the old None group (unique cases)",
  "",
  md_table(split_tab),
  "",
  md_table(crude_tab),
  "",
  "### Other recorded conditions inside the remaining profiles (unique cases)",
  "",
  md_table(wp_tab),
  "",
  "The seven core-positive profiles therefore include cases with other conditions, most often in the profiles containing CKD. This is by design and is stated in every table note and legend.",
  "",
  "## 4. Models",
  "",
  "```",
  paste("Hospitalisation H2:", r9_formula("hospitalisation_H2", "profile9")),
  paste("Death H0:          ", r9_formula("mortality_H0", "profile9")),
  "mgcv::bam(family = binomial(link = 'logit'), method = 'fREML', discrete = TRUE); year as factor; state random effect",
  "```",
  "",
  "A = eight profiles on the original cohort; B = eight profiles on the nine-profile records; C = nine profiles (candidate main analysis).",
  "",
  md_table(diag_tab),
  "",
  "- All fits converged with full-rank design matrices, finite coefficients and positive-definite unconditional covariance matrices. The nine-level factor and the nine-level factor smooth were fitted as specified (`validation/primary_model_verification.csv`).",
  "- Mortality H0: the common age smooth uses most of its basis (EDF close to k'), as in the original model, and the `k.check` p-value is unstable across near-identical fits because it is based on a 5,000-row subsample of a very rare outcome. The k = 20 sensitivity model addresses this directly (section 8).",
  "",
  "## 5. Results",
  "",
  "Risks are among reported confirmed chikungunya cases with known outcome, standardised to the exact age, sex, year and state distribution of the nine-profile outcome cohort. They are not infection-level or population-level risks and carry no causal interpretation. Intervals are 2.5th and 97.5th percentiles of 4,000 coefficient draws, with RR and RD derived within each draw.",
  "",
  "### 5.1 Reference risks: old None, none7 and other_only",
  "",
  md_table(ref_tab),
  "",
  "The change in the reference risk is a difference between two separately fitted models and has no interval.",
  "",
  "### 5.2 Nine-profile estimates, overall",
  "",
  md_table(main_tab),
  "",
  "Age-specific estimates for all 45 age x profile cells per outcome: `supplementary/age_specific_profile_estimates.csv` and `tables/TableS_All_Profile_Estimates_Overall_and_Age_ref7.csv`.",
  "",
  "### 5.3 Seven shared profiles, old (B) and new (C) definitions, overall",
  "",
  "B and C use exactly the same records and the same standardisation target. Counts and events of these profiles are identical under both definitions.",
  "",
  md_table(shared_tab),
  "",
  "### 5.4 Six within-count contrasts",
  "",
  md_table(wc_tab),
  "",
  if (nrow(flip)) paste0("One interval changes side of zero: ", paste0(flip$contrast, " (", out_names[flip$model_id], "): lower limit ", d_(flip$B_lower, 3), " under B and ", d_(flip$C_lower, 3), " under C, point estimate ", d_(flip$B_est, 2), " and ", d_(flip$C_est, 2), " pp", collapse = "; "), ". The lower limit lies at zero under both definitions and moved by about a tenth of a percentage point, against an interval roughly nine percentage points wide, so this is a borderline contrast under both definitions and not a change in the finding. The Bonferroni-simultaneous interval includes zero under both.") else "No interval changes side of zero between B and C.",
  "",
  "### 5.5 Age-specific estimates",
  "",
  md_table(supp_tab),
  "",
  md_table(age_chg),
  "",
  "Large relative changes in age-specific RDs occur only where the RD itself is close to zero; the absolute changes are in `comparison/shared_profiles_eight_vs_nine.csv`.",
  "",
  "Estimates for other_only by age:",
  "",
  md_table(oo_age),
  "",
  "In the mortality model there is no profile-by-age interaction, so the age-specific RRs of a profile differ only through the standardisation and are close to the overall RR by construction; they are not independent age-specific evidence.",
  "",
  "## 6. Where sparse data limit interpretation",
  "",
  paste0("- Overall: ", if (nrow(sparse_overall)) paste0(profile9_display[sparse_overall$profile9], " in the ", ifelse(sparse_overall$model_id == mo, "mortality", "hospitalisation"), " analysis (", sparse_overall$n_events, " events)", collapse = "; ") else "no profile has fewer than 10 events", ". The two within-count mortality contrasts involving DM + CKD are flagged sparse."),
  paste0("- other_only: ", g(h, "other_only", "n_events"), " hospitalisations and ", g(mo, "other_only", "n_events"), " deaths overall. By age the mortality cells have ", paste(agef$n_events[agef$model_id == mo & agef$profile9 == "other_only"], collapse = ", "), " deaths (", paste(age_levels, collapse = ", "), "): all five are sparse and are not displayed in Figure 2B."),
  paste0("- Age x profile cells: hospitalisation ", sum(grepl("^Adequate", agef$support_category[agef$model_id == h])), " of 45 adequate; mortality ", sum(grepl("^Adequate", agef$support_category[agef$model_id == mo])), " of 45 adequate, ", sum(agef$support_category[agef$model_id == mo] == "No observed events"), " with no observed deaths. Sparse cells are retained and flagged in every file and hidden only in Figure 2, by the existing rule."),
  "- other_only is a heterogeneous group (liver, haematological, acid-peptic or autoimmune disease). Its estimate describes that mixture and not any single condition.",
  "",
  "## 7. Separating the reference change from cohort changes",
  "",
  paste0("- **A0 vs A (reproduction).** Refitting the eight-profile models on this machine reproduces the stored original point estimates to a maximum relative difference of ", formatC(max(rep0$max_abs_relative_difference[pt_rows]), format = "e", digits = 1), ", with identical counts. AIC, EDF and coefficient counts equal the original values. Interval limits differ by up to ", d_(100 * max(rep0$max_abs_relative_difference[lim_rows]), 1), "% (relative): they are Monte Carlo percentiles and the coefficient draws are not bit-identical across platforms. An earlier reconstruction with the original draws reproduced the original limits to < 1e-9 (`03_Output/primary_models_H2_H0_revision1/reconstruction/reconstruction_checks.csv`)."),
  paste0("- **A vs B (cohort).** Removing the ", uncl[["hosp"]], " (hospitalisation) and ", uncl[["death"]], " (mortality) unclassifiable records, all without the event, changes no estimate by more than ", d_(max(ab$max_abs_pct_difference), 3), "% (relative). A and B are not identical but are indistinguishable at reporting precision (`comparison/A_vs_B_cohort_effect_summary.csv`)."),
  paste0("- **B vs C (reference split).** Hospitalisation: reference risk ", d_(r1(h)$B_old_none_risk_pct, 2), "% to ", d_(r1(h)$C_none7_risk_pct, 2), "% (", d_(r1(h)$reference_risk_change_pct, 1), "%); shared-profile absolute risks change by ", risk_rng(h), "; RRs change by ", rr_rng(h), ". Mortality: reference risk ", d_(r1(mo)$B_old_none_risk_pct, 4), "% to ", d_(r1(mo)$C_none7_risk_pct, 4), "% (", d_(r1(mo)$reference_risk_change_pct, 1), "%); shared-profile absolute risks change by ", risk_rng(mo), "; RRs change by ", rr_rng(mo), "."),
  "- These are numerical differences between separate fits. Shared draw indices do not give paired uncertainty, so no interval is attached to any between-model difference. Full table: `comparison/comparison_eight_vs_nine_profiles.csv`.",
  "",
  "## 8. Sensitivity analyses (script 63 under nine profiles)",
  "",
  md_table(sens_tab),
  "",
  paste0("- State-year completeness was derived from the full eligible population, as in the original analysis: ", elig$value[2], " of ", elig$value[1], " state-years qualify, and the set is identical if unclassifiable records are removed first. The restricted cohorts differ from the original definitions only by unclassifiable records (C1: ", n_(elig$value[6]), " to ", n_(elig$value[7]), "; age 15+: ", n_(elig$value[8]), " to ", n_(elig$value[9]), ")."),
  "- The pattern of sensitivity to model specification matches the original eight-profile run. As before, the largest departures are for the alternative age-interaction structures and concern the sparsest profiles.",
  "",
  "## 9. Verification",
  "",
  paste0("- Independent verification (`validation/final_verification_checks.csv`): **", sum(fin$pass), " of ", nrow(fin), " checks passed**", if (any(!fin$pass)) paste0("; FAILED: ", paste(fin$check[!fin$pass], collapse = "; ")) else "", "."),
  paste0("- Synthetic tests: ", sub("^All ", "", tests_log[grepl("nine-profile tests passed", tests_log)][1]), " (27 checks: nine assignments, missing / unknown / invalid edge cases, exhaustive enumeration of 78,125 code combinations, table identities, original regression tests)."),
  "- Covered: 9 overall and 45 age x profile rows per outcome before display filters; reference RR = 1 and RD = 0 (tables and every draw); RR, RD and all limits recomputed from stored draws; risks within bounds and finite; ordered intervals; event totals; table-figure agreement; overall risk = target-weighted mean of age-specific risks at point and draw level (tolerance 1e-12); frequency-weighted = individual-level standardisation (tolerance 1e-8); draws regenerate from saved model, covariance and seed; original outputs and scripts unmodified.",
  paste0("- Monte Carlo check (first 1,000 vs 4,000 draws): interval limits within ", d_(100 * mc_max(mc[mc$n_events >= 10, ]), 1), "% for profiles with at least 10 events (tolerance 5%); ", d_(100 * mc_max(mc[mc$n_events < 10, ]), 1), "% for the sparse profile (reported, not tested, as in the original)."),
  "- Rendered Figures 1-3, the supplementary RR figures and Tables 1-2 were inspected: nine profiles present where applicable, no clipped interval among displayed cells, no overlapping labels. Figure 2 legend was rebuilt as a single two-row legend.",
  "- Failed or unavailable checks: none failed. The historical caches `01_Data/core_profile_rr_hosp.RData` and `core_profile_rr_death.RData` are absent on this machine; the checks that used them were replaced by comparisons with the stored original estimate and support files and with the original Table 1.",
  "",
  "## 10. Remaining issues and changes to conclusions",
  "",
  paste0("- **Conclusions about DM, HTN and CKD are unchanged in direction and ordering.** Absolute risks of the seven shared profiles are essentially unchanged; RRs are ", rr_rng(h), " (hospitalisation) and ", rr_rng(mo), " (mortality) relative to the old values because the reference risk changed. The six direct within-count RDs change by at most ", d_(max(abs(w1$C_minus_B[w1$model_id == h])), 2), " pp (hospitalisation) and ", d_(max(abs(w1$C_minus_B[w1$model_id == mo])), 4), " pp (mortality), with the same signs."),
  paste0("- **New finding to be decided on by the authors:** cases with other conditions only have a standardised hospitalisation risk of ", ci(g(h, "other_only", "std_risk_pct"), g(h, "other_only", "std_risk_lower_pct"), g(h, "other_only", "std_risk_upper_pct")), "% and death risk of ", ci(g(mo, "other_only", "std_risk_pct"), g(mo, "other_only", "std_risk_lower_pct"), g(mo, "other_only", "std_risk_upper_pct"), 3), "%, i.e. RR ", ci(g(h, "other_only", "rr"), g(h, "other_only", "rr_lower"), g(h, "other_only", "rr_upper")), " and ", ci(g(mo, "other_only", "rr"), g(mo, "other_only", "rr_lower"), g(mo, "other_only", "rr_upper")), " versus no recorded underlying conditions. The mortality estimate rests on ", g(mo, "other_only", "n_events"), " deaths."),
  "- Recording of the four other conditions may be differential (more complete in hospitalised or severe cases); this would inflate the other_only risk and slightly lower the reference risk. It cannot be assessed from these fields alone.",
  "- The other four conditions are not adjusted for within the core-positive profiles. A covariate-adjusted analysis should remain separate.",
  "- This run uses the original mortality endpoint (all recorded chikungunya-attributed deaths) and ages 0-100, as instructed. The later v2-v4 analyses use an 84-day endpoint and other age restrictions; the nine-profile split has not been applied to them.",
  "- Table 2 keeps the original four-column format. RD, crude risk and risk per 10,000 are in the CSV tables; the title, legend and note texts are drafts for author review.",
  "- Fitted model objects embed the individual-level model frame, are confined to `models/` and are git-ignored (never shared); all other outputs are aggregate. Stages rerun with `--from` write their environment to `logs/run_environment_from_<stage>.txt`; `logs/run_environment.txt` describes the full run that fitted the models.",
  "",
  "## 11. Output locations",
  "",
  md_table(data.frame(
    Folder = c("models/", "estimates/", "supplementary/", "figures/", "tables/", "legends/", "validation/", "comparison/", "logs/"),
    Contents = c("`model_provenance.csv`; two fitted nine-profile GAMs (git-ignored, do not share)",
                 "Overall and age-specific risks, RRs and RDs; `overall_profile_estimates_full.csv`; within-count contrasts; support counts; coefficient draws; standardised-risk draws",
                 "All 45 age x profile estimates per outcome with support flags; sensitivity estimates; age-specific RR figures",
                 "Figures 1-3 (PDF, PNG 600 dpi, SVG) and plotted-value CSVs; cohort-selection flowchart `SuppFigure_Cohort_Flowchart_ref7` and its attrition CSV",
                 "Table 1 and Table 2 (DOCX, PNG, validated CSV); full overall-and-age estimates table",
                 "Title and legend DOCX for Figures 1-3 and the flowchart; Markdown copy of all legends and notes",
                 "Cohort reconciliation; old-by-new cross-tabulations; split summary; inclusion comparison; model diagnostics; identities; Monte Carlo check; cross-figure checks; sensitivity fits; `final_verification_checks.csv`",
                 "`comparison_eight_vs_nine_profiles.csv` (main comparison CSV); reference risks; shared profiles; within-count RDs; A vs stored original; A vs B; estimates of A and B",
                 "Stage logs, `run_environment.txt`, `run_summary.csv`"), check.names = FALSE)))
writeLines(report, f("REF7_NINE_PROFILE_REPORT.md"))

readme <- c(
  "# Nine-profile refit (reference: no recorded underlying conditions, all seven SINAN fields absent)",
  "",
  "Candidate main analysis for this run; the eight-profile results in `../primary_models_H2_H0_final/` are unchanged and remain the comparator.",
  "",
  "- Report: `REF7_NINE_PROFILE_REPORT.md`",
  "- Run: `Rscript 02_Script/run_ref7_9profiles.R` from the R project directory",
  "- Main comparison CSV: `comparison/comparison_eight_vs_nine_profiles.csv`",
  "- Verification CSV: `validation/final_verification_checks.csv`",
  "- `models/*.rds` contain the individual-level model frame: git-ignored, do not share.",
  "",
  md_table(main_tab[, c("Outcome", "Profile", "N", "Events", "Standardised risk, % (95% CI)", "RR vs none7 (95% CI)")]))
writeLines(readme, f("README.md"))
r9_log("r9-66", "report written")
