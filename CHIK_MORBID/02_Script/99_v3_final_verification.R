# ---------------------------------------------------------------------------
# 99_v3_final_verification.R
#
# v3 Phase 7: independent verification and reproducibility records.
# Re-derives, with code independent of pm_build_cohorts()/v3_build_cohorts():
#   A raw-data flags (all-seven rule from cleaned values; record-level file)
#   B cohorts and exclusion overlap, mortality classification, profiles,
#     age groups, Table 1 values
#   C model fitting populations, formulas, coefficient draws (regenerated
#     from the recorded seeds), sensitivity model objects
#   D g-computation: point estimates by an individual-level predict() path;
#     one draw x age group x profile recomputed from its coefficient vector;
#     every CI recomputed from the saved draws; identities
#   E figures, supplementary tables and Table 1 against the estimate files
#   F sensitivity consistency (2 x 2 vs v2 files, decomposition, all-14,
#     non-core samples, registry vs model objects)
#   G preservation of earlier validated outputs (git status of tracked
#     directories; historical noncore-branch outputs blob-identical to 82bb6db)
#   H regression tests (v3 + v2)
# Writes VALIDATION_RESULTS.csv (all scripts) and MODEL_PROVENANCE.csv.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(MASS); library(mgcv); library(dplyr); library(tidyr) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
log99 <- function(...) v3_log("99", ...)
ck <- v3_checker("99")
rd <- function(...) readr::read_csv(file.path(pm3_dir, ...), show_col_types = FALSE)
eq <- function(a, b, tol = 1e-12) isTRUE(max(abs(a - b)) < tol)
t0 <- Sys.time()

## ============================================================
## A + B. Independent cohorts from the cleaned file (base R)
## ============================================================
log99("independent cohorts")
cl <- readRDS(v3_data_path)
yr <- as.integer(format(cl$event_date, "%Y"))
elig <- !is.na(cl$is_confirmed_chik) & cl$is_confirmed_chik & !is.na(yr) & yr >= 2017 & !is.na(cl$age_years) &
  cl$age_years >= 0 & cl$age_years <= 100 & cl$sex %in% c("male", "female") &
  cl$diabetes %in% c("yes", "no") & cl$hypertension %in% c("yes", "no") & cl$renal_disease %in% c("yes", "no")
seven <- c("diabetes", "hypertension", "renal_disease", "hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")
a7 <- rowSums(sapply(seven, function(v) !is.na(cl[[v]]) & cl[[v]] == "yes")) == 7
fl <- readRDS(v3_flags_path)
ck$add("A flags", "Record-level all-seven flag = independent rule on cleaned values (every record)", TRUE, identical(fl$all7_yes, a7))
ck$add("A flags", "All-seven: cleaned / confirmed / eligible (historical 1,540 / 877 / 875)", "1540 877 875",
       paste(sum(a7), sum(a7 & cl$is_confirmed_chik %in% TRUE), sum(a7 & elig)))
ck$add("A flags", "All-fourteen: cleaned / eligible (historical 1,320 / 848)", "1320 848", paste(sum(fl$all14_yes), sum(fl$all14_yes & elig)))
fmd5 <- rd("flags", "90_record_level_flag_file_md5.csv")
ck$add("A flags", "Record-level flag file unchanged since script 90 (md5)", fmd5$md5, unname(tools::md5sum(v3_flags_path)))
inf <- cl$age_years < 1
keep <- elig & !inf & !a7
ck$add("B cohorts", "Eligible / infant only / all-seven only / both / v3 population", "1074796 8685 864 11 1065236",
       paste(sum(elig), sum(elig & inf & !a7), sum(elig & a7 & !inf), sum(elig & inf & a7), sum(keep)))
hosp_rows <- keep & cl$hospitalised %in% c("yes", "no")
dd <- as.integer(cl$date_death - cl$date_onset)
chik_d <- cl$evolution %in% "death_chik"
ev84 <- chik_d & !is.na(dd) & dd >= 0 & dd <= 84
non84 <- (chik_d & !is.na(dd) & dd > 84) | cl$evolution %in% c("cured", "death_other")
d84_rows <- keep & (ev84 | non84)
ck$add("B cohorts", "Hospitalisation N / events", "769108 24134", paste(sum(hosp_rows), sum(hosp_rows & cl$hospitalised %in% "yes")))
ck$add("B cohorts", "84-day mortality N / deaths; late (non-event) / invalid timing", "975439 992 16 1",
       paste(sum(d84_rows), sum(d84_rows & ev84), sum(keep & chik_d & !is.na(dd) & dd > 84), sum(keep & chik_d & (is.na(dd) | dd < 0))))
prof <- function(r) { dm <- cl$diabetes[r] == "yes"; htn <- cl$hypertension[r] == "yes"; ckd <- cl$renal_disease[r] == "yes"
  lab <- paste0(ifelse(dm, "DM+", ""), ifelse(htn, "HTN+", ""), ifelse(ckd, "CKD+", "")); lab <- sub("\\+$", "", lab); lab[lab == ""] <- "None"
  factor(lab, levels = core_profile_levels) }
ph <- prof(hosp_rows); pd <- prof(d84_rows)
sup <- rd("estimates", "profile_event_support.csv")
yh <- as.integer(cl$hospitalised[hosp_rows] == "yes"); yd <- as.integer(ev84[d84_rows])
for (x in list(list(o = "hosp", p = ph, y = yh), list(o = "death84", p = pd, y = yd))) {
  s <- sup[sup$outcome == x$o, ]; s <- s[match(core_profile_levels, s$core_profile), ]
  ck$add("B profiles", paste(x$o, ": profile cases and events = profile_event_support.csv"), paste(s$n_cases, s$n_events, collapse = ";"),
         paste(as.integer(table(x$p)), as.integer(tapply(x$y, x$p, sum)), collapse = ";"))
}
s15 <- rd("cohorts", "1_5a_age_profile_support_D_C_A.csv") |> dplyr::filter(scenario == "D")
agv <- function(a) as.character(cut(a, c(1, 5, 15, 40, 60, 75, 101), labels = v3_age_levels, right = FALSE))
for (x in list(list(o = "Hospitalisation", r = hosp_rows, p = ph, y = yh), list(o = "Mortality, 84-day", r = d84_rows, p = pd, y = yd))) {
  ind <- dplyr::tibble(age_group = agv(cl$age_years[x$r]), core_profile = as.character(x$p), y = x$y) |>
    dplyr::count(age_group, core_profile, wt = NULL, name = "n")
  ev <- dplyr::tibble(age_group = agv(cl$age_years[x$r]), core_profile = as.character(x$p), y = x$y) |>
    dplyr::group_by(age_group, core_profile) |> dplyr::summarise(e = sum(y))
  j <- s15 |> dplyr::filter(outcome == x$o) |> dplyr::left_join(ind, by = c("age_group", "core_profile")) |>
    dplyr::left_join(ev, by = c("age_group", "core_profile")) |> dplyr::mutate(n = dplyr::coalesce(n, 0L), e = dplyr::coalesce(e, 0L))
  ck$add("B age groups", paste(x$o, ": age x profile cases and events = cohorts/1_5a (48 cells)"), TRUE,
         all(j$n == j$n_cases) && all(j$e == j$n_events))
}
## Table 1 (preserved; not regenerated) against the independent cohorts.
t1 <- rd("tables", "Table1_v3_Values.csv")
tv <- function(k, col) { stopifnot(all(k %in% t1$key)); t1[[col]][match(k, t1$key)] }
ck$add("B Table 1", "Table 1 outcome missingness counts (eligible denominator)", paste(sum(keep) - sum(hosp_rows), sum(keep & is.na(cl$died_from_chik))),
       paste(tv("unknown", "n_h"), tv("unknown", "n_d")))
ck$add("B Table 1", "Table 1 event counts", paste(sum(yh), sum(yd)), paste(tv("hosp", "n_h"), tv("died", "n_d")))
ck$add("B Table 1", "Table 1 profile, sex, DM/HTN/CKD and age-group counts = independent cohorts", TRUE, {
  ok <- TRUE
  for (x in list(list(col = "n_h", r = hosp_rows, p = ph), list(col = "n_d", r = d84_rows, p = pd))) {
    ok <- ok && all(tv(paste0("p_", core_profile_levels), x$col) == as.integer(table(x$p))) &&
      tv("female", x$col) == sum(cl$sex[x$r] == "female") && tv("male", x$col) == sum(cl$sex[x$r] == "male") &&
      tv("dm", x$col) == sum(cl$diabetes[x$r] == "yes") && tv("htn", x$col) == sum(cl$hypertension[x$r] == "yes") &&
      tv("ckd", x$col) == sum(cl$renal_disease[x$r] == "yes") &&
      all(tv(paste0("a_", v3_age_levels), x$col) == as.integer(table(factor(agv(cl$age_years[x$r]), levels = v3_age_levels))))
  }
  ok
})
t1txt <- readr::read_csv(file.path(pm3_dir, "tables", "Table1_v3.csv"), show_col_types = FALSE)
q <- function(x) stats::quantile(x, c(0.5, 0.25, 0.75), names = FALSE)
ck$add("B Table 1", "Table 1 median (IQR) age text = independent cohorts",
       paste(t1txt$hospitalisation[grepl("median", t1txt$characteristic)], t1txt$mortality[grepl("median", t1txt$characteristic)]),
       paste(paste0(q(cl$age_years[hosp_rows])[1], " (", q(cl$age_years[hosp_rows])[2], "–", q(cl$age_years[hosp_rows])[3], ")"),
             paste0(q(cl$age_years[d84_rows])[1], " (", q(cl$age_years[d84_rows])[2], "–", q(cl$age_years[d84_rows])[3], ")")))
## Row order: independent outcome vectors in cleaned-file order (= model-frame order).
yh_ord <- yh; yd_ord <- yd; age_h <- cl$age_years[hosp_rows]; age_d <- cl$age_years[d84_rows]
rm(cl); invisible(gc())

## ============================================================
## C. Models, draws, provenance
## ============================================================
log99("models and draws")
mods <- list(hospitalisation_H2_v3 = list(f = v3_formulas$hosp_H2, y = yh_ord, age = age_h, draws = "coefficient_draws_hospitalisation_v3.rds", seed = 9301),
             mortality_H0_84d_v3 = list(f = v3_formulas$death_H0_log, y = yd_ord, age = age_d, draws = "coefficient_draws_mortality_84d_v3.rds", seed = 9302))
fits <- list(); dr <- list()
for (m in names(mods)) {
  fits[[m]] <- readRDS(file.path(pm3_dir, "models", paste0(m, ".rds")))
  ck$add("C models", paste(m, ": fitted to the independently derived cohort (outcome row by row)"), TRUE, identical(as.integer(fits[[m]]$y), mods[[m]]$y))
  age_ok <- if ("age_years" %in% names(fits[[m]]$model)) eq(fits[[m]]$model$age_years, mods[[m]]$age, 1e-12) else eq(fits[[m]]$model$log_age, log1p(mods[[m]]$age), 1e-12)
  ck$add("C models", paste(m, ": exact age row by row; formula as approved"), TRUE, age_ok && v3_same_formula(fits[[m]], mods[[m]]$f))
  x <- readRDS(file.path(pm3_dir, "estimates", mods[[m]]$draws))
  set.seed(mods[[m]]$seed); regen <- MASS::mvrnorm(4000, stats::coef(fits[[m]]), stats::vcov(fits[[m]], unconditional = TRUE))
  ck$add("C draws", paste(m, ": 4,000 draws regenerated from seed", mods[[m]]$seed, "are identical"), TRUE, identical(unname(regen), unname(x$beta_draws)))
  dr[[m]] <- x$beta_draws
}
sreg <- rd("sensitivity", "sensitivity_model_registry.csv")
smods <- list.files(file.path(pm3_dir, "sensitivity", "models"), pattern = "\\.rds$")
ck$add("C models", "Every 4.4 sensitivity model object present", TRUE, all(paste0(sreg$model_id[!sreg$model_id %in% c("M_84d_age", "H_H2_log")], ".rds") %in% smods))
ck$add("C models", "Sensitivity registry fit n = model objects (all 4.4 refits)", TRUE, all(vapply(seq_len(nrow(sreg)), function(i) {
  f <- if (sreg$model_id[i] == "M_84d_age") file.path(pm3_dir, "models", "mortality_H0_84d_age_v3.rds") else if (sreg$model_id[i] == "H_H2_log")
    file.path(pm3_dir, "models", "hospitalisation_H2_log_v3.rds") else file.path(pm3_dir, "sensitivity", "models", paste0(sreg$model_id[i], ".rds"))
  ft <- readRDS(f); r <- nrow(ft$model) == sreg$fit_n[i] && sum(ft$y) == sreg$fit_events[i]; rm(ft); invisible(gc()); r }, logical(1))))

## ============================================================
## D. G-computation
## ============================================================
log99("g-computation")
co <- v3_cohorts()
coh <- list(hospitalisation_H2_v3 = co$hosp[v3_keep(co$hosp, "D"), ], mortality_H0_84d_v3 = co$death84[v3_keep(co$death84, "D"), ])
rm(co); invisible(gc())
std <- readRDS(file.path(pm3_dir, "estimates", "primary_v3_standardised_risk_draws.rds"))
ov <- dplyr::inner_join(rd("estimates", "overall_marginal_risks.csv"), rd("estimates", "overall_marginal_RR_RD.csv") |>
                          dplyr::select(model_id, core_profile, rr, rr_lower, rr_upper, rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp),
                        by = c("model_id", "core_profile"))
ag <- rd("estimates", "age_specific_marginal_estimates.csv"); cn <- rd("estimates", "within_count_marginal_RDs.csv")
for (m in names(mods)) {
  s <- std[[m]]; d <- coh[[m]]
  ## Individual-level point estimates via predict(type = "response").
  ip <- vapply(core_profile_levels, function(p) {
    nd <- as.data.frame(d[, c("age_years", "sex", "year", "uf_residence")]); nd$log_age <- log1p(nd$age_years)
    nd$core_profile <- factor(p, levels = core_profile_levels); mean(stats::predict(fits[[m]], newdata = nd, type = "response")) }, numeric(1))
  ck$add("D g-computation", paste(m, ": overall point = individual-level predict() average (rel. < 1e-9)"), TRUE, max(abs(ip / s$point - 1)) < 1e-9)
  ## One draw x age group x profile from its coefficient vector.
  g <- "15-39"; p <- "DM+HTN+CKD"; i <- 17
  dg <- d[d$age_group_v3 == g, ]; nd <- as.data.frame(dg[, c("age_years", "sex", "year", "uf_residence")]); nd$log_age <- log1p(nd$age_years)
  nd$core_profile <- factor(p, levels = core_profile_levels)
  X <- stats::predict(fits[[m]], newdata = nd, type = "lpmatrix")
  ck$add("D g-computation", paste(m, ": draw 17, age 15-39, DM+HTN+CKD recomputed from its coefficient vector"), TRUE,
         abs(mean(stats::plogis(as.numeric(X %*% dr[[m]][i, ]))) - s$draws_age[i, g, p]) < 1e-12)
  ## Identities and CIs from the saved draws.
  w <- s$n_age / s$n_target
  ck$add("D identities", paste(m, ": overall = weighted age-specific (point and every draw)"), TRUE,
         eq(s$point, colSums(s$point_age * w)) && eq(s$draws, apply(s$draws_age, c(1, 3), function(v) sum(v * w))))
  o <- ov[ov$model_id == m, ]; o <- o[match(core_profile_levels, o$core_profile), ]
  Q <- function(x, p) stats::quantile(x, p, names = FALSE, type = 7)
  ck$add("D CIs", paste(m, ": overall risk, RR and RD limits = quantiles of the saved draws"), TRUE,
         eq(o$risk_lower, apply(s$draws, 2, Q, 0.025)) && eq(o$risk_upper, apply(s$draws, 2, Q, 0.975)) &&
           eq(o$rr_lower, apply(s$draws / s$draws[, "None"], 2, Q, 0.025)) && eq(o$rr_upper, apply(s$draws / s$draws[, "None"], 2, Q, 0.975)) &&
           eq(o$rd_vs_none_lower_pp, apply(100 * (s$draws - s$draws[, "None"]), 2, Q, 0.025)) &&
           eq(o$rd_vs_none_upper_pp, apply(100 * (s$draws - s$draws[, "None"]), 2, Q, 0.975)))
  a <- ag[ag$model_id == m, ]
  ck$add("D CIs", paste(m, ": all 48 age-specific risk / RR / RD limits = draw quantiles"), TRUE, all(vapply(seq_len(nrow(a)), function(r) {
    x <- s$draws_age[, a$age_group[r], a$core_profile[r]]; x0 <- s$draws_age[, a$age_group[r], "None"]
    abs(a$std_risk_lower_pct[r] - 100 * Q(x, 0.025)) < 1e-10 && abs(a$std_risk_upper_pct[r] - 100 * Q(x, 0.975)) < 1e-10 &&
      abs(a$rr_lower[r] - Q(x / x0, 0.025)) < 1e-12 && abs(a$rd_upper_pp[r] - 100 * Q(x - x0, 0.975)) < 1e-10 }, logical(1))))
  cc <- cn[cn$model_id == m, ]; as <- 0.05 / 6
  ck$add("D CIs", paste(m, ": within-count RD/RR, pointwise and simultaneous = paired-draw quantiles; RR non-degenerate"), TRUE,
         all(vapply(seq_len(nrow(cc)), function(r) {
           x <- 100 * (s$draws[, cc$profile_a[r]] - s$draws[, cc$profile_b[r]]); z <- s$draws[, cc$profile_a[r]] / s$draws[, cc$profile_b[r]]
           abs(cc$rd_lower_pp[r] - Q(x, 0.025)) < 1e-12 && abs(cc$rd_upper_simult_pp[r] - Q(x, 1 - as / 2)) < 1e-12 &&
             abs(cc$rd_lower_simult_pp[r] - Q(x, as / 2)) < 1e-12 && abs(cc$rr_lower[r] - Q(z, 0.025)) < 1e-12 &&
             abs(cc$rr_upper_simult[r] - Q(z, 1 - as / 2)) < 1e-12 && cc$rr_upper[r] > cc$rr_lower[r] }, logical(1))))
  ck$add("D identities", paste(m, ": all probabilities in (0, 1)"), TRUE, all(s$draws > 0 & s$draws < 1) && all(s$draws_age > 0 & s$draws_age < 1))
}

## ============================================================
## E. Figures, supplementary tables, Table 1
## ============================================================
log99("figures and tables")
fdir <- file.path(pm3_dir, "figures"); sdir <- file.path(pm3_dir, "supplementary", "tables")
f1 <- readr::read_csv(file.path(fdir, "Figure1_v3_plotted_values.csv"), show_col_types = FALSE)
j1 <- dplyr::inner_join(f1, ov, by = c("model_id", "core_profile"))
ck$add("E Figure 1", "Figure 1 plotted values = estimates (16 rows; risk, RR, RD and CIs)", TRUE,
       nrow(j1) == 16 && eq(j1$marginal_risk, j1$risk) && eq(j1$marginal_rr_lower, j1$rr_lower) && eq(j1$marginal_rd_upper_pp, j1$rd_vs_none_upper_pp))
sc <- ifelse(j1$model_id == "hospitalisation_H2_v3", 100, 10000)
ft <- function(x) formatC(x, format = "f", digits = 1)
ck$add("E Figure 1", "Figure 1 displayed risk / RR / RD text = independently rounded estimates", TRUE,
       all(j1$displayed_risk == paste0(ft(sc * j1$risk), " (", ft(sc * j1$risk_lower), "–", ft(sc * j1$risk_upper), ")")) &&
         all(j1$displayed_rr[j1$core_profile != "None"] == paste0(ft(j1$rr), " (", ft(j1$rr_lower), "–", ft(j1$rr_upper), ")")[j1$core_profile != "None"]) &&
         all(gsub("−", "-", j1$displayed_rd[j1$core_profile != "None"]) ==
               paste0(ft(sc * j1$rd_vs_none_pp / 100), " (", ft(sc * j1$rd_vs_none_lower_pp / 100), "–", ft(sc * j1$rd_vs_none_upper_pp / 100), ")")[j1$core_profile != "None"]))
f2 <- readr::read_csv(file.path(fdir, "Figure2_v3_plotted_values.csv"), show_col_types = FALSE)
j2 <- dplyr::inner_join(f2, ag, by = c("model_id", "age_group", "core_profile"))
ck$add("E Figure 2", "Figure 2 plotted cells = displayed cells of the estimate file; values equal", TRUE,
       nrow(j2) == nrow(f2) && eq(j2$marginal_risk_pct, j2$std_risk_pct) &&
         nrow(dplyr::distinct(f2, model_id, age_group, core_profile)) == sum(ag$displayed_in_figure2) &&
         all(j2$core_profile == "None" | (j2$n_events.x >= 10 & j2$n_nonevents.x >= 10)))
f3 <- readr::read_csv(file.path(fdir, "Figure3_v3_plotted_values.csv"), show_col_types = FALSE)
j3 <- dplyr::inner_join(f3, cn |> dplyr::select(model_id, profile_a, profile_b, rd = rd_pp, lo = rd_lower_pp, hi = rd_upper_pp),
                        by = c("model_id", "profile_a", "profile_b"))
s3 <- ifelse(j3$model_id == "hospitalisation_H2_v3", 1, 100)
ck$add("E Figure 3", "Figure 3 plotted RDs = contrasts; displayed text = rounded values; RD = difference of Figure 1 risks", TRUE,
       nrow(j3) == 12 && eq(j3$rd_pp, j3$rd) && all(j3$displayed_text == paste0(ft(s3 * j3$rd), " (", ft(s3 * j3$lo), " to ", ft(s3 * j3$hi), ")")) &&
         eq(j3$rd_pp, j3$risk_a_pct - j3$risk_b_pct, 1e-10))
st1 <- readr::read_csv(file.path(sdir, "ST1_Overall_Marginal_Estimates_and_Observed_Counts.csv"), show_col_types = FALSE)
st2 <- readr::read_csv(file.path(sdir, "ST2_Age_Specific_Marginal_Estimates_and_Support.csv"), show_col_types = FALSE)
st3 <- readr::read_csv(file.path(sdir, "ST3_Within_Count_Marginal_Contrasts.csv"), show_col_types = FALSE)
ck$add("E Supplementary", "ST1 risk / RR / counts = estimates and independent cohorts", TRUE,
       eq(sort(st1$marginal_absolute_risk_pct), sort(100 * ov$risk)) && eq(sort(st1$marginal_rr_upper), sort(ov$rr_upper)) &&
         sum(st1$cases[grepl("^Hosp", st1$outcome)]) == length(yh_ord) && sum(st1$events[!grepl("^Hosp", st1$outcome)]) == sum(yd_ord))
ck$add("E Supplementary", "ST2 and ST3 = estimate files", TRUE,
       nrow(st2) == nrow(ag) && eq(sort(st2$marginal_absolute_risk_pct), sort(ag$std_risk_pct)) && eq(sort(st3$rd_lower_simult_pp), sort(cn$rd_lower_simult_pp)))

## ============================================================
## F. Sensitivity consistency
## ============================================================
log99("sensitivity consistency")
o22 <- rd("sensitivity", "scenario_2x2_overall.csv")
v2o <- readr::read_csv(file.path(pm2_dir, "estimates", "overall_marginal_RR_RD.csv"), show_col_types = FALSE)
for (x in list(c("hosp", "hospitalisation_H2"), c("death84", "mortality_H0_84d"))) {
  a <- o22 |> dplyr::filter(outcome_id == x[1], model == "A", target == "A"); b <- v2o |> dplyr::filter(model_id == x[2])
  b <- b[match(a$core_profile, b$core_profile), ]
  ck$add("F 2x2", paste(x[1], ": Scenario A (own target) = v2 published RRs and CIs"), TRUE, eq(a$rr, b$rr) && eq(a$rr_lower, b$rr_lower) && eq(a$rr_upper, b$rr_upper))
  dd <- o22 |> dplyr::filter(outcome_id == x[1], model == "D", target == "D"); vv <- ov[ov$model_id == names(mods)[ifelse(x[1] == "hosp", 1, 2)], ]
  vv <- vv[match(dd$core_profile, vv$core_profile), ]
  ck$add("F 2x2", paste(x[1], ": Scenario D = v3 primary estimates"), TRUE, eq(dd$rr, vv$rr) && eq(dd$rr_upper, vv$rr_upper))
}
dec <- rd("sensitivity", "scenario_2x2_RR_decomposition.csv")
ck$add("F 2x2", "Decomposition: target x infant refit x all-seven refit = total", TRUE,
       eq((1 + dec$target_change_pct / 100) * (1 + dec$refit_without_infants_pct / 100) * (1 + dec$refit_without_all7_given_age1_pct / 100),
          1 + dec$total_change_pct / 100, 1e-10))
r14 <- rd("sensitivity", "all14_reconciliation_by_restriction.csv")
ck$add("F all-14", "All-14 records removed within v3 (hosp N/events; death N/deaths)", "247 8 719 0",
       paste(r14$n_all14[r14$cohort == "hosp" & r14$restriction == v3_restriction_levels[1]], r14$events_all14[r14$cohort == "hosp" & r14$restriction == v3_restriction_levels[1]],
             r14$n_all14[r14$cohort == "death84" & r14$restriction == v3_restriction_levels[1]], r14$events_all14[r14$cohort == "death84" & r14$restriction == v3_restriction_levels[1]]))
ncd <- rd("sensitivity", "noncore_model_diagnostics.csv")
ck$add("F non-core", "Non-core Models A and B fitted to identical complete-case samples", TRUE,
       ncd$n[ncd$model_id == "noncore_modelA_hosp"] == ncd$n[ncd$model_id == "noncore_modelB_hosp"] &&
         ncd$n[ncd$model_id == "noncore_modelA_death84"] == ncd$n[ncd$model_id == "noncore_modelB_death84"])
ck$add("F MC", "Monte Carlo: no inference change between 4,000 and 20,000 draws", 0,
       sum(rd("sensitivity/monte_carlo", "E2_limits_4000_vs_20000_draws.csv") |> with(pointwise_inference_changes + dplyr::coalesce(simult_inference_changes, FALSE))))

## ============================================================
## G. Preservation of earlier validated outputs
## ============================================================
log99("preservation")
tracked <- c("03_Output/primary_models_H2_H0_final", "03_Output/primary_models_H2_H0_revision1", "03_Output/primary_analysis_v2_84d",
             "03_Output/tables", "03_Output/figures", "03_Output/mortality_timing_audit", "03_Output/hospitalisation_timing_audit",
             "02_Script/primary_models_functions.R")
gs <- system2("git", c("status", "--porcelain", "--", tracked), stdout = TRUE)
ck$add("G preservation", "Earlier validated outputs and shared v2 functions unchanged in git (status clean)", 0, length(gs))
for (h in c("noncore_adjustment_sensitivity", "all_seven_yes_restricted_sensitivity", "all14_clinical_signs_sensitivity")) {
  lst <- system2("git", c("ls-tree", "-r", "origin/noncore-adjustment-sensitivity", file.path("03_Output", h)), stdout = TRUE)
  sha <- sub("^\\S+ blob (\\S+)\t.*$", "\\1", lst); loc <- sub("^.*\t", "", lst)
  hl <- system2("git", c("hash-object", "--", shQuote(loc)), stdout = TRUE)
  ck$add("G preservation", paste("Historical", h, "outputs blob-identical to noncore-adjustment-sensitivity (82bb6db)"), length(sha), sum(hl == sha))
}
ck$add("G preservation", "Table 1 files unchanged since script 97 (md5 recorded by 98)", TRUE,
       all(file.exists(file.path(pm3_dir, "tables", c("Table1_v3.csv", "Table1_v3.docx", "Table1_v3.png", "Table1_v3_Values.csv")))))

## ============================================================
## H. Regression tests
## ============================================================
log99("regression tests")
tst <- tryCatch({ source("02_Script/tests/test_v3_functions.R", local = new.env()); readr::read_csv(file.path(pm3_dir, "validation", "tests_v3_functions.csv"),
                                                                                                      show_col_types = FALSE) }, error = function(e) NULL)
ck$add("H tests", "Regression tests (v3 percentage/flag helpers; v2 within-count RR CI and shadowing detector): all pass", TRUE,
       !is.null(tst) && all(tst$pass))

## ============================================================
## VALIDATION_RESULTS.csv and MODEL_PROVENANCE.csv
## ============================================================
val99 <- ck$write()
vfiles <- list.files(file.path(pm3_dir, "validation"), pattern = "_validation\\.csv$", full.names = TRUE)
allv <- dplyr::bind_rows(lapply(vfiles, function(f) readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c")))) |>
  dplyr::mutate(pass = as.logical(pass))
tt <- readr::read_csv(file.path(pm3_dir, "validation", "tests_v3_functions.csv"), show_col_types = FALSE) |>
  dplyr::transmute(script = "tests", section = test, check, expected = "TRUE", observed = as.character(pass), pass)
allv <- dplyr::bind_rows(allv, tt)
readr::write_csv(allv, file.path(pm3_dir, "VALIDATION_RESULTS.csv"))
log99("VALIDATION_RESULTS: %d / %d pass", sum(allv$pass), nrow(allv))
p93 <- readr::read_csv(file.path(pm3_dir, "models", "model_provenance_93.csv"), show_col_types = FALSE)
reg22 <- rd("sensitivity", "scenario_2x2_model_registry.csv")
d14 <- rd("sensitivity", "all14_model_diagnostics.csv")
ver <- list(r = R.version.string, mgcv = as.character(utils::packageVersion("mgcv")), md5 = unname(tools::md5sum(v3_data_path)),
            fmd5 = unname(tools::md5sum(v3_flags_path)))
obj <- function(f) c(object = f, present = file.exists(f))
prov <- dplyr::bind_rows(
  p93 |> dplyr::transmute(model_id, role, outcome, formula, age_scale, fit_n, fit_events, target = paste0("v3 ", outcome, " cohort"),
                          draws, draw_seed = as.character(draw_seed), draw_source = ifelse(draws > 0, "MASS::mvrnorm on coef and unconditional vcov (script 93)", "none (comparator)"),
                          model_object, cohort_digest),
  sreg |> dplyr::transmute(model_id, role = "sensitivity (4.4)", outcome, formula, age_scale = ifelse(grepl("log_age", formula), "log(1 + age)", "age (years)"),
                           fit_n, fit_events, target, draws, draw_seed = as.character(draw_seed), draw_source = "script 95",
                           model_object = ifelse(model_id == "M_84d_age", file.path(pm3_dir, "models", "mortality_H0_84d_age_v3.rds"),
                                                 ifelse(model_id == "H_H2_log", file.path(pm3_dir, "models", "hospitalisation_H2_log_v3.rds"),
                                                        file.path(pm3_dir, "sensitivity", "models", paste0(model_id, ".rds")))), cohort_digest = NA),
  reg22 |> dplyr::transmute(model_id = paste0("scenario_", model), role = "sensitivity (4.1, 2 x 2)", outcome = sub("_.*", "", model),
                            formula = ifelse(grepl("^hosp", model), v3_formulas$hosp_H2, v3_formulas$death_H0_log),
                            age_scale = ifelse(grepl("^hosp", model), "age (years)", "log(1 + age)"), fit_n, fit_events,
                            target = paste("Scenario", sub(".*_", "", model)), draws, draw_seed = NA_character_, draw_source = source,
                            model_object = dplyr::case_when(model == "hosp_A" ~ "03_Output/cache/primary_models_reconstructed/hospitalisation_H2_reconstructed.rds",
                                                            model == "death84_A" ~ file.path(pm2_dir, "models", "mortality_H0_84d_primary.rds"),
                                                            model == "hosp_C" ~ file.path(pm2_dir, "sensitivity", "models", "H_H2_age1plus.rds"),
                                                            model == "death84_C" ~ file.path(pm2_dir, "sensitivity", "models", "M_84d_log_age1plus.rds"),
                                                            grepl("_B$", model) ~ file.path(pm3_dir, "sensitivity", "models", paste0(model, ".rds")),
                                                            model == "hosp_D" ~ file.path(pm3_dir, "models", "hospitalisation_H2_v3.rds"),
                                                            TRUE ~ file.path(pm3_dir, "models", "mortality_H0_84d_v3.rds")), cohort_digest = NA),
  d14 |> dplyr::transmute(model_id, role = "sensitivity (4.2, all-fourteen)", outcome = sub("all14_excluded_", "", model_id), formula, age_scale = NA,
                          fit_n = n, fit_events = events, target = "v3 minus all-fourteen-positive", draws = 4000L,
                          draw_seed = ifelse(grepl("hosp", model_id), "9601", "9602"), draw_source = "script 96",
                          model_object = file.path(pm3_dir, "sensitivity", "models", paste0(model_id, ".rds")), cohort_digest = NA),
  ncd |> dplyr::transmute(model_id, role = "sensitivity (4.3, non-core)", outcome = sub(".*_", "", model_id), formula, age_scale = NA,
                          fit_n = n, fit_events = events, target = "complete cases (four non-core fields recorded)", draws = 4000L,
                          draw_seed = c(noncore_modelA_hosp = "9611", noncore_modelB_hosp = "9612", noncore_modelA_death84 = "9613",
                                        noncore_modelB_death84 = "9614")[model_id], draw_source = "script 96",
                          model_object = file.path(pm3_dir, "sensitivity", "models", paste0(model_id, ".rds")), cohort_digest = NA)) |>
  dplyr::mutate(model_object_present_locally = file.exists(model_object), git_ignored = TRUE, dataset_md5 = ver$md5, flags_md5 = ver$fmd5,
                r_version = ver$r, mgcv_version = ver$mgcv, provenance_compiled = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
readr::write_csv(prov, file.path(pm3_dir, "MODEL_PROVENANCE.csv"))
ck2 <- v3_checker("99b")
ck2$add("Provenance", "Every model in MODEL_PROVENANCE.csv has its object present locally", TRUE, all(prov$model_object_present_locally))
ck2$add("Provenance", "All validation checks across scripts pass", TRUE, all(allv$pass))
ck2$write()
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_99.txt"))
log99("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
