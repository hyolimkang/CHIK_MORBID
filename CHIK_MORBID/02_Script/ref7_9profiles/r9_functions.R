# ---------------------------------------------------------------------------
# ref7_9profiles/r9_functions.R
#
# Nine-profile ("ref7") version of the harmonised primary-model pipeline
# (scripts 62-65). The ONLY design change is that the original reference
# profile None (no DM, HTN or CKD) is split by the four additional SINAN
# comorbidity fields (hepatopathy, hematologic, peptic_ulcer, autoimmune):
#   none7       DM, HTN, CKD = no AND all four additional fields explicitly no
#   other_only  DM, HTN, CKD = no AND at least one additional field = yes
#   (unclassifiable: DM, HTN, CKD = no, no additional yes, and at least one
#    additional field missing / unknown / invalid -> excluded from the
#    nine-profile fit, never recoded to "no")
# The seven core-positive profiles are defined by DM, HTN and CKD alone, exactly
# as before, whatever the status of the four additional fields.
#
# Everything validated is reused from primary_models_functions.R (cohort rules,
# formulas, fitting, draws, age bands, contrast definitions). The functions
# here are profile-variable-generic copies of pm_standardise() and the summary
# tables, so that the same code runs
#   A  eight profiles, original cohort          (pvar = "core_profile")
#   B  eight profiles, nine-profile records     (pvar = "core_profile")
#   C  nine profiles, nine-profile records      (pvar = "profile9")
# The original eight-profile scripts and outputs are not modified.
# Sourced, not run on its own (working directory: the R project directory).
# ---------------------------------------------------------------------------

source("02_Script/primary_models_functions.R")

r9_dir <- "03_Output/primary_models_H2_H0_ref7_9profiles"
r9_data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"

core3_fields <- c("diabetes", "hypertension", "renal_disease")              # DM, HTN, CKD
other4_fields <- c("hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")

profile9_levels <- c("none7", "other_only", "DM", "HTN", "CKD", "DM+HTN", "DM+CKD",
                     "HTN+CKD", "DM+HTN+CKD")
profile9_ref <- "none7"
core_positive_levels <- setdiff(core_profile_levels, "None")
## Reporting labels. "No recorded underlying conditions" = all seven SINAN
## comorbidity fields explicitly recorded as absent (never "healthy").
profile9_report <- c(
  none7 = "No recorded underlying conditions (reference)", other_only = "Other conditions only",
  DM = "DM", HTN = "HTN", CKD = "CKD", `DM+HTN` = "DM + HTN", `DM+CKD` = "DM + CKD",
  `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
profile9_display <- c(profile9_report[-1], none7 = "No recorded underlying conditions")[profile9_levels]
r9_footnote_ref <- paste0(
  "No recorded underlying conditions: all seven SINAN comorbidity fields (diabetes, hypertension, chronic kidney ",
  "disease, liver disease, haematological disease, acid-peptic disease, autoimmune disease) explicitly recorded as absent.")
r9_footnote_other <- paste0(
  "Other conditions only: no DM, HTN or CKD and at least one of liver, haematological, acid-peptic or autoimmune ",
  "disease recorded. The seven profiles containing DM, HTN or CKD are defined by these three conditions alone; cases ",
  "in them may also have any of the four other conditions recorded.")

## Analyses run through the same code.
r9_analyses <- list(
  A8_original_cohort = list(pvar = "core_profile", levels = core_profile_levels, ref = "None", records = "original",
                            label = "A: eight profiles, original cohort (reference: no DM, HTN or CKD)"),
  B8_same_records = list(pvar = "core_profile", levels = core_profile_levels, ref = "None", records = "classified",
                         label = "B: eight profiles, nine-profile records (reference: no DM, HTN or CKD)"),
  C9_ref7 = list(pvar = "profile9", levels = profile9_levels, ref = profile9_ref, records = "classified",
                 label = "C: nine profiles (reference: no recorded underlying conditions, all seven fields no)"))

r9_log <- function(tag, ...) pm_log(tag, ...)

## ---- Classification ----------------------------------------------------------
## Inputs are the cleaned SINAN character codes ("yes", "no", "unknown", NA; any
## other value is treated as invalid). Returns a character vector:
##   one of profile9_levels; "unclassifiable"; or NA when DM/HTN/CKD are not all
##   explicitly yes/no (such records are outside the eligible population).
## Missing values are never converted to "no".
r9_classify <- function(dm, htn, ckd, hep, hem, pep, aut) {
  n <- length(dm)
  stopifnot(length(htn) == n, length(ckd) == n, length(hep) == n, length(hem) == n,
            length(pep) == n, length(aut) == n)
  yn <- c("no", "yes")
  core_valid <- dm %in% yn & htn %in% yn & ckd %in% yn
  d <- dm %in% "yes"; h <- htn %in% "yes"; k <- ckd %in% "yes"
  other <- cbind(hep, hem, pep, aut)
  any_other_yes <- rowSums(other == "yes", na.rm = TRUE) > 0
  all_other_no <- rowSums(other == "no", na.rm = TRUE) == 4L
  out <- rep(NA_character_, n)
  out[core_valid & d & !h & !k] <- "DM"
  out[core_valid & !d & h & !k] <- "HTN"
  out[core_valid & !d & !h & k] <- "CKD"
  out[core_valid & d & h & !k] <- "DM+HTN"
  out[core_valid & d & !h & k] <- "DM+CKD"
  out[core_valid & !d & h & k] <- "HTN+CKD"
  out[core_valid & d & h & k] <- "DM+HTN+CKD"
  none <- core_valid & !d & !h & !k
  out[none & any_other_yes] <- "other_only"
  out[none & !any_other_yes & all_other_no] <- "none7"
  out[none & !any_other_yes & !all_other_no] <- "unclassifiable"
  out
}

## ---- Cohorts -------------------------------------------------------------------
## Same eligibility and outcome rules as pm_build_cohorts() (confirmed, event
## year >= 2017, age 0-100, sex male/female, DM/HTN/CKD explicitly yes/no;
## hospitalisation explicitly yes/no; died_from_chik: EVOLUCAO 2 = event,
## 1/3 = non-event, other codes excluded), with the four additional fields kept
## and the nine-profile classification added. Returns
##   eligible   all eligible records (unclassifiable retained, for the audit)
##   hosp/death original outcome cohorts (unclassifiable retained): analysis A
##   hosp9/death9 outcome cohorts restricted to classified records: analyses B, C
r9_build_cohorts <- function(path = r9_data_path) {
  ind <- readRDS(path)
  stopifnot(all(c(core3_fields, other4_fields, "hospitalised", "died_from_chik", "evolution") %in% names(ind)))
  eligible <- ind |>
    dplyr::filter(
      is_confirmed_chik,
      lubridate::year(event_date) >= 2017,
      !is.na(age_years), age_years >= 0, age_years <= 100,
      sex %in% c("male", "female"),
      dplyr::if_all(dplyr::all_of(core3_fields), ~ .x %in% c("no", "yes"))
    ) |>
    dplyr::mutate(
      year = factor(lubridate::year(event_date)),
      sex = factor(sex, levels = c("female", "male")),
      uf_residence = factor(uf_residence),
      dm = as.integer(diabetes == "yes"),
      htn = as.integer(hypertension == "yes"),
      ckd = as.integer(renal_disease == "yes"),
      core_profile = factor(dplyr::case_when(
        dm == 0 & htn == 0 & ckd == 0 ~ "None",
        dm == 1 & htn == 0 & ckd == 0 ~ "DM",
        dm == 0 & htn == 1 & ckd == 0 ~ "HTN",
        dm == 0 & htn == 0 & ckd == 1 ~ "CKD",
        dm == 1 & htn == 1 & ckd == 0 ~ "DM+HTN",
        dm == 1 & htn == 0 & ckd == 1 ~ "DM+CKD",
        dm == 0 & htn == 1 & ckd == 1 ~ "HTN+CKD",
        TRUE ~ "DM+HTN+CKD"
      ), levels = core_profile_levels),
      profile9_status = r9_classify(diabetes, hypertension, renal_disease,
                                    hepatopathy, hematologic, peptic_ulcer, autoimmune),
      profile9 = factor(profile9_status, levels = profile9_levels),   # unclassifiable -> NA
      n_other_yes = (hepatopathy %in% "yes") + (hematologic %in% "yes") +
        (peptic_ulcer %in% "yes") + (autoimmune %in% "yes"),
      age_group = cut_age(age_years),
      log_age = log1p(age_years)
    ) |>
    dplyr::select(age_years, log_age, age_group, sex, year, uf_residence, dm, htn, ckd, core_profile,
                  profile9, profile9_status, n_other_yes, dplyr::all_of(other4_fields),
                  hospitalised, died_from_chik, evolution)
  rm(ind); invisible(gc())
  keep <- c("y", "age_years", "log_age", "age_group", "sex", "year", "uf_residence", "core_profile",
            "profile9", "profile9_status")
  hosp <- eligible |> dplyr::filter(hospitalised %in% c("no", "yes")) |>
    dplyr::mutate(y = as.integer(hospitalised == "yes")) |> dplyr::select(dplyr::all_of(keep))
  death <- eligible |> dplyr::filter(!is.na(died_from_chik)) |>
    dplyr::mutate(y = as.integer(died_from_chik)) |> dplyr::select(dplyr::all_of(keep))
  list(eligible = eligible, hosp = hosp, death = death,
       hosp9 = dplyr::filter(hosp, !is.na(profile9)), death9 = dplyr::filter(death, !is.na(profile9)))
}

## Formula of a validated primary model with the profile variable swapped.
r9_formula <- function(model_id, pvar) gsub("core_profile", pvar, primary_models[[model_id]]$formula, fixed = TRUE)

## ---- Standardisation (generic copy of pm_standardise) ---------------------------
## Target: unique (exact age, sex, year, state) combinations of `target`,
## frequency-weighted; the same target for every profile. The complete linear
## predictor (all smooths, incl. profile-specific age deviations) is evaluated
## for each profile; overall and age-band risks come from the same
## per-combination probabilities and the same coefficient draws.
r9_standardise <- function(fit, target, beta_draws, pvar, plevels, groups = age_levels,
                           block = 250, cut_fun = cut_age) {
  combo <- dplyr::count(target, age_years, sex, year, uf_residence, name = "n")
  combo$age_group <- factor(as.character(cut_fun(combo$age_years)), levels = groups)
  combo$log_age <- log1p(combo$age_years)
  stopifnot(!anyNA(combo$age_group), identical(levels(fit$model[[pvar]]), plevels))
  w <- combo$n; N <- sum(w); Na <- as.numeric(tapply(w, combo$age_group, sum))
  beta <- coef(fit); B <- nrow(beta_draws)
  np <- length(plevels); ng <- length(groups)
  pt_all <- setNames(numeric(np), plevels)
  pt_age <- matrix(NA_real_, ng, np, dimnames = list(groups, plevels))
  dr_all <- matrix(NA_real_, B, np, dimnames = list(NULL, plevels))
  dr_age <- array(NA_real_, c(B, ng, np), dimnames = list(NULL, groups, plevels))
  for (p in plevels) {
    nd <- combo
    nd[[pvar]] <- factor(p, levels = plevels)
    nd$uf_residence <- factor(as.character(nd$uf_residence), levels = levels(fit$model$uf_residence))
    nd$year <- factor(as.character(nd$year), levels = levels(fit$model$year))
    stopifnot(!anyNA(nd$uf_residence), !anyNA(nd$year))
    X <- stats::predict(fit, newdata = nd, type = "lpmatrix")
    pr <- stats::plogis(as.numeric(X %*% beta))
    pt_all[p] <- sum(pr * w) / N
    pt_age[, p] <- as.numeric(rowsum(pr * w, combo$age_group, reorder = TRUE)) / Na
    for (i in seq.int(1, B, by = block)) {
      idx <- i:min(i + block - 1, B)
      W <- stats::plogis(X %*% t(beta_draws[idx, , drop = FALSE])) * w
      dr_all[idx, p] <- colSums(W) / N
      dr_age[idx, , p] <- t(rowsum(W, combo$age_group, reorder = TRUE) / Na)
    }
  }
  list(point = pt_all, draws = dr_all, point_age = pt_age, draws_age = dr_age,
       n_target = N, n_age = setNames(Na, groups), n_combos = nrow(combo))
}

## Individual-level (unweighted) point standardisation, chunked.
r9_individual_point <- function(fit, target, pvar, plevels, chunk = 200000) {
  sapply(plevels, function(p) {
    tot <- 0
    for (i in seq.int(1, nrow(target), by = chunk)) {
      nd <- as.data.frame(target[i:min(i + chunk - 1, nrow(target)), c("age_years", "sex", "year", "uf_residence")])
      nd$log_age <- log1p(nd$age_years)
      nd[[pvar]] <- factor(p, levels = plevels)
      tot <- tot + sum(stats::predict(fit, newdata = nd, type = "response"))
    }
    tot / nrow(target)
  })
}

## ---- Support (observed counts) -----------------------------------------------------
r9_support_category <- function(n_events, n_nonevents) dplyr::case_when(
  n_events >= 10 & n_nonevents >= 10 ~ "Adequate (>=10 events and >=10 non-events)",
  n_events >= 1 ~ "Sparse (1-9 events)",
  TRUE ~ "No observed events")

r9_support <- function(cohort, pvar) {
  cohort |>
    dplyr::mutate(profile = .data[[pvar]]) |>
    dplyr::group_by(profile, .drop = FALSE) |>
    dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y), .groups = "drop") |>
    dplyr::mutate(profile = as.character(profile), n_nonevents = n_cases - n_events,
                  crude_risk_pct = 100 * n_events / n_cases,
                  support_category = r9_support_category(n_events, n_nonevents),
                  sparse_lt10_events = n_events < 10)
}

r9_age_support <- function(cohort, pvar) {
  cohort |>
    dplyr::mutate(profile = .data[[pvar]]) |>
    dplyr::group_by(age_group, profile, .drop = FALSE) |>
    dplyr::summarise(n_cases = dplyr::n(), n_events = sum(y), .groups = "drop") |>
    dplyr::mutate(age_group = as.character(age_group), profile = as.character(profile),
                  n_nonevents = n_cases - n_events,
                  crude_risk_pct = ifelse(n_cases > 0, 100 * n_events / n_cases, NA_real_),
                  support_category = r9_support_category(n_events, n_nonevents),
                  sparse_lt10_events = n_events < 10)
}

## ---- Summaries ------------------------------------------------------------------------
## Risks are on the 0-1 scale in `s`. RR(g) = risk(g) / risk(ref);
## RD(g) = 100 x [risk(g) - risk(ref)] (percentage points); both are derived
## within each draw and summarised by the 2.5th / 97.5th percentiles. Draw-level
## objects are named *_d so that no tibble column can shadow them.
r9_overall_table <- function(s, model_id, outcome, support, ref) {
  pr <- names(s$point)
  stopifnot(ref %in% pr, identical(colnames(s$draws), pr))
  rr_d <- s$draws / s$draws[, ref]
  rd_d <- s$draws - s$draws[, ref]            # limits are 100 x quantile, as in pm_overall_table
  lo <- function(m) unname(apply(m, 2, qq, 0.025)); hi <- function(m) unname(apply(m, 2, qq, 0.975))
  dplyr::tibble(
    outcome = outcome, model_id = model_id, profile = pr, reference_profile = ref,
    is_reference = pr == ref,
    risk = unname(s$point), risk_lower = lo(s$draws), risk_upper = hi(s$draws),
    std_risk_pct = 100 * unname(s$point), std_risk_lower_pct = 100 * lo(s$draws),
    std_risk_upper_pct = 100 * hi(s$draws),
    risk_per_10000 = 1e4 * unname(s$point), risk_per_10000_lower = 1e4 * lo(s$draws),
    risk_per_10000_upper = 1e4 * hi(s$draws),
    rr = unname(s$point / s$point[[ref]]), rr_lower = lo(rr_d), rr_upper = hi(rr_d),
    rd_pp = 100 * unname(s$point - s$point[[ref]]), rd_lower_pp = 100 * lo(rd_d), rd_upper_pp = 100 * hi(rd_d)
  ) |>
    dplyr::left_join(support, by = "profile")
}

r9_age_table <- function(s, model_id, outcome, ref) {
  purrr::map_dfr(dimnames(s$draws_age)[[2]], function(g) {
    pt <- s$point_age[g, ]; dr <- s$draws_age[, g, ]
    purrr::map_dfr(names(pt), function(p) {
      risk_d <- dr[, p]; rr_d <- dr[, p] / dr[, ref]; rd_d <- dr[, p] - dr[, ref]
      dplyr::tibble(
        outcome = outcome, model_id = model_id, age_group = g, profile = p, reference_profile = ref,
        is_reference = p == ref, n_target_age = s$n_age[[g]],
        std_risk_pct = 100 * pt[[p]],
        std_risk_lower_pct = 100 * qq(risk_d, 0.025), std_risk_upper_pct = 100 * qq(risk_d, 0.975),
        risk_per_10000 = 1e4 * pt[[p]],
        risk_per_10000_lower = 1e4 * qq(risk_d, 0.025), risk_per_10000_upper = 1e4 * qq(risk_d, 0.975),
        rr = pt[[p]] / pt[[ref]], rr_lower = qq(rr_d, 0.025), rr_upper = qq(rr_d, 0.975),
        rd_pp = 100 * (pt[[p]] - pt[[ref]]), rd_lower_pp = 100 * qq(rd_d, 0.025), rd_upper_pp = 100 * qq(rd_d, 0.975))
    })
  })
}

## Six within-count contrasts of contrast_defs (DM, HTN, CKD only; the two
## zero-core-condition profiles never enter); pointwise 95% and
## Bonferroni-simultaneous (6 per outcome) intervals from shared draws.
r9_contrasts <- function(s, model_id, outcome, support) {
  a_s <- 0.05 / nrow(contrast_defs)
  purrr::pmap_dfr(contrast_defs, function(group, profile_a, profile_b) {
    rd_d <- 100 * (s$draws[, profile_a] - s$draws[, profile_b])
    rr_d <- s$draws[, profile_a] / s$draws[, profile_b]
    sa <- support[support$profile == profile_a, ]; sb <- support[support$profile == profile_b, ]
    dplyr::tibble(
      outcome = outcome, model_id = model_id, group = group, profile_a = profile_a, profile_b = profile_b,
      contrast = paste(profile_a, "vs", profile_b),
      risk_a_pct = 100 * s$point[[profile_a]], risk_b_pct = 100 * s$point[[profile_b]],
      rd_pp = 100 * (s$point[[profile_a]] - s$point[[profile_b]]),
      rd_lower_pp = qq(rd_d, 0.025), rd_upper_pp = qq(rd_d, 0.975),
      rd_lower_simult_pp = qq(rd_d, a_s / 2), rd_upper_simult_pp = qq(rd_d, 1 - a_s / 2),
      rr = s$point[[profile_a]] / s$point[[profile_b]],
      rr_lower = qq(rr_d, 0.025), rr_upper = qq(rr_d, 0.975),
      rr_lower_simult = qq(rr_d, a_s / 2), rr_upper_simult = qq(rr_d, 1 - a_s / 2),
      prop_draws_rd_gt0 = mean(rd_d > 0),
      n_cases_a = sa$n_cases, n_events_a = sa$n_events, n_cases_b = sb$n_cases, n_events_b = sb$n_events,
      sparse = min(sa$n_events, sb$n_events) < 10)
  })
}

## ---- Figure constants (nine profiles) ----------------------------------------------------
## Same colours and shapes as figure_revision_theme.R for the seven shared
## profiles and the reference; one new entry for other_only.
r9_profile_count <- c(none7 = 0, other_only = 0, DM = 1, HTN = 1, CKD = 1, `DM+HTN` = 2, `DM+CKD` = 2,
                      `HTN+CKD` = 2, `DM+HTN+CKD` = 3)
r9_group_key <- c(none7 = "ref", other_only = "other", DM = "1", HTN = "1", CKD = "1", `DM+HTN` = "2",
                  `DM+CKD` = "2", `HTN+CKD` = "2", `DM+HTN+CKD` = "3")
r9_group_labels <- c(ref = "", other = "No DM, HTN\nor CKD", `1` = "One core\ncondition",
                     `2` = "Two core\nconditions", `3` = "Three core\nconditions")
r9_group_colours <- c(ref = "#7A7A7A", other = "#8C6D31", `1` = "#5B9BD5", `2` = "#1F5FA8", `3` = "#0B2E59")
r9_profile_colours <- c(none7 = "#5F5F5F", other_only = "#8C6D31", DM = "#E69F00", HTN = "#0072B2",
                        CKD = "#56B4E9", `DM+HTN` = "#009E73", `DM+CKD` = "#B8A300", `HTN+CKD` = "#D55E00",
                        `DM+HTN+CKD` = "#CC79A7")
r9_profile_shapes <- c(none7 = 21, other_only = 22, DM = 24, HTN = 22, CKD = 23, `DM+HTN` = 25, `DM+CKD` = 4,
                       `HTN+CKD` = 23, `DM+HTN+CKD` = 21)
r9_fill_solid <- c(none7 = TRUE, other_only = TRUE, DM = FALSE, HTN = FALSE, CKD = FALSE, `DM+HTN` = FALSE,
                   `DM+CKD` = FALSE, `HTN+CKD` = TRUE, `DM+HTN+CKD` = TRUE)
