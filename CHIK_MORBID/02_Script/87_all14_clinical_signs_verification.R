# ---------------------------------------------------------------------------
# 87_all14_clinical_signs_verification.R
#
# Independent verification of the all-fourteen-positive clinical-sign audit and
# sensitivity analysis (scripts 84-86).
#   - The raw files are re-parsed with a different parser (data.table::fread,
#     the loader of 02_clean) and the flags are re-derived from a separately
#     typed list of the 14 fields; they must equal script 84's record-level
#     flags for every analysed record.
#   - Cohorts, profiles and scenario exclusions are re-derived in base R from
#     the cleaned file and compared with the primary and refitted model frames
#     row by row.
#   - Every reported estimate is recomputed from the saved standardised draws;
#     figures and tables (including the text of the Word tables) are checked
#     against the estimate files; protected files are re-hashed; record-level
#     and model objects are confirmed git-ignored.
#
#  1 primary cohorts            2 raw-to-cleaned alignment and flags (fread)
#  3 exactly 14 fields          4 unknown / missing / unavailable handling
#  5 overlap groups             6 combined exclusion without double counting
#  7 scenario N and events      8 formulas and factor levels
#  9 no added adjustment       10 valid probabilities, RR and RD
# 11 draw-based CIs            12 age-specific event support
# 13 figures / tables          14 seeds, draws, provenance
# 15 protected files           16 no individual-level data in tracked outputs
# Output: validation/verification_checks.csv. Stops on any failed required check.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(mgcv)
  library(data.table)
})
source("02_Script/all14_clinical_signs_functions.R")
vdir <- file.path(a14_dir, "validation"); res <- list(); tol <- 1e-10
v <- function(n, check, pass, detail = "", required = TRUE)
  res[[length(res) + 1]] <<- tibble::tibble(item = n, check = check, required = required, pass = isTRUE(pass),
                                           detail = paste(as.character(detail), collapse = "; "))
rdc <- function(...) readr::read_csv(file.path(a14_dir, ...), show_col_types = FALSE)
q7 <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE, type = 7))
oc <- c("hosp", "death"); pid <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
mtag <- c(hosp = "H2", death = "H0")
mid <- function(s, o) switch(s, A = paste0(mtag[[o]], "_primary"), B = paste0(mtag[[o]], "_restricted_all7"),
                             C = paste0(mtag[[o]], "_C_all14_excluded"), D = paste0(mtag[[o]], "_D_all7_or_all14_excluded"))
log87 <- function(...) nc_log("87", ...)

## ---- 2-4. Independent raw parse (fread) and flags ------------------------------------------
## The 14 fields typed here from the data dictionary (items 24-37), not taken from the helper file.
signs14 <- c("FEBRE", "MIALGIA", "CEFALEIA", "EXANTEMA", "VOMITO", "NAUSEA", "DOR_COSTAS", "CONJUNTVIT", "ARTRITE", "ARTRALGIA",
             "PETEQUIA_N", "LEUCOPENIA", "LACO", "DOR_RETRO")
cm7 <- c("DIABETES", "HIPERTENSA", "RENAL", "HEPATOPAT", "HEMATOLOG", "ACIDO_PEPT", "AUTO_IMUNE")
dict <- rdc("audit", "dictionary_verification.csv")
dsg <- dict[dict$raw_field %in% signs14, ]
v(3, "Exactly 14 sign fields; same set as the analysis; dictionary items 24-37, section 'Sinais clinicos', coded 1 = Sim / 2 = Nao",
  length(signs14) == 14 && !anyDuplicated(signs14) && setequal(signs14, names(a14_signs)) && nrow(dsg) == 14 &&
    setequal(dsg$dictionary_item, 24:37) && all(grepl("^Sinais", dsg$dictionary_section)) && all(dsg$documented_1_sim & dsg$documented_2_nao),
  paste(dsg$raw_field, dsg$dictionary_item, sep = "=", collapse = ", "))
files <- sort(list.files(a14_raw_dir, pattern = "^CHIKBR[0-9]{2}[.]csv[.]zip$", full.names = TRUE))
parts <- list()
for (f in files) {
  inside <- sub("[.]zip$", "", basename(f)); cmd <- sprintf("unzip -p %s %s", shQuote(f), shQuote(inside))
  hdr <- names(data.table::fread(cmd = cmd, nrows = 0, sep = ","))
  sel <- intersect(c("DT_NOTIFIC", "DT_SIN_PRI", "NU_IDADE_N", signs14, cm7), hdr)
  x <- suppressWarnings(data.table::fread(cmd = cmd, sep = ",", encoding = "Latin-1", select = sel, colClasses = "character",
                                          showProgress = FALSE, fill = TRUE))
  for (z in setdiff(c(signs14, cm7), names(x))) x[[z]] <- NA_character_   # structurally absent field
  sm <- as.matrix(x[, signs14, with = FALSE]); cmm <- as.matrix(x[, cm7, with = FALSE])
  is1 <- !is.na(sm) & sm == "1"; is2 <- !is.na(sm) & sm == "2"
  parts[[f]] <- data.table::data.table(
    file = basename(f), year = 2000L + as.integer(substr(basename(f), 7, 8)), DT_NOTIFIC = x$DT_NOTIFIC, DT_SIN_PRI = x$DT_SIN_PRI,
    NU_IDADE_N = x$NU_IDADE_N, k_yes = rowSums(is1), k_rec = rowSums(is1 | is2), k_avail = rowSums(!is.na(sm)),
    k9 = rowSums(!is.na(sm) & sm == "9"), all7 = rowSums(!is.na(cmm) & cmm == "1") == 7)
  rm(x, sm, cmm, is1, is2); invisible(gc())
}
fr <- data.table::rbindlist(parts); rm(parts); invisible(gc())
d8 <- function(x) as.Date(ifelse(is.na(x) | x == "", NA_character_, x), format = "%Y-%m-%d")
ev <- d8(fr$DT_SIN_PRI); ev[is.na(ev)] <- d8(fr$DT_NOTIFIC)[is.na(ev)]
ey <- as.integer(format(ev, "%Y"))
fr <- fr[!is.na(ey) & ey >= 2015 & ey <= 2025]
ind <- readRDS(nc_data_path)
ag <- suppressWarnings(as.integer(fr$NU_IDADE_N)); u <- ag %/% 1000; val <- ag %% 1000
age_fr <- ifelse(u == 1, val / (24 * 365.25), ifelse(u == 2, val / 365.25, ifelse(u == 3, val / 12, ifelse(u == 4, val, NA_real_))))
v(2, "fread parse after the date filter has as many rows as the cleaned file (2,362,820)", nrow(fr) == nrow(ind) && nrow(ind) == 2362820L, nrow(fr))
v(2, "fread rows aligned with cleaned rows: source year, notification date, exact age identical row by row",
  identical(as.integer(fr$year), as.integer(ind$source_year)) &&
    identical(as.character(d8(fr$DT_NOTIFIC)), as.character(ind$date_notification)) &&
    identical(is.na(age_fr), is.na(ind$age_years)) && isTRUE(all(abs(age_fr - ind$age_years) < 1e-9, na.rm = TRUE)))
fl <- readRDS(a14_flags_path)
yr <- as.integer(format(as.Date(ind$event_date), "%Y"))
yn <- function(x) !is.na(x) & x %in% c("no", "yes")
el <- (ind$is_confirmed_chik %in% TRUE) & !is.na(yr) & yr >= 2017 & !is.na(ind$age_years) & ind$age_years >= 0 & ind$age_years <= 100 &
  ind$sex %in% c("male", "female") & yn(ind$diabetes) & yn(ind$hypertension) & yn(ind$renal_disease)
a14_f <- fr$k_yes == 14; rec_f <- fr$k_rec == 14
diff_any <- (fr$k_yes != fl$n_signs_yes) | (fr$k_rec != fl$n_signs_recorded) | (a14_f != fl$all14_yes) | (rec_f != fl$all14_recorded) | (fr$all7 != fl$all7_yes)
v(2, "Independent (fread) flags = script 84 flags in every confirmed record (n_signs_yes, n_signs_recorded, all14_yes, all14_recorded, all7_yes)",
  !any(diff_any & ind$is_confirmed_chik %in% TRUE), sum(diff_any & ind$is_confirmed_chik %in% TRUE))
v(2, "Independent flags: at most the 4 known corrupted CHIKBR21 rows differ in the whole cleaned file; none is confirmed",
  sum(diff_any) <= 4 && all(fl$source_file[diff_any] == "CHIKBR21.csv.zip"), paste(sum(diff_any), "records differ"))
v(2, "Independent all14_yes count in cleaned file = script 84", sum(a14_f) == sum(fl$all14_yes), paste(sum(a14_f), sum(fl$all14_yes)))
v(4, "Only code 1 counts as yes: no all14_yes record has a 9, blank or unavailable field (independent parse)",
  all(fr$k_rec[a14_f] == 14 & fr$k_avail[a14_f] == 14 & fr$k9[a14_f] == 0))
v(4, "Records with any 9 or any unavailable field are never all14_yes or all14_recorded",
  !any((fr$k9 > 0 | fr$k_avail < 14) & (a14_f | rec_f)))
v(4, "Structural unavailability confined to the 2015-2016 files (no sign columns); all 14 fields present in CHIKBR17-25",
  all(fr$year[fr$k_avail < 14 & fr$k_avail == 0] %in% c(2015L, 2016L)) && all(fr$k_avail[fr$year >= 2017] == 14 | is.na(fr$k_avail[fr$year >= 2017])) &&
    all(fr$k_avail[fr$year <= 2016] == 0))
pv <- rdc("audit", "prevalence_by_universe.csv")
v(4, "Every core-3 eligible record has all 14 fields recorded (denominators of the audit)",
  all(rec_f[el]) && pv$n_all14_recorded[pv$universe == "Core-3 eligible cohort"] == sum(el))
r70 <- rdc("audit", "reconciliation_11_9_percent.csv")
rec7 <- Reduce(`&`, lapply(seven_vars, function(z) ind[[z]] %in% c("yes", "no"))); y7 <- dq_flag_seven(ind)
v(5, "Script 70 figures reproduced independently: 184 / 1,540 all-seven vs 1,136 / 1,926,223 others with all-14 positive",
  sum(rec7 & y7 & a14_f) == r70$n_all14_yes[1] && sum(rec7 & y7) == r70$denominator[1] && sum(rec7 & !y7 & a14_f) == r70$n_all14_yes[2] &&
    sum(rec7 & !y7) == r70$denominator[2] && isTRUE(all(r70$reproduces_script70[1:2])),
  sprintf("%d/%d; %d/%d", sum(rec7 & y7 & a14_f), sum(rec7 & y7), sum(rec7 & !y7 & a14_f), sum(rec7 & !y7)))
rm(fr, fl); invisible(gc())
log87("raw re-parse checks done")

## ---- 1, 5-7. Cohorts and scenarios (base R) ---------------------------------------------------
lookup <- c(`000` = "None", `100` = "DM", `010` = "HTN", `001` = "CKD", `110` = "DM+HTN", `101` = "DM+CKD", `011` = "HTN+CKD", `111` = "DM+HTN+CKD")
prof <- unname(lookup[paste0(as.integer(ind$diabetes %in% "yes"), as.integer(ind$hypertension %in% "yes"), as.integer(ind$renal_disease %in% "yes"))])
sets <- list(hosp = el & yn(ind$hospitalised), death = el & !is.na(ind$died_from_chik))
yv <- list(hosp = as.integer(ind$hospitalised == "yes"), death = as.integer(ind$died_from_chik %in% TRUE))
excl <- list(A = rep(FALSE, nrow(ind)), B = y7, C = a14_f, D = y7 | a14_f)
fits <- list(A = list(hosp = readRDS(file.path(pm_dir, "models", "hospitalisation_H2_primary.rds")),
                      death = readRDS(file.path(pm_dir, "models", "mortality_H0_primary.rds"))),
             B = lapply(c(hosp = "hosp", death = "death"), function(o) readRDS(file.path(dq_dir, "models", paste0(mid("B", o), ".rds")))),
             C = lapply(c(hosp = "hosp", death = "death"), function(o) readRDS(file.path(a14_dir, "models", paste0(mid("C", o), ".rds")))),
             D = lapply(c(hosp = "hosp", death = "death"), function(o) readRDS(file.path(a14_dir, "models", paste0(mid("D", o), ".rds")))))
v(1, "Core-3 eligible cohort N = 1,074,796", sum(el) == expected_counts$eligible, sum(el))
ovg <- rdc("audit", "overlap_groups_by_cohort.csv"); sc <- rdc("validation", "scenario_cohort_counts.csv")
grp_of <- function(m) c(neither = sum(m & !y7 & !a14_f), seven = sum(m & y7 & !a14_f), fourteen = sum(m & !y7 & a14_f), both = sum(m & y7 & a14_f))
g_el <- grp_of(el)
v(5, "Four overlap groups partition the eligible cohort and equal the audit counts",
  sum(g_el) == sum(el) && identical(as.numeric(g_el), as.numeric(ovg$n[ovg$cohort == "Core-3 eligible cohort"])), paste(g_el, collapse = "/"))
for (o in oc) {
  s <- sets[[o]]; mf <- fits$A[[o]]$model
  v(1, paste("Primary cohort reconstructed row by row (y, profile, age, sex, year, state):", o),
    nrow(mf) == sum(s) && sum(yv[[o]][s]) == c(hosp = expected_counts$hosp_events, death = expected_counts$death_events)[[o]] &&
      identical(as.integer(mf$y), yv[[o]][s]) && identical(as.character(mf$core_profile), prof[s]) &&
      identical(as.numeric(mf$age_years), as.numeric(ind$age_years[s])) && identical(as.character(mf$sex), ind$sex[s]) &&
      identical(as.character(mf$year), as.character(yr[s])) && identical(as.character(mf$uf_residence), as.character(ind$uf_residence[s])))
  g <- grp_of(s)
  v(5, paste("Overlap groups partition the cohort and equal the audit counts:", o),
    sum(g) == sum(s) && identical(as.numeric(g), as.numeric(ovg$n[ovg$cohort == c(hosp = "Hospitalisation cohort", death = "Mortality cohort")[[o]]])),
    paste(g, collapse = "/"))
  v(6, paste("Combined exclusion D removes |all7 union all14| (overlap once) and no other record:", o),
    sum(s & excl$D) == sum(s & y7) + sum(s & a14_f) - sum(s & y7 & a14_f) && nrow(fits$D[[o]]$model) == sum(s) - sum(s & excl$D),
    sprintf("%d = %d + %d - %d", sum(s & excl$D), sum(s & y7), sum(s & a14_f), sum(s & y7 & a14_f)))
  for (sc_id in c("B", "C", "D")) {
    keep <- s & !excl[[sc_id]]; rf <- fits[[sc_id]][[o]]$model
    v(7, paste0("Scenario ", sc_id, " model frame = primary frame minus flagged rows only, row by row (N, events, y, profile, age, sex, year, state): ", o),
      nrow(rf) == sum(keep) && sum(rf$y) == sum(yv[[o]][keep]) &&
        all(sapply(c("y", "core_profile", "sex", "year", "uf_residence", "age_years"),
                   function(z) identical(as.character(rf[[z]]), as.character(mf[[z]][!excl[[sc_id]][s]])))) &&
        sc$n_retained[sc$scenario == sc_id & sc$outcome == o] == sum(keep) && sc$events_retained[sc$scenario == sc_id & sc$outcome == o] == sum(yv[[o]][keep]),
      sprintf("N %d, events %d", sum(keep), sum(yv[[o]][keep])))
  }
}
## Independent recounts for Figure 2 and Table 1 (from the base-R cohort and the fread flags).
agegrp <- as.character(cut_age(ind$age_years))
rc_prof <- data.frame(core_profile = core_profile_levels,
                      N = sapply(core_profile_levels, function(p) sum(el & prof %in% p)),
                      n14 = sapply(core_profile_levels, function(p) sum(el & prof %in% p & a14_f)),
                      n7 = sapply(core_profile_levels, function(p) sum(el & prof %in% p & y7)))
rc_age <- data.frame(age_group = age_levels, N = sapply(age_levels, function(g) sum(el & agegrp %in% g)),
                     n14 = sapply(age_levels, function(g) sum(el & agegrp %in% g & a14_f)), n7 = sapply(age_levels, function(g) sum(el & agegrp %in% g & y7)))
rc_rm <- do.call(rbind, lapply(oc, function(o) do.call(rbind, lapply(c("C", "D"), function(s_id) {
  s <- sets[[o]]; ex <- excl[[s_id]]
  data.frame(outcome = o, scenario = s_id, core_profile = core_profile_levels,
             n_removed = sapply(core_profile_levels, function(p) sum(s & ex & prof %in% p)),
             events_removed = sapply(core_profile_levels, function(p) sum(yv[[o]][s & ex & prof %in% p])))
}))))
v(7, "Scenario B cohorts equal the earlier all-seven analysis (775,451 / 25,342; 983,151 / 1,050)",
  nrow(fits$B$hosp$model) == 775451 && sum(fits$B$hosp$y) == 25342 && nrow(fits$B$death$model) == 983151 && sum(fits$B$death$y) == 1050)

## ---- 8-9. Model specification -----------------------------------------------------------------
dep <- function(f) paste(deparse(stats::as.formula(f), width.cutoff = 500L), collapse = "")
sm <- function(f) vapply(f$smooth, function(s) paste(class(s)[1], s$label, s$bs.dim, sep = "|"), "")
for (o in oc) for (s_id in c("C", "D")) {
  f <- fits[[s_id]][[o]]; a <- fits$A[[o]]
  v(8, paste0("Formula identical to primary ", mtag[[o]], "; bam binomial-logit fREML discrete; converged; covariance PD: ", s_id, " ", o),
    identical(dep(formula(f)), dep(primary_models[[pid[[o]]]]$formula)) && identical(dep(formula(f)), dep(formula(a))) && inherits(f, "bam") &&
      f$family$link == "logit" && f$method == "fREML" && isTRUE(f$call$discrete) && isTRUE(f$converged) &&
      min(eigen(vcov(f, unconditional = TRUE), symmetric = TRUE, only.values = TRUE)$values) > 0)
  v(8, paste0("Factor levels (8 profiles, reference None; sex; year; state), coefficient names and smooths identical to primary: ", s_id, " ", o),
    identical(levels(f$model$core_profile), core_profile_levels) && identical(levels(f$model$sex), levels(a$model$sex)) &&
      identical(levels(f$model$year), levels(a$model$year)) && identical(levels(f$model$uf_residence), levels(a$model$uf_residence)) &&
      identical(names(coef(f)), names(coef(a))) && identical(sm(f), sm(a)))
  v(8, paste0(if (o == "hosp") "H2 keeps the age-by-profile factor smooth" else "H0 has no age-by-profile interaction", ": ", s_id),
    if (o == "hosp") any(grepl("age_years,core_profile", sm(f))) else !any(grepl("core_profile", sm(f))))
  v(9, paste0("No clinical-sign, non-core or flag variable in the model: ", s_id, " ", o),
    setequal(all.vars(formula(f)), c("y", "core_profile", "sex", "year", "uf_residence", "age_years")))
}
rm(ind); invisible(gc())

## ---- 10-12. Estimates from the saved draws ------------------------------------------------------
std <- readRDS(file.path(a14_dir, "models", "standardised_risk_draws_all_sets.rds"))
ov <- rdc("estimates", "overall_estimates_all_sets.csv"); ag <- rdc("estimates", "age_specific_estimates_all_sets.csv")
cn <- rdc("estimates", "within_count_contrasts_all_sets.csv")
for (o in oc) for (k in a14_sets$set_id) {
  s <- std[[o]][[k]]; lab <- paste(o, k)
  v(10, paste("Standardised risks (overall, age-specific; point and every draw) finite and in (0, 1):", lab),
    all(is.finite(s$draws)) && all(s$draws > 0 & s$draws < 1) && all(is.finite(s$draws_age)) && all(s$draws_age > 0 & s$draws_age < 1) &&
      all(s$point > 0 & s$point < 1))
  e <- ov[ov$outcome_code == o & ov$set_id == k, ]; e <- e[match(names(s$point), e$core_profile), ]
  rr_d <- s$draws / s$draws[, "None"]
  v(10, paste("Risk, RR = risk / risk(None) and RD vs None reproduce the point estimates:", lab),
    max(abs(c(e$risk - s$point, e$rr - s$point / s$point[["None"]], e$rd_vs_none_pp - 100 * (s$point - s$point[["None"]])))) < tol)
  v(11, paste("Risk, RR and RD 95% CIs = 2.5th/97.5th percentiles of the draws:", lab),
    max(abs(c(e$risk_lower - apply(s$draws, 2, q7, 0.025), e$risk_upper - apply(s$draws, 2, q7, 0.975),
              e$rr_lower - apply(rr_d, 2, q7, 0.025), e$rr_upper - apply(rr_d, 2, q7, 0.975),
              e$rd_vs_none_lower_pp - apply(100 * (s$draws - s$draws[, "None"]), 2, q7, 0.025)))) < tol)
  c_k <- cn[cn$outcome_code == o & cn$set_id == k, ]
  rdd <- mapply(function(a, b) 100 * (s$draws[, a] - s$draws[, b]), c_k$profile_a, c_k$profile_b)
  rrc <- mapply(function(a, b) s$draws[, a] / s$draws[, b], c_k$profile_a, c_k$profile_b)
  v(11, paste("Within-count RD and contrast-RR intervals from paired draws (RR CI not collapsed):", lab),
    nrow(c_k) == 6 && max(abs(c(c_k$rd_pp - 100 * (s$point[c_k$profile_a] - s$point[c_k$profile_b]), c_k$rd_lower_pp - apply(rdd, 2, q7, 0.025),
                                c_k$rd_upper_pp - apply(rdd, 2, q7, 0.975), c_k$rr_contrast_lower - apply(rrc, 2, q7, 0.025),
                                c_k$rr_contrast_upper - apply(rrc, 2, q7, 0.975)))) < tol &&
      all(c_k$rr_contrast_lower < c_k$rr_contrast) && all(c_k$rr_contrast_upper > c_k$rr_contrast))
  a_k <- ag[ag$outcome_code == o & ag$set_id == k, ]
  v(11, paste("Age-specific risks, RRs and CIs reproduce the draws:", lab),
    nrow(a_k) == 40 && max(abs(c(a_k$std_risk_pct - 100 * s$point_age[cbind(a_k$age_group, a_k$core_profile)],
                                 a_k$rr - s$point_age[cbind(a_k$age_group, a_k$core_profile)] / s$point_age[cbind(a_k$age_group, "None")],
                                 a_k$std_risk_upper_pct - 100 * mapply(function(g, p) q7(s$draws_age[, g, p], 0.975), a_k$age_group, a_k$core_profile),
                                 a_k$rr_lower - mapply(function(g, p) q7(s$draws_age[, g, p] / s$draws_age[, g, "None"], 0.025), a_k$age_group, a_k$core_profile)))) < tol)
  wa <- s$n_age / s$n_target
  v(10, paste("Overall = target-weighted mean of age-specific risks (point and all draws):", lab),
    max(abs(s$point - colSums(s$point_age * wa))) < 1e-12 && max(abs(s$draws - apply(s$draws_age, c(1, 3), function(z) sum(z * wa)))) < 1e-12)
}
prr <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
jA <- dplyr::inner_join(ov[ov$set_id == "A_TA", ], prr, by = c("outcome", "core_profile"), suffix = c("", "_p"))
v(10, "Scenario A equals the canonical primary estimates (RR and CI)", nrow(jA) == 16 &&
    max(abs(c(jA$rr - jA$rr_p, jA$rr_lower - jA$rr_lower_p, jA$rr_upper - jA$rr_upper_p))) < tol)
dqo <- readr::read_csv(file.path(dq_dir, "estimates", "overall_risks_RRs_ABC.csv"), show_col_types = FALSE)
jB <- dplyr::inner_join(ov[ov$set_id == "B_TB", ], dqo[dqo$model_id == "C", ], by = c("outcome_code", "core_profile"), suffix = c("", "_d"))
v(10, "Scenario B equals the earlier all-seven restricted estimates (RR and CI)", nrow(jB) == 16 &&
    max(abs(c(jB$rr - jB$rr_d, jB$rr_lower - jB$rr_lower_d, jB$rr_upper - jB$rr_upper_d))) < tol)
w <- rdc("estimates", "comparison_overall.csv")
v(10, "Between-model changes use the stated definitions; no interval is reported for them",
  max(abs(w$rr_pct_change_total_C_vs_A - 100 * (w$rr__C_TC / w$rr__A_TA - 1))) < tol &&
    max(abs(w$rr_pct_change_common_target_D_vs_A - 100 * (w$rr__D_TA / w$rr__A_TA - 1))) < tol &&
    max(abs(w$rr_pct_change_target_only_C - 100 * (w$rr__A_TC / w$rr__A_TA - 1))) < tol &&
    !any(grepl("(change|diff).*(lower|upper)", names(w))))
ids <- rdc("validation", "standardisation_identities.csv"); shr <- rdc("validation", "shared_targets.csv")
v(10, "Sets sharing a target use an identical target; targets equal the scenario cohorts; weighted = individual-level standardisation (C, D)",
  all(shr$identical_target) && all(ids$n_target == ids$n_target_cohort) &&
    all(ids$max_rel_diff_weighted_vs_individual[!is.na(ids$max_rel_diff_weighted_vs_individual)] < 1e-8) &&
    sum(!is.na(ids$max_rel_diff_weighted_vs_individual)) == 4)

## Age-specific support: recount from the model frames of each fitted model.
for (o in oc) for (s_id in c("A", "B", "C", "D")) {
  mf <- fits[[s_id]][[o]]$model
  cnt <- as.data.frame(table(age_group = as.character(cut_age(mf$age_years)), core_profile = as.character(mf$core_profile)), stringsAsFactors = FALSE)
  evn <- tapply(mf$y, list(as.character(cut_age(mf$age_years)), as.character(mf$core_profile)), sum)
  a_k <- ag[ag$outcome_code == o & ag$set_id == paste0(s_id, "_T", s_id), ]
  ok <- all(mapply(function(g, p, n, e) { m <- cnt$Freq[cnt$age_group == g & cnt$core_profile == p]
    (if (length(m)) m else 0L) == n && (if (is.na(evn[g, p])) 0 else evn[g, p]) == e }, a_k$age_group, a_k$core_profile, a_k$fit_n_cases, a_k$fit_n_events))
  cat_ok <- all(a_k$fit_support_category == a14_sup_cat(a_k$fit_n_events, a_k$fit_n_cases - a_k$fit_n_events))
  v(12, paste0("Age x profile cases, events and support category = recount from the fitted model frame: ", s_id, " ", o), ok && cat_ok && nrow(a_k) == 40)
}

## ---- 13. Figures and tables ------------------------------------------------------------------
fd <- file.path(a14_dir, "figures"); td <- file.path(a14_dir, "tables")
fc <- rdc("validation", "figure_table_consistency.csv")
v(13, "Script 86 figure / table / estimate cross-checks passed (Figures 1A-C, 2A-C, 3, 4; Tables 1-3 CSV)", nrow(fc) == 10 && all(fc$pass))
f3 <- readr::read_csv(file.path(fd, "Figure3_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(ov |> dplyr::filter(set_id %in% c("A_TA", "B_TB", "C_TC", "D_TD")) |>
                      dplyr::select(outcome_code, model = model_scenario, core_profile, rr_e = rr, lo_e = rr_lower), by = c("outcome_code", "model", "core_profile"))
v(13, "Figure 3 values = estimate file (56 points)", nrow(f3) == 56 && max(abs(c(f3$rr - f3$rr_e, f3$rr_lower - f3$lo_e))) < tol)
f4 <- readr::read_csv(file.path(fd, "Figure4_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(ag |> dplyr::filter(set_id %in% c("A_TA", "C_TC", "D_TD")) |>
                      dplyr::select(outcome_code, model = model_scenario, age_group, core_profile, r_e = std_risk_pct, n_e = fit_n_events),
                    by = c("outcome_code", "model", "age_group", "core_profile"))
v(13, "Figure 4 values and event support = estimate file (240 cells)", nrow(f4) == 240 && max(abs(f4$std_risk_pct - f4$r_e)) < tol && all(f4$fit_n_events == f4$n_e))
f1 <- readr::read_csv(file.path(fd, "Figure1_plotted_values.csv"), show_col_types = FALSE)
dist <- rdc("audit", "positive_sign_count_distribution.csv")
v(13, "Figure 1A counts = audit distribution; the 14-positive bar = all-14-positive records in the eligible cohort",
  all(f1$n[f1$panel == "A"] == dist$n[dist$universe == "Core-3 eligible cohort"]) &&
    f1$n[f1$panel == "A" & f1$item == "14"] == sum(el & a14_f))
## Word tables: the text of the .docx cells equals the values recomputed from the estimate files.
cells <- function(stem) { s <- officer::docx_summary(officer::read_docx(file.path(td, paste0(stem, ".docx"))))
  s$text[s$content_type == "table cell"] }
t2c <- cells("Table2_overall_model_comparisons")
exp2 <- ov |> dplyr::filter(set_id %in% c("A_TA", "B_TB", "C_TC", "D_TD"), core_profile != "None") |> dplyr::mutate(txt = dq_ci(rr, rr_lower, rr_upper, 2))
v(13, "Table 2 (.docx): every RR (95% CI) for A-D appears in the Word table", all(exp2$txt %in% t2c), sum(!exp2$txt %in% t2c))
t3c <- cells("Table3_within_count_and_age_specific")
kd <- c(hosp = 2, death = 3)
exp3 <- cn |> dplyr::filter(set_id %in% c("A_TA", "B_TB", "C_TC", "D_TD")) |>
  dplyr::mutate(txt = mapply(dq_ci_to, rd_pp, rd_lower_pp, rd_upper_pp, kd[outcome_code]))
v(13, "Table 3 (.docx): every within-count RD (95% CI) for A-D appears in the Word table", all(exp3$txt %in% t3c), sum(!exp3$txt %in% t3c))
t1c <- cells("Table1_audit_and_exclusions")
v(13, "Table 1 (.docx): all-14-positive counts of all six populations (raw to mortality cohort) appear in the Word table",
  all(sapply(dq_int(pv$n_all14_yes[pv$universe != "Cleaned file, files with sign fields (CHIKBR17-25)"]), function(z) any(grepl(paste0("^", z, " \\("), t1c)))))
exp1o <- ovg |> dplyr::filter(cohort %in% c("Core-3 eligible cohort", "Hospitalisation cohort", "Mortality cohort")) |>
  dplyr::mutate(txt = paste0(dq_int(n), " (", dq_n(pct_of_cohort, 3), ")"))
v(13, "Table 1 (.docx): every overlap-group N (% of cohort) for the three analytic cohorts appears in the Word table", all(exp1o$txt %in% t1c),
  sum(!exp1o$txt %in% t1c))
exp2r <- ov |> dplyr::filter(set_id %in% c("A_TA", "B_TB", "C_TC", "D_TD")) |>
  dplyr::mutate(txt = mapply(function(e, l, u, o) dq_ci(100 * e, 100 * l, 100 * u, kd[[o]]), risk, risk_lower, risk_upper, outcome_code))
v(13, "Table 2 (.docx, Risks sheet): every absolute risk (95% CI) for A-D appears in the Word table", all(exp2r$txt %in% t2c), sum(!exp2r$txt %in% t2c))
exp3a <- ag |> dplyr::filter(set_id %in% c("A_TA", "C_TC", "D_TD")) |>
  dplyr::mutate(rk = mapply(function(e, l, u, o) dq_ci(e, l, u, kd[[o]]), std_risk_pct, std_risk_lower_pct, std_risk_upper_pct, outcome_code),
                rr_txt = ifelse(core_profile == "None", "1 (ref.)", dq_ci(rr, rr_lower, rr_upper, 2)))
## Figure 2 against independent recounts (not the audit files that produced it).
f2 <- readr::read_csv(file.path(fd, "Figure2_plotted_values.csv"), show_col_types = FALSE, col_types = readr::cols(row = "c"))
f2b <- f2[f2$panel == "B", ]; f2c <- f2[f2$panel == "C", ]
pick <- function(df, key, pat) ifelse(grepl("fourteen", pat), df$n14[match(key, df[[1]])], df$n7[match(key, df[[1]])])
v(13, "Figure 2B-C flagged counts and denominators = independent recount from the cohort and fread flags (26 points)",
  nrow(f2b) == 16 && nrow(f2c) == 10 &&
    all(f2b$k == mapply(function(r, it) pick(rc_prof, r, it), f2b$row, f2b$item)) && all(f2b$N == rc_prof$N[match(f2b$row, rc_prof$core_profile)]) &&
    all(f2c$k == mapply(function(r, it) pick(rc_age, r, it), f2c$row, f2c$item)) && all(f2c$N == rc_age$N[match(f2c$row, rc_age$age_group)]))
f2a <- f2[f2$panel == "A", ]
v(13, "Figure 2A overlap segments = independent recount (all-7 only, both, all-14 only)",
  all(sort(f2a$k) == sort(c(g_el[["seven"]], g_el[["both"]], g_el[["both"]], g_el[["fourteen"]]))))
## Table 1 main sheet: missing, removed and retained cells; Profiles sheet rows; standardised-ratio cells.
v(13, "Table 1 (.docx): unknown/missing counts, removed N / events and retained N (C / D) of every population appear in the Word table",
  all(sapply(pv$n_any_sign_unknown_or_missing[pv$universe != "Cleaned file, files with sign fields (CHIKBR17-25)"], function(z) any(grepl(paste0("^", dq_int(z), " \\("), t1c)))) &&
    all(paste0(dq_int(pv$n_retained_C), " / ", dq_int(pv$n_retained_D))[pv$universe != "Cleaned file, files with sign fields (CHIKBR17-25)"] %in% t1c) &&
    all(c(paste0(dq_int(sum(sets$hosp & excl$C)), " / ", sum(yv$hosp[sets$hosp & excl$C])), paste0(dq_int(sum(sets$death & excl$D)), " / ", sum(yv$death[sets$death & excl$D]))) %in% t1c))
s1 <- officer::docx_summary(officer::read_docx(file.path(td, "Table1_audit_and_exclusions.docx"))); s1 <- s1[s1$content_type == "table cell", ]
prof_lab <- c(None = "None", DM = "DM only", HTN = "HTN only", CKD = "CKD only", `DM+HTN` = "DM + HTN", `DM+CKD` = "DM + CKD", `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
row_ok <- sapply(core_profile_levels, function(p) {
  hits <- s1[s1$text == prof_lab[[p]], c("table_index", "row_id")]
  any(apply(hits, 1, function(h) { cells <- s1$text[s1$table_index == h[["table_index"]] & s1$row_id == h[["row_id"]]]
    r <- rc_prof[rc_prof$core_profile == p, ]; rm_ <- rc_rm[rc_rm$core_profile == p, ]
    any(startsWith(cells, paste0(dq_int(r$n14), " ("))) && any(startsWith(cells, paste0(dq_int(r$n7), " ("))) && dq_int(r$N) %in% cells &&
      all(paste0(dq_int(rm_$n_removed), " / ", rm_$events_removed) %in% cells) }))
})
v(13, "Table 1 (.docx, Profiles sheet): every profile row carries the independently recounted N, all-14 and all-7 counts and removed N / events (C, D)",
  all(row_ok), paste(names(row_ok)[!row_ok], collapse = ", "))
oe <- rdc("audit", "selection_standardised_outcome_ratios.csv")
oe_exp <- with(oe[oe$outcome == "hosp" & oe$group %in% c("All-fourteen-positive (any)", "All-fourteen-positive only"), ],
               paste0(observed_in_matched_strata, " / ", dq_n(expected_in_matched_strata, 1), "; ", dq_ci(standardised_ratio, lower, upper, 2)))
v(13, "Table 1 (.docx, Characteristics sheet): standardised hospitalisation ratios (all-14-positive, all-14-positive only) appear in the Word table",
  all(oe_exp %in% t1c), paste(oe_exp, collapse = " | "))
v(13, "Table 3 (.docx, Age-specific sheet): every age-specific risk and RR (95% CI) for A, C and D appears in the Word table",
  all(exp3a$rk %in% t3c) && all(exp3a$rr_txt %in% t3c), sum(!exp3a$rk %in% t3c) + sum(!exp3a$rr_txt %in% t3c))
stems <- c("Figure1_positive_sign_count_distribution", "Figure2_overlap_all7_all14", "Figure3_overall_RR_scenarios_A_to_D",
           "Figure4_age_specific_risk_scenarios_A_C_D")
v(13, "Every figure exists as PDF, PNG and SVG", all(file.exists(file.path(fd, paste0(rep(stems, each = 3), c(".pdf", ".png", ".svg"))))))
tabs <- c("Table1_audit_and_exclusions", "Table2_overall_model_comparisons", "Table3_within_count_and_age_specific")
v(13, "Every table exists as DOCX, XLSX and CSV", all(file.exists(file.path(td, paste0(rep(tabs, each = 3), c(".docx", ".xlsx", ".csv"))))))

## ---- 14. Seeds, draws, provenance --------------------------------------------------------------
dp <- rdc("validation", "coefficient_draw_provenance.csv")
v(14, "4,000 draws per model; seeds 6201/6202 (A), 7211/7212 (B), 8521/8522 (C), 8531/8532 (D); names match the fitted coefficients",
  all(dp$n_draws == 4000) && setequal(dp$seed, c(6201, 6202, 7211, 7212, 8521, 8522, 8531, 8532)) && all(dp$names_match_fit) &&
    all(sapply(oc, function(o) all(sapply(c("C", "D"), function(s_id) {
      z <- readRDS(file.path(a14_dir, "models", paste0("coefficient_draws_", mid(s_id, o), ".rds")))
      nrow(z$beta_draws) == 4000 && identical(z$coef_names, names(coef(fits[[s_id]][[o]]))) })))))
pvn <- rdc("validation", "model_provenance_C_D.csv")
v(14, "Provenance records formula, seeds, draws, data and flag md5, R and package versions",
  nrow(pvn) == 4 && all(pvn$dataset_md5 == unname(tools::md5sum(nc_data_path))) && all(pvn$flags_md5 == unname(tools::md5sum(a14_flags_path))) &&
    all(pvn$coefficient_draws == 4000) && all(grepl("R version", pvn$r_version)))
dg <- rdc("validation", "model_diagnostics_all_scenarios.csv")
w_new <- unique(unlist(strsplit(dg$warnings[dg$scenario %in% c("C", "D") & !is.na(dg$warnings)], " | ", fixed = TRUE)))
v(14, "C/D fits: only the documented H2 warning (repeated 1-d smooths of age); none for H0",
  all(w_new %in% "model has repeated 1-d smooths of same variable.") && all(dg$n_warnings[dg$scenario %in% c("C", "D") & dg$outcome == "death"] == 0),
  paste(w_new, collapse = " | "))

## ---- 15. Protected files ----------------------------------------------------------------------
before <- readr::read_csv(file.path(vdir, "protected_files_md5_before.csv"), col_types = readr::cols(.default = "c")) |> dplyr::mutate(bytes = as.numeric(bytes))
now <- dq_md5(a14_protected_files()) |> dplyr::mutate(bytes = as.numeric(bytes))
jm <- dplyr::full_join(before, now, by = "file", suffix = c("_b", "_n"))
both <- !is.na(jm$md5_b) & !is.na(jm$md5_n)
same <- ifelse(both, jm$md5_b == jm$md5_n, !is.na(jm$bytes_b) & !is.na(jm$bytes_n) & jm$bytes_b == jm$bytes_n & jm$modified_b == jm$modified_n)
same[is.na(same)] <- FALSE
v(15, "Primary, non-core and all-seven outputs and scripts, functions, cleaned data, raw files and dictionary unchanged since script 84 started",
  all(same), if (all(same)) paste(nrow(jm), "files unchanged") else paste("CHANGED:", paste(jm$file[!same], collapse = ", ")))
v(15, "No new file written into protected folders", length(setdiff(now$file, before$file)) == 0, paste(setdiff(now$file, before$file), collapse = ", "))

## ---- 16. No individual-level data in tracked outputs ----------------------------------------------
ign <- function(p) { r <- suppressWarnings(system2("git", c("check-ignore", "-q", shQuote(p)), stdout = FALSE, stderr = FALSE)); r == 0 }
rds_local <- c(a14_flags_path, list.files(file.path(a14_dir, "models"), pattern = "[.]rds$", full.names = TRUE))
v(16, "Record-level flags and all model / draw objects are git-ignored", length(rds_local) >= 10 && all(vapply(rds_local, ign, logical(1))),
  paste(sum(!vapply(rds_local, ign, logical(1))), "not ignored"))
csvs <- list.files(file.path(a14_dir, c("audit", "estimates", "figures", "tables", "validation")), pattern = "[.]csv$", full.names = TRUE)
bad <- vapply(csvs, function(p) { h <- names(readr::read_csv(p, n_max = 0, show_col_types = FALSE)); nr <- length(readLines(p, warn = FALSE)) - 1
  any(tolower(h) %in% c("cleaned_row", "raw_line", "unit", "id_unidade", "nu_idade_n", "dt_notific", "dt_sin_pri")) || nr > 5000 }, logical(1))
v(16, "Tracked CSV outputs are aggregates (no record identifiers or unit codes; <= 5,000 rows)", !any(bad), paste(basename(csvs[bad]), collapse = ", "))

out <- dplyr::bind_rows(res)
readr::write_csv(out, file.path(vdir, "verification_checks.csv"))
print(as.data.frame(out[, c("item", "check", "pass")]), right = FALSE)
message(sprintf("[87] required checks: %d / %d passed", sum(out$pass[out$required]), sum(out$required)))
if (!all(out$pass[out$required])) stop("Verification failed - see validation/verification_checks.csv")
