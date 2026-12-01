# ---------------------------------------------------------------------------
# 101_v3_policy_casemix_scenarios.R
#
# Policy-translation extension, Analysis 2: outbreak case-mix severity
# scenarios over state-year surveillance case-mix units.
#
# Case mix: the full v3 eligible population (1,065,236 confirmed cases aged
# >= 1 year, all-seven pattern excluded), by state of residence x event year
# (calendar year of onset; notification year when onset is missing), six age
# groups x eight core-condition profiles. State-years with >= 1,000 eligible
# cases enter the main comparison.
#
# Common risk surface r(a, p): the v3 age-specific marginal risks of script 94,
# i.e. each profile applied to the national covariate distribution (exact age,
# sex, calendar year, state) of the age group in the outcome cohort. Point
# estimates and the 4,000 saved paired draws are reused; nothing is refitted.
#
#   B0    = 10,000 x sum_ap wN(a,p) r(a,p)                (national reference)
#   B1(s) = 10,000 x sum_ap wS(a) wN(p|a) r(a,p)          (age-informed)
#   B2(s) = 10,000 x sum_ap wS(a,p) r(a,p)                (age- and composition-informed)
#   Age contribution B1 - B0; composition contribution B2 - B1; total B2 - B0.
#
# All scenario quantities are computed draw by draw with the same risk draws,
# so intervals for differences are paired-draw percentiles.
# ---------------------------------------------------------------------------

source("02_Script/v3_policy_functions.R")
ck <- pol_checker("101")
log101 <- function(...) pol_log("101", ...)
t0 <- Sys.time()

## ---- 1. Eligible case mix ----------------------------------------------------------------
co <- v3_cohorts()
el <- co$eligible[v3_keep(co$eligible, "D"), c("uf_residence", "year", "age_group_v3", "core_profile", "hospitalised", "died_from_chik_84d")]
n_h_cohort <- sum(v3_keep(co$hosp, "D")); n_d_cohort <- sum(v3_keep(co$death84, "D"))
rm(co); invisible(gc())
el$hosp_known <- el$hospitalised %in% c("no", "yes")
el$death_known <- !is.na(el$died_from_chik_84d)
el$cell <- factor(paste(el$age_group_v3, el$core_profile, sep = "|"), levels = pol_cells$cell)
el$sy <- paste(state_lookup[as.character(el$uf_residence)], el$year)
ck$add("1 case mix", "Eligible v3 population size", 1065236L, nrow(el))
ck$add("1 case mix", "No missing age group, profile, state or event year", 0L,
       sum(is.na(el$cell) | is.na(el$uf_residence) | is.na(el$year)))
ck$add("1 case mix", "Outcome-known subsets equal the v3 outcome cohorts (769,108; 975,439)", paste(n_h_cohort, n_d_cohort),
       paste(sum(el$hosp_known), sum(el$death_known)))
ck$add("1 case mix", "Every state code maps to an abbreviation", 0L, sum(is.na(state_lookup[as.character(el$uf_residence)])))

## Counts: state-year x cell, for all eligible cases and for each outcome cohort
cnt <- function(mask) {
  t <- table(factor(el$sy[mask], levels = sort(unique(el$sy))), el$cell[mask])
  matrix(as.numeric(t), nrow(t), dimnames = dimnames(t))
}
C_el <- cnt(rep(TRUE, nrow(el))); C_h <- cnt(el$hosp_known); C_d <- cnt(el$death_known)
sy_info <- el |> dplyr::group_by(sy) |>
  dplyr::summarise(state = state_lookup[as.character(uf_residence[1])], uf_code = as.character(uf_residence[1]),
                   year = as.integer(as.character(year[1])), n_eligible = dplyr::n(),
                   n_hosp_known = sum(hosp_known), n_death_known = sum(death_known), .groups = "drop") |>
  dplyr::mutate(pct_hosp_status_recorded = 100 * n_hosp_known / n_eligible, pct_death84_status_recorded = 100 * n_death_known / n_eligible,
                retained = n_eligible >= pol_min_cases) |>
  dplyr::arrange(match(sy, rownames(C_el)))
ck$add("1 case mix", "State-year table aligned with the count matrix; counts sum to the eligible population", TRUE,
       identical(sy_info$sy, rownames(C_el)) && sum(C_el) == nrow(el) && all(rowSums(C_el) == sy_info$n_eligible))
ck$add("1 case mix", "Event years within 2017-2025", TRUE, all(sy_info$year >= 2017 & sy_info$year <= 2025))

## National reference (full eligible population, every state-year)
age_of <- as.character(pol_cells$age_group); prof_of <- as.character(pol_cells$core_profile)
nat <- colSums(C_el); wN <- nat / sum(nat)
wN_age <- c(tapply(wN, factor(age_of, levels = v3_age_levels), sum))
wN_cond <- as.numeric(wN / wN_age[age_of])                                # wN(p | a), aligned to cells
ck$add("1 case mix", "National joint distribution sums to 1", 1, sum(wN), tol = 1e-12)
ck$add("1 case mix", "National conditional profile distribution sums to 1 within every age group", rep(1, 6),
       as.numeric(tapply(wN_cond, factor(age_of, levels = v3_age_levels), sum)), tol = 1e-12)

## State-year distributions (rows = state-years, columns = cells)
joint <- function(Cm) Cm / rowSums(Cm)
age_marg <- function(W) sapply(v3_age_levels, function(a) rowSums(W[, age_of == a, drop = FALSE]))
W2 <- joint(C_el)                                               # wS(a,p)
WA <- age_marg(W2)                                              # wS(a)
W1 <- WA[, age_of, drop = FALSE] * matrix(wN_cond, nrow(W2), length(wN_cond), byrow = TRUE)   # wS(a) wN(p|a)
dimnames(W1) <- dimnames(W2)
ck$add("1 case mix", "Every state-year joint distribution sums to 1 (all state-years)", 0, max(abs(rowSums(W2) - 1)), tol = 1e-12)
ck$add("1 case mix", "Every state-year age distribution sums to 1", 0, max(abs(rowSums(WA) - 1)), tol = 1e-12)
ck$add("1 case mix", "Scenario 1 weights sum to 1 and reproduce the state-year age distribution", 0,
       max(abs(rowSums(W1) - 1), abs(age_marg(W1) - WA)), tol = 1e-12)
ck$add("1 case mix", "All weights are valid proportions", TRUE, all(W1 >= 0 & W1 <= 1) && all(W2 >= 0 & W2 <= 1))
## Conditional profile distributions within age (state-year), where the age group has cases
WC <- W2; for (a in v3_age_levels) { j <- age_of == a; WC[, j] <- W2[, j] / WA[, a]; WC[WA[, a] == 0, j] <- NA_real_ }
ck$add("1 case mix", "State-year conditional profile distributions sum to 1 within each populated age group", 0,
       max(abs(sapply(v3_age_levels, function(a) rowSums(WC[, age_of == a, drop = FALSE])) - 1), na.rm = TRUE), tol = 1e-12)

## ---- 2. Common risk surface ----------------------------------------------------------------
std <- readRDS(pol_in$std_draws)
age_est <- readr::read_csv(pol_in$age_est, show_col_types = FALSE)
sup <- age_est |> dplyr::mutate(cell = paste(age_group, core_profile, sep = "|"),
                                outcome_code = ifelse(model_id == pol_models[["hosp"]], "hosp", "death"))
R <- list(); Rpt <- list(); adequate <- list()
for (o in c("hosp", "death")) {
  sd <- std[[pol_models[[o]]]]
  R[[o]] <- pol_flat_draws(sd$draws_age); Rpt[[o]] <- setNames(pol_flat_point(sd$point_age), pol_cells$cell)
  s <- sup[sup$outcome_code == o, ]; s <- s[match(pol_cells$cell, s$cell), ]
  adequate[[o]] <- setNames(s$support_class == "adequate", pol_cells$cell)
  ck$add("2 risk surface", paste(o, ": risk surface equals the canonical v3 age-specific estimates (point)"), 0,
         max(abs(100 * Rpt[[o]] - s$std_risk_pct)), tol = 1e-10)
  ck$add("2 risk surface", paste(o, ": 4,000 x 48 paired draws, all valid probabilities"), TRUE,
         identical(dim(R[[o]]), c(4000L, 48L)) && all(R[[o]] > 0 & R[[o]] < 1))
  ck$add("2 risk surface", paste(o, ": reference covariate distribution = national outcome cohort within each age group"),
         paste(c(n_h_cohort, n_d_cohort)[match(o, c("hosp", "death"))]), paste(sd$n_target))
}

## ---- 3. Scenarios -------------------------------------------------------------------------------
keep <- sy_info$retained
ret <- sy_info[keep, ]
W1r <- W1[keep, , drop = FALSE]; W2r <- W2[keep, , drop = FALSE]
W2h <- joint(C_h)[keep, , drop = FALSE]; W2d <- joint(C_d)[keep, , drop = FALSE]   # outcome-cohort case mixes (selection check)
res <- list(); draws <- list(); contrib <- list()
summ <- function(pt, dr) tibble::tibble(est = pt, lower = apply(dr, 2, qq, 0.025), upper = apply(dr, 2, qq, 0.975))
for (o in c("hosp", "death")) {
  r <- Rpt[[o]]; Rd <- R[[o]]
  b0_pt <- pol_per * sum(wN * r); b0_dr <- pol_per * as.numeric(Rd %*% wN)
  b1_pt <- pol_per * as.numeric(W1r %*% r); b1_dr <- pol_per * Rd %*% t(W1r)
  b2_pt <- pol_per * as.numeric(W2r %*% r); b2_dr <- pol_per * Rd %*% t(W2r)
  age_pt <- b1_pt - b0_pt; age_dr <- b1_dr - b0_dr
  comp_pt <- b2_pt - b1_pt; comp_dr <- b2_dr - b1_dr
  tot_pt <- b2_pt - b0_pt; tot_dr <- b2_dr - b0_dr
  rel_pt <- 100 * (b2_pt / b1_pt - 1); rel_dr <- 100 * (b2_dr / b1_dr - 1)
  ck$add("3 scenarios", paste(o, ": B2 - B0 = (B1 - B0) + (B2 - B1), point and every draw"), 0,
         max(abs(tot_pt - (age_pt + comp_pt)), abs(tot_dr - (age_dr + comp_dr))), tol = 1e-9)
  ck$add("3 scenarios", paste(o, ": expected outcomes are valid (0 < B < 10,000) for every draw"), TRUE,
         all(b0_dr > 0 & b0_dr < pol_per) && all(b1_dr > 0 & b1_dr < pol_per) && all(b2_dr > 0 & b2_dr < pol_per))
  ## Selection check: the same scenario with the outcome-cohort (known-outcome) case mix
  Wo <- if (o == "hosp") W2h else W2d
  b2o_pt <- pol_per * as.numeric(Wo %*% r)
  tvd <- 0.5 * rowSums(abs(Wo - W2r))
  ## Exact cell attribution of the composition contribution:
  ## B2 - B1 = 10,000 x sum_a wS(a) sum_{p != None} [wS(p|a) - wN(p|a)] [r(a,p) - r(a,None)]
  none_r <- r[paste(age_of, "None", sep = "|")]
  excess <- r - none_r                                          # 0 for None cells
  dW <- W2r - W1r                                               # = wS(a) [wS(p|a) - wN(p|a)]
  cell_c <- pol_per * sweep(dW, 2, excess, `*`)                 # state-years x cells
  ex_dr <- Rd - Rd[, match(paste(age_of, "None", sep = "|"), pol_cells$cell)]
  is_ckd <- prof_of %in% ckd_profiles; is_lim <- !adequate[[o]]; is_young <- age_of %in% c("1-4", "5-14", "15-39")
  ckd_dr <- pol_per * ex_dr[, is_ckd] %*% t(dW[, is_ckd])
  ck$add("3 scenarios", paste(o, ": cell attribution of the composition contribution sums exactly to B2 - B1 (point and draws)"), 0,
         max(abs(rowSums(cell_c) - comp_pt), abs(pol_per * ex_dr %*% t(dW) - comp_dr)), tol = 1e-9)
  ## Exact age attribution of the age contribution: B1 - B0 = 10,000 x sum_a [wS(a) - wN(a)] rbarN(a)
  rbar <- tapply(wN_cond * r, factor(age_of, levels = v3_age_levels), sum)
  age_c <- pol_per * sweep(sweep(WA[keep, , drop = FALSE], 2, wN_age), 2, rbar, `*`)
  ck$add("3 scenarios", paste(o, ": age-group attribution sums exactly to B1 - B0"), 0, max(abs(rowSums(age_c) - age_pt)), tol = 1e-9)
  ## Share of expected outcomes arising in cells with limited support (no cells dropped or renormalised)
  lim_share <- function(W) as.numeric((W[, is_lim, drop = FALSE] %*% r[is_lim]) / (W %*% r))
  res[[o]] <- dplyr::bind_cols(
    ret |> dplyr::select(sy, state, uf_code, year, n_eligible, n_hosp_known, n_death_known, pct_hosp_status_recorded, pct_death84_status_recorded),
    tibble::tibble(outcome = pol_outcome_label[[o]], outcome_code = o),
    summ(rep(b0_pt, nrow(ret)), matrix(b0_dr, length(b0_dr), nrow(ret))) |> dplyr::rename_with(~ paste0("B0_", .x)),
    summ(b1_pt, b1_dr) |> dplyr::rename_with(~ paste0("B1_", .x)),
    summ(b2_pt, b2_dr) |> dplyr::rename_with(~ paste0("B2_", .x)),
    summ(age_pt, age_dr) |> dplyr::rename_with(~ paste0("age_contrib_", .x)),
    summ(comp_pt, comp_dr) |> dplyr::rename_with(~ paste0("comp_contrib_", .x)),
    summ(tot_pt, tot_dr) |> dplyr::rename_with(~ paste0("total_diff_", .x)),
    summ(rel_pt, rel_dr) |> dplyr::rename_with(~ paste0("rel_B2_vs_B1_pct_", .x)),
    tibble::tibble(comp_ci_excludes_0 = (apply(comp_dr, 2, qq, 0.025) > 0) | (apply(comp_dr, 2, qq, 0.975) < 0),
                   total_ci_excludes_0 = (apply(tot_dr, 2, qq, 0.025) > 0) | (apply(tot_dr, 2, qq, 0.975) < 0),
                   comp_from_ckd_profiles = rowSums(cell_c[, is_ckd, drop = FALSE]),
                   comp_from_ckd_lower = apply(ckd_dr, 2, qq, 0.025), comp_from_ckd_upper = apply(ckd_dr, 2, qq, 0.975),
                   comp_without_ckd_terms = comp_pt - rowSums(cell_c[, is_ckd, drop = FALSE]),
                   comp_without_ckd_lower = apply(comp_dr - ckd_dr, 2, qq, 0.025), comp_without_ckd_upper = apply(comp_dr - ckd_dr, 2, qq, 0.975),
                   comp_from_limited_support_cells = rowSums(cell_c[, is_lim, drop = FALSE]),
                   comp_from_ages_1_39 = rowSums(cell_c[, is_young, drop = FALSE]),
                   comp_from_ages_40plus = rowSums(cell_c[, !is_young, drop = FALSE]),
                   age_contrib_from_ages_1_39 = rowSums(age_c[, c("1-4", "5-14", "15-39"), drop = FALSE]),
                   age_contrib_from_ages_40plus = rowSums(age_c[, c("40-59", "60-74", "75+"), drop = FALSE]),
                   share_B2_from_limited_support_cells = lim_share(W2r),
                   share_B0_from_limited_support_cells = sum(wN[is_lim] * r[is_lim]) / sum(wN * r),
                   B2_outcome_cohort_mix = b2o_pt, B2_outcome_mix_minus_B2 = b2o_pt - b2_pt,
                   tvd_eligible_vs_outcome_cohort_mix = tvd))
  draws[[o]] <- list(B0 = b0_dr, B1 = b1_dr, B2 = b2_dr, sy = ret$sy)
  contrib[[o]] <- tibble::as_tibble(cell_c) |> dplyr::mutate(sy = ret$sy) |>
    tidyr::pivot_longer(-sy, names_to = "cell", values_to = "comp_contrib") |>
    dplyr::mutate(outcome = pol_outcome_label[[o]], age_group = sub("\\|.*", "", cell), core_profile = sub(".*\\|", "", cell),
                  limited_support = !adequate[[o]][cell], ckd_containing = core_profile %in% ckd_profiles) |>
    dplyr::filter(core_profile != "None")
}
scen <- dplyr::bind_rows(res)
readr::write_csv(scen, file.path(pol_path$data, "A2_state_year_scenarios.csv"))
readr::write_csv(dplyr::bind_rows(contrib), file.path(pol_path$data, "A2_composition_contribution_by_cell.csv"))
saveRDS(list(draws = draws, W1 = W1r, W2 = W2r, wN = wN, cells = pol_cells$cell, B = 4000,
             note = "Scenario draws from the saved v3 standardised risk draws (aggregate; no individual-level data)"),
        file.path(pol_path$data, "A2_scenario_draws.rds"))       # matches *_draws.rds (git-ignored)

## ---- 4. Case-mix descriptions --------------------------------------------------------------------
cm <- sy_info |> dplyr::bind_cols(
  tibble::as_tibble(100 * WA) |> dplyr::rename_with(~ paste0("pct_age_", .x)),
  tibble::as_tibble(100 * sapply(core_profile_levels, function(p) rowSums(W2[, prof_of == p, drop = FALSE]))) |>
    dplyr::rename_with(~ paste0("pct_profile_", .x)),
  tibble::tibble(pct_ckd_containing = 100 * rowSums(W2[, prof_of %in% ckd_profiles, drop = FALSE]),
                 pct_any_core_condition = 100 * rowSums(W2[, prof_of != "None", drop = FALSE]),
                 pct_aged_60plus = 100 * rowSums(W2[, age_of %in% c("60-74", "75+"), drop = FALSE])))
readr::write_csv(cm, file.path(pol_path$data, "A2_state_year_case_mix.csv"))
## Full joint and conditional distributions (long format)
joint_long <- tibble::as_tibble(W2) |> dplyr::mutate(sy = rownames(W2)) |>
  tidyr::pivot_longer(-sy, names_to = "cell", values_to = "w_joint") |>
  dplyr::left_join(tibble::as_tibble(WC) |> dplyr::mutate(sy = rownames(WC)) |> tidyr::pivot_longer(-sy, names_to = "cell", values_to = "w_profile_given_age"),
                   by = c("sy", "cell")) |>
  dplyr::left_join(tibble::as_tibble(C_el) |> dplyr::mutate(sy = rownames(C_el)) |> tidyr::pivot_longer(-sy, names_to = "cell", values_to = "n_cases"),
                   by = c("sy", "cell")) |>
  dplyr::mutate(age_group = sub("\\|.*", "", cell), core_profile = sub(".*\\|", "", cell),
                retained = sy %in% ret$sy)
readr::write_csv(joint_long, file.path(pol_path$data, "A2_state_year_joint_distributions_long.csv"))
nat_tab <- tibble::tibble(cell = pol_cells$cell, age_group = age_of, core_profile = prof_of,
                          n_eligible = nat, w_national_joint = wN, w_national_profile_given_age = wN_cond,
                          w_hosp_cohort_joint = colSums(C_h) / sum(C_h), w_death_cohort_joint = colSums(C_d) / sum(C_d))
readr::write_csv(nat_tab, file.path(pol_path$data, "A2_national_case_mix_eligible_vs_outcome_cohorts.csv"))

## ---- 5. Selection of representative state-years and summaries ------------------------------------
pick <- function(d) {
  d <- d |> dplyr::mutate(med_dist = abs(total_diff_est - stats::median(total_diff_est)))
  sel <- dplyr::bind_rows(
    d |> dplyr::slice_max(total_diff_est, n = 3) |> dplyr::mutate(selection = "Largest positive total case-mix difference"),
    d |> dplyr::slice_min(total_diff_est, n = 3) |> dplyr::mutate(selection = "Largest negative total case-mix difference"),
    d |> dplyr::slice_min(med_dist, n = 2) |> dplyr::mutate(selection = "Closest to the median total difference"),
    d |> dplyr::slice_max(comp_contrib_est, n = 1) |> dplyr::mutate(selection = "Largest positive composition contribution"),
    d |> dplyr::slice_min(comp_contrib_est, n = 1) |> dplyr::mutate(selection = "Largest negative composition contribution"))
  sel |> dplyr::distinct(sy, .keep_all = TRUE)
}
selected <- dplyr::bind_rows(lapply(split(scen, scen$outcome_code), pick)) |>
  dplyr::select(outcome, outcome_code, sy, selection, n_eligible, B1_est, B2_est, age_contrib_est, comp_contrib_est, total_diff_est)
readr::write_csv(selected, file.path(pol_path$data, "A2_selected_state_years.csv"))

overview <- scen |> dplyr::group_by(outcome, outcome_code) |>
  dplyr::summarise(n_state_years = dplyr::n(), n_eligible_cases = sum(n_eligible), B0 = B0_est[1], B0_lower = B0_lower[1], B0_upper = B0_upper[1],
                   B1_min = min(B1_est), B1_max = max(B1_est), B2_min = min(B2_est), B2_max = max(B2_est),
                   B2_p10 = qq(B2_est, 0.1), B2_p90 = qq(B2_est, 0.9),
                   sd_age_contrib = stats::sd(age_contrib_est), sd_comp_contrib = stats::sd(comp_contrib_est), sd_total = stats::sd(total_diff_est),
                   iqr_age_contrib = stats::IQR(age_contrib_est), iqr_comp_contrib = stats::IQR(comp_contrib_est),
                   median_abs_age_contrib = stats::median(abs(age_contrib_est)), median_abs_comp_contrib = stats::median(abs(comp_contrib_est)),
                   max_abs_comp_contrib = max(abs(comp_contrib_est)),
                   median_rel_B2_vs_B1_pct = stats::median(rel_B2_vs_B1_pct_est), min_rel_B2_vs_B1_pct = min(rel_B2_vs_B1_pct_est),
                   max_rel_B2_vs_B1_pct = max(rel_B2_vs_B1_pct_est),
                   median_comp_ci_halfwidth = stats::median((comp_contrib_upper - comp_contrib_lower) / 2),
                   n_comp_ci_excludes_0 = sum(comp_ci_excludes_0), n_comp_positive = sum(comp_contrib_est > 0),
                   n_total_ci_excludes_0 = sum(total_ci_excludes_0),
                   cor_age_vs_comp = stats::cor(age_contrib_est, comp_contrib_est),
                   share_var_total_from_age = stats::var(age_contrib_est) / stats::var(total_diff_est),
                   share_var_total_from_comp = stats::var(comp_contrib_est) / stats::var(total_diff_est),
                   median_abs_share_comp_from_ckd = stats::median(abs(comp_from_ckd_profiles) / sum(abs(comp_from_ckd_profiles)) * dplyr::n()),
                   sum_abs_comp_from_ckd_over_sum_abs_comp_terms = NA_real_,
                   median_share_B2_from_limited_cells = stats::median(share_B2_from_limited_support_cells),
                   max_share_B2_from_limited_cells = max(share_B2_from_limited_support_cells),
                   share_B0_from_limited_cells = share_B0_from_limited_support_cells[1],
                   max_abs_B2_outcome_mix_minus_B2 = max(abs(B2_outcome_mix_minus_B2)),
                   median_tvd_outcome_mix = stats::median(tvd_eligible_vs_outcome_cohort_mix),
                   cor_B2_eligible_vs_outcome_mix = stats::cor(B2_est, B2_outcome_cohort_mix), .groups = "drop")
## Share of the composition contribution's absolute cell terms arising in CKD profiles / limited-support cells / ages < 40
cc_all <- dplyr::bind_rows(contrib)
abs_share <- cc_all |> dplyr::group_by(outcome) |>
  dplyr::summarise(abs_terms_share_ckd = sum(abs(comp_contrib[ckd_containing])) / sum(abs(comp_contrib)),
                   abs_terms_share_limited_support = sum(abs(comp_contrib[limited_support])) / sum(abs(comp_contrib)),
                   abs_terms_share_ages_1_39 = sum(abs(comp_contrib[age_group %in% c("1-4", "5-14", "15-39")])) / sum(abs(comp_contrib)),
                   .groups = "drop")
overview <- overview |> dplyr::select(-median_abs_share_comp_from_ckd, -sum_abs_comp_from_ckd_over_sum_abs_comp_terms) |>
  dplyr::left_join(abs_share, by = "outcome") |>
  dplyr::left_join(scen |> dplyr::group_by(outcome) |>
                     dplyr::summarise(cor_comp_vs_comp_without_ckd = stats::cor(comp_contrib_est, comp_without_ckd_terms),
                                      median_abs_comp_without_ckd = stats::median(abs(comp_without_ckd_terms)),
                                      sd_comp_without_ckd = stats::sd(comp_without_ckd_terms), .groups = "drop"), by = "outcome")
readr::write_csv(overview, file.path(pol_path$data, "A2_scenario_overview.csv"))
excl <- sy_info |> dplyr::filter(!retained) |> dplyr::select(sy, state, year, n_eligible)
readr::write_csv(excl, file.path(pol_path$data, "A2_state_years_excluded_lt1000.csv"))
ret_sum <- tibble::tibble(state_years_with_cases = nrow(sy_info), retained = sum(sy_info$retained), excluded = sum(!sy_info$retained),
                          eligible_cases_retained = sum(sy_info$n_eligible[sy_info$retained]),
                          pct_eligible_cases_retained = 100 * sum(sy_info$n_eligible[sy_info$retained]) / nrow(el),
                          states_retained = dplyr::n_distinct(sy_info$state[sy_info$retained]),
                          possible_state_years = 27 * 9)
readr::write_csv(ret_sum, file.path(pol_path$data, "A2_state_year_retention.csv"))
ck$add("5 summaries", "Retained + excluded state-years = all state-years with cases", nrow(sy_info), ret_sum$retained + ret_sum$excluded)
ck$add("5 summaries", "Every retained state-year has >= 1,000 eligible cases; every excluded one has fewer", TRUE,
       all(ret$n_eligible >= pol_min_cases) && all(excl$n_eligible < pol_min_cases))
ck$add("5 summaries", "Selected state-years are retained state-years and the selection rule is deterministic", TRUE,
       all(selected$sy %in% ret$sy) && nrow(selected) >= 8)
## B0 equals the national case mix applied to the risk surface; sanity: close to the observed outcome rate
obs_rate <- c(hosp = 24134 / 769108 * pol_per, death = 992 / 975439 * pol_per)
for (o in c("hosp", "death")) {
  ck$add("5 summaries", paste(o, ": B0 within 10% of the observed outcome rate per 10,000 (sanity check)"), TRUE,
         abs(overview$B0[overview$outcome_code == o] / obs_rate[[o]] - 1) < 0.10)
}

ck$write()
log101("retained %d of %d state-years; done in %.1f min", ret_sum$retained, ret_sum$state_years_with_cases,
       as.numeric(difftime(Sys.time(), t0, units = "mins")))
