# ---------------------------------------------------------------------------
# 100_v3_policy_risk_burden.R
#
# Policy-translation extension, Analysis 1: individual severity risk versus
# population-level burden across the 48 age x core-condition profile strata.
#
# - Observed cases, events and non-events per stratum from the v3 outcome
#   cohorts (hospitalisation 769,108 / 24,134; 84-day mortality 975,439 / 992).
# - Observed burden share = observed events in the stratum / all observed
#   events in the outcome cohort x 100 (full event denominator, every stratum).
# - Model-based marginal absolute risk and 95% CI: the canonical v3 age-specific
#   marginal estimates (script 94), checked against the saved 4,000 draws.
# - Figure 4 candidate A (strata with adequate support) and its supplementary
#   all-strata version; tables for the policy interpretation (section 1.3).
#
# No model is refitted; no v3 primary output is modified.
# ---------------------------------------------------------------------------

source("02_Script/v3_policy_functions.R")
ck <- pol_checker("100")
log100 <- function(...) pol_log("100", ...)
t0 <- Sys.time()

## Snapshot of the validated v3 outputs before the extension writes anything
md5_before_file <- file.path(pol_path$val, "v3_outputs_md5_before_extension.csv")
if (!file.exists(md5_before_file)) readr::write_csv(pol_v3_md5(), md5_before_file)

## ---- 1. Inputs ------------------------------------------------------------------------
co <- v3_cohorts()
coh <- list(hosp = co$hosp[v3_keep(co$hosp, "D"), c("y", "age_group_v3", "core_profile")],
            death = co$death84[v3_keep(co$death84, "D"), c("y", "age_group_v3", "core_profile")])
rm(co); invisible(gc())
key <- readr::read_csv(pol_in$key, show_col_types = FALSE); kv <- function(q) key$value[key$quantity == q]
N <- c(hosp = kv("Hospitalisation v3 N"), death = kv("Mortality 84-day v3 N"))
E <- c(hosp = kv("Hospitalisation v3 events"), death = kv("Mortality 84-day v3 events"))
for (o in names(coh)) {
  ck$add("1 inputs", paste(o, ": cohort size and events equal the v3 key counts"), paste(N[[o]], E[[o]]),
         paste(nrow(coh[[o]]), sum(coh[[o]]$y)))
  ck$add("1 inputs", paste(o, ": no missing age group or profile"), 0, sum(is.na(coh[[o]]$age_group_v3) | is.na(coh[[o]]$core_profile)))
}
age_est <- readr::read_csv(pol_in$age_est, show_col_types = FALSE)
sup <- readr::read_csv(pol_in$support, show_col_types = FALSE) |> dplyr::filter(scenario == "D", scheme == "v3")
std <- readRDS(pol_in$std_draws)

## ---- 2. Stratum dataset (48 strata x 2 outcomes) -------------------------------------
obs <- dplyr::bind_rows(lapply(names(coh), function(o) {
  coh[[o]] |> dplyr::count(age_group = age_group_v3, core_profile, name = "n_cases") |>
    dplyr::left_join(coh[[o]] |> dplyr::group_by(age_group = age_group_v3, core_profile) |>
                       dplyr::summarise(n_events = sum(y), .groups = "drop"), by = c("age_group", "core_profile")) |>
    dplyr::right_join(pol_cells |> dplyr::select(age_group, core_profile), by = c("age_group", "core_profile")) |>
    dplyr::mutate(outcome_code = o, n_cases = dplyr::coalesce(n_cases, 0L), n_events = dplyr::coalesce(as.integer(n_events), 0L))
}))
strata <- obs |>
  dplyr::mutate(n_nonevents = n_cases - n_events,
                cohort_n = N[outcome_code], cohort_events = E[outcome_code],
                pct_of_cohort = 100 * n_cases / cohort_n,
                burden_share_pct = 100 * n_events / cohort_events,
                crude_risk = ifelse(n_cases > 0, pol_risk_mult[outcome_code] * n_events / n_cases, NA_real_)) |>
  dplyr::left_join(age_est |> dplyr::transmute(outcome_code = ifelse(model_id == pol_models[["hosp"]], "hosp", "death"),
                                               age_group = factor(age_group, levels = v3_age_levels),
                                               core_profile = factor(core_profile, levels = core_profile_levels),
                                               model_id, std_risk_pct, std_risk_lower_pct, std_risk_upper_pct,
                                               canon_n_cases = n_cases, canon_n_events = n_events, canon_n_nonevents = n_nonevents,
                                               support_class, support_category),
                   by = c("outcome_code", "age_group", "core_profile")) |>
  dplyr::mutate(marginal_risk = std_risk_pct / 100 * pol_risk_mult[outcome_code],
                marginal_risk_lower = std_risk_lower_pct / 100 * pol_risk_mult[outcome_code],
                marginal_risk_upper = std_risk_upper_pct / 100 * pol_risk_mult[outcome_code],
                risk_unit = pol_risk_unit[outcome_code],
                adequate_support = support_class == "adequate",
                ckd_containing = core_profile %in% ckd_profiles,
                outcome = pol_outcome_label[outcome_code]) |>
  dplyr::arrange(factor(outcome_code, levels = c("hosp", "death")), age_group, core_profile)

## Reconciliation with canonical v3 outputs
ck$add("2 strata", "96 strata (48 per outcome), complete grid", "96,48,48",
       paste(nrow(strata), sum(strata$outcome_code == "hosp"), sum(strata$outcome_code == "death"), sep = ","))
ck$add("2 strata", "Stratum cases / events / non-events equal canonical age-specific estimates (script 94)", TRUE,
       identical(as.integer(strata$n_cases), as.integer(strata$canon_n_cases)) && identical(as.integer(strata$n_events), as.integer(strata$canon_n_events)) &&
         identical(as.integer(strata$n_nonevents), as.integer(strata$canon_n_nonevents)))
sup_j <- strata |> dplyr::mutate(outcome_sup = ifelse(outcome_code == "hosp", "Hospitalisation", "Mortality, 84-day")) |>
  dplyr::left_join(sup |> dplyr::mutate(age_group = factor(age_group, levels = v3_age_levels), core_profile = factor(core_profile, levels = core_profile_levels)),
                   by = c("outcome_sup" = "outcome", "age_group", "core_profile"), suffix = c("", ".sup"))
ck$add("2 strata", "Stratum counts and support class equal the Checkpoint 1 support table (1_5a, scenario D)", TRUE,
       !anyNA(sup_j$n_cases.sup) && all(sup_j$n_cases == sup_j$n_cases.sup) && all(sup_j$n_events == sup_j$n_events.sup) &&
         all(sup_j$support_class == sup_j$support_class.sup))
ck$add("2 strata", "Support class follows the rule (>= 10 events and >= 10 non-events = adequate)", TRUE,
       identical(strata$support_class, v3_support_class(strata$n_events, strata$n_nonevents)))
for (o in c("hosp", "death")) {
  s <- strata[strata$outcome_code == o, ]
  ck$add("2 strata", paste(o, ": stratum cases and events sum to the cohort totals"), paste(N[[o]], E[[o]]), paste(sum(s$n_cases), sum(s$n_events)))
  ck$add("2 strata", paste(o, ": observed burden shares sum to 100%"), 100, sum(s$burden_share_pct), tol = 1e-9)
  ck$add("2 strata", paste(o, ": cohort shares sum to 100%"), 100, sum(s$pct_of_cohort), tol = 1e-9)
  ## Risks equal the saved standardised draws (point and paired-draw 95% CI)
  sd <- std[[pol_models[[o]]]]
  pt <- pol_flat_point(sd$point_age); dr <- pol_flat_draws(sd$draws_age)
  ck$add("2 strata", paste(o, ": marginal risks equal the saved point estimates (draw file)"), 0,
         max(abs(100 * pt - s$std_risk_pct)), tol = 1e-10)
  ck$add("2 strata", paste(o, ": 95% CIs equal 2.5th / 97.5th percentiles of the 4,000 saved draws"), 0,
         max(abs(100 * apply(dr, 2, qq, 0.025) - s$std_risk_lower_pct), abs(100 * apply(dr, 2, qq, 0.975) - s$std_risk_upper_pct)), tol = 1e-10)
  ck$add("2 strata", paste(o, ": draws are 4,000 x 48 and every risk is a valid probability"), TRUE,
         identical(dim(dr), c(4000L, 48L)) && all(dr > 0 & dr < 1) && all(pt > 0 & pt < 1))
}
strata_out <- strata |>
  dplyr::transmute(outcome, outcome_code, model_id, age_group, core_profile, ckd_containing,
                   n_cases, n_events, n_nonevents, pct_of_cohort, burden_share_pct,
                   crude_risk_observed = crude_risk, marginal_risk, marginal_risk_lower, marginal_risk_upper, risk_unit,
                   support_class, adequate_support,
                   shown_in_main_landscape = adequate_support,
                   risk_source = "Model-based marginal absolute risk (g-computed over the age group's national covariate distribution; v3 primary model)",
                   burden_source = "Observed events in the stratum / all observed events in the outcome cohort")
readr::write_csv(strata_out, file.path(pol_path$data, "A1_strata_risk_burden.csv"))

## ---- 3. Policy-oriented summaries (section 1.3) -----------------------------------------
grp_share <- function(s, mask, label) tibble::tibble(group = label, n_strata = sum(mask), n_cases = sum(s$n_cases[mask]),
                                                     pct_of_cases = 100 * sum(s$n_cases[mask]) / sum(s$n_cases),
                                                     n_events = sum(s$n_events[mask]), pct_of_events = 100 * sum(s$n_events[mask]) / sum(s$n_events),
                                                     observed_risk = pol_risk_mult[s$outcome_code[1]] * sum(s$n_events[mask]) / sum(s$n_cases[mask]))
groups <- dplyr::bind_rows(lapply(c("hosp", "death"), function(o) {
  s <- strata[strata$outcome_code == o, ]
  p <- as.character(s$core_profile); a <- as.character(s$age_group)
  dplyr::bind_rows(
    grp_share(s, p == "None", "None (no recorded DM, HTN or CKD)"),
    grp_share(s, p %in% c("DM", "HTN", "DM+HTN"), "DM, HTN or DM + HTN (no CKD)"),
    grp_share(s, p %in% ckd_profiles, "CKD-containing profiles"),
    grp_share(s, p == "DM+HTN+CKD", "DM + HTN + CKD"),
    grp_share(s, a %in% c("1-4", "5-14", "15-39", "40-59"), "Aged 1-59 years, any profile"),
    grp_share(s, a %in% c("1-4", "5-14", "15-39", "40-59") & p == "None", "Aged 1-59 years, None"),
    grp_share(s, a %in% c("60-74", "75+"), "Aged >= 60 years, any profile"),
    grp_share(s, a %in% c("60-74", "75+") & p %in% c("HTN", "DM+HTN"), "Aged >= 60 years, HTN or DM + HTN"),
    grp_share(s, a %in% c("60-74", "75+") & p %in% ckd_profiles, "Aged >= 60 years, CKD-containing"),
    grp_share(s, a == "75+" & p == "DM+HTN+CKD", "Aged >= 75 years, DM + HTN + CKD"),
    grp_share(s, s$adequate_support, "Strata with adequate support (shown in main landscape)"),
    grp_share(s, !s$adequate_support, "Strata with limited support (omitted from main landscape)"),
    grp_share(s, !s$adequate_support & s$n_events == 0, "  of which: no observed events"),
    grp_share(s, s$n_cases == 0, "  of which: no observed cases")
  ) |> dplyr::mutate(outcome = pol_outcome_label[[o]], risk_unit = pol_risk_unit[[o]], .before = 1)
}))
readr::write_csv(groups, file.path(pol_path$data, "A1_group_shares.csv"))

## By profile (all ages) and by age (all profiles)
prof_share <- strata |> dplyr::group_by(outcome, outcome_code, core_profile) |>
  dplyr::summarise(n_cases = sum(n_cases), n_events = sum(n_events), .groups = "drop_last") |>
  dplyr::mutate(pct_of_cases = 100 * n_cases / sum(n_cases), pct_of_events = 100 * n_events / sum(n_events)) |> dplyr::ungroup()
age_share <- strata |> dplyr::group_by(outcome, outcome_code, age_group) |>
  dplyr::summarise(n_cases = sum(n_cases), n_events = sum(n_events), .groups = "drop_last") |>
  dplyr::mutate(pct_of_cases = 100 * n_cases / sum(n_cases), pct_of_events = 100 * n_events / sum(n_events)) |> dplyr::ungroup()
readr::write_csv(prof_share, file.path(pol_path$data, "A1_profile_shares.csv"))
readr::write_csv(age_share, file.path(pol_path$data, "A1_age_shares.csv"))

## Risk-ranked concentration: strata ordered by model-based marginal risk (highest
## first); cumulative shares of cases and of observed events. Descriptive only.
conc <- strata |> dplyr::filter(n_cases > 0) |> dplyr::group_by(outcome, outcome_code) |>
  dplyr::arrange(dplyr::desc(marginal_risk), .by_group = TRUE) |>
  dplyr::mutate(risk_rank = dplyr::row_number(), cum_pct_cases = cumsum(n_cases) / sum(n_cases) * 100,
                cum_pct_events = cumsum(n_events) / sum(n_events) * 100) |> dplyr::ungroup() |>
  dplyr::select(outcome, outcome_code, risk_rank, age_group, core_profile, support_class, marginal_risk, n_cases, n_events,
                cum_pct_cases, cum_pct_events)
readr::write_csv(conc, file.path(pol_path$data, "A1_risk_ranked_concentration.csv"))
conc_pts <- dplyr::bind_rows(lapply(c("hosp", "death"), function(o) {
  cc <- conc[conc$outcome_code == o, ]
  dplyr::bind_rows(lapply(c(1, 5, 10, 25), function(q) {
    i <- which(cc$cum_pct_cases >= q)[1]
    tibble::tibble(outcome = pol_outcome_label[[o]], target_pct_cases = q, n_highest_risk_strata = i,
                   cum_pct_cases = cc$cum_pct_cases[i], cum_pct_events = cc$cum_pct_events[i],
                   lowest_risk_included = cc$marginal_risk[i], risk_unit = pol_risk_unit[[o]])
  }))
}))
readr::write_csv(conc_pts, file.path(pol_path$data, "A1_risk_ranked_concentration_summary.csv"))

## Highest individual risk vs largest burden (adequately supported strata)
top_tab <- dplyr::bind_rows(lapply(c("hosp", "death"), function(o) {
  s <- strata[strata$outcome_code == o & strata$adequate_support, ]
  dplyr::bind_rows(
    s |> dplyr::arrange(dplyr::desc(marginal_risk)) |> dplyr::slice_head(n = 5) |> dplyr::mutate(ranking = "Five highest marginal risks", rank = 1:5),
    s |> dplyr::arrange(dplyr::desc(burden_share_pct)) |> dplyr::slice_head(n = 5) |> dplyr::mutate(ranking = "Five largest observed burden shares", rank = 1:5))
})) |> dplyr::select(outcome, ranking, rank, age_group, core_profile, marginal_risk, marginal_risk_lower, marginal_risk_upper, risk_unit,
                     n_cases, pct_of_cohort, n_events, burden_share_pct)
readr::write_csv(top_tab, file.path(pol_path$data, "A1_top_risk_vs_top_burden.csv"))
## Rank correlation between risk and burden share (adequate strata; descriptive)
rank_cor <- strata |> dplyr::group_by(outcome) |>
  dplyr::summarise(spearman_all_strata_with_cases = stats::cor(marginal_risk[n_cases > 0], burden_share_pct[n_cases > 0], method = "spearman"),
                   spearman_adequate = stats::cor(marginal_risk[adequate_support], burden_share_pct[adequate_support], method = "spearman"),
                   spearman_risk_vs_cases_adequate = stats::cor(marginal_risk[adequate_support], n_cases[adequate_support], method = "spearman"))
readr::write_csv(rank_cor, file.path(pol_path$data, "A1_rank_correlations.csv"))
for (o in c("hosp", "death")) {
  g <- groups[groups$outcome == pol_outcome_label[[o]], ]
  ck$add("3 summaries", paste(o, ": adequate + limited strata = 100% of events and cases"), "100,100",
         paste(round(sum(g$pct_of_events[g$group %in% c("Strata with adequate support (shown in main landscape)", "Strata with limited support (omitted from main landscape)")]), 10),
               round(sum(g$pct_of_cases[g$group %in% c("Strata with adequate support (shown in main landscape)", "Strata with limited support (omitted from main landscape)")]), 10), sep = ","))
  ck$add("3 summaries", paste(o, ": None + (DM, HTN, DM+HTN) + CKD-containing = 100% of events"), 100,
         sum(g$pct_of_events[g$group %in% c("None (no recorded DM, HTN or CKD)", "DM, HTN or DM + HTN (no CKD)", "CKD-containing profiles")]), tol = 1e-9)
  cc <- conc[conc$outcome_code == o, ]
  ck$add("3 summaries", paste(o, ": risk-ranked cumulative shares end at 100% and are monotone"), TRUE,
         abs(tail(cc$cum_pct_cases, 1) - 100) < 1e-9 && abs(tail(cc$cum_pct_events, 1) - 100) < 1e-9 &&
           all(diff(cc$marginal_risk) <= 0) && all(diff(cc$cum_pct_events) >= 0))
}

## ---- 4. Figure 4 candidate A -----------------------------------------------------------
pal <- profile_colours
lab_rules <- list(
  hosp = c("15-39|None", "1-4|None", "40-59|None", "60-74|HTN", "75+|DM+HTN", "75+|HTN+CKD", "75+|DM+HTN+CKD"),
  death = c("15-39|None", "75+|None", "60-74|HTN", "75+|HTN", "75+|DM+HTN", "75+|CKD", "75+|HTN+CKD", "75+|DM+HTN+CKD"))
short_lab <- function(a, p) paste0(profile_display[as.character(p)], ", ", v3_age_labels[as.character(a)], " y")
pd_all <- strata |>
  dplyr::filter(n_cases > 0) |>
  dplyr::mutate(cell = paste(age_group, core_profile, sep = "|")) |>
  dplyr::group_by(outcome_code) |>
  dplyr::mutate(label = ifelse(cell %in% lab_rules[[outcome_code[1]]], short_lab(age_group, core_profile), NA_character_)) |>
  dplyr::ungroup() |>
  dplyr::mutate(panel = ifelse(outcome_code == "hosp", "A", "B"),
                fill_key = ifelse(adequate_support, as.character(core_profile), "open")) |>
  dplyr::arrange(outcome_code, dplyr::desc(n_cases))
max_cases <- max(pd_all$n_cases)
size_breaks <- c(1000, 10000, 100000, 300000)
size_max <- 11
fill_alpha <- 0.6
nice_log <- c(0.5, 1, 2, 3, 5, 10, 20, 30, 50, 100, 200, 300, 500, 1000, 2000, 3000, 5000)

omitted <- groups |> dplyr::filter(group == "Strata with limited support (omitted from main landscape)")
om_txt <- function(o) {
  g <- omitted[omitted$outcome == pol_outcome_label[[o]], ]
  sprintf("%d of 48 strata shown (≥10 events and ≥10 non-events).\nThe %d omitted strata: %s%% of cases, %s%% of %s.",
          48L - g$n_strata, g$n_strata, fmt(g$pct_of_cases, 1), fmt(g$pct_of_events, 1),
          ifelse(o == "hosp", "hospitalisations", "deaths"))
}

landscape_panel <- function(d, o, tag, title, subtitle, show_open) {
  xl <- range(c(d$marginal_risk_lower, d$marginal_risk_upper)); xl <- c(xl[1] / 1.15, xl[2] * 1.15)
  brk_set <- if (o == "hosp") c(1, 2, 3, 5, 10, 20, 30, 50) else c(1, 3, 10, 30, 100, 300, 1000, 3000)
  brk <- brk_set[brk_set >= xl[1] & brk_set <= xl[2]]
  yl <- c(0, max(d$burden_share_pct) * 1.12)
  xlab <- if (o == "hosp") "Marginal absolute risk of hospitalisation (%, log scale)" else
    "Marginal absolute risk of death within 84 days\n(per 10,000 cases, log scale)"
  ylab <- if (o == "hosp") "Share of all observed hospitalisations (%)" else "Share of all observed deaths within 84 days (%)"
  g <- ggplot(d, aes(x = marginal_risk, y = burden_share_pct)) +
    geom_linerange(aes(xmin = marginal_risk_lower, xmax = marginal_risk_upper, colour = core_profile),
                   linewidth = 0.35, alpha = 0.45, show.legend = FALSE) +
    geom_point(aes(size = n_cases, colour = core_profile, fill = fill_key), shape = 21, stroke = 0.45, show.legend = TRUE) +
    ggrepel::geom_text_repel(aes(label = dplyr::coalesce(label, ""), point.size = sqrt(n_cases / max_cases) * size_max), size = 2.45, family = "Arial", colour = ink,
                             min.segment.length = 0, segment.size = 0.25, segment.colour = "#7F7F7F", box.padding = 0.5, point.padding = 0.2,
                             max.overlaps = Inf, seed = 100, force = 3, force_pull = 0.4, lineheight = 0.9,
                             ylim = c(0.07 * yl[2], NA), max.time = 3, max.iter = 1e5) +
    ggplot2::scale_continuous_identity(aesthetics = "point.size", guide = "none") +
    scale_x_log10(limits = xl, breaks = brk, labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE),
                  expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = yl, expand = expansion(mult = c(0.03, 0.02)), labels = function(x) paste0(x, "%")) +
    scale_size_area(max_size = size_max, limits = c(0, max_cases), breaks = size_breaks, labels = v3_n(size_breaks), name = "Cases in stratum") +
    scale_colour_manual(values = pal, labels = profile_display, limits = core_profile_levels, drop = FALSE, name = "Core-condition profile") +
    scale_fill_manual(values = c(setNames(scales::alpha(pal, fill_alpha), names(pal)), open = NA), breaks = "open",
                      labels = "Open marker: limited support (<10 events or <10 non-events); model-extrapolated risk",
                      limits = c(core_profile_levels, "open"), name = NULL, na.value = NA) +
    labs(tag = tag, title = title, subtitle = subtitle, x = xlab, y = ylab) +
    theme_rev(base_size = 8.5) +
    theme(panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
          panel.grid.major.x = element_line(linewidth = 0.2, colour = grid_col))
  g
}

fig_theme <- theme(plot.title = element_text(face = "bold", size = 9, colour = ink, margin = margin(b = 2)),
                   plot.subtitle = element_text(size = 7.2, colour = ink_soft, margin = margin(b = 4)),
                   plot.title.position = "plot", plot.tag.position = "topleft",
                   plot.tag = element_text(face = "bold", size = 12, colour = ink, margin = margin(r = 2)),
                   legend.position = "bottom", legend.box = "vertical", legend.justification = "center",
                   legend.title = element_text(size = 7.8, face = "bold", colour = ink, margin = margin(r = 6)),
                   legend.text = element_text(size = 7.4, margin = margin(r = 6)), legend.key.size = unit(4, "mm"),
                   legend.spacing.y = unit(0.5, "mm"), legend.margin = margin(0, 0, 0, 0),
                   plot.margin = margin(4, 6, 2, 4))

build_landscape <- function(d, main) {
  dh <- d[d$outcome_code == "hosp", ]; dd <- d[d$outcome_code == "death", ]
  sub <- function(o) if (main) om_txt(o) else
    sprintf("All %d strata with ≥1 case (%d with no cases not shown).\nOpen markers: limited support; risks largely model-extrapolated.",
            sum(d$outcome_code == o), 48L - sum(d$outcome_code == o))
  gA <- landscape_panel(dh, "hosp", "A", "Hospitalisation", sub("hosp"), !main)
  gB <- landscape_panel(dd, "death", "B", "Chikungunya-attributed death within 84 days", sub("death"), !main)
  guides_main <- guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE,
                                              override.aes = list(size = 3, shape = 21, fill = unname(scales::alpha(pal, fill_alpha)))),
                        size = guide_legend(order = 2, nrow = 1, override.aes = list(colour = ink_soft, fill = scales::alpha("#9A9A9A", fill_alpha))),
                        fill = if (main) "none" else guide_legend(order = 3, nrow = 1, override.aes = list(size = 3, colour = ink_soft)))
  (gA | gB) + plot_layout(guides = "collect") & fig_theme & guides_main
}

pd_main <- pd_all |> dplyr::filter(adequate_support)
fig4a <- build_landscape(pd_main, main = TRUE)
fig4a_w <- 180; fig4a_h <- 128
pol_save_figure(fig4a, pol_path$fig, "Figure4_CandidateA_Risk_Burden_Landscape", fig4a_w, fig4a_h)
pd_sup <- pd_all |> dplyr::mutate(label = NA_character_) |>
  dplyr::mutate(label = ifelse(paste(age_group, core_profile, sep = "|") %in% c("75+|DM+HTN+CKD", "15-39|None", "75+|None") |
                                 (!adequate_support & marginal_risk == ave(ifelse(adequate_support, -Inf, marginal_risk), outcome_code, FUN = max)),
                               short_lab(age_group, core_profile), NA_character_))
sfig4a <- build_landscape(pd_sup, main = FALSE)
pol_save_figure(sfig4a, pol_path$sfig, "SF_P1_Risk_Burden_Landscape_All_Strata", fig4a_w, 134)

## Plotted values and checks against the rendered layers
plot_csv <- function(d) d |> dplyr::transmute(panel, outcome, age_group, core_profile, support_class,
                                              x_marginal_risk = marginal_risk, x_lower = marginal_risk_lower, x_upper = marginal_risk_upper,
                                              risk_unit, y_burden_share_pct = burden_share_pct, bubble_n_cases = n_cases, n_events,
                                              marker = ifelse(adequate_support, "filled", "open"), label)
readr::write_csv(plot_csv(pd_main), file.path(pol_path$fig, "Figure4_CandidateA_plotted_values.csv"))
readr::write_csv(plot_csv(pd_sup), file.path(pol_path$sfig, "SF_P1_plotted_values.csv"))
for (spec in list(list(fig = fig4a, d = pd_main, nm = "Figure 4A main"), list(fig = sfig4a, d = pd_sup, nm = "SF P1 all strata"))) {
  for (k in 1:2) {
    o <- c("hosp", "death")[k]
    b <- ggplot_build(spec$fig[[k]]); pts <- b$data[[2]]; d <- spec$d[spec$d$outcome_code == o, ]
    ck$add("4 figure", paste(spec$nm, o, ": points drawn = strata, x and y equal the CSV values"), TRUE,
           nrow(pts) == nrow(d) && max(abs(10^pts$x - d$marginal_risk)) < 1e-9 && max(abs(pts$y - d$burden_share_pct)) < 1e-9)
    ck$add("4 figure", paste(spec$nm, o, ": interval ends equal the CSV CIs; no point outside the axis limits"), TRUE,
           max(abs(10^b$data[[1]]$xmin - d$marginal_risk_lower)) < 1e-9 && max(abs(10^b$data[[1]]$xmax - d$marginal_risk_upper)) < 1e-9 &&
             !anyNA(pts$x) && !anyNA(pts$y))
    ck$add("4 figure", paste(spec$nm, o, ": bubble area proportional to cases (size^2 / n constant)"), TRUE,
           stats::sd((pts$size^2 / d$n_cases)) / mean(pts$size^2 / d$n_cases) < 1e-9)
  }
}
ck$add("4 figure", "Main landscape shows only adequately supported strata (32 hospitalisation, 17 death)", "32,17",
       paste(sum(pd_main$outcome_code == "hosp"), sum(pd_main$outcome_code == "death"), sep = ","))
ck$add("4 figure", "Every annotated stratum in the main landscape is adequately supported and present", TRUE,
       all(unlist(lapply(c("hosp", "death"), function(o) lab_rules[[o]] %in% pd_main$cell[pd_main$outcome_code == o]))))

## ---- 5. Supplementary tables ---------------------------------------------------------
st1 <- strata_out |> dplyr::mutate(age_group = v3_age_labels[as.character(age_group)], core_profile = profile_display[as.character(core_profile)],
                                   dig = ifelse(outcome_code == "hosp", 1, 1)) |>
  dplyr::transmute(Outcome = outcome, `Age group (years)` = age_group, Profile = core_profile,
                   Cases = v3_n(n_cases), `% of cohort` = fmt(pct_of_cohort, 2), Events = v3_n(n_events), `Non-events` = v3_n(n_nonevents),
                   `% of all observed events` = fmt(burden_share_pct, 2),
                   `Observed crude risk` = ifelse(is.na(crude_risk_observed), "—", fmt(crude_risk_observed, 1)),
                   `Marginal risk (95% CI)` = ci_txt(marginal_risk, marginal_risk_lower, marginal_risk_upper, 1),
                   Unit = risk_unit, Support = support_class)
readr::write_csv(strata_out, file.path(pol_path$stab, "STP1_Strata_Risk_and_Observed_Burden.csv"))
pol_write_table_docx(st1, "Supplementary Table P1. Individual risk and observed burden across 48 age × core-condition profile strata",
                     paste("Marginal risk: model-based (v3 primary models; g-computed over the national covariate distribution of each age group). ",
                           "% of all observed events: observed events in the stratum / all observed events in the outcome cohort (full denominator). ",
                           "Hospitalisation risks in %, death risks per 10,000 cases. Support: adequate = ≥10 events and ≥10 non-events.",
                           "Observed burden shares are descriptive; they are not attributable fractions or preventable events."),
                     "STP1_Strata_Risk_and_Observed_Burden", size = 6.5)
st2 <- groups |> dplyr::transmute(Outcome = outcome, Group = group, Strata = n_strata, Cases = v3_n(n_cases), `% of cases` = fmt(pct_of_cases, 1),
                                  Events = v3_n(n_events), `% of observed events` = fmt(pct_of_events, 1),
                                  `Observed risk` = ifelse(is.na(observed_risk), "—", fmt(observed_risk, 1)), Unit = risk_unit)
readr::write_csv(groups, file.path(pol_path$stab, "STP2_Group_Shares_of_Cases_and_Events.csv"))
readr::write_csv(conc_pts, file.path(pol_path$stab, "STP2b_Risk_Ranked_Concentration.csv"))
readr::write_csv(top_tab, file.path(pol_path$stab, "STP2c_Highest_Risk_vs_Largest_Burden_Strata.csv"))
pol_write_table_docx(st2, "Supplementary Table P2. Shares of cases and observed severe outcomes by profile and age group",
                     paste("Observed counts in the v3 outcome cohorts. Risk-ranked concentration and the highest-risk versus largest-burden strata are in",
                           "STP2b and STP2c. Shares describe where observed events occurred; they are not causal attributable fractions."),
                     "STP2_Group_Shares_of_Cases_and_Events")

ck$write()
log100("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
